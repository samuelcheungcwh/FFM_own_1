"""4.2 OLS with a lagged daily VIX interaction, and the OLS parts of 4.4 (robustness).

Model, per portfolio i (daily excess returns):
    r_it = a + sum_k b_k f_kt + d D_t + sum_k g_k D_t f_kt + e_it,     D_t = 1[VIX_{t-1} > threshold]
g_k is the change in the loading on factor k on days that follow a high-VIX close. Of main interest:
g_SMB (VIX x size), g_RMW (VIX x robust/profitability), g_CMA (VIX x conservative/investment).

Cross-portfolio summaries use the equal-weighted portfolio of the test assets. OLS is linear, so its
coefficients are exactly the average of the individual coefficients, and its HAC standard errors
account for the correlation across portfolios.

4.4 here: thresholds 25, 30 and mean + 1 SD of lagged VIX; leave-one-crisis-out (re-estimate after
dropping one extended high-VIX episode at a time, episodes defined in vix_common.episodes).

Writes output/daily_vix/ols_*.csv and ols_results.md.
Usage: python src/vix_ols.py
"""
import numpy as np
import pandas as pd
import statsmodels.api as sm

from vix_common import (FACTORS, HAC_LAGS, INTERACT, OUT, THRESHOLDS, design, episodes, load_daily, ols_hac,
                        param_names, threshold_value, vix_dummy)

PRIMARY = "25"
GAMMAS = [f"{k}:D" for k in FACTORS]


def fit_avg(y_avg, f, D):
    """Interaction regression of the equal-weighted portfolio -> (params, t, Wald p of all g = 0)."""
    X = design(f, D)
    m = ols_hac(y_avg, X)
    R = np.zeros((len(GAMMAS), X.shape[1]))
    for i, g in enumerate(GAMMAS):
        R[i, list(X.columns).index(g)] = 1
    w = m.wald_test(R, scalar=True)
    return m, float(w.pvalue)


def per_portfolio(ex, f, D):
    X = design(f, D)
    X0 = design(f, D, interact=False)
    R = np.zeros((len(GAMMAS), X.shape[1]))
    for i, g in enumerate(GAMMAS):
        R[i, list(X.columns).index(g)] = 1
    rows = []
    for p in ex.columns:
        m = ols_hac(ex[p], X)
        base = sm.OLS(ex[p], X0).fit()
        row = {"portfolio": p}
        for n in param_names():
            row[n] = m.params[n]
            row[f"t_{n}"] = m.tvalues[n]
        row["wald_p_all_gamma"] = float(m.wald_test(R, scalar=True).pvalue)
        row["adj_R2_interaction"] = m.rsquared_adj
        row["adj_R2_base"] = base.rsquared_adj
        rows.append(row)
    return pd.DataFrame(rows).set_index("portfolio")


def grid_25(series):
    """Reshape the 25 portfolios (row-major: ME1 BM1..BM5, ME2 ...) to a 5 x 5 size x B/M grid."""
    return pd.DataFrame(series.values.reshape(5, 5), index=["Small", "2", "3", "4", "Big"],
                        columns=["Low", "2", "3", "4", "High"])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    f, sets = load_daily()
    vix = f["VIX_lag1"]
    print(f"Daily sample {f.index[0]:%Y-%m-%d} to {f.index[-1]:%Y-%m-%d}, T = {len(f)}, "
          f"lagged VIX mean {vix.mean():.1f}, sd {vix.std():.1f}")

    summary, per_port, loco, ep_rows, ep_load, grids = [], {}, [], [], [], {}
    md = []

    for spec in THRESHOLDS:
        thr = threshold_value(spec, vix)
        D = vix_dummy(vix, thr)
        eps = episodes(D)
        print(f"\nthreshold {spec} = {thr:.2f}: {int(D.sum())} high days ({D.mean():.1%}), {len(eps)} episodes")
        for s, ex in sets.items():
            avg = ex.mean(axis=1)
            m, wp = fit_avg(avg, f, D)
            for n in param_names():
                summary.append({"set": s, "threshold": spec, "thr_value": thr, "high_days": int(D.sum()),
                                "param": n, "coef": m.params[n], "t": m.tvalues[n], "p": m.pvalues[n]})
            summary.append({"set": s, "threshold": spec, "thr_value": thr, "high_days": int(D.sum()),
                            "param": "wald_p_all_gamma", "coef": wp, "t": np.nan, "p": wp})
            if spec == PRIMARY:
                pp = per_portfolio(ex, f, D)
                per_port[s] = pp
                pp.round(4).to_csv(OUT / f"ols_interaction_{s.split()[0].replace('/', '')}{s.split()[1]}_thr{spec}.csv")
                if s == "Size/BM 25":
                    for g in ["SMB:D", "RMW:D", "CMA:D"]:
                        grids[g] = pd.concat({"gamma": grid_25(pp[g]), "t": grid_25(pp[f"t_{g}"])}, axis=1)

    summ = pd.DataFrame(summary)
    summ.round(4).to_csv(OUT / "ols_summary_thresholds.csv", index=False)

    # ---- episodes at the primary threshold: dates and loadings estimated inside each episode
    D = vix_dummy(vix, threshold_value(PRIMARY, vix))
    eps = episodes(D)
    for (a, b, n) in eps:
        ep_rows.append({"start": a.date(), "end": b.date(), "trading_days": int(((f.index >= a) & (f.index <= b)).sum()),
                        "high_days": n, "mean_lagged_VIX": vix.loc[a:b].mean(), "peak_lagged_VIX": vix.loc[a:b].max()})
    pd.DataFrame(ep_rows).round(2).to_csv(OUT / "ols_crisis_episodes.csv", index=False)
    for s, ex in sets.items():
        avg = ex.mean(axis=1)
        out_ep = np.ones(len(f), bool)
        for (a, b, _) in eps:
            out_ep &= ~((f.index >= a) & (f.index <= b))
        windows = [(f"{a:%Y-%m}..{b:%Y-%m}", (f.index >= a) & (f.index <= b)) for (a, b, _) in eps]
        for label, mask in windows + [("outside all episodes", out_ep), ("full sample", np.ones(len(f), bool))]:
            m = ols_hac(avg[mask], sm.add_constant(f.loc[mask, FACTORS]))
            ep_load.append({"set": s, "window": label, "days": int(mask.sum()),
                            **{k: m.params[k] for k in FACTORS}, **{f"t_{k}": m.tvalues[k] for k in FACTORS}})
    pd.DataFrame(ep_load).round(4).to_csv(OUT / "ols_episode_loadings.csv", index=False)

    # ---- leave one crisis out (primary threshold)
    for s, ex in sets.items():
        avg = ex.mean(axis=1)
        for label, drop in [("none", None)] + [(f"{a:%Y-%m}..{b:%Y-%m}", (a, b)) for (a, b, _) in eps]:
            keep = np.ones(len(f), bool) if drop is None else ~((f.index >= drop[0]) & (f.index <= drop[1]))
            m, wp = fit_avg(avg[keep], f[keep], D[keep])
            loco.append({"set": s, "dropped_episode": label, "T": int(keep.sum()), "high_days": int(D[keep].sum()),
                         **{n: m.params[n] for n in GAMMAS}, **{f"t_{n}": m.tvalues[n] for n in GAMMAS},
                         "wald_p_all_gamma": wp})
    loco = pd.DataFrame(loco)
    loco.round(4).to_csv(OUT / "ols_leave_one_crisis_out.csv", index=False)

    # ---- report
    for s in sets:
        sub = summ[(summ.set == s) & summ.param.isin(GAMMAS + ["D"])]
        piv = sub.pivot(index="param", columns="threshold", values="coef").reindex(["D"] + GAMMAS)
        pt = sub.pivot(index="param", columns="threshold", values="t").reindex(["D"] + GAMMAS)
        both = pd.concat({"coef": piv[THRESHOLDS], "t": pt[THRESHOLDS]}, axis=1)
        md.append(f"## {s}: interaction terms by VIX threshold (equal-weighted portfolio, HAC {HAC_LAGS} lags)\n"
                  + both.round(3).to_markdown() + "\n")
        pp = per_portfolio_tables(per_port[s])
        md.append(f"### {s}: per-portfolio summary at threshold {PRIMARY}\n" + pp.round(3).to_markdown() + "\n")
        md.append(f"### {s}: leave-one-crisis-out (threshold {PRIMARY})\n"
                  + loco[loco.set == s].drop(columns="set").round(3).to_markdown(index=False) + "\n")
    md.append("## High-VIX episodes (threshold 25; runs merged when gaps <= 60 trading days, >= 20 high days)\n"
              + pd.DataFrame(ep_rows).round(1).to_markdown(index=False) + "\n")
    md.append("## Loadings of the equal-weighted portfolio inside each episode\n"
              + pd.DataFrame(ep_load).round(3).to_markdown(index=False) + "\n")
    hdr = (f"# OLS with lagged daily VIX interaction\nSample {f.index[0]:%Y-%m-%d} to {f.index[-1]:%Y-%m-%d}, "
           f"T = {len(f)}. D = 1[VIX(t-1) > threshold]; thresholds 25, 30 and mean+1SD "
           f"({threshold_value('1sd', vix):.1f}).\n\n")
    (OUT / "ols_results.md").write_text(hdr + "\n".join(md))
    for g, gr in grids.items():
        gr.round(4).to_csv(OUT / f"ols_grid_{g.split(':')[0]}.csv")
    print((OUT / "ols_results.md").read_text()[:6000])


def per_portfolio_tables(pp):
    """Average gamma and share of portfolios with |t| > 1.96 for each interaction term."""
    rows = {}
    for g in ["D"] + GAMMAS:
        rows[g] = {"mean_coef": pp[g].mean(), "share_|t|>1.96": (pp[f"t_{g}"].abs() > 1.96).mean(),
                   "share_pos": (pp[g] > 0).mean()}
    out = pd.DataFrame(rows).T
    out.loc["wald_all_gamma"] = {"mean_coef": np.nan, "share_|t|>1.96": (pp["wald_p_all_gamma"] < 0.05).mean(),
                                 "share_pos": np.nan}
    out.loc["adj_R2 base -> interaction"] = {"mean_coef": pp["adj_R2_base"].mean(),
                                             "share_|t|>1.96": pp["adj_R2_interaction"].mean(), "share_pos": np.nan}
    return out


if __name__ == "__main__":
    main()
