"""Step 4 (4.4): robustness of the VIX interaction (OLS, three models) and of the QR gamma(VIX x SMB).

  - thresholds: VIX(t-1) > 25 (baseline), > 30, > mean + 1 SD of lagged VIX
  - leave-one-crisis-out: drop one extended high-VIX episode (threshold 25) at a time and re-estimate
    (episodes = runs of high-VIX days merged when <= 60 trading days apart, with >= 20 high days)
OLS: gamma and HAC t of the equal-weighted portfolio. QR: cross-portfolio average gamma(tau); thresholds use the date-block
bootstrap (B = --B), leave-one-crisis-out reports point estimates only.
Output: output/04_robustness/
Usage: python src/s4_robustness.py [--B 100] [--block 21]
"""
import argparse

import numpy as np
import pandas as pd

from common import FACTORS, HAC_LAGS, INTERACTIONS, QUANTILES, design, episodes, load, ols_hac, out_dir, threshold_value, vix_dummy
from s3_vix_qr import Q05, Q95, fit_qr, bootstrap, wald_equal

GAM = 6                    # column of D x SMB in the six-factor design

THRESHOLDS = ["25", "30", "1sd"]


def ols_gammas(f, avg, D):
    """gamma and t for the three single-interaction models, equal-weighted portfolio."""
    out = {}
    for w in INTERACTIONS:
        m = ols_hac(avg, design(f, D, w), HAC_LAGS["daily"])
        out[f"VIX x {w}"] = (m.params[f"{w}:D"], m.tvalues[f"{w}:D"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--B", type=int, default=100)
    ap.add_argument("--block", type=int, default=21)
    a = ap.parse_args()
    out = out_dir("04_robustness")
    f, sets = load("daily")
    vix = f["VIX_lag1"]
    D25 = vix_dummy(vix, 25.0)
    eps = episodes(D25)
    ep_tab = pd.DataFrame([{"start": x.date(), "end": y.date(), "high_days": n, "peak_lagged_VIX": vix.loc[x:y].max()}
                           for x, y, n in eps])
    ep_tab.round(1).to_csv(out / "episodes.csv", index=False)
    drops = [("none", None)] + [(f"{x:%Y-%m}..{y:%Y-%m}", (x, y)) for x, y, _ in eps]

    ols_thr, ols_loco, qr_thr, qr_loco = [], [], [], []
    for s, ex in sets.items():
        avg = ex.mean(axis=1)
        for spec in THRESHOLDS:
            thr = threshold_value(spec, vix)
            D = vix_dummy(vix, thr)
            for model, (g, t) in ols_gammas(f, avg, D).items():
                ols_thr.append({"set": s, "threshold": spec, "VIX_level": round(thr, 1), "high_days": int(D.sum()),
                                "model": model, "gamma": g, "t": t})
        for label, drop in drops:
            keep = np.ones(len(f), bool) if drop is None else ~((f.index >= drop[0]) & (f.index <= drop[1]))
            for model, (g, t) in ols_gammas(f[keep], avg[keep], D25[keep]).items():
                ols_loco.append({"set": s, "dropped_episode": label, "T": int(keep.sum()), "model": model, "gamma": g, "t": t})
            e = fit_qr(design(f[keep], D25[keep], "SMB").values, ex[keep].values).mean(0)[:, GAM]
            qr_loco.append({"set": s, "dropped_episode": label, **{f"gamma_q{q}": e[i] for i, q in enumerate(QUANTILES)},
                            "gamma_q95_minus_q05": e[Q95] - e[Q05]})
        for spec in ["30", "1sd"]:
            D = vix_dummy(vix, threshold_value(spec, vix))
            X = design(f, D, "SMB").values
            e = fit_qr(X, ex.values).mean(0)[:, GAM]
            _, (dr,) = bootstrap(None, [X], ex.values, a.block, a.B, seed0=10_000)
            dr = dr.mean(1)[:, :, GAM]
            se = dr.std(0, ddof=1)
            sp_se = (dr[:, Q95] - dr[:, Q05]).std(ddof=1)
            qr_thr.append({"set": s, "threshold": spec, **{f"gamma_q{q}": e[i] for i, q in enumerate(QUANTILES)},
                           **{f"t_q{q}": e[i] / se[i] for i, q in enumerate(QUANTILES)},
                           "gamma_q95_minus_q05": e[Q95] - e[Q05], "t_spread": (e[Q95] - e[Q05]) / sp_se,
                           "wald_equal_p": wald_equal(e, dr)[1]})
        print(f"[{s}] done")

    tabs = {"ols_thresholds": pd.DataFrame(ols_thr), "ols_leave_one_crisis_out": pd.DataFrame(ols_loco),
            "qr_thresholds": pd.DataFrame(qr_thr), "qr_leave_one_crisis_out": pd.DataFrame(qr_loco)}
    for k, t in tabs.items():
        t.round(4).to_csv(out / f"{k}.csv", index=False)

    def wide(t, idx, cols="model"):
        return pd.concat({v: t.pivot_table(index=idx, columns=cols, values=v, sort=False) for v in ["gamma", "t"]}, axis=1)

    md = ["# Step 4 (4.4): robustness\n",
          f"Baseline threshold 25 (the 1SD threshold is {threshold_value('1sd', vix):.1f}). OLS: equal-weighted portfolio, HAC t.\n",
          "## High-VIX episodes (threshold 25)\n" + ep_tab.round(1).to_markdown(index=False),
          "\n## OLS: gamma by VIX threshold\n" + wide(tabs["ols_thresholds"], ["set", "threshold"]).round(3).to_markdown(),
          "\n## OLS: leave-one-crisis-out\n" + wide(tabs["ols_leave_one_crisis_out"], ["set", "dropped_episode"]).round(3).to_markdown(),
          f"\n## QR: gamma(VIX x SMB) by threshold (bootstrap B = {a.B}, block {a.block})\n"
          + tabs["qr_thresholds"].round(3).to_markdown(index=False),
          "\n## QR: leave-one-crisis-out, gamma(VIX x SMB) (threshold 25, point estimates)\n"
          + tabs["qr_leave_one_crisis_out"].round(4).to_markdown(index=False) + "\n"]
    (out / "summary.md").write_text("\n".join(md))
    print("\n".join(md[:5]))


if __name__ == "__main__":
    main()
