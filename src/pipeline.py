"""FF5: OLS + GRS baseline, quantile regressions, and bootstrap tests of beta(0.1) = beta(0.9).

Test assets (left-hand side):
  Size/BM 25   25 size x book-to-market portfolios   (benchmark: FF5's own sorts)
  E/P 10       10 earnings-to-price deciles          (valuation sort, not a factor sort)
  Industry 12  FF 12 industry portfolios             (economic grouping, no characteristic sort)

Steps
  1. OLS with HAC standard errors, GRS test per set
  2. Quantile regressions at tau = 0.1, 0.3, 0.5, 0.7, 0.9 with 95% confidence bands
     (statsmodels kernel-based robust SEs) and Koenker-Machado pseudo-R1
  3. Moving-block bootstrap (same resampled months for every portfolio):
       - per portfolio x factor: H0 beta(0.9) = beta(0.1), BH-adjusted within each set
       - per portfolio, all 5 factors jointly (Wald chi2(5))
       - between sets: noise-corrected heterogeneity H = mean[spread^2 - Var_boot(spread)]
  4. Tables, figures and results_summary.md in output/<freq>/

Note: quantile intercepts are not alphas, so only loadings are compared across tau.

Usage: python src/pipeline.py [--freq monthly] [--B 999]
"""
import argparse
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.regression.quantile_regression import QuantReg
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
FACTORS = ["Mkt-RF", "SMB", "HML", "RMW", "CMA"]
TAUS = [0.1, 0.3, 0.5, 0.7, 0.9]
TEST_LO, TEST_HI = 0.1, 0.9
BENCHMARK = "Size/BM 25"
COLORS = {"Size/BM 25": "#2a78d6", "E/P 10": "#eb6834", "Industry 12": "#1baf7a"}  # categorical slots 1-3

# Per-frequency settings. Daily is not wired up yet: E/P has no daily data and the daily
# files still need a processing step.
CONFIG = {
    "monthly": {
        "factors": "five_factors.csv",
        "sets": {"Size/BM 25": "return_25.csv", "E/P 10": "ep_10.csv", "Industry 12": "industry_12.csv"},
        "hac_lags": 6,
        "block": 12,      # months
    },
}


# ------------------------------------------------------------------ data
def load(freq):
    cfg = CONFIG[freq]
    proc = ROOT / "data/processed"
    factors = pd.read_csv(proc / cfg["factors"], index_col=0, parse_dates=True)
    frames = {k: pd.read_csv(proc / v, index_col=0, parse_dates=True) for k, v in cfg["sets"].items()}
    dates = factors.index
    for df in frames.values():
        dates = dates.intersection(df.index)
    factors = factors.loc[dates]
    excess = {k: df.loc[dates].sub(factors["RF"], axis=0) for k, df in frames.items()}
    return factors, excess


# ------------------------------------------------------------------ helpers
def grs_test(alphas, resid, f):
    """Gibbons, Ross & Shanken (1989). alphas (N,), resid (T,N), f (T,L)."""
    T, N = resid.shape
    L = f.shape[1]
    sigma = resid.T @ resid / (T - L - 1)
    mu = f.mean(axis=0)
    omega = np.cov(f, rowvar=False, ddof=1)
    stat = (T / N) * ((T - N - L) / (T - L - 1)) * (alphas @ np.linalg.solve(sigma, alphas)) \
        / (1 + mu @ np.linalg.solve(omega, mu))
    return stat, 1 - stats.f.cdf(stat, N, T - N - L)


def pseudo_r1(y, fitted, tau):
    """Koenker & Machado (1999): 1 - V(full model) / V(intercept only)."""
    def loss(u):
        return np.sum(u * (tau - (u < 0)))
    return 1 - loss(y - fitted) / loss(y - np.quantile(y, tau))


def bh(p):
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    adj = p[order] * len(p) / np.arange(1, len(p) + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty_like(adj)
    out[order] = np.minimum(adj, 1)
    return out


def spreads(X, Y):
    """beta(TEST_HI) - beta(TEST_LO) for every portfolio, shape (n_portfolios, n_factors)."""
    warnings.filterwarnings("ignore")
    out = np.empty((Y.shape[1], len(FACTORS)))
    for i in range(Y.shape[1]):
        hi = QuantReg(Y[:, i], X).fit(q=TEST_HI, max_iter=5000).params[1:]
        lo = QuantReg(Y[:, i], X).fit(q=TEST_LO, max_iter=5000).params[1:]
        out[i] = hi - lo
    return out


def _init(X, Y, block):
    global X_G, Y_G, BLOCK_G
    X_G, Y_G, BLOCK_G = X, Y, block


def _draw(seed):
    rng = np.random.default_rng(seed)
    n = len(X_G)
    starts = rng.integers(0, n - BLOCK_G + 1, size=n // BLOCK_G + 1)
    idx = np.concatenate([np.arange(s, s + BLOCK_G) for s in starts])[:n]
    return spreads(X_G[idx], Y_G[idx])


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e5e4df", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(colors="#555", labelsize=8)


# ------------------------------------------------------------------ main
def main(freq, B):
    cfg = CONFIG[freq]
    out = ROOT / "output" / freq
    fig_dir = out / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    warnings.filterwarnings("ignore")

    factors, excess = load(freq)
    X = sm.add_constant(factors[FACTORS])
    Xv = X.values
    T = len(X)
    print(f"[{freq}] {factors.index[0]:%Y-%m} to {factors.index[-1]:%Y-%m}, T = {T}")

    # ---- 1. OLS + GRS
    ols_rows, grs_rows = [], []
    for s, Y in excess.items():
        alphas, resids = [], []
        for p in Y.columns:
            m = sm.OLS(Y[p], X).fit(cov_type="HAC", cov_kwds={"maxlags": cfg["hac_lags"]})
            row = {"set": s, "portfolio": p, "alpha": m.params["const"], "t_alpha": m.tvalues["const"]}
            for f in FACTORS:
                row[f] = m.params[f]
                row[f"t_{f}"] = m.tvalues[f]
            row["R2"] = m.rsquared
            ols_rows.append(row)
            alphas.append(m.params["const"])
            resids.append(m.resid.values)
        stat, pv = grs_test(np.array(alphas), np.column_stack(resids), factors[FACTORS].values)
        grs_rows.append({"set": s, "N": Y.shape[1], "T": T, "GRS": stat, "p_value": pv,
                         "mean_abs_alpha": np.mean(np.abs(alphas)),
                         "n_alpha_sig_5pct": sum(abs(r["t_alpha"]) > 1.96 for r in ols_rows if r["set"] == s),
                         "mean_R2": np.mean([r["R2"] for r in ols_rows if r["set"] == s])})
    ols = pd.DataFrame(ols_rows)
    grs = pd.DataFrame(grs_rows)
    ols.round(4).to_csv(out / "ols_results.csv", index=False)
    grs.round(4).to_csv(out / "grs_test.csv", index=False)

    # ---- 2. quantile regressions with 95% bands
    qr_rows, r1_rows = [], []
    for s, Y in excess.items():
        for p in Y.columns:
            y = Y[p].values
            for tau in TAUS:
                m = QuantReg(y, Xv).fit(q=tau, max_iter=5000)
                ci = m.conf_int(alpha=0.05)
                for j, term in enumerate(["const"] + FACTORS):
                    qr_rows.append({"set": s, "portfolio": p, "tau": tau, "term": term, "coef": m.params[j],
                                    "se": m.bse[j], "ci_low": ci[j, 0], "ci_high": ci[j, 1]})
                r1_rows.append({"set": s, "portfolio": p, "tau": tau,
                                "pseudo_R1": pseudo_r1(y, Xv @ m.params, tau)})
    qr = pd.DataFrame(qr_rows)
    r1 = pd.DataFrame(r1_rows)
    qr.round(4).to_csv(out / "quantile_coefficients.csv", index=False)
    r1.round(4).to_csv(out / "pseudo_r1.csv", index=False)
    r1_summary = r1.groupby(["tau", "set"])["pseudo_R1"].mean().unstack("set")[list(excess)].round(3)

    # ---- 3. bootstrap test of beta(0.9) = beta(0.1)
    labels = [(s, p) for s, Y in excess.items() for p in Y.columns]
    set_of = np.array([s for s, _ in labels])
    Yall = np.column_stack([Y.values for Y in excess.values()])
    t0 = time.time()
    spread = spreads(Xv, Yall)                                         # (P, K)
    with Pool(initializer=_init, initargs=(Xv, Yall, cfg["block"])) as pool:
        draws = np.stack(pool.map(_draw, range(B), chunksize=8))       # (B, P, K)
    print(f"[{freq}] bootstrap: B = {B}, block = {cfg['block']}, {time.time() - t0:.0f}s")
    np.savez_compressed(out / "bootstrap_draws.npz", spread=spread, draws=draws.astype(np.float32),
                        labels=np.array([f"{s}|{p}" for s, p in labels]), factors=FACTORS)
    se = draws.std(axis=0, ddof=1)
    z = spread / se

    tests = []
    for i, (s, p) in enumerate(labels):
        for k, f in enumerate(FACTORS):
            tests.append({"set": s, "portfolio": p, "factor": f, "spread_90_10": spread[i, k],
                          "boot_se": se[i, k], "ci_low": np.percentile(draws[:, i, k], 2.5),
                          "ci_high": np.percentile(draws[:, i, k], 97.5), "z": z[i, k],
                          "p_value": 2 * (1 - stats.norm.cdf(abs(z[i, k])))})
    tests = pd.DataFrame(tests)
    tests["p_bh"] = tests.groupby("set")["p_value"].transform(bh)

    joint = []
    for i, (s, p) in enumerate(labels):
        stat = spread[i] @ np.linalg.pinv(np.cov(draws[:, i], rowvar=False)) @ spread[i]
        joint.append({"set": s, "portfolio": p, "wald_5factors": stat,
                      "p_value": 1 - stats.chi2.cdf(stat, len(FACTORS))})
    joint = pd.DataFrame(joint)

    counts = (tests.assign(n_tests=1, reject_5pct=tests.p_value < 0.05, reject_bh=tests.p_bh < 0.05)
              .groupby(["set", "factor"])[["n_tests", "reject_5pct", "reject_bh"]].sum()
              .reindex(pd.MultiIndex.from_product([list(excess), FACTORS], names=["set", "factor"])))
    totals = counts.groupby(level="set", sort=False).sum()
    totals["expected_by_chance"] = (totals.n_tests * 0.05).round(1)
    totals["joint_5factor_rejections"] = joint.groupby("set").p_value.apply(lambda p: (p < 0.05).sum())
    totals["N_portfolios"] = joint.groupby("set").size()

    # between-set comparison, noise-corrected
    var = se ** 2
    h_point = spread ** 2 - var
    h_boot = draws ** 2 - var
    comps = []
    set_names = list(excess)
    pairs = [(a, b) for i, a in enumerate(set_names) for b in set_names[i + 1:]]
    for a, b in pairs:
        ia, ib = set_of == a, set_of == b
        for k, f in list(enumerate(FACTORS)) + [(slice(None), "All factors")]:
            ha = h_point[ia][:, k].mean()
            hb = h_point[ib][:, k].mean()
            db = h_boot[:, ia][:, :, k].reshape(B, -1).mean(1) - h_boot[:, ib][:, :, k].reshape(B, -1).mean(1)
            sd = db.std(ddof=1)
            zz = (ha - hb) / sd
            comps.append({"set_A": a, "set_B": b, "factor": f,
                          "rms_true_spread_A": np.sqrt(max(ha, 0)), "rms_true_spread_B": np.sqrt(max(hb, 0)),
                          "mean_abs_spread_A": np.abs(spread[ia][:, k]).mean(),
                          "mean_abs_spread_B": np.abs(spread[ib][:, k]).mean(),
                          "H_diff": ha - hb, "boot_se": sd, "z": zz,
                          "p_two_sided": 2 * (1 - stats.norm.cdf(abs(zz)))})
    comps = pd.DataFrame(comps)

    tests.round(4).to_csv(out / "test_spread_by_portfolio.csv", index=False)
    joint.round(4).to_csv(out / "test_joint_by_portfolio.csv", index=False)
    counts.to_csv(out / "test_rejection_counts.csv")
    totals.to_csv(out / "test_rejection_totals.csv")
    comps.round(4).to_csv(out / "test_set_comparison.csv", index=False)

    # ---- 4. figures
    # (a) average loading by tau per set, band = interquartile range across portfolios
    fig, axes = plt.subplots(1, 5, figsize=(16, 3.6), sharex=True)
    for ax, f in zip(axes, FACTORS):
        for s, color in COLORS.items():
            g = qr[(qr.set == s) & (qr.term == f)].groupby("tau")["coef"]
            mean = g.mean()
            ax.fill_between(mean.index, g.quantile(0.25), g.quantile(0.75), color=color, alpha=0.12, linewidth=0)
            ax.plot(mean.index, mean.values, color=color, linewidth=2, marker="o", markersize=4, label=s)
            ax.axhline(ols.loc[ols.set == s, f].mean(), color=color, linewidth=1, linestyle="--")
        ax.set_title(f, fontsize=10, color="#222")
        ax.set_xlabel("quantile τ", fontsize=8, color="#555")
        ax.set_xticks(TAUS)
        style(ax)
    axes[0].set_ylabel("loading", fontsize=8, color="#555")
    axes[0].legend(fontsize=8, frameon=False)
    fig.suptitle("FF5 loadings across quantiles, average across portfolios "
                 "(band = interquartile range across portfolios, dashed = average OLS beta)",
                 fontsize=10, color="#222", x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(fig_dir / "avg_loading_by_tau.png", dpi=200)
    plt.close(fig)

    # (b) per-portfolio grids with 95% bands and OLS line
    for s, Y in excess.items():
        n = Y.shape[1]
        ncols = 5 if n in (10, 25) else 4
        nrows = int(np.ceil(n / ncols))
        tag = s.lower().replace("/", "").replace(" ", "_")
        for f in FACTORS:
            fig, axes = plt.subplots(nrows, ncols, figsize=(3 * ncols, 2.2 * nrows), sharex=True, sharey=True,
                                     squeeze=False)
            for ax, p in zip(axes.flat, Y.columns):
                sub = qr[(qr.set == s) & (qr.portfolio == p) & (qr.term == f)]
                ax.fill_between(sub.tau, sub.ci_low, sub.ci_high, color=COLORS[s], alpha=0.18, linewidth=0)
                ax.plot(sub.tau, sub.coef, color=COLORS[s], linewidth=2, marker="o", markersize=3)
                ax.axhline(ols.loc[(ols.set == s) & (ols.portfolio == p), f].item(),
                           color="#555", linewidth=1, linestyle="--")
                pb = tests.loc[(tests.set == s) & (tests.portfolio == p) & (tests.factor == f), "p_value"].item()
                ax.set_title(f"{p}   p(β.9=β.1) = {pb:.2f}", fontsize=8, color="#222")
                ax.set_xticks(TAUS)
                style(ax)
            for ax in axes.flat[n:]:
                ax.set_visible(False)
            fig.suptitle(f"{s}: {f} loading by quantile (band = 95% CI, dashed = OLS; "
                         f"p = bootstrap test, unadjusted)", fontsize=10, color="#222", x=0.01, ha="left")
            fig.tight_layout()
            fig.savefig(fig_dir / f"{tag}_{f.replace('-', '')}.png", dpi=150)
            plt.close(fig)

    # (c) pseudo-R1 by tau
    fig, ax = plt.subplots(figsize=(5.5, 3.6))
    for s, color in COLORS.items():
        ax.plot(r1_summary.index, r1_summary[s], color=color, linewidth=2, marker="o", markersize=4, label=s)
    style(ax)
    ax.set_xticks(TAUS)
    ax.set_xlabel("quantile τ", fontsize=8, color="#555")
    ax.set_ylabel("mean pseudo-R¹", fontsize=8, color="#555")
    ax.legend(fontsize=8, frameon=False)
    ax.set_title("Goodness of fit across quantiles (Koenker–Machado)", fontsize=10, color="#222", loc="left")
    fig.tight_layout()
    fig.savefig(fig_dir / "pseudo_r1_by_tau.png", dpi=200)
    plt.close(fig)

    # (d) spread estimates with bootstrap 95% CI, every portfolio, one panel per factor
    fig, axes = plt.subplots(1, 5, figsize=(17, 8), sharey=True)
    order = [f"{s} | {p}" for s, p in labels]
    ypos = np.arange(len(order))[::-1]
    for ax, f in zip(axes, FACTORS):
        sub = tests[tests.factor == f].reset_index(drop=True)
        for i, r in sub.iterrows():
            c = COLORS[r.set]
            ax.plot([r.ci_low, r.ci_high], [ypos[i]] * 2, color=c, linewidth=1.5, alpha=0.6)
            ax.plot(r.spread_90_10, ypos[i], "o", color=c, markersize=4)
        ax.axvline(0, color="#555", linewidth=1)
        ax.set_title(f, fontsize=10, color="#222")
        ax.set_xlabel("β(0.9) − β(0.1)", fontsize=8, color="#555")
        style(ax)
        ax.grid(axis="y", visible=False)
    axes[0].set_yticks(ypos)
    axes[0].set_yticklabels([o.split(" | ")[1] for o in order], fontsize=6)
    handles = [plt.Line2D([], [], color=c, marker="o", linewidth=1.5, label=s) for s, c in COLORS.items()]
    fig.legend(handles=handles, loc="upper right", fontsize=8, frameon=False, ncol=3)
    fig.suptitle("Spread β(0.9) − β(0.1) with block-bootstrap 95% CI (crossing 0 = not significant)",
                 fontsize=10, color="#222", x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(fig_dir / "spread_ci_all_portfolios.png", dpi=200)
    plt.close(fig)

    # ---- 5. report
    sig = tests[tests.p_bh < 0.05].sort_values("p_value")
    ols_avg = ols.groupby("set")[FACTORS].mean().reindex(list(excess)).round(3)
    report = [
        f"# FF5 OLS vs quantile regression ({freq})",
        f"Sample {factors.index[0]:%Y-%m} to {factors.index[-1]:%Y-%m}, T = {T}. Value-weighted excess returns.",
        f"Quantiles τ = {TAUS}. Bootstrap: moving blocks of {cfg['block']}, B = {B}, same resampled periods "
        "for every portfolio. Quantile intercepts are not alphas.",
        "",
        "## 1. OLS baseline and GRS test",
        f"HAC standard errors with {cfg['hac_lags']} lags. GRS assumes normal residuals (see footnote in paper).",
        grs.round(3).to_markdown(index=False),
        "", "Average OLS loadings by set:", ols_avg.to_markdown(),
        "",
        "## 2. Fit across quantiles (mean Koenker–Machado pseudo-R¹)",
        r1_summary.to_markdown(),
        "",
        "## 3. Test of β(0.9) = β(0.1)",
        "Each portfolio × factor tested separately; BH = Benjamini–Hochberg adjustment within each set.",
        totals.to_markdown(),
        "", "By factor:", counts.to_markdown(),
        "",
        "## 4. Do sets differ in quantile heterogeneity? (noise-corrected)",
        "`rms_true_spread` = √mean(spread² − bootstrap variance), the typical true spread after removing "
        "estimation noise. H_diff = A − B in mean squared true spread; two-sided p.",
        comps[comps.factor == "All factors"].round(3).to_markdown(index=False),
        "", "By factor:",
        comps[comps.factor != "All factors"].round(3).to_markdown(index=False),
        "",
        "## 5. Individual spreads significant after BH correction",
        sig[["set", "portfolio", "factor", "spread_90_10", "ci_low", "ci_high", "z", "p_value", "p_bh"]]
        .round(3).to_markdown(index=False) if len(sig) else "None.",
        "",
        "## Figures",
        "- `figures/avg_loading_by_tau.png`: average β(τ) per set vs average OLS beta",
        "- `figures/spread_ci_all_portfolios.png`: every spread with its bootstrap 95% CI",
        "- `figures/pseudo_r1_by_tau.png`: fit across quantiles",
        "- `figures/<set>_<factor>.png`: per-portfolio β(τ) with 95% bands, OLS line and test p-value",
    ]
    (out / "results_summary.md").write_text("\n".join(report) + "\n")
    print(f"[{freq}] outputs written to {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--freq", default="monthly", choices=list(CONFIG))
    ap.add_argument("--B", type=int, default=999)
    a = ap.parse_args()
    main(a.freq, a.B)
