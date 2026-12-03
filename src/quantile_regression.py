"""FF5 OLS baseline vs. quantile regression on two sets of test assets.

Benchmark LHS : 25 size/BM portfolios (FF5's "home turf")
Main LHS      : FF 12 industry portfolios

Outputs (all in output/):
  ols_results.csv            OLS alpha (HAC t), loadings, R2 per portfolio
  grs_test.csv               GRS test per portfolio set
  quantile_coefficients.csv  beta(tau) with SE and 95% CI, long format
  pseudo_r1.csv              Koenker-Machado pseudo-R1 per portfolio and tau
  summary_by_set.csv         average OLS beta and beta(tau) per set and factor, plus spread q90-q10
  figures/*.png              coefficient-vs-tau plots

Note: the quantile intercept is NOT alpha. At tau=0.05 it is roughly the 5th percentile
of the residual distribution; only the median intercept is loosely comparable to OLS alpha.
"""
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
OUT = ROOT / "output/archive_v0"   # superseded by src/pipeline.py
FIG = OUT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

FACTORS = ["Mkt-RF", "SMB", "HML", "RMW", "CMA"]
TAUS = [0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95]
HAC_LAGS = 6
COLORS = {"Size/BM 25": "#2a78d6", "Industry 12": "#eb6834"}  # categorical slots 1 and 2

# ---------------------------------------------------------------- data
factors = pd.read_csv(ROOT / "data/processed/five_factors.csv", index_col=0, parse_dates=True)
sets = {
    "Size/BM 25": pd.read_csv(ROOT / "data/processed/return_25.csv", index_col=0, parse_dates=True),
    "Industry 12": pd.read_csv(ROOT / "data/processed/industry_12.csv", index_col=0, parse_dates=True),
}
dates = factors.index
for df in sets.values():
    dates = dates.intersection(df.index)
factors = factors.loc[dates]
X = sm.add_constant(factors[FACTORS])
excess = {name: df.loc[dates].sub(factors["RF"], axis=0) for name, df in sets.items()}
print(f"Sample: {dates[0]:%Y-%m} to {dates[-1]:%Y-%m}, T = {len(dates)} months")


# ---------------------------------------------------------------- helpers
def check_loss(u, tau):
    return np.sum(u * (tau - (u < 0)))


def pseudo_r1(y, fitted, tau):
    """Koenker & Machado (1999): 1 - V(tau, full) / V(tau, intercept only)."""
    v_full = check_loss(y - fitted, tau)
    v_null = check_loss(y - np.quantile(y, tau), tau)
    return 1 - v_full / v_null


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


# ---------------------------------------------------------------- 1. OLS baseline
ols_rows, grs_rows = [], []
for set_name, Y in excess.items():
    alphas, resids = [], []
    for p in Y.columns:
        m = sm.OLS(Y[p], X).fit(cov_type="HAC", cov_kwds={"maxlags": HAC_LAGS})
        row = {"set": set_name, "portfolio": p, "alpha": m.params["const"], "t_alpha": m.tvalues["const"]}
        row.update({f: m.params[f] for f in FACTORS})
        row["R2"] = m.rsquared
        ols_rows.append(row)
        alphas.append(m.params["const"])
        resids.append(m.resid.values)
    stat, pval = grs_test(np.array(alphas), np.column_stack(resids), factors[FACTORS].values)
    grs_rows.append({"set": set_name, "N": Y.shape[1], "T": len(Y), "GRS": stat, "p_value": pval,
                     "mean_abs_alpha": np.mean(np.abs(alphas)),
                     "mean_R2": np.mean([r["R2"] for r in ols_rows if r["set"] == set_name])})
ols = pd.DataFrame(ols_rows)
grs = pd.DataFrame(grs_rows)
ols.round(4).to_csv(OUT / "ols_results.csv", index=False)
grs.round(4).to_csv(OUT / "grs_test.csv", index=False)

# ---------------------------------------------------------------- 2. quantile regressions
qr_rows, r1_rows = [], []
for set_name, Y in excess.items():
    for p in Y.columns:
        y = Y[p].values
        for tau in TAUS:
            m = QuantReg(y, X.values).fit(q=tau, max_iter=5000)
            ci = m.conf_int(alpha=0.05)
            for j, term in enumerate(["const"] + FACTORS):
                qr_rows.append({"set": set_name, "portfolio": p, "tau": tau, "term": term,
                                "coef": m.params[j], "se": m.bse[j],
                                "ci_low": ci[j, 0], "ci_high": ci[j, 1]})
            r1_rows.append({"set": set_name, "portfolio": p, "tau": tau,
                            "pseudo_R1": pseudo_r1(y, X.values @ m.params, tau)})
    print(f"Quantile regressions done: {set_name}")
qr = pd.DataFrame(qr_rows)
r1 = pd.DataFrame(r1_rows)
qr.round(4).to_csv(OUT / "quantile_coefficients.csv", index=False)
r1.round(4).to_csv(OUT / "pseudo_r1.csv", index=False)

# ---------------------------------------------------------------- 3. summary by set
wide = qr[qr.term.isin(FACTORS)].pivot_table(index=["set", "portfolio", "term"], columns="tau", values="coef")
wide["spread_90_10"] = wide[0.90] - wide[0.10]
wide["abs_spread_90_10"] = wide["spread_90_10"].abs()
ols_long = ols.melt(id_vars=["set", "portfolio"], value_vars=FACTORS, var_name="term", value_name="ols")
wide = wide.reset_index().merge(ols_long, on=["set", "portfolio", "term"])
summary = (wide.groupby(["set", "term"])
           [["ols", 0.10, 0.50, 0.90, "spread_90_10", "abs_spread_90_10"]].mean()
           .rename(columns={0.10: "q10", 0.50: "q50", 0.90: "q90"}))
summary.columns = [f"mean_{c}" for c in summary.columns]
summary = summary.reindex(FACTORS, level="term").round(3)
summary.to_csv(OUT / "summary_by_set.csv")
wide.round(4).to_csv(OUT / "spread_by_portfolio.csv", index=False)

r1_summary = r1.groupby(["set", "tau"])["pseudo_R1"].mean().unstack("set").round(3)


# ---------------------------------------------------------------- 4. figures
def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e5e4df", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(colors="#555", labelsize=8)


# (a) headline: average beta(tau) per set, with OLS average as dashed reference
fig, axes = plt.subplots(1, 5, figsize=(16, 3.6), sharex=True)
for ax, f in zip(axes, FACTORS):
    for set_name, color in COLORS.items():
        sub = qr[(qr.set == set_name) & (qr.term == f)]
        g = sub.groupby("tau")["coef"]
        mean, lo, hi = g.mean(), g.quantile(0.25), g.quantile(0.75)
        ax.fill_between(mean.index, lo, hi, color=color, alpha=0.15, linewidth=0)
        ax.plot(mean.index, mean.values, color=color, linewidth=2, marker="o", markersize=4, label=set_name)
        ols_mean = ols.loc[ols.set == set_name, f].mean()
        ax.axhline(ols_mean, color=color, linewidth=1, linestyle="--")
    ax.set_title(f, fontsize=10, color="#222")
    ax.set_xlabel("quantile τ", fontsize=8, color="#555")
    style(ax)
axes[0].set_ylabel("loading", fontsize=8, color="#555")
axes[0].legend(fontsize=8, frameon=False, loc="best")
fig.suptitle("FF5 loadings across quantiles: average across portfolios (band = interquartile range across "
             "portfolios, dashed = average OLS beta)", fontsize=10, color="#222", x=0.01, ha="left")
fig.tight_layout()
fig.savefig(FIG / "avg_loading_by_tau.png", dpi=200)
plt.close(fig)

# (b) per-portfolio grids, one figure per set and factor, with 95% CI and OLS line
for set_name, Y in excess.items():
    n = Y.shape[1]
    ncols = 5 if n == 25 else 4
    nrows = int(np.ceil(n / ncols))
    color = COLORS[set_name]
    tag = "size_bm25" if n == 25 else "industry12"
    for f in FACTORS:
        fig, axes = plt.subplots(nrows, ncols, figsize=(3 * ncols, 2.2 * nrows), sharex=True, sharey=True)
        for ax, p in zip(axes.flat, Y.columns):
            sub = qr[(qr.set == set_name) & (qr.portfolio == p) & (qr.term == f)]
            ax.fill_between(sub.tau, sub.ci_low, sub.ci_high, color=color, alpha=0.18, linewidth=0)
            ax.plot(sub.tau, sub.coef, color=color, linewidth=2, marker="o", markersize=3)
            ax.axhline(ols.loc[(ols.set == set_name) & (ols.portfolio == p), f].item(),
                       color="#555", linewidth=1, linestyle="--")
            ax.set_title(p, fontsize=8, color="#222")
            style(ax)
        for ax in axes.flat[n:]:
            ax.set_visible(False)
        fig.suptitle(f"{set_name}: {f} loading by quantile (band = 95% CI, dashed = OLS)",
                     fontsize=10, color="#222", x=0.01, ha="left")
        fig.tight_layout()
        fig.savefig(FIG / f"{tag}_{f.replace('-', '')}.png", dpi=150)
        plt.close(fig)

# (c) pseudo-R1 by tau vs OLS R2
fig, ax = plt.subplots(figsize=(5.5, 3.6))
for set_name, color in COLORS.items():
    ax.plot(r1_summary.index, r1_summary[set_name], color=color, linewidth=2, marker="o", markersize=4,
            label=f"{set_name} pseudo-R¹")
style(ax)
ax.set_xlabel("quantile τ", fontsize=8, color="#555")
ax.set_ylabel("mean pseudo-R¹", fontsize=8, color="#555")
ax.legend(fontsize=8, frameon=False)
ax.set_title("Goodness of fit across quantiles (Koenker–Machado)", fontsize=10, color="#222", loc="left")
fig.tight_layout()
fig.savefig(FIG / "pseudo_r1_by_tau.png", dpi=200)
plt.close(fig)

# ---------------------------------------------------------------- 5. console + markdown report
pd.set_option("display.width", 200)
report = [
    "# FF5: OLS baseline vs quantile regression",
    f"Sample {dates[0]:%Y-%m} to {dates[-1]:%Y-%m}, T = {len(dates)} months. Excess returns, value-weighted.",
    "Quantile intercepts are not alphas; only loadings are compared across τ.",
    "", "## 1. OLS baseline and GRS test", grs.round(3).to_markdown(index=False),
    "", "## 2. Average loadings by set: OLS vs τ = 0.10 / 0.50 / 0.90",
    "`mean_spread_90_10` = average of β(0.90) − β(0.10); `mean_abs_spread_90_10` ignores the sign.",
    summary.to_markdown(),
    "", "## 3. Mean pseudo-R¹ by τ", r1_summary.to_markdown(),
    "", "## 4. Industry 12: OLS loadings and R²",
    ols[ols.set == "Industry 12"].drop(columns="set").round(3).to_markdown(index=False),
    "", "## 5. Industry 12: β(0.90) − β(0.10) by factor",
    wide[wide.set == "Industry 12"].pivot(index="portfolio", columns="term", values="spread_90_10")
    [FACTORS].round(3).to_markdown(),
    "", "## Figures",
    "- `figures/avg_loading_by_tau.png`: headline comparison",
    "- `figures/pseudo_r1_by_tau.png`: fit across quantiles",
    "- `figures/industry12_<factor>.png`, `figures/size_bm25_<factor>.png`: per-portfolio β(τ) with 95% CI",
]
(OUT / "results_summary.md").write_text("\n".join(report) + "\n")
print("\n".join(report[:12]))
print(f"\nAll outputs written to {OUT}")
