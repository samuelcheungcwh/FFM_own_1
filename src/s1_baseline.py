"""Step 1: FF5 baseline on 25 size x B/M and 49 industry portfolios.

Samples: daily and monthly 1990-01 to 2026-09, and monthly 1963-07 to 2026-09.
Outputs in output/01_baseline/:
  summary.md   FF5 tables (1990, 1963), daily vs monthly correlations, 5x5 alpha grid
  appendix.md  definitions and data notes
  fig_industry_alpha.png, ff5_summary.csv, alpha_by_portfolio.csv, daily_vs_monthly.csv
Usage: python src/s1_baseline.py
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm

from common import FACTORS, HAC_LAGS, PROC, grs_test, load, ols_hac, out_dir
from s2_vix_ols import NAMES

SETS = ["Size/BM 25", "Industry 49"]
MAIN = "monthly 1990-2026"          # sample used for the 5x5 grid and the industry figure

DATA_MODEL = r"""## Data

| Item | Description |
|---|---|
| Portfolio returns | 25 size x B/M and 49 industry portfolios, value-weighted, Kenneth French Data Library |
| Factors and risk-free rate | Fama-French five factors, same source |
| Samples | Daily and monthly 1990-01 to 2026-09; monthly 1963-07 to 2026-09 |
| Dependent variable | Portfolio return minus the risk-free rate, in % |

## Model

$$
r_{it} = \alpha_i + \beta_{i1}\mathrm{MktRF}_t + \beta_{i2}\mathrm{SMB}_t + \beta_{i3}\mathrm{HMLO}_t
+ \beta_{i4}\mathrm{RMW}_t + \beta_{i5}\mathrm{CMA}_t + \varepsilon_{it}
$$

GRS tests all alphas jointly:

$$H_0: \alpha_1 = \cdots = \alpha_N = 0$$
"""


def run_ff5(ex, f, lags, scale):
    """Alpha (scaled to % per month), HAC t and R2 per portfolio; GRS on periods where all portfolios exist."""
    rows = []
    for p in ex.columns:
        y = ex[p].dropna()
        m = ols_hac(y, sm.add_constant(f.loc[y.index, FACTORS]), lags)
        rows.append({"portfolio": p, "T_i": len(y), "alpha": m.params["const"] * scale, "se": m.bse["const"] * scale,
                     "t": m.tvalues["const"], "R2": m.rsquared, "adj_R2": m.rsquared_adj, "mean_excess": y.mean() * scale})
    tab = pd.DataFrame(rows)

    bal = ex.dropna()
    X = sm.add_constant(f.loc[bal.index, FACTORS]).values
    coef = np.linalg.lstsq(X, bal.values, rcond=None)[0]
    grs, p_value = grs_test(coef[0], bal.values - X @ coef, X[:, 1:])
    summary = {"N": ex.shape[1], "T": len(ex), "T_GRS": len(bal), "GRS": grs, "GRS_p": p_value,
               "mean_abs_alpha": tab.alpha.abs().mean(),
               "alpha_over_excess": tab.alpha.abs().mean() / tab.mean_excess.abs().mean(),
               "share_sig5": (tab.t.abs() > 1.96).mean(), "mean_R2": tab.R2.mean(), "mean_adj_R2": tab.adj_R2.mean()}
    return tab, summary


def estimate():
    """FF5 for both portfolio sets in all three samples."""
    tabs, summaries = [], []
    for sample, freq, key in [("daily 1990-2026", "daily", "daily"), (MAIN, "monthly", "monthly"),
                              ("monthly 1963-2026", "monthly", "monthly_full")]:
        f, sets = load(key)
        scale = len(f) / f.index.to_period("M").nunique() if key == "daily" else 1.0
        for s in SETS:
            tab, summary = run_ff5(sets[s], f, HAC_LAGS[key], scale)
            tabs.append(tab.assign(sample=sample, set=s))
            summaries.append({"set": s, "frequency": freq, "sample": sample, **summary})
    return pd.concat(tabs), pd.DataFrame(summaries)


def daily_vs_monthly(tabs):
    """Two correlations per set: returns (daily compounded to months vs monthly file) and FF5 alphas."""
    files = {"Size/BM 25": "return_25.csv", "Industry 49": "industry_49.csv"}
    rows = []
    for s, name in files.items():
        m = pd.read_csv(PROC / name, index_col=0, parse_dates=True)
        d = pd.read_csv(PROC / f"daily_{name}", index_col=0, parse_dates=True)
        c = np.expm1(np.log1p(d / 100).groupby(d.index.to_period("M")).sum()) * 100
        c.index = c.index.to_timestamp()
        r = c.reindex(m.index).corrwith(m)
        a = tabs[tabs.set == s].pivot(index="portfolio", columns="sample", values="alpha")
        rows.append({"set": s, "return_corr_mean": r.mean(), "return_corr_min": r.min(),
                     "alpha_corr": a["daily 1990-2026"].corr(a[MAIN])})
    return pd.DataFrame(rows)


def alpha_grid(tabs):
    """5x5 'alpha (t)' for the 25 portfolios: rows small to big, columns low to high B/M."""
    t = tabs[(tabs["sample"] == MAIN) & (tabs.set == "Size/BM 25")]
    cells = [f"{a:.2f} ({tv:.1f})" for a, tv in zip(t.alpha, t.t)]
    return pd.DataFrame(np.array(cells).reshape(5, 5), index=["Small", "ME2", "ME3", "ME4", "Big"],
                        columns=["Low BM", "BM2", "BM3", "BM4", "High BM"])


def industry_figure(tabs, path):
    """Forest plot: 10 highest and 10 lowest industry alphas with 95% HAC intervals."""
    t = tabs[(tabs["sample"] == MAIN) & (tabs.set == "Industry 49")].sort_values("alpha")
    t = pd.concat([t.head(10), t.tail(10)])
    y = np.r_[np.arange(10), np.arange(10) + 11]                       # blank row between the two groups
    sig = (t.t.abs() > 1.96).values
    fig, ax = plt.subplots(figsize=(8, 6.4))
    ax.errorbar(t.alpha, y, xerr=1.96 * t.se, fmt="none", ecolor="#999999", lw=1)
    ax.scatter(t.alpha[sig], y[sig], color="#c0392b", zorder=3, label="|t| > 1.96")
    ax.scatter(t.alpha[~sig], y[~sig], facecolors="white", edgecolors="#555555", zorder=3, label="|t| <= 1.96")
    ax.axvline(0, color="k", lw=0.8)
    ax.set_yticks(y, [NAMES.get(c, c) for c in t.portfolio])
    ax.set_xlabel("FF5 alpha, % per month (95% interval)")
    ax.set_title(f"49 industries: 10 lowest and 10 highest alphas, {MAIN}", fontsize=10)
    ax.legend(fontsize=8, loc="lower right")
    plt.tight_layout()
    plt.savefig(path, dpi=170)
    plt.close()


def main():
    out = out_dir("01_baseline")
    tabs, summ = estimate()
    corr = daily_vs_monthly(tabs)
    tabs[["sample", "set", "portfolio", "T_i", "alpha", "se", "t", "R2", "adj_R2", "mean_excess"]].round(5).to_csv(
        out / "alpha_by_portfolio.csv", index=False)
    summ.round(5).to_csv(out / "ff5_summary.csv", index=False)
    corr.round(5).to_csv(out / "daily_vs_monthly.csv", index=False)
    industry_figure(tabs, out / "fig_industry_alpha.png")

    def table(start):
        t = summ[summ["sample"].str.contains(start)].copy()
        t["set"] = pd.Categorical(t.set, SETS)
        return t.sort_values(["set", "frequency"]).drop(columns="sample").to_markdown(index=False, floatfmt=".3f")

    summary = [
        "# Step 1: FF5 baseline\n",
        "Alphas in % per month (daily alphas x average trading days per month). Definitions: `appendix.md`.\n",
        DATA_MODEL,
        "## Table 1. 1990-2026\n", table("1990"),
        "\n## Table 2. 1963-2026 (monthly only)\n", table("1963"),
        "\n## Table 3. Daily vs monthly correlations, 1990-2026\n", corr.to_markdown(index=False, floatfmt=".4f"),
        f"\n## Table 4. Alphas of the 25 size x B/M portfolios, {MAIN}: alpha (HAC t)\n", alpha_grid(tabs).to_markdown(),
        "\n## Figure 1. Industry alphas\n\n![10 lowest and 10 highest industry alphas](fig_industry_alpha.png)\n"]
    (out / "summary.md").write_text("\n".join(summary))

    appendix = [
        "# Appendix to Step 1\n",
        "- FF5: excess return on Mkt-RF, SMB, HMLO, RMW, CMA. HMLO is HML orthogonalised on the other four factors; "
        "alphas, GRS and R2 are the same as with HML. Slopes on Mkt-RF, SMB, RMW and CMA therefore differ from standard FF5 slopes.",
        "- t statistics: Newey-West, 6 lags (monthly) or 10 lags (daily).",
        "- GRS: joint test that all alphas are zero. It assumes homoskedastic, serially uncorrelated, normal errors, "
        "so read it with care for daily data.",
        "- alpha_over_excess: mean |alpha| divided by mean |average excess return|. share_sig5: share with |t| > 1.96.",
        "- R2 and adjusted R2 are averages across portfolios.",
        "- 1963-2026: some industries start late. Each alpha uses that industry's own months; GRS uses only months "
        "where all are present (T_GRS).",
        "- Return correlation: daily returns compounded within each month against the monthly file, per portfolio. "
        "Alpha correlation: across portfolios, daily-based against monthly-based FF5 alpha.\n"]
    (out / "appendix.md").write_text("\n".join(appendix))
    print("\n".join(summary))


if __name__ == "__main__":
    main()
