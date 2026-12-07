"""Step 1: CAPM / FF3 / FF5 on 25 size x B/M and 49 industries.

Three samples:  monthly 1990-01..2026-09,  daily 1990-01-03..2026-09-30,  monthly full 1963-07..2026-09.
Per model: GRS, Jensen alpha with HAC t (and plain OLS t), mean |alpha|, share significant, R2 and adjusted R2.
Daily alphas are reported per trading day first, then scaled to a monthly equivalent (x average trading days/month).
Output: output/01_baseline/  (summary.md = tables, appendix.md = grids, definitions, data notes, csv files)
Usage: python src/s1_baseline.py
"""
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

from common import FACTORS, HAC_LAGS, PROC, grs_test, load, ols_hac, out_dir

MODELS = {"CAPM": ["Mkt-RF"], "FF3": ["Mkt-RF", "SMB", "HML"], "FF5": FACTORS}      # FF5 uses HMLO
SAMPLES = {"monthly 1990-2026": "monthly", "daily 1990-2026": "daily", "monthly 1963-2026": "monthly_full"}


def run_model(ex, f, cols, lags, scale):
    """Per-portfolio OLS with HAC t on that portfolio's own months; GRS on the balanced block (all portfolios present)."""
    rows = []
    for p in ex.columns:
        y = ex[p].dropna()
        X = sm.add_constant(f.loc[y.index, cols])
        m = ols_hac(y, X, lags)
        rows.append({"portfolio": p, "T_i": len(y), "alpha": m.params["const"], "alpha_month": m.params["const"] * scale,
                     "t_hac": m.tvalues["const"], "t_ols": sm.OLS(y, X).fit().tvalues["const"],
                     "R2": m.rsquared, "adj_R2": m.rsquared_adj, "mean_excess": y.mean()})
    tab = pd.DataFrame(rows).set_index("portfolio")
    bal = ex.dropna()
    Xb = sm.add_constant(f.loc[bal.index, cols]).values
    B = np.linalg.lstsq(Xb, bal.values, rcond=None)[0]
    resid = bal.values - Xb @ B
    alpha_b = B[0]
    g, pv = grs_test(alpha_b, resid, f.loc[bal.index, cols].values)
    sigma = resid.T @ resid / (len(bal) - len(cols) - 1)
    sh_alpha = float(np.sqrt(alpha_b @ np.linalg.solve(sigma, alpha_b)))
    a = tab.alpha.abs()
    summ = {"N": ex.shape[1], "T": len(ex), "T_balanced": len(bal), "GRS": g, "GRS_p": pv,
            "mean_alpha": tab.alpha.mean(), "mean_abs_alpha": a.mean(), "mean_excess": tab.mean_excess.mean(),
            "abs_alpha_over_abs_excess": a.mean() / tab.mean_excess.abs().mean(),
            "mean_abs_alpha_month": tab.alpha_month.abs().mean(), "mean_excess_month": tab.mean_excess.mean() * scale,
            "sharpe_alpha": sh_alpha,
            "share_sig5_hac": (tab.t_hac.abs() > 1.96).mean(), "share_sig10_hac": (tab.t_hac.abs() > 1.645).mean(),
            "share_sig5_ols": (tab.t_ols.abs() > 1.96).mean(),
            "mean_R2": tab.R2.mean(), "mean_adj_R2": tab.adj_R2.mean()}
    return tab, summ


def daily_vs_monthly():
    pairs = {"Factors": ("five_factors.csv", "daily_five_factors.csv"),
             "Size/BM 25": ("return_25.csv", "daily_return_25.csv"),
             "Industry 49": ("industry_49.csv", "daily_industry_49.csv")}
    rows = []
    for name, (m_file, d_file) in pairs.items():
        m = pd.read_csv(PROC / m_file, index_col=0, parse_dates=True)
        d = pd.read_csv(PROC / d_file, index_col=0, parse_dates=True)
        c = np.expm1(np.log1p(d / 100).groupby(d.index.to_period("M")).sum()) * 100
        c.index = c.index.to_timestamp()
        c = c.reindex(m.index)
        rows.append({"set": name, "min_corr": min(c[k].corr(m[k]) for k in m.columns),
                     "mean_abs_diff_pct": (c - m).abs().mean().mean(), "max_abs_diff_pct": (c - m).abs().max().max()})
    return pd.DataFrame(rows)


def grid(tab, col_a="alpha_month", col_t="t_hac"):
    """25 portfolios -> 5x5 text grid 'alpha (t)': rows small->big, columns growth->value."""
    a = tab[col_a].values.reshape(5, 5)
    t = tab[col_t].values.reshape(5, 5)
    g = pd.DataFrame([[f"{a[i, j]:.2f} ({t[i, j]:.1f})" for j in range(5)] for i in range(5)],
                     index=["Small", "ME2", "ME3", "ME4", "Big"], columns=["Low BM", "BM2", "BM3", "BM4", "High BM"])
    return g.to_markdown()


def md(df, nd=3):
    df = df.round(nd)
    if isinstance(df.index, pd.MultiIndex) or df.index.name:
        df = df.reset_index()
    df.columns = [" ".join(c) if isinstance(c, tuple) else c for c in df.columns]
    return df.to_markdown(index=False)


def main():
    out = out_dir("01_baseline")
    for old in out.glob("jensen_alpha_*.csv"):          # superseded layout
        old.unlink()
    summaries, long_tabs, grids, info = [], [], {}, {}
    for sname, key in SAMPLES.items():
        f, sets = load(key)
        daily = key == "daily"
        scale = len(f) / f.index.to_period("M").nunique() if daily else 1.0
        info[sname] = {"start": f.index[0], "end": f.index[-1], "T": len(f), "scale": scale}
        for s, ex in sets.items():
            for model, cols in MODELS.items():
                tab, summ = run_model(ex, f, cols, HAC_LAGS[key], scale)
                summaries.append({"sample": sname, "set": s, "model": model, **summ})
                long_tabs.append(tab.reset_index().assign(sample=sname, set=s, model=model))
                if s == "Size/BM 25":
                    grids[(sname, model)] = grid(tab)
    comp = pd.concat([pd.DataFrame(summaries)]).reset_index(drop=True)
    comp.round(5).to_csv(out / "model_comparison.csv", index=False)
    pd.concat(long_tabs).round(5)[["sample", "set", "model", "portfolio", "T_i", "alpha", "alpha_month", "t_hac", "t_ols",
                                   "R2", "adj_R2", "mean_excess"]].to_csv(out / "alpha_by_portfolio.csv", index=False)
    chk = daily_vs_monthly()
    chk.round(4).to_csv(out / "daily_vs_monthly_check.csv", index=False)

    # ---------------- summary.md
    T_ = {k: v for k, v in info.items()}
    txt = ["# Step 1: baseline asset-pricing tests (CAPM, FF3, FF5)\n",
           "Test assets: 25 size x B/M and 49 industries (value-weighted, excess of RF). Alpha unit: % per month (monthly) "
           "or % per trading day (daily). t-stats HAC/Newey-West (6 lags monthly, 10 daily). Definitions, 5x5 alpha grids and "
           "data notes: `appendix.md`. Per-portfolio estimates: `alpha_by_portfolio.csv`.\n",
           "Samples: " + "; ".join(f"**{k}** = {v['start']:%Y-%m-%d} to {v['end']:%Y-%m-%d}, T = {v['T']}" for k, v in T_.items()) + ".\n"]
    cols_main = ["set", "model", "N", "T_balanced", "GRS", "GRS_p", "mean_abs_alpha", "abs_alpha_over_abs_excess",
                 "share_sig5_hac", "share_sig5_ols", "mean_R2", "mean_adj_R2"]
    for sname in ["monthly 1990-2026", "monthly 1963-2026"]:
        d = comp[comp["sample"] == sname][cols_main].set_index(["set", "model"])
        txt.append(f"## {sname}: alphas in % per month\n\n" + md(d, 4) + "\n")
    # daily: per day first, then monthly equivalent
    d = comp[comp["sample"] == "daily 1990-2026"]
    sc = info["daily 1990-2026"]["scale"]
    txt.append(f"## daily 1990-2026, part 1: data as measured (alphas in % per trading day)\n\n"
               + md(d[["set", "model", "N", "T", "GRS", "GRS_p", "mean_excess", "mean_alpha", "mean_abs_alpha",
                       "abs_alpha_over_abs_excess", "share_sig5_hac", "share_sig5_ols", "mean_R2", "mean_adj_R2"]]
                    .set_index(["set", "model"]), 4) + "\n")
    txt.append(f"## daily 1990-2026, part 2: monthly equivalent (daily x {sc:.2f} trading days per month) vs monthly data\n")
    cmp_rows = []
    for s in ["Size/BM 25", "Industry 49"]:
        for m in MODELS:
            dd = d[(d.set == s) & (d.model == m)].iloc[0]
            mm = comp[(comp["sample"] == "monthly 1990-2026") & (comp.set == s) & (comp.model == m)].iloc[0]
            cmp_rows.append({"set": s, "model": m, "daily abs_alpha x days": dd.mean_abs_alpha_month,
                             "monthly abs_alpha": mm.mean_abs_alpha, "ratio": dd.mean_abs_alpha_month / mm.mean_abs_alpha,
                             "daily mean_excess x days": dd.mean_excess_month, "monthly mean_excess": mm.mean_excess})
    txt.append(md(pd.DataFrame(cmp_rows), 4).replace("\n|", "\n|", 1) + "\n")
    # R2 comparison across samples
    r2 = comp.pivot_table(index=["set", "model"], columns="sample", values=["mean_R2", "mean_adj_R2"])
    txt.append("## R2 and adjusted R2 across samples (cross-portfolio means)\n\n" + md(r2, 4) + "\n")
    (out / "summary.md").write_text("\n".join(txt))

    # ---------------- appendix.md
    ap = ["# Appendix to Step 1\n",
          "## Definitions\n",
          "- Model k regresses excess return on a constant and the factors: CAPM = Mkt-RF; FF3 = Mkt-RF, SMB, HML; FF5 = Mkt-RF, SMB, "
          "HMLO, RMW, CMA. HMLO is HML orthogonalised on the other four factors (FF 2015 eq. 6) using the full sample of each "
          "sample's window. It spans the same space as HML, so FF5 alphas, GRS and R2 are the same as with plain HML.",
          "- **Jensen alpha** = regression intercept. `t_hac` uses Newey-West with 6 (monthly) or 10 (daily) lags; `t_ols` is the "
          "classical t. Comparing the two shows the effect of autocorrelation/heteroskedasticity (large for daily data).",
          "- **GRS** (Gibbons-Ross-Shanken): F(N, T-N-L) test that all N alphas are jointly zero. It assumes homoskedastic, "
          "serially uncorrelated, normal errors, so for daily data its p-value is only indicative. The HAC t-statistics are the "
          "robust per-portfolio check.",
          "- `mean_abs_alpha`: average of |alpha| across portfolios. `abs_alpha_over_abs_excess`: that average divided by the average "
          "|mean excess return| (FF 2015 metric: how much of average returns is left unexplained). `sharpe_alpha`: sqrt(alpha' S^-1 alpha) "
          "is the monthly-scale Sharpe ratio of the alpha vector, in `model_comparison.csv`.",
          "- `R2` and `adj_R2` are per-portfolio, then averaged across portfolios (simple mean).",
          "- Daily: alphas in the first table are % per trading day. The monthly equivalent multiplies by the average number of trading "
          f"days per month in the sample ({sc:.2f}); it is a linear scaling (no compounding) so it is comparable with monthly alphas.",
          "- 1990-2026 samples: all 25 portfolios and 49 industries are observed in every period; `T_balanced` = T.",
          "- 1963-2026: Size/BM 25 is fully observed (759 months). Some industries have missing early months (French's -99.99). Each "
          "portfolio's alpha, t and R2 use its own available months (`T_i` in the CSV); GRS uses the balanced block "
          f"({int(comp[(comp['sample']=='monthly 1963-2026') & (comp.set=='Industry 49')].T_balanced.iloc[0])} months, all 49 present).\n",
          "## Data files\n",
          "- 1990-2026: `data/processed/five_factors.csv, return_25.csv, industry_49.csv` (monthly), `daily_*.csv` (daily), from `src/process_data.py`.",
          "- 1963-2026 (new, full sample): `data/processed/full_five_factors.csv, full_return_25.csv, full_industry_49.csv`, from "
          "`src/process_data_full.py`. Missing industry cells are left as NaN.\n",
          "## Daily vs monthly data check\n",
          "Daily returns compounded within each month vs the monthly files (factors are long-short, so their match is only approximate).\n",
          chk.round(4).to_markdown(index=False) + "\n",
          "## 5x5 size x B/M alpha grids\n",
          "Cell = alpha in % per month (daily samples: monthly equivalent), with HAC t in parentheses. Rows: size small to big; columns: "
          "B/M growth (low) to value (high).\n"]
    for sname in SAMPLES:
        for model in MODELS:
            ap.append(f"### {sname}, {model}\n\n{grids[(sname, model)]}\n")
    ap.append("## 49 industries\n\nPer-industry alphas, t-stats, R2 and adjusted R2 for every model and sample: `alpha_by_portfolio.csv` "
              "(filter `set == 'Industry 49'`).\n")
    (out / "appendix.md").write_text("\n".join(ap))
    print((out / "summary.md").read_text())


if __name__ == "__main__":
    main()
