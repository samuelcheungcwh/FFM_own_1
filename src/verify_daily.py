"""Verify the daily files against the monthly files, 1990-01 to 2026-09.

1. Compound daily returns within each month and compare with the monthly series
   (correlation, mean and max absolute difference, in % per month) for the factors, the 25 portfolios
   and the 12 industries.
2. Run FF5 on (a) monthly data, (b) daily data compounded to months, (c) daily data; compare the average
   loadings, the average alpha (daily alpha x average trading days per month) and the GRS test.

Writes output/daily_check/{compounding_check.csv, ff5_monthly_vs_daily.csv, summary.md}.
Usage: python src/verify_daily.py
"""
import numpy as np
import pandas as pd
import statsmodels.api as sm

from pipeline import grs_test
from vix_common import FACTORS, PROC, ROOT

OUT = ROOT / "output/daily_check"
PAIRS = {"Factors": ("five_factors.csv", "daily_five_factors.csv"),
         "Size/BM 25": ("return_25.csv", "daily_return_25.csv"),
         "Industry 12": ("industry_12.csv", "daily_industry_12.csv")}


def compound(daily):
    """Daily % returns -> monthly % returns, indexed by first day of month."""
    g = np.log1p(daily / 100).groupby(daily.index.to_period("M")).sum()
    out = np.expm1(g) * 100
    out.index = out.index.to_timestamp()
    return out


def ff5(ex, f):
    X = sm.add_constant(f[FACTORS])
    coefs, res = {}, {}
    for p in ex.columns:
        m = sm.OLS(ex[p], X).fit()
        coefs[p] = m.params
        res[p] = m.resid
    c = pd.DataFrame(coefs).T
    stat, pv = grs_test(c["const"].values, pd.DataFrame(res).values, f[FACTORS].values)
    return c, stat, pv


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    chk, data = [], {}
    for name, (mfile, dfile) in PAIRS.items():
        m = pd.read_csv(PROC / mfile, index_col=0, parse_dates=True)
        d = pd.read_csv(PROC / dfile, index_col=0, parse_dates=True)
        c = compound(d).reindex(m.index)
        data[name] = (m, d, c)
        diff = (c - m)
        for col in m.columns:
            chk.append({"set": name, "series": col, "corr": c[col].corr(m[col]),
                        "mean_abs_diff": diff[col].abs().mean(), "max_abs_diff": diff[col].abs().max(),
                        "mean_diff": diff[col].mean()})
    chk = pd.DataFrame(chk)
    chk.round(4).to_csv(OUT / "compounding_check.csv", index=False)
    agg = chk.groupby("set").agg(min_corr=("corr", "min"), mean_abs_diff=("mean_abs_diff", "mean"),
                                 worst_abs_diff=("max_abs_diff", "max")).round(4)
    print(agg)

    mf, df_, cf = data["Factors"]
    days = df_.groupby(df_.index.to_period("M")).size().mean()
    rows = []
    for name in ["Size/BM 25", "Industry 12"]:
        m, d, c = data[name]
        for label, ex, fac in [("monthly", m.sub(mf["RF"], axis=0), mf),
                               ("daily compounded to months", c.sub(cf["RF"], axis=0), cf),
                               ("daily", d.sub(df_["RF"], axis=0), df_)]:
            coef, stat, pv = ff5(ex, fac)
            scale = days if label == "daily" else 1.0       # daily alpha -> approx. monthly
            rows.append({"set": name, "data": label, "T": len(ex), "alpha_per_month": coef["const"].mean() * scale,
                         "mean_abs_alpha_per_month": coef["const"].abs().mean() * scale,
                         **{f"avg_{k}": coef[k].mean() for k in FACTORS}, "GRS": stat, "GRS_p": pv})
    tab = pd.DataFrame(rows)
    tab.round(4).to_csv(OUT / "ff5_monthly_vs_daily.csv", index=False)
    md = (f"# Daily vs monthly data check (1990-01 to 2026-09)\n\nAverage trading days per month: {days:.1f}.\n\n"
          "## Compounded daily vs monthly returns (% per month)\n" + agg.to_markdown() + "\n\n"
          "Factors are long-short, so compounding daily factor returns only approximates the monthly factor; "
          "the portfolios are long-only and should match closely.\n\n"
          "## FF5 on monthly vs daily data\n" + tab.round(4).to_markdown(index=False) + "\n")
    (OUT / "summary.md").write_text(md)
    print(tab.round(3).to_string())


if __name__ == "__main__":
    main()
