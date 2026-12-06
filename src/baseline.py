"""Section 1: CAPM / FF3 / FF5 time-series regressions, 1990-01 to 2026-09.

For every frequency x test-asset set x model:
  Jensen alpha per portfolio (HAC t), GRS test of H0: all alphas = 0, mean |alpha|, share of significant
  alphas, mean adjusted R2.
Monthly sets: Size/BM 25, Industry 12, E/P 10.  Daily sets: Size/BM 25, Industry 12 (E/P is not daily).
FF3 uses Mkt-RF, SMB, HML from the five-factor file (its SMB is the 2x3 five-factor version).

Writes output/baseline/{model_comparison.csv, jensen_alpha_<freq>_<model>.csv, model_comparison.md}.
Usage: python src/baseline.py
"""
import numpy as np
import pandas as pd
import statsmodels.api as sm

from pipeline import grs_test
from vix_common import FACTORS, PROC, ROOT, ols_hac

OUT = ROOT / "output/baseline"
MODELS = {"CAPM": ["Mkt-RF"], "FF3": ["Mkt-RF", "SMB", "HML"], "FF5": FACTORS}
FREQS = {
    "monthly": dict(factors="five_factors.csv", lags=6,
                    sets={"Size/BM 25": "return_25.csv", "Industry 12": "industry_12.csv", "E/P 10": "ep_10.csv"}),
    "daily": dict(factors="daily_five_factors.csv", lags=10,
                  sets={"Size/BM 25": "daily_return_25.csv", "Industry 12": "daily_industry_12.csv"}),
}


def run_model(excess, f, cols, lags):
    X = sm.add_constant(f[cols])
    rows, resid = [], {}
    for p in excess.columns:
        m = ols_hac(excess[p], X, lags)
        rows.append({"portfolio": p, "alpha": m.params["const"], "t_alpha": m.tvalues["const"],
                     "R2": m.rsquared, "adj_R2": m.rsquared_adj, "mean_excess": excess[p].mean()})
        resid[p] = m.resid
    tab = pd.DataFrame(rows).set_index("portfolio")
    res = pd.DataFrame(resid)
    stat, pv = grs_test(tab["alpha"].values, res.values, f[cols].values)
    summ = {"N": excess.shape[1], "T": len(excess), "GRS": stat, "GRS_p": pv,
            "mean_abs_alpha": tab.alpha.abs().mean(),
            "abs_alpha_over_abs_mean_ret": tab.alpha.abs().mean() / tab.mean_excess.abs().mean(),
            "share_sig_5pct": (tab.t_alpha.abs() > 1.96).mean(), "mean_adj_R2": tab.adj_R2.mean()}
    return tab, summ


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for freq, cfg in FREQS.items():
        f = pd.read_csv(PROC / cfg["factors"], index_col=0, parse_dates=True)
        for sname, fn in cfg["sets"].items():
            r = pd.read_csv(PROC / fn, index_col=0, parse_dates=True)
            dates = f.index.intersection(r.index)
            ff, ex = f.loc[dates], r.loc[dates].sub(f.loc[dates, "RF"], axis=0)
            for mname, cols in MODELS.items():
                tab, summ = run_model(ex, ff, cols, cfg["lags"])
                tab.round(4).to_csv(OUT / f"jensen_alpha_{freq}_{sname.split()[0].replace('/', '')}{sname.split()[1]}"
                                         f"_{mname}.csv")
                rows.append({"freq": freq, "set": sname, "model": mname, **summ})
                print(f"{freq:7s} {sname:12s} {mname:5s} GRS={summ['GRS']:7.3f} (p={summ['GRS_p']:.3f}) "
                      f"mean|a|={summ['mean_abs_alpha']:.4f} adjR2={summ['mean_adj_R2']:.3f}")
    comp = pd.DataFrame(rows)
    comp.round(4).to_csv(OUT / "model_comparison.csv", index=False)
    note = ("Alpha units: % per month (monthly) or % per trading day (daily). t-stats are HAC "
            "(6 lags monthly, 10 lags daily). GRS_p is the F-test p-value; a rejection means the model "
            "leaves jointly significant alphas. Sample 1990-01 to 2026-09.\n\n")
    (OUT / "model_comparison.md").write_text(note + comp.round(4).to_markdown(index=False) + "\n")


if __name__ == "__main__":
    main()
