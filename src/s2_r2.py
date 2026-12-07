"""R2 and adjusted R2 of FF5, FF5 + D, FF5 + D + D x X (each X), and FF5 + D + all three interactions (daily, 1990-2026).
Output: output/02_ols_vix/r2_comparison.csv, r2_by_portfolio.csv.   Usage: python src/s2_r2.py"""
import numpy as np
import pandas as pd

from common import FACTORS, INTERACTIONS, load, out_dir, vix_dummy

out = out_dir("02_ols_vix")
f, sets = load("daily")
D = vix_dummy(f["VIX_lag1"], 25).values
T = len(f)
base = np.column_stack([np.ones(T), f[FACTORS].values])
inter = {w: D * f[w].values for w in INTERACTIONS}


def r2(Y, X):
    e = Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]
    r = 1 - (e ** 2).sum(0) / ((Y - Y.mean(0)) ** 2).sum(0)
    return r, 1 - (1 - r) * (T - 1) / (T - X.shape[1])


models = {"FF5": base, "FF5 + D": np.column_stack([base, D])}
for w in INTERACTIONS:
    models[f"FF5 + D + D x {w}"] = np.column_stack([base, D, inter[w]])
models["FF5 + D + D x (SMB, RMW, CMA)"] = np.column_stack([base, D] + [inter[w] for w in INTERACTIONS])
rows, per = [], []
for s, ex in sets.items():
    Y = ex.values
    res = {m: r2(Y, X) for m, X in models.items()}
    for m, (r, a) in res.items():
        rows.append({"set": s, "model": m, "k": models[m].shape[1], "mean_R2": r.mean(), "mean_adjR2": a.mean(),
                     "gain_R2_vs_FF5_pp": 100 * (r - res["FF5"][0]).mean(), "gain_adjR2_vs_FF5_pp": 100 * (a - res["FF5"][1]).mean(),
                     "max_gain_adjR2_pp": 100 * (a - res["FF5"][1]).max(), "share_adjR2_improves": ((a - res["FF5"][1]) > 0).mean()})
        per.append(pd.DataFrame({"set": s, "model": m, "portfolio": ex.columns, "R2": r, "adjR2": a}))
pd.DataFrame(rows).round(5).to_csv(out / "r2_comparison.csv", index=False)
pd.concat(per).round(5).to_csv(out / "r2_by_portfolio.csv", index=False)
print(pd.DataFrame(rows).round(4).to_string())
