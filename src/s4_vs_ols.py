"""Step 4 add-on: per-industry comparison of the quantile slope gamma_i(tau) with the OLS slope gamma_i (no new bootstrap).
Uses the saved draws (output/04_qr_vix/bootstrap_draws.npz): in each draw QR and OLS come from the same dates, so the
difference gamma_i(tau) - gamma_i^OLS has its own bootstrap se. Ratio gamma_i(tau) / gamma_i^OLS is reported only for the
industries with a significant OLS gamma (|t| > 1.96), because a ratio explodes when the denominator is near zero.
Usage: python src/s4_vs_ols.py [25]
"""
import sys

import numpy as np
import pandas as pd
from scipy import stats

from common import out_dir
from s4_qr_vix import G, TAUS
from vixols import bh_qvalues

out = out_dir("04_qr_vix" if len(sys.argv) < 2 else "04_qr_vix/size_bm25")
res = pd.read_csv(out / "gamma_by_industry.csv")
z = np.load(out / "bootstrap_draws.npz")
dr, dols = z["dr"], z["dols"]
est = np.load(out / "est_all.npy")
B = len(dr)
ols = res.ols_gamma.values
sig = np.abs(res.ols_t.values) > 1.96
rows = res[["industry", "ols_gamma", "ols_t"]].copy()
summ = []
for k, tau in enumerate([0.05, 0.25, 0.50, 0.75, 0.95]):
    g = est[:, k, G]
    d = g - ols
    dd = dr[:, :, k, G] - dols
    se = dd.std(0, ddof=1)
    t = d / se
    p = 2 * stats.norm.sf(np.abs(t))
    q = bh_qvalues(p)
    rat = np.where(sig, g / np.where(sig, ols, 1), np.nan)
    rd = dr[:, :, k, G] / dols
    lo, hi = np.nanpercentile(rd[:, sig], [2.5, 97.5], axis=0)
    rows[f"g({tau:.2f})"] = g
    rows[f"diff_{tau:.2f}"] = d
    rows[f"t_{tau:.2f}"] = t
    rows[f"q_{tau:.2f}"] = q
    rows[f"ratio_{tau:.2f}"] = rat
    full = np.full(len(g), np.nan)
    full[sig] = lo
    rows[f"ratio_lo_{tau:.2f}"] = full
    full = np.full(len(g), np.nan)
    full[sig] = hi
    rows[f"ratio_hi_{tau:.2f}"] = full
    s0 = (t ** 2).sum()
    sb = (((dd - d) / se) ** 2).sum(1)
    summ.append({"tau": tau, "sum_t2": s0, "joint_boot_p": (1 + (sb >= s0).sum()) / (B + 1),
                 "share_|t|>1.96": (np.abs(t) > 1.96).mean(), "n_q<0.10": int((q < 0.10).sum()),
                 "median_ratio_sig_OLS": np.nanmedian(rat[sig]) if sig.any() else np.nan,
                 "n_ratio_CI_excl_1": int(((rows[f"ratio_lo_{tau:.2f}"] > 1) | (rows[f"ratio_hi_{tau:.2f}"] < 1)).sum())})
rows.round(4).to_csv(out / "qr_vs_ols_by_industry.csv", index=False)
summ = pd.DataFrame(summ)
summ.round(3).to_csv(out / "qr_vs_ols_joint.csv", index=False)
s = rows[sig].sort_values("ols_t", key=np.abs, ascending=False)
cols = ["industry", "ols_gamma", "ratio_0.05", "ratio_lo_0.05", "ratio_hi_0.05", "ratio_0.50", "ratio_0.95", "ratio_lo_0.95", "ratio_hi_0.95", "q_0.05", "q_0.95"]
print(summ.round(3).to_string())
print(s[cols].round(2).to_string(index=False))
print("n with q<0.10 any tau:", int((rows[[f"q_{t:.2f}" for t in (0.05, 0.5, 0.95)]].min(axis=1) < 0.10).sum()))
