"""Step 5: robustness, industry by industry, always with the D main effect (same model as steps 2 and 4).

    r_i = a + b'FF5 + d D + g D x SMB      (OLS also for D x RMW and D x CMA, one interaction at a time)
Scenarios: VIX(t-1) > 25 (baseline), > 30, > mean + 1 SD; and threshold 25 dropping one high-VIX episode at a time.
No coefficient is averaged across industries.
Usage: python src/s5_robustness.py [--B 500] [--B-drop 200]     (run s4_qr_vix.py first: baseline QR draws are reused)
"""
import argparse

import numpy as np
import pandas as pd

from common import INTERACTIONS, design, episodes, load, out_dir, threshold_value, vix_dummy
from qrboot import TAUS, bootstrap, fit_ols, fit_qr, test_zero
from s2_vix_ols import LAGS, boot_pvalue
from s4_qr_vix import G
from vixols import bh_qvalues, fit, wald_zero


def ols_part(f, Y, D, label, B_wald):
    base = np.column_stack([design(f).values, D.values])
    cl = f.index.to_period("M").astype(str).values
    rows, gam = [], {}
    for w in INTERACTIONS:
        z = D.values * f[w].values
        r = fit(Y, base, z, LAGS)
        W = wald_zero(r["gamma"], r["V"])[0]
        gam[w] = r["gamma"]
        rows.append({"scenario": label, "interaction": w, "high_days": int(D.sum()), "wald": W,
                     "p_wild_boot": boot_pvalue(Y, base, z, cl, "zero", W, B_wald),
                     "n_|t|>1.96": int((np.abs(r["t"]) > 1.96).sum()), "n_q<0.10": int((bh_qvalues(r["p"]) < 0.10).sum())})
    return rows, gam


def qr_part(est, ols, dr, dols, label):
    delta = est[:, 4, G] - est[:, 0, G]
    if dr is None:                                          # point estimates only, no inference
        return {"scenario": label, "draws": 0, "industries_tail_diff<0": int((delta < 0).sum())}, delta
    s, _ = test_zero(delta, dr[:, :, 4, G] - dr[:, :, 0, G])
    row = {"scenario": label, "draws": len(dr), "tail_diff_joint_p": s["joint_p"], "tail_diff_n_q<0.10": s["n_q<0.10"],
           "industries_tail_diff<0": int((delta < 0).sum())}
    for k, q in enumerate(TAUS):
        v, _ = test_zero(est[:, k, G] - ols[:, G], dr[:, :, k, G] - dols[:, :, G])
        row[f"vsOLS_p_{q:.2f}"], row[f"vsOLS_nq_{q:.2f}"] = v["joint_p"], v["n_q<0.10"]
        g, _ = test_zero(est[:, k, G], dr[:, :, k, G])
        row[f"gamma_n_q_{q:.2f}"] = g["n_q<0.10"]
    return row, delta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--B", type=int, default=500)
    ap.add_argument("--B-drop", type=int, default=200)
    a = ap.parse_args()
    out = out_dir("05_robustness")
    f, sets = load("daily")
    ex = sets["Industry 49"]
    vix = f["VIX_lag1"]
    D25 = vix_dummy(vix, 25.0)
    eps = episodes(D25)
    ep = pd.DataFrame([{"start": x.date(), "end": y.date(), "high_days": n, "peak_VIX": vix.loc[x:y].max()} for x, y, n in eps])

    scen = [("VIX>25 (baseline)", None, "25"), ("VIX>30", None, "30"), ("VIX>mean+1SD", None, "1sd")]
    scen += [(f"drop {x:%Y-%m}..{y:%Y-%m}", (x, y), "25") for x, y, _ in eps]
    ols_rows, qr_rows, base_g, base_d, corr = [], [], None, None, []
    for label, drop, spec in scen:
        keep = np.ones(len(f), bool) if drop is None else ~((f.index >= drop[0]) & (f.index <= drop[1]))
        fk, Y = f[keep], ex.values[keep]
        D = vix_dummy(fk["VIX_lag1"], threshold_value(spec, vix))
        rows, gam = ols_part(fk, Y, D, label, 999 if drop is None else 499)
        ols_rows += rows
        X = design(fk, D, "SMB", True).values
        est, ols = fit_qr(X, Y), fit_ols(X, Y)
        if label.startswith("VIX>25"):
            z = np.load(out_dir("04_qr_vix") / "bootstrap_draws.npz")
            dr, dols_g = z["dr"], z["dols"]               # step 4 saved the OLS draws of gamma only
            dols = np.zeros((len(dr), ex.shape[1], X.shape[1]))
            dols[:, :, G] = dols_g
        elif drop is None or a.B_drop > 0:
            dr, dols = bootstrap(X, Y, a.B if drop is None else a.B_drop)
        else:
            dr = dols = None
        row, delta = qr_part(est, ols, dr, dols, label)
        qr_rows.append(row)
        if base_g is None:
            base_g, base_d = gam, delta
        corr.append({"scenario": label, **{f"OLS gamma {w}": np.corrcoef(gam[w], base_g[w])[0, 1] for w in INTERACTIONS},
                     "QR tail diff (SMB)": np.corrcoef(delta, base_d)[0, 1]})
        print(label, {k: round(v, 3) for k, v in row.items() if "tail" in k}, flush=True)

    O, Q, C = pd.DataFrame(ols_rows), pd.DataFrame(qr_rows), pd.DataFrame(corr)
    ep.round(1).to_csv(out / "episodes.csv", index=False)
    O.round(4).to_csv(out / "ols_robustness.csv", index=False)
    Q.round(4).to_csv(out / "qr_robustness.csv", index=False)
    C.round(3).to_csv(out / "correlation_with_baseline.csv", index=False)
    order = [s[0] for s in scen]

    def wide(col, t):
        return t.pivot(index="scenario", columns="interaction", values=col).reindex(order)[INTERACTIONS]

    md = ["# Step 5: robustness (49 industries, daily 1990-01 to 2026-09, model includes the D main effect)",
          "\n## High-VIX episodes (threshold 25)\n" + ep.round(1).to_markdown(index=False),
          "\n## OLS: joint test that every industry's gamma is zero (wild cluster bootstrap p)\n"
          + wide("p_wild_boot", O).to_markdown(floatfmt=".3f"),
          "\n## OLS: industries with q < 0.10\n" + wide("n_q<0.10", O).to_markdown(),
          "\n## QR, D x SMB: tail difference and QR vs OLS\n"
          + Q[["scenario", "draws", "tail_diff_joint_p", "tail_diff_n_q<0.10", "industries_tail_diff<0",
               "vsOLS_p_0.05", "vsOLS_p_0.50", "vsOLS_p_0.95"]].to_markdown(index=False, floatfmt=".3f"),
          "\n## Correlation across industries with the baseline estimates\n" + C.to_markdown(index=False, floatfmt=".3f")]
    (out / "summary.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
