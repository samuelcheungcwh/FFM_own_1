"""Step 6: do the quantile-regression tests depend on the bootstrap block length or on the particular random draws?
(49 industries, daily; step 3 = plain FF5, step 4 = FF5 + D + D x SMB at the baseline VIX cut-off.)

Point estimates are those of steps 3 and 4. Only the bootstrap changes:
    main       block 21 days, seeds 0-499      (draws saved by steps 3 and 4)
    new draws  block 21 days, seeds 1000-1499
    block 5    block 5 days,  seeds 0-499
    block 63   block 63 days, seeds 0-499
Output: output/06_boot_sensitivity/summary.md (draws cached in the same folder)
Usage: python src/s6_boot_sensitivity.py [--B 500]   (run s3_qr_ff5.py and s4_qr_vix.py first)
"""
import argparse

import numpy as np
import pandas as pd

from common import FACTORS, base_threshold, design, load, out_dir, vix_dummy
from qrboot import TAUS, bootstrap, test_zero
from s3_qr_ff5 import slope_equality
from s4_qr_vix import BS, G

CONFIGS = [("main (block 21)", 21, 0), ("new draws (block 21)", 21, 1000), ("block 5", 5, 0), ("block 63", 63, 0)]


def draws(out, step, label_block, seed0, X, Y, B):
    if label_block == 21 and seed0 == 0:
        z = np.load(out.parent / ("03_qr_ff5" if step == 3 else "04_qr_vix") / "bootstrap_draws.npz")
        return z["dr"], z["dols"]
    cache = out / f"draws_step{step}_block{label_block}_seed{seed0}.npz"
    if cache.exists():
        z = np.load(cache)
        return z["dr"], z["dols"]
    dr, dols = bootstrap(X, Y, B, label_block, seed0)
    if step == 4:
        dols = dols[:, :, G]
    np.savez_compressed(cache, dr=dr, dols=dols)
    return dr, dols


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--B", type=int, default=500)
    a = ap.parse_args()
    out = out_dir("06_boot_sensitivity")
    f, sets = load("daily")
    Y = sets["Industry 49"].values
    D = vix_dummy(f["VIX_lag1"], base_threshold(f["VIX_lag1"]))
    X3, X4 = design(f).values, design(f, D, "SMB", True).values
    e3 = np.load(out.parent / "03_qr_ff5/est_all.npy")
    e4 = np.load(out.parent / "04_qr_vix/est_all.npy")
    ols4 = np.linalg.lstsq(X4, Y, rcond=None)[0][G]
    rows, se = {}, {}

    def add(test, config, s_p, n=None):
        rows.setdefault(test, {})[config] = f"{s_p:.3f}" + ("" if n is None else f" ({n})")

    for name, block, seed0 in CONFIGS:
        d3, _ = draws(out, 3, block, seed0, X3, Y, a.B)
        for p, fac in enumerate(FACTORS, start=1):
            s = test_zero(e3[:, 4, p] - e3[:, 0, p], d3[:, :, 4, p] - d3[:, :, 0, p])[0]
            add(f"Step 3, {fac}: 0.95 minus 0.05", name, s["joint_p"], s["n_q<0.10"])
            pv, _, q = slope_equality(e3[:, :, p], d3[:, :, :, p])
            add(f"Step 3, {fac}: equal at all five quantiles", name, pv, int((q < 0.10).sum()))
        d4, g4 = draws(out, 4, block, seed0, X4, Y, a.B)
        for k, q in enumerate(TAUS):
            s = test_zero(e4[:, k, G], d4[:, :, k, G])[0]
            add(f"Step 4, gamma({q:.2f}) = 0", name, s["joint_p"], s["n_q<0.10"])
            s = test_zero(e4[:, k, G] - ols4, d4[:, :, k, G] - g4)[0]
            add(f"Step 4, gamma({q:.2f}) = OLS gamma", name, s["joint_p"], s["n_q<0.10"])
        s = test_zero(e4[:, 4, G] - e4[:, 0, G], d4[:, :, 4, G] - d4[:, :, 0, G])[0]
        add("Step 4, gamma(0.95) minus gamma(0.05)", name, s["joint_p"], s["n_q<0.10"])
        for lab, j in [("calm-day SMB slope", BS), ("gamma", G)]:
            pv, _, q = slope_equality(e4[:, :, j], d4[:, :, :, j])
            add(f"Step 4, {lab}: equal at all five quantiles", name, pv, int((q < 0.10).sum()))
        se[name] = d4[:, :, :, G].std(0, ddof=1)
        print(name, "done", flush=True)

    tab = pd.DataFrame([{"Test (null holds in every industry)": t, **v} for t, v in rows.items()])
    tab = tab.sort_values("Test (null holds in every industry)", kind="stable")
    base = se[CONFIGS[0][0]]
    ratio = pd.DataFrame([{"Bootstrap": n, **{f"tau = {q:.2f}": f"{np.median(se[n][:, k] / base[:, k]):.3f}"
                                             for k, q in enumerate(TAUS)}} for n, _, _ in CONFIGS])
    md = ["# Step 6: bootstrap sensitivity (49 industries, daily 1990-01 to 2026-09)",
          f"Each cell: joint bootstrap p-value (number of industries with q < 0.10). {a.B} draws per column; "
          f"smallest possible p = {1 / (a.B + 1):.3f}. Near p = 0.05 the simulation error alone is about +/- 0.02.",
          tab.to_markdown(index=False, disable_numparse=True),
          "## Median bootstrap standard error of gamma(tau), relative to the main run",
          ratio.to_markdown(index=False, disable_numparse=True)]
    (out / "summary.md").write_text("\n\n".join(md) + "\n")
    print("\n\n".join(md))


if __name__ == "__main__":
    main()
