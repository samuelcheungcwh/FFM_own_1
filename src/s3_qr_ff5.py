"""Step 3: per-industry daily quantile regression on plain FF5 (no VIX).

    Q_tau(r_it | x_t) = a_i(tau) + b_i(tau)'FF5_t,    tau in {0.05, 0.25, 0.50, 0.75, 0.95}
For every factor: (a) does the loading differ between the tails, b_i(0.95) - b_i(0.05)?  (b) between the quartiles?
(c) does b_i(tau) differ from the OLS loading? Each is tested industry by industry (BH q) and jointly (sum of t^2).
Usage: python src/s3_qr_ff5.py [--B 500] [--set "Size/BM 25"] [--reuse]
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import FACTORS, design, load, out_dir
from qrboot import TAUS, bootstrap, fit_ols, fit_qr, test_zero
from s2_vix_ols import NAMES


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--B", type=int, default=500)
    ap.add_argument("--set", default="Industry 49")
    ap.add_argument("--reuse", action="store_true")
    a = ap.parse_args()
    main_set = a.set == "Industry 49"
    out = out_dir("03_qr_ff5" if main_set else "03_qr_ff5/size_bm25")
    f, sets = load("daily")
    ex = sets[a.set]
    X, Y = design(f).values, ex.values
    names = [NAMES.get(c, c) for c in ex.columns]
    est, ols = fit_qr(X, Y), fit_ols(X, Y)                  # (N,5,6), (N,6)
    cache = out / "bootstrap_draws.npz"
    if a.reuse and cache.exists():
        z = np.load(cache)
        dr, dols = z["dr"], z["dols"]
    else:
        dr, dols = bootstrap(X, Y, a.B)
        np.savez_compressed(cache, dr=dr, dols=dols)
    np.save(out / "est_all.npy", est)

    spreads, vs_ols, per = [], [], []
    for p, fac in enumerate(FACTORS, start=1):
        se_ols = dols[:, :, p].std(0, ddof=1)
        tab = pd.DataFrame({"factor": fac, "industry": names, "ols": ols[:, p], "ols_se": se_ols})
        for k, q in enumerate(TAUS):
            tab[f"b_{q:.2f}"] = est[:, k, p]
            tab[f"se_{q:.2f}"] = dr[:, :, k, p].std(0, ddof=1)
        for lab, hi, lo in [("95-05", 4, 0), ("75-25", 3, 1)]:
            s, t = test_zero(est[:, hi, p] - est[:, lo, p], dr[:, :, hi, p] - dr[:, :, lo, p])
            spreads.append({"factor": fac, "spread": lab, **s})
            for c in ["est", "se", "t", "q"]:
                tab[f"spread{lab}_{c}"] = t[c]
        for k, q in enumerate(TAUS):
            s, t = test_zero(est[:, k, p] - ols[:, p], dr[:, :, k, p] - dols[:, :, p])
            vs_ols.append({"factor": fac, "tau": q, **s})
            tab[f"vsols_t_{q:.2f}"], tab[f"vsols_q_{q:.2f}"] = t["t"], t["q"]
        g = est[:, :, p]
        tab["n_outside_OLS_band"] = (np.abs(g - ols[:, [p]]) > 1.96 * se_ols[:, None]).sum(1)
        per.append(tab)
    spreads, vs_ols, per = pd.DataFrame(spreads), pd.DataFrame(vs_ols), pd.concat(per)
    spreads.round(4).to_csv(out / "spread_tests.csv", index=False)
    vs_ols.round(4).to_csv(out / "qr_vs_ols_joint.csv", index=False)
    per.round(5).to_csv(out / "loadings_by_industry.csv", index=False)

    # figure 1: tail spread for every portfolio, one panel per factor
    fig, axs = plt.subplots(1, 5, figsize=(13, 4.2), sharey=True)
    for ax, fac in zip(axs, FACTORS):
        t = per[per.factor == fac].sort_values("spread95-05_est")
        x, sig = np.arange(len(t)), (t["spread95-05_q"] < 0.10).values
        ax.errorbar(x, t["spread95-05_est"], yerr=1.96 * t["spread95-05_se"], fmt="none", ecolor="#cccccc", lw=0.8)
        ax.scatter(x[~sig], t["spread95-05_est"][~sig], s=10, color="#777777")
        ax.scatter(x[sig], t["spread95-05_est"][sig], s=18, color="#c0392b")
        ax.axhline(0, color="k", lw=0.8)
        ax.set_title(fac, fontsize=10)
        ax.set_xticks([])
    axs[0].set_ylabel("loading at τ=0.95 minus loading at τ=0.05")
    fig.suptitle(f"{a.set}: tail difference in each loading, sorted (95% bands; red: q < 0.10)", fontsize=10.5)
    plt.tight_layout()
    plt.savefig(out / "fig_spread_by_factor.png", dpi=170)
    plt.close()

    # figure 2: six industry-factor pairs where QR differs most from OLS (largest paired |t| at tau .05 or .95)
    per["max_t"] = per[["vsols_t_0.05", "vsols_t_0.95"]].abs().max(axis=1)
    sel = per.sort_values("max_t", ascending=False).head(6)
    fig, axs = plt.subplots(2, 3, figsize=(11.5, 6.4), sharex=True)
    for ax, (_, r) in zip(axs.ravel(), sel.iterrows()):
        g = np.array([r[f"b_{q:.2f}"] for q in TAUS], float)
        s = np.array([r[f"se_{q:.2f}"] for q in TAUS], float)
        ax.axhspan(r.ols - 1.96 * r.ols_se, r.ols + 1.96 * r.ols_se, color="#2c6fbb", alpha=0.25, lw=0)
        ax.axhline(r.ols, color="#2c6fbb", lw=1.6, label="OLS (95% band)")
        ax.fill_between(TAUS, g - 1.96 * s, g + 1.96 * s, color="#c0392b", alpha=0.13, lw=0)
        ax.plot(TAUS, g, "o-", color="#c0392b", lw=1.4, label="quantile regression (95% band)")
        ax.set_title(f"{r.industry}: {r.factor}", fontsize=9)
        ax.set_xticks(TAUS)
    axs[0, 0].legend(fontsize=7.5)
    fig.suptitle("Largest QR vs OLS differences (picked after estimation: illustrations only)", fontsize=10.5)
    plt.tight_layout()
    plt.savefig(out / "fig_selected_vs_ols.png", dpi=170)
    plt.close()

    top = per.sort_values("max_t", ascending=False).head(10)[
        ["industry", "factor", "ols", "b_0.05", "b_0.50", "b_0.95", "vsols_t_0.05", "vsols_q_0.05", "vsols_t_0.95", "vsols_q_0.95"]]
    outside = per.groupby("factor", sort=False).n_outside_OLS_band.agg(
        industries_with_any=lambda s: int((s > 0).sum()), points_outside="sum").reset_index()
    pv = vs_ols.pivot(index="factor", columns="tau", values="joint_p").reindex(FACTORS)
    nq = vs_ols.pivot(index="factor", columns="tau", values="n_q<0.10").reindex(FACTORS)
    md = [f"# Step 3: quantile regression on plain FF5 ({a.set}, daily 1990-01 to 2026-09, bootstrap {len(dr)} draws)",
          "\n## Table 1. Does each loading differ across quantiles?\n" + spreads.to_markdown(index=False, floatfmt=".3f"),
          "\n## Table 2. QR loading = OLS loading for every portfolio? Joint bootstrap p\n" + pv.to_markdown(floatfmt=".3f"),
          "\n## Table 3. Number of portfolios whose QR loading differs from OLS (q < 0.10)\n" + nq.to_markdown(),
          "\n## Table 4. Points outside the OLS 95% band (informal screen)\n" + outside.to_markdown(index=False),
          "\n## Table 5. Ten largest QR vs OLS differences (chosen after estimation)\n" + top.to_markdown(index=False, floatfmt=".3f")]
    (out / ("summary.md" if main_set else "tables.md")).write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
