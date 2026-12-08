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
from scipy import stats

from common import FACTORS, design, load, out_dir
from qrboot import TAUS, bootstrap, fit_ols, fit_qr, test_zero
from s2_vix_ols import NAMES
from vixols import bh_qvalues

MODEL = r"""
## Model

For each portfolio $i$ and quantile $\tau \in \{0.05, 0.25, 0.50, 0.75, 0.95\}$:

$$
Q_\tau(r_{it} \mid F_t) = \alpha_i(\tau) + \beta_i(\tau)' F_t,
\qquad F_t = (\mathrm{MktRF}_t, \mathrm{SMB}_t, \mathrm{HMLO}_t, \mathrm{RMW}_t, \mathrm{CMA}_t)'
$$

$r_{it}$ is the daily return in excess of the risk-free rate. Data: Kenneth French Data Library.

For each factor $k$, over all $N$ portfolios jointly:

$$
\text{Table 1: } H_0: \beta_{ik}(\tau_{high}) - \beta_{ik}(\tau_{low}) = 0 \ \forall i
\qquad
\text{Table 2: } H_0: \beta_{ik}(\tau) - \beta_{ik}^{OLS} = 0 \ \forall i
$$

p-values come from a bootstrap that resamples blocks of 21 trading days."""

KEY1 = r"""| Column | Meaning |
|---|---|
| p, 95-05 | Joint bootstrap p-value for $H_0: \beta_{ik}(0.95) - \beta_{ik}(0.05) = 0$ for all $i$ |
| p, 75-25 | Same for $\beta_{ik}(0.75) - \beta_{ik}(0.25)$ |
| q<0.10 | Number of portfolios still significant one at a time after Benjamini-Hochberg adjustment |"""


SLOPE = r"""For each factor $k$:

$$H_0: \beta_{ik}(0.05) = \beta_{ik}(0.25) = \beta_{ik}(0.50) = \beta_{ik}(0.75) = \beta_{ik}(0.95) \quad \forall i$$

Each portfolio gets a Wald statistic (4 restrictions, bootstrap covariance). The joint statistic is their sum, with a
bootstrap p-value. q is the Benjamini-Hochberg adjusted chi-square p-value of each portfolio. This is a bootstrap,
multi-portfolio version of the Koenker-Bassett (1982) slope equality test.
"""

PSEUDO = r"""Koenker and Machado (1999), with $\rho_\tau(u) = u(\tau - \mathbf{1}[u<0])$:

$$R^1(\tau) = 1 - \frac{\sum_t \rho_\tau\left(r_{it} - \hat Q_\tau(r_{it} \mid F_t)\right)}{\sum_t \rho_\tau\left(r_{it} - \hat q_\tau\right)}$$

$\hat q_\tau$ is the unconditional quantile. Values are averages across portfolios.

| Column | Meaning |
|---|---|
| OLS adj. R² | Usual adjusted R² of the OLS regression (squared errors). Shown for reference; **not comparable** with pseudo R² |
| QR pseudo R² | $R^1$ of the quantile regression |
| OLS slopes, pseudo R² | Same measure using the OLS slopes, with only the intercept moved to quantile $\tau$ |
| Gain from QR | Difference of the two pseudo R², in percentage points. In sample it cannot be negative before rounding, because QR minimises this loss |
"""


def condense(spreads):
    """One row per factor, with the two spreads side by side."""
    t = spreads.set_index(["factor", "spread"])
    return pd.DataFrame([{"Factor": k,
                          "p, 95-05": f"{t.loc[(k, '95-05'), 'joint_p']:.3f}",
                          "p, 75-25": f"{t.loc[(k, '75-25'), 'joint_p']:.3f}",
                          "q<0.10, 95-05": t.loc[(k, "95-05"), "n_q<0.10"],
                          "q<0.10, 75-25": t.loc[(k, "75-25"), "n_q<0.10"]} for k in FACTORS])


def slope_equality(est, draws):
    """H0 for one factor: beta_i(tau) is the same at all five quantiles, for every portfolio i.
    est (N,5), draws (B,N,5). W_i = Wald statistic on the 4 successive differences with bootstrap covariance;
    joint statistic = sum of W_i, p from draws centred at the estimates."""
    d, db = np.diff(est, axis=1), np.diff(draws, axis=2)
    W, Wb = np.empty(len(d)), np.empty((len(db), len(d)))
    for i in range(len(d)):
        Vinv = np.linalg.inv(np.cov(db[:, i], rowvar=False))
        c = db[:, i] - d[i]
        W[i], Wb[:, i] = d[i] @ Vinv @ d[i], np.einsum("bj,jk,bk->b", c, Vinv, c)
    joint_p = (1 + (Wb.sum(1) >= W.sum()).sum()) / (len(db) + 1)
    return joint_p, W, bh_qvalues(stats.chi2.sf(W, d.shape[1]))


def pseudo_r2(X, Y, est):
    """Koenker-Machado R1(tau) = 1 - check loss of the model / check loss of a constant only. Shape (N,5)."""
    out = np.empty(est.shape[:2])
    for k, q in enumerate(TAUS):
        u = Y - X @ est[:, k].T
        u0 = Y - np.quantile(Y, q, axis=0)
        out[:, k] = 1 - (u * (q - (u < 0))).sum(0) / (u0 * (q - (u0 < 0))).sum(0)
    return out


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

    equal, per_equal = [], []
    for p, fac in enumerate(FACTORS, start=1):
        joint_p, W, q = slope_equality(est[:, :, p], dr[:, :, :, p])
        equal.append({"Factor": fac, "Joint p": f"{joint_p:.3f}", "Portfolios with q<0.10": int((q < 0.10).sum())})
        per_equal.append(pd.DataFrame({"factor": fac, "industry": names, "wald": W, "q": q}))
    equal = pd.DataFrame(equal)
    pd.concat(per_equal).round(5).to_csv(out / "slope_equality.csv", index=False)
    T, K = X.shape                                          # K includes the constant
    adjust = lambda r: 1 - (1 - r) * (T - 1) / (T - K)
    shifted = np.repeat(ols[:, None, :], len(TAUS), axis=1)  # OLS slopes, intercept moved to each quantile
    resid = Y - X @ ols.T
    shifted[:, :, 0] = ols[:, [0]] + np.quantile(resid, TAUS, axis=0).T
    r_qr, r_ols_slopes = pseudo_r2(X, Y, est), pseudo_r2(X, Y, shifted)
    r_ols = adjust(1 - (resid ** 2).sum(0) / ((Y - Y.mean(0)) ** 2).sum(0))
    gain = 100 * (r_qr - r_ols_slopes)
    pd.DataFrame({"industry": np.repeat(names, len(TAUS)), "tau": np.tile(TAUS, len(names)),
                  "ols_adj_R2": np.repeat(r_ols, len(TAUS)), "qr_pseudo_R2": r_qr.ravel(),
                  "ols_slopes_pseudo_R2": r_ols_slopes.ravel(), "gain_pp": gain.ravel()}).round(6).to_csv(
        out / "pseudo_r2.csv", index=False)
    r1_tab = pd.DataFrame({"Quantile": [f"{q:.2f}" for q in TAUS],
                           "OLS adj. R²": f"{r_ols.mean():.3f}",
                           "QR pseudo R²": [f"{v:.4f}" for v in r_qr.mean(0)],
                           "OLS slopes, pseudo R²": [f"{v:.4f}" for v in r_ols_slopes.mean(0)],
                           "Gain from QR (pp)": [f"{v:.2f}" for v in gain.mean(0)],
                           "Largest gain (pp)": [f"{v:.2f}" for v in gain.max(0)],
                           "Industry with largest gain" if main_set else "Portfolio with largest gain":
                               [names[i] for i in gain.argmax(0)]})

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

    # figure 2: SMB loadings of the portfolios that reject slope equality for SMB (Table 4, q < 0.10)
    smb = per_equal[FACTORS.index("SMB")]
    passed = smb[smb.q < 0.10].sort_values("q")
    sel = per[per.factor == "SMB"].set_index("industry", drop=False).loc[passed.industry]
    rows = max(1, int(np.ceil(len(sel) / 3)))
    fig, axs = plt.subplots(rows, 3, figsize=(11.5, 3.2 * rows), sharex=True, squeeze=False)
    for ax, (_, r) in zip(axs.ravel(), sel.iterrows()):
        g = np.array([r[f"b_{q:.2f}"] for q in TAUS], float)
        s = np.array([r[f"se_{q:.2f}"] for q in TAUS], float)
        ax.axhspan(r.ols - 1.96 * r.ols_se, r.ols + 1.96 * r.ols_se, color="#2c6fbb", alpha=0.25, lw=0)
        ax.axhline(r.ols, color="#2c6fbb", lw=1.6, label="OLS (95% band)")
        ax.fill_between(TAUS, g - 1.96 * s, g + 1.96 * s, color="#c0392b", alpha=0.13, lw=0)
        ax.plot(TAUS, g, "o-", color="#c0392b", lw=1.4, label="quantile regression (95% band)")
        q_i = passed.set_index("industry").q[r.industry]
        ax.set_title(f"{r.industry} ({'q < 0.001' if q_i < 0.001 else f'q = {q_i:.3f}'})", fontsize=9)
        ax.set_xticks(TAUS)
    for ax in axs.ravel()[len(sel):]:
        ax.set_visible(False)
    axs[0, 0].legend(fontsize=7.5)
    fig.suptitle("SMB loading by quantile: portfolios rejecting slope equality (q < 0.10)", fontsize=10.5)
    plt.tight_layout()
    plt.savefig(out / "fig_selected_vs_ols.png", dpi=170)
    plt.close()

    pv = vs_ols.pivot(index="factor", columns="tau", values="joint_p").reindex(FACTORS)
    nq = vs_ols.pivot(index="factor", columns="tau", values="n_q<0.10").reindex(FACTORS)
    md = [f"# Step 3: quantile regression on plain FF5 ({a.set}, daily 1990-01 to 2026-09, bootstrap {len(dr)} draws)",
          MODEL,
          "\n## Table 1. Does each loading differ across quantiles?\n\n" + condense(spreads).to_markdown(index=False, disable_numparse=True),
          "\n" + KEY1,
          "\n![Tail difference in each loading](fig_spread_by_factor.png)",
          "\n## Table 2. QR loading = OLS loading for every portfolio? Joint bootstrap p\n\n" + pv.to_markdown(floatfmt=".3f"),
          "\n## Table 3. Number of portfolios whose QR loading differs from OLS (q < 0.10)\n\n" + nq.to_markdown(),
          "\n## Table 4. Slope equality across all five quantiles\n",
          SLOPE, equal.to_markdown(index=False, disable_numparse=True),
          "\n## Table 5. Fit: quantile regression against OLS slopes\n",
          PSEUDO, r1_tab.to_markdown(index=False, disable_numparse=True),
          "\n## SMB loadings by quantile\n\nPortfolios with q<0.10 for SMB in the slope equality test (Table 4).",
          "\n![SMB loadings by quantile](fig_selected_vs_ols.png)"]
    (out / ("summary.md" if main_set else "tables.md")).write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
