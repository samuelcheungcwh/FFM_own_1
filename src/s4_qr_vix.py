"""Step 4: per-industry daily quantile regression, FF5 + D x SMB  (49 industries, one QR per industry and quantile).

For each industry i and tau in {0.05, 0.25, 0.50, 0.75, 0.95}:
    Q_tau(r_it | x_t) = a_i(tau) + b_i(tau)'FF5_t + d_i(tau) D_t + g_i(tau) D_t SMB_t,    D_t = 1[VIX(t-1) > 80th percentile]
g_i(tau) = change in the tau-quantile slope on SMB after a high-VIX close (same specification as the OLS step).
Main statistic per industry:  Delta_i = g_i(0.95) - g_i(0.05)  ("does the SMB slope shift differently in the two tails?").
Inference: moving-block bootstrap over DATES (block 21 trading days); every industry keeps the same days, so
cross-industry dependence is inside every draw. Joint test of Delta_i = 0 for all i: sum of squared t-statistics,
bootstrap distribution under H0 obtained by centring the draws at the point estimates.
OLS gamma_i is re-estimated in every draw so that the OLS and QR bands are comparable.
Output: output/04_qr_vix/  (per-industry csv files, summary.md, appendix.md, figures)
Usage: python src/s4_qr_vix.py [--B 500] [--block 21] [--reuse]
"""
import argparse
import os
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.regression.quantile_regression import QuantReg

from common import FACTORS, base_threshold, design, load, out_dir, vix_dummy
from s2_vix_ols import NAMES
from vixols import bh_qvalues

TAUS = [0.05, 0.25, 0.50, 0.75, 0.95]
NQ = len(TAUS)
LO, HI = 0, NQ - 1
PARAMS = ["const"] + FACTORS + ["D", "SMB:D"]
G = PARAMS.index("SMB:D")
BS = PARAMS.index("SMB")
_S = {}


def fit_qr(X, Y, tol):
    """Coefficients, shape (industries, quantiles, params)."""
    warnings.filterwarnings("ignore")
    out = np.empty((Y.shape[1], NQ, X.shape[1]))
    for j in range(Y.shape[1]):
        for i, q in enumerate(TAUS):
            out[j, i] = QuantReg(Y[:, j], X).fit(q=q, max_iter=2000, p_tol=tol).params
    return out


def ols_gamma(X, Y):
    return np.linalg.lstsq(X, Y, rcond=None)[0][G]


def _init(X, Y, block):
    _S.update(X=X, Y=Y, block=block)


def _draw(seed):
    rng = np.random.default_rng(seed)
    X, Y, b = _S["X"], _S["Y"], _S["block"]
    T = len(Y)
    idx = ((rng.integers(0, T, int(np.ceil(T / b)))[:, None] + np.arange(b)) % T).ravel()[:T]
    return fit_qr(X[idx], Y[idx], 1e-4), ols_gamma(X[idx], Y[idx])


def bootstrap(X, Y, block, B):
    with ProcessPoolExecutor(max_workers=8, initializer=_init, initargs=(X, Y, block)) as ex:
        res = list(ex.map(_draw, range(B), chunksize=4))
    return np.stack([r[0] for r in res]), np.stack([r[1] for r in res])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--B", type=int, default=500)
    ap.add_argument("--block", type=int, default=21)
    ap.add_argument("--set", default="Industry 49", help='"Industry 49" (main) or "Size/BM 25" (appendix)')
    ap.add_argument("--reuse", action="store_true", help="reuse saved bootstrap draws")
    a = ap.parse_args()
    out = out_dir("04_qr_vix" if a.set == "Industry 49" else "04_qr_vix/size_bm25")
    f, sets = load("daily")
    ex = sets[a.set]
    D = vix_dummy(f["VIX_lag1"], base_threshold(f["VIX_lag1"]))
    X = design(f, D, "SMB", True).values
    Y = ex.values
    names = [NAMES.get(c, c) for c in ex.columns]
    t0 = time.time()
    est = fit_qr(X, Y, 1e-7)                                    # (49, 5, 8)
    ols = ols_gamma(X, Y)
    cache = out / "bootstrap_draws.npz"
    if a.reuse and cache.exists():
        z = np.load(cache)
        dr, dols = z["dr"], z["dols"]
    else:
        dr, dols = bootstrap(X, Y, a.block, a.B)
        np.savez_compressed(cache, dr=dr, dols=dols)
    B = len(dr)
    print(f"point estimates + {B} draws: {time.time() - t0:.0f}s")

    se = dr.std(0, ddof=1)                                      # (49, 5, 8)
    rows = []
    for i, nm in enumerate(names):
        r = {"industry": nm, "code": ex.columns[i], "ols_gamma": ols[i], "ols_se": dols[:, i].std(ddof=1)}
        for k, q in enumerate(TAUS):
            r[f"g_{q:.2f}"] = est[i, k, G]
            r[f"se_{q:.2f}"] = se[i, k, G]
        rows.append(r)
    res = pd.DataFrame(rows)

    # main statistic: gamma(0.9) - gamma(0.1), and the same for the calm-day SMB loading
    def contrast(par, hi=HI, lo=LO):
        d_est = est[:, hi, par] - est[:, lo, par]
        d_dr = dr[:, :, hi, par] - dr[:, :, lo, par]
        return d_est, d_dr, d_dr.std(0, ddof=1)

    d_est, d_dr, d_se = contrast(G)
    res["delta_g"] = d_est
    res["delta_se"] = d_se
    res["delta_t"] = d_est / d_se
    res["delta_p"] = 2 * stats.norm.sf(np.abs(res["delta_t"]))
    res["delta_q"] = bh_qvalues(res["delta_p"].values)
    res["gamma_tau_vs_ols_med"] = est[:, 2, G] - ols
    iq_est, iq_dr, iq_se = contrast(G, 3, 1)
    res["iqr_delta_g"], res["iqr_t"] = iq_est, iq_est / iq_se
    b_est, b_dr, b_se = contrast(BS)
    res["calm_smb_spread"], res["calm_smb_spread_t"] = b_est, b_est / b_se
    res["calm_smb_spread_q"] = bh_qvalues(2 * stats.norm.sf(np.abs(b_est / b_se)))
    res["ols_t"] = res["ols_gamma"] / res["ols_se"]
    res.round(5).to_csv(out / "gamma_by_industry.csv", index=False)

    # joint tests: sum of squared t under H0 (draws centred at the estimates)
    def joint(est_, dr_, se_):
        s0 = ((est_ / se_) ** 2).sum()
        sb = (((dr_ - est_) / se_) ** 2).sum(1)
        return s0, (1 + (sb >= s0).sum()) / (B + 1)

    tests = []
    for lab, e_, d_, s_ in [("g(0.95) - g(0.05)", d_est, d_dr, d_se), ("g(0.75) - g(0.25)", iq_est, iq_dr, iq_se),
                            ("calm-day SMB loading, q95 - q05", b_est, b_dr, b_se)]:
        s0, p = joint(e_, d_, s_)
        pv = 2 * stats.norm.sf(np.abs(e_ / s_))
        tests.append({"statistic": lab, "sum_t2": s0, "boot_p_joint": p, "share_|t|>1.96": (np.abs(e_ / s_) > 1.96).mean(),
                      "n_q<0.10": int((bh_qvalues(pv) < 0.10).sum()), "n_pos": int(((e_ / s_ > 1.96)).sum()),
                      "n_neg": int(((e_ / s_ < -1.96)).sum())})
    tests = pd.DataFrame(tests)
    tests.round(4).to_csv(out / "joint_tests.csv", index=False)
    # cross-quantile profile: average t of g(tau) alone
    prof = pd.DataFrame({"tau": TAUS, "share_|t|>1.96": [(np.abs(est[:, k, G] / se[:, k, G]) > 1.96).mean() for k in range(NQ)],
                         "n_pos": [(est[:, k, G] / se[:, k, G] > 1.96).sum() for k in range(NQ)],
                         "n_neg": [(est[:, k, G] / se[:, k, G] < -1.96).sum() for k in range(NQ)]})
    prof.round(3).to_csv(out / "gamma_tau_profile.csv", index=False)
    np.save(out / "est_all.npy", est)
    pd.DataFrame(se[:, :, G], index=names, columns=TAUS).to_csv(out / "se_gamma_tau.csv")
    print(tests.round(3).to_string())
    print(prof.round(3).to_string())
    print("n delta q<0.10:", int((res.delta_q < 0.10).sum()), " B =", B)


if __name__ == "__main__":
    main()
