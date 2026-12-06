"""4.3 Quantile regression with and without the lagged-VIX interaction, and the QR parts of 4.4.

Daily excess returns, tau = 0.05, 0.25, 0.5, 0.75, 0.95.
  Base model         r = a(tau) + sum_k b_k(tau) f_k
  Interaction model  r = a(tau) + sum_k b_k(tau) f_k + d(tau) D + sum_k g_k(tau) D f_k,   D = 1[VIX(t-1) > thr]

Questions
  (a) Do the loadings differ across quantiles in the base model?  b_k(0.95) - b_k(0.05)
  (b) Does g_k differ across quantiles?  g_k(0.95) - g_k(0.05), g_k(0.75) - g_k(0.25), and a joint test that
      g_k(tau) is the same at all five quantiles (Wald with the bootstrap covariance).
  (c) Are the quantile differences just a high-VIX effect?  Compare the base spread with the spread in the
      calm regime (b_k(0.95) - b_k(0.05) in the interaction model) and in the high-VIX regime
      ((b+g)_k(0.95) - (b+g)_k(0.05)). If VIX explains the differences, the calm-regime spread is smaller
      than the base spread.

Inference: circular moving-block bootstrap over DATES. A draw resamples blocks of consecutive trading days
and every portfolio keeps the same resampled days (the portfolios share days, so they are not independent
clusters; blocks keep volatility clustering and autocorrelation). Statistics use cross-portfolio averages
(equal weights) computed inside each draw, so the cross-portfolio correlation is in the standard errors.

4.4 here: thresholds 30 and mean + 1 SD (bootstrap, B_rob draws) and leave-one-crisis-out (point estimates).

Writes output/daily_vix/qr_*.csv, qr_results.md (bootstrap draws in qr_*_draws.npz, git-ignored).
Usage: python src/vix_qr.py [--B 200] [--block 21] [--rob-B 100] [--sets "Size/BM 25" "Industry 12"]
"""
import argparse
import time
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.regression.quantile_regression import QuantReg

from vix_common import (FACTORS, OUT, QUANTILES, design, episodes, load_daily, param_names, threshold_value,
                        vix_dummy)

PRIMARY = "25"
NQ = len(QUANTILES)
PN_INT = param_names(True)
PN_BASE = param_names(False)
GIDX = [PN_INT.index(f"{k}:D") for k in FACTORS]      # gamma positions in the interaction model
BIDX = [PN_INT.index(k) for k in FACTORS]             # beta positions
Q05, Q25, Q50, Q75, Q95 = range(NQ)


def fit_qr(X, Y, tol):
    """(N portfolios, NQ, P) quantile-regression coefficients."""
    warnings.filterwarnings("ignore")
    out = np.empty((Y.shape[1], NQ, X.shape[1]))
    for j in range(Y.shape[1]):
        for i, q in enumerate(QUANTILES):
            out[j, i] = QuantReg(Y[:, j], X).fit(q=q, max_iter=2000, p_tol=tol).params
    return out


_G = {}


def _init(Xi, Xb, Y, block):
    _G.update(Xi=Xi, Xb=Xb, Y=Y, block=block)


def block_index(rng, T, block):
    nb = int(np.ceil(T / block))
    return ((rng.integers(0, T, nb)[:, None] + np.arange(block)) % T).ravel()[:T]


def _draw(seed):
    rng = np.random.default_rng(seed)
    idx = block_index(rng, len(_G["Y"]), _G["block"])
    Y = _G["Y"][idx]
    bi = fit_qr(_G["Xi"][idx], Y, 1e-4)
    bb = fit_qr(_G["Xb"][idx], Y, 1e-4) if _G["Xb"] is not None else None
    return bi, bb


def bootstrap(Xi, Xb, Y, block, B, seed0=0):
    with Pool(initializer=_init, initargs=(Xi, Xb, Y, block)) as pool:
        res = pool.map(_draw, range(seed0, seed0 + B), chunksize=2)
    bi = np.stack([r[0] for r in res])
    bb = np.stack([r[1] for r in res]) if Xb is not None else None
    return bi, bb


def tstat(est, draws):
    se = draws.std(axis=0, ddof=1)
    return se, est / se


def wald_equal(est_vec, draws_vec, ref=Q50):
    """Joint test that a coefficient is equal at all quantiles: contrasts against the median."""
    cols = [i for i in range(NQ) if i != ref]
    d0 = est_vec[cols] - est_vec[ref]
    db = draws_vec[:, cols] - draws_vec[:, [ref]]
    w = d0 @ np.linalg.pinv(np.cov(db, rowvar=False)) @ d0
    return w, 1 - stats.chi2.cdf(w, len(cols))


def analyse(est_i, est_b, bi, bb, tag):
    """Cross-portfolio-average statistics from point estimates (N,NQ,P) and draws (B,N,NQ,P)."""
    avg_i, avg_b = est_i.mean(0), est_b.mean(0)
    dav_i, dav_b = bi.mean(1), bb.mean(1)                        # (B, NQ, P)
    labs = [f"q{q}" for q in QUANTILES]

    # (a) base loadings by quantile, spread q95 - q05
    base_rows = []
    for k, name in enumerate(PN_BASE):
        se, t = tstat(avg_b[:, k], dav_b[:, :, k])
        for i, lab in enumerate(labs):
            base_rows.append({"model": "base", "param": name, "tau": QUANTILES[i], "coef": avg_b[i, k],
                              "boot_se": se[i], "t": t[i]})
    inter_rows = []
    for k, name in enumerate(PN_INT):
        se, t = tstat(avg_i[:, k], dav_i[:, :, k])
        for i in range(NQ):
            inter_rows.append({"model": "interaction", "param": name, "tau": QUANTILES[i], "coef": avg_i[i, k],
                               "boot_se": se[i], "t": t[i]})
    coefs = pd.DataFrame(base_rows + inter_rows)

    # (b) tests across quantiles
    def diff_row(label, name, a, d_a):
        se = d_a.std(ddof=1)
        return {"test": label, "param": name, "diff": a, "boot_se": se, "t": a / se,
                "p": 2 * (1 - stats.norm.cdf(abs(a / se)))}

    tests = []
    for k, f in enumerate(FACTORS):
        kb, kg, kbi = PN_BASE.index(f), GIDX[k], BIDX[k]
        for (hi, lo, lab) in [(Q95, Q05, "q95-q05"), (Q75, Q25, "q75-q25")]:
            tests.append(diff_row(f"base beta {lab}", f, avg_b[hi, kb] - avg_b[lo, kb],
                                  dav_b[:, hi, kb] - dav_b[:, lo, kb]))
            tests.append(diff_row(f"calm beta {lab} (interaction model)", f, avg_i[hi, kbi] - avg_i[lo, kbi],
                                  dav_i[:, hi, kbi] - dav_i[:, lo, kbi]))
            tests.append(diff_row(f"high-VIX beta+gamma {lab}", f,
                                  (avg_i[hi, kbi] + avg_i[hi, kg]) - (avg_i[lo, kbi] + avg_i[lo, kg]),
                                  (dav_i[:, hi, kbi] + dav_i[:, hi, kg]) - (dav_i[:, lo, kbi] + dav_i[:, lo, kg])))
            tests.append(diff_row(f"gamma {lab}", f, avg_i[hi, kg] - avg_i[lo, kg],
                                  dav_i[:, hi, kg] - dav_i[:, lo, kg]))
            tests.append(diff_row(f"base spread minus calm spread {lab}", f,
                                  (avg_b[hi, kb] - avg_b[lo, kb]) - (avg_i[hi, kbi] - avg_i[lo, kbi]),
                                  (dav_b[:, hi, kb] - dav_b[:, lo, kb]) - (dav_i[:, hi, kbi] - dav_i[:, lo, kbi])))
        w, p = wald_equal(avg_i[:, kg], dav_i[:, :, kg])
        tests.append({"test": "gamma equal at all 5 quantiles (Wald, chi2(4))", "param": f, "diff": w,
                      "boot_se": np.nan, "t": np.nan, "p": p})
        w, p = wald_equal(avg_b[:, kb], dav_b[:, :, kb])
        tests.append({"test": "base beta equal at all 5 quantiles (Wald, chi2(4))", "param": f, "diff": w,
                      "boot_se": np.nan, "t": np.nan, "p": p})
    tests = pd.DataFrame(tests)

    # per-portfolio share rejecting g(q95) = g(q05), 5%
    se_p = (bi[:, :, Q95, :] - bi[:, :, Q05, :]).std(axis=0, ddof=1)               # (N, P)
    t_p = (est_i[:, Q95, :] - est_i[:, Q05, :]) / se_p
    share = pd.Series({f: (np.abs(t_p[:, GIDX[k]]) > 1.96).mean() for k, f in enumerate(FACTORS)},
                      name="share of portfolios rejecting gamma(q95)=gamma(q05)")
    return coefs, tests, share


def point_estimates(f, ex, D, tol=1e-7):
    Xi = design(f, D).values
    return fit_qr(Xi, ex.values, tol)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--B", type=int, default=200)
    ap.add_argument("--rob-B", type=int, default=100)
    ap.add_argument("--block", type=int, default=21)
    ap.add_argument("--sets", nargs="+", default=["Size/BM 25", "Industry 12"])
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    f, sets = load_daily()
    vix = f["VIX_lag1"]
    D0 = vix_dummy(vix, threshold_value(PRIMARY, vix))
    eps = episodes(D0)
    md = [f"# Quantile regression with lagged VIX interaction\nSample {f.index[0]:%Y-%m-%d} to {f.index[-1]:%Y-%m-%d}, "
          f"T = {len(f)}. tau = {QUANTILES}. Primary D = 1[VIX(t-1) > 25]. Circular block bootstrap over dates, "
          f"block = {a.block} days, B = {a.B} (robustness thresholds: B = {a.rob_B}); all portfolios resampled "
          "on the same days; statistics are cross-portfolio averages.\n"]

    for s in a.sets:
        ex = sets[s]
        tag = s.split()[0].replace("/", "") + s.split()[1]
        Y = ex.values
        Xi, Xb = design(f, D0).values, design(f, D0, interact=False).values
        t0 = time.time()
        est_i, est_b = fit_qr(Xi, Y, 1e-7), fit_qr(Xb, Y, 1e-7)
        bi, bb = bootstrap(Xi, Xb, Y, a.block, a.B)
        print(f"[{s}] main bootstrap B={a.B}: {time.time() - t0:.0f}s")
        np.savez_compressed(OUT / f"qr_{tag}_draws.npz", est_i=est_i, est_b=est_b, bi=bi.astype(np.float32),
                            bb=bb.astype(np.float32))
        coefs, tests, share = analyse(est_i, est_b, bi, bb, tag)
        coefs.round(5).to_csv(OUT / f"qr_{tag}_coefficients.csv", index=False)
        tests.round(5).to_csv(OUT / f"qr_{tag}_tests.csv", index=False)

        # per-portfolio point estimates
        rows = [{"portfolio": p, "model": m, "tau": q, "param": n, "coef": est[j, i, k]}
                for m, est, pn in [("base", est_b, PN_BASE), ("interaction", est_i, PN_INT)]
                for j, p in enumerate(ex.columns) for i, q in enumerate(QUANTILES) for k, n in enumerate(pn)]
        pd.DataFrame(rows).round(5).to_csv(OUT / f"qr_{tag}_by_portfolio.csv", index=False)

        piv_b = coefs[coefs.model == "base"].pivot(index="param", columns="tau", values="coef").reindex(PN_BASE)
        piv_g = coefs[(coefs.model == "interaction") & coefs.param.str.contains(":D|^D$")] \
            .pivot(index="param", columns="tau", values="coef").reindex(["D"] + [f"{k}:D" for k in FACTORS])
        tg = coefs[(coefs.model == "interaction") & coefs.param.str.contains(":D|^D$")] \
            .pivot(index="param", columns="tau", values="t").reindex(piv_g.index)
        md += [f"## {s}\n### Base QR: cross-portfolio average coefficient by quantile\n" + piv_b.round(3).to_markdown(),
               "\n### Interaction QR: dummy and gamma by quantile (coef)\n" + piv_g.round(4).to_markdown(),
               "\n### Same, bootstrap t\n" + tg.round(2).to_markdown(),
               "\n### Tests across quantiles (cross-portfolio averages, bootstrap)\n"
               + tests.round(4).to_markdown(index=False),
               "\n" + share.round(2).to_frame().to_markdown(), ""]

        # ---- 4.4 thresholds 30 and 1sd, with bootstrap (interaction model only)
        rob = []
        for spec in ["30", "1sd"]:
            thr = threshold_value(spec, vix)
            D = vix_dummy(vix, thr)
            Xr = design(f, D).values
            e = fit_qr(Xr, Y, 1e-7)
            bi_r, _ = bootstrap(Xr, None, Y, a.block, a.rob_B, seed0=10_000)
            avg, dav = e.mean(0), bi_r.mean(1)
            for k, fac in enumerate(FACTORS):
                se = dav[:, :, GIDX[k]].std(0, ddof=1)
                sp = avg[Q95, GIDX[k]] - avg[Q05, GIDX[k]]
                sp_se = (dav[:, Q95, GIDX[k]] - dav[:, Q05, GIDX[k]]).std(ddof=1)
                w, p = wald_equal(avg[:, GIDX[k]], dav[:, :, GIDX[k]])
                rob.append({"set": s, "threshold": spec, "thr_value": thr, "high_days": int(D.sum()), "factor": fac,
                            **{f"gamma_q{q}": avg[i, GIDX[k]] for i, q in enumerate(QUANTILES)},
                            **{f"t_q{q}": avg[i, GIDX[k]] / se[i] for i, q in enumerate(QUANTILES)},
                            "gamma_q95_minus_q05": sp, "t_spread": sp / sp_se, "wald_equal_p": p})
        rob = pd.DataFrame(rob)
        rob.round(4).to_csv(OUT / f"qr_{tag}_robust_thresholds.csv", index=False)
        md.append(f"### {s}: robustness to the VIX threshold (gamma, average over portfolios)\n"
                  + rob.round(3).to_markdown(index=False) + "\n")

        # ---- 4.4 leave-one-crisis-out (point estimates, threshold 25)
        loco = []
        for label, drop in [("none", None)] + [(f"{x:%Y-%m}..{y:%Y-%m}", (x, y)) for (x, y, _) in eps]:
            keep = np.ones(len(f), bool) if drop is None else ~((f.index >= drop[0]) & (f.index <= drop[1]))
            e = point_estimates(f[keep], ex[keep], D0[keep]).mean(0)
            for k, fac in enumerate(FACTORS):
                loco.append({"set": s, "dropped_episode": label, "T": int(keep.sum()), "factor": fac,
                             **{f"gamma_q{q}": e[i, GIDX[k]] for i, q in enumerate(QUANTILES)},
                             "gamma_q95_minus_q05": e[Q95, GIDX[k]] - e[Q05, GIDX[k]]})
        loco = pd.DataFrame(loco)
        loco.round(4).to_csv(OUT / f"qr_{tag}_leave_one_crisis_out.csv", index=False)
        sub = loco[loco.factor.isin(["SMB", "RMW", "CMA"])]
        md.append(f"### {s}: leave-one-crisis-out, gamma(q95) - gamma(q05) (point estimates)\n"
                  + sub.pivot(index="dropped_episode", columns="factor", values="gamma_q95_minus_q05")
                  .round(4).to_markdown() + "\n")
        print(f"[{s}] done in {time.time() - t0:.0f}s")

    (OUT / "qr_results.md").write_text("\n".join(md))


if __name__ == "__main__":
    main()
