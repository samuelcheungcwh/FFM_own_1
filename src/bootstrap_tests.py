"""Moving-block bootstrap tests: do FF5 loadings vary across quantiles, and more so for industries?

Each draw resamples whole months in blocks of BLOCK months, using the SAME months for every
portfolio and factor, so time-series dependence and cross-portfolio correlation are preserved.
In each draw all 37 portfolios are re-estimated at all 7 quantiles.

Tests
  A. Per portfolio x factor, H0: beta(0.90) = beta(0.10)           (z-test, bootstrap SE)
  B. Per portfolio x factor, H0: beta(tau) equal at all 7 quantiles (Wald chi2(6), bootstrap cov)
  C. Per portfolio, all 5 factors jointly, H0: beta(0.90) = beta(0.10)  (Wald chi2(5))
  D. Set comparison. Raw |spread| is inflated by estimation noise, and industries are noisier,
     so we compare a noise-corrected heterogeneity measure:
         H = mean over portfolios of [spread^2 - Var_boot(spread)]
     an (approximately) unbiased estimate of the mean squared TRUE spread. The difference
     H_industry - H_sizeBM gets a bootstrap SE from the same draws.

Usage: python src/bootstrap_tests.py [B]     (default B = 999)
"""
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.regression.quantile_regression import QuantReg

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output/archive_v0"   # superseded by src/pipeline.py
FACTORS = ["Mkt-RF", "SMB", "HML", "RMW", "CMA"]
TAUS = [0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95]
LO, HI = TAUS.index(0.10), TAUS.index(0.90)
MED = TAUS.index(0.50)
BLOCK = 12
SETS = {"Size/BM 25": "return_25.csv", "Industry 12": "industry_12.csv"}


def load():
    factors = pd.read_csv(ROOT / "data/processed/five_factors.csv", index_col=0, parse_dates=True)
    frames = {k: pd.read_csv(ROOT / "data/processed" / v, index_col=0, parse_dates=True) for k, v in SETS.items()}
    dates = factors.index
    for df in frames.values():
        dates = dates.intersection(df.index)
    X = sm.add_constant(factors.loc[dates, FACTORS]).values
    Ys, labels = [], []
    for name, df in frames.items():
        ex = df.loc[dates].sub(factors.loc[dates, "RF"], axis=0)
        Ys.append(ex.values)
        labels += [(name, p) for p in ex.columns]
    return X, np.column_stack(Ys), labels


def estimate(X, Y):
    """Factor loadings, shape (n_portfolios, n_taus, n_factors)."""
    warnings.filterwarnings("ignore")
    out = np.empty((Y.shape[1], len(TAUS), len(FACTORS)))
    for i in range(Y.shape[1]):
        for t, tau in enumerate(TAUS):
            out[i, t] = QuantReg(Y[:, i], X).fit(q=tau, max_iter=5000).params[1:]
    return out


def one_draw(seed):
    rng = np.random.default_rng(seed)
    n = len(X_G)
    starts = rng.integers(0, n - BLOCK + 1, size=n // BLOCK + 1)
    idx = np.concatenate([np.arange(s, s + BLOCK) for s in starts])[:n]
    return estimate(X_G[idx], Y_G[idx])


def init(X, Y):
    global X_G, Y_G
    X_G, Y_G = X, Y


def bh(p):
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p)
    order = np.argsort(p)
    adj = p[order] * len(p) / np.arange(1, len(p) + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty_like(adj)
    out[order] = np.minimum(adj, 1)
    return out


def wald(d, cov):
    stat = d @ np.linalg.pinv(cov) @ d
    return stat, 1 - stats.chi2.cdf(stat, len(d))


if __name__ == "__main__":
    B = int(sys.argv[1]) if len(sys.argv) > 1 else 999
    X, Y, labels = load()
    sets = np.array([s for s, _ in labels])
    t0 = time.time()
    beta = estimate(X, Y)
    with Pool(initializer=init, initargs=(X, Y)) as pool:
        draws = np.stack(pool.map(one_draw, range(B), chunksize=8))   # (B, P, T, K)
    print(f"{B} block-bootstrap draws (block = {BLOCK} months) in {time.time() - t0:.0f}s")
    np.savez_compressed(OUT / "bootstrap_draws.npz", beta=beta, draws=draws.astype(np.float32),
                        labels=np.array([f"{s}|{p}" for s, p in labels]), taus=TAUS, factors=FACTORS)

    spread = beta[:, HI] - beta[:, LO]                    # (P, K)
    spread_b = draws[:, :, HI] - draws[:, :, LO]          # (B, P, K)
    se = spread_b.std(axis=0, ddof=1)

    # ---- A and B: per portfolio x factor
    rows = []
    for i, (s, p) in enumerate(labels):
        for k, f in enumerate(FACTORS):
            z = spread[i, k] / se[i, k]
            # B: equality across all quantiles, as differences from the median
            others = [t for t in range(len(TAUS)) if t != MED]
            d = beta[i, others, k] - beta[i, MED, k]
            d_b = draws[:, i, others, k] - draws[:, i, MED, k][:, None]
            w_stat, w_p = wald(d, np.cov(d_b, rowvar=False))
            rows.append({"set": s, "portfolio": p, "factor": f,
                         "beta_q10": beta[i, LO, k], "beta_q90": beta[i, HI, k],
                         "spread_90_10": spread[i, k], "boot_se": se[i, k], "z": z,
                         "p_spread": 2 * (1 - stats.norm.cdf(abs(z))),
                         "wald_all_taus": w_stat, "p_all_taus": w_p})
    tests = pd.DataFrame(rows)
    for col in ["p_spread", "p_all_taus"]:
        tests[col + "_bh"] = tests.groupby("set")[col].transform(bh)   # BH within each set

    # ---- C: per portfolio, all factors jointly
    joint = []
    for i, (s, p) in enumerate(labels):
        stat, pv = wald(spread[i], np.cov(spread_b[:, i], rowvar=False))
        joint.append({"set": s, "portfolio": p, "wald_5factors": stat, "p_value": pv})
    joint = pd.DataFrame(joint)

    # ---- counts of rejections per set and factor
    counts = (tests.assign(rej_spread=tests.p_spread < 0.05, rej_spread_bh=tests.p_spread_bh < 0.05,
                           rej_all_taus=tests.p_all_taus < 0.05, rej_all_taus_bh=tests.p_all_taus_bh < 0.05)
              .groupby(["set", "factor"])[["rej_spread", "rej_spread_bh", "rej_all_taus", "rej_all_taus_bh"]]
              .sum().astype(int))
    n_per_set = tests.groupby("set").portfolio.nunique()
    counts["N"] = counts.index.get_level_values("set").map(n_per_set)
    counts = counts.reindex(FACTORS, level="factor")

    # ---- D: noise-corrected heterogeneity, industry minus size/BM
    var = se ** 2
    h_point = spread ** 2 - var                           # (P, K)
    h_boot = spread_b ** 2 - var                          # (B, P, K)
    ind, sbm = sets == "Industry 12", sets == "Size/BM 25"
    comp = []
    for k, f in list(enumerate(FACTORS)) + [(slice(None), "All factors")]:
        h_i, h_s = h_point[ind][:, k].mean(), h_point[sbm][:, k].mean()
        diff_b = h_boot[:, ind][:, :, k].reshape(B, -1).mean(1) - h_boot[:, sbm][:, :, k].reshape(B, -1).mean(1)
        sd = diff_b.std(ddof=1)
        z = (h_i - h_s) / sd
        comp.append({"factor": f,
                     "rms_true_spread_industry": np.sqrt(max(h_i, 0)),
                     "rms_true_spread_sizeBM": np.sqrt(max(h_s, 0)),
                     "mean_abs_spread_industry": np.abs(spread[ind][:, k]).mean(),
                     "mean_abs_spread_sizeBM": np.abs(spread[sbm][:, k]).mean(),
                     "H_diff": h_i - h_s, "boot_se": sd, "z": z,
                     "p_one_sided": 1 - stats.norm.cdf(z)})
    comp = pd.DataFrame(comp)

    tests.round(4).to_csv(OUT / "test_spread_by_portfolio.csv", index=False)
    joint.round(4).to_csv(OUT / "test_joint_by_portfolio.csv", index=False)
    counts.to_csv(OUT / "test_rejection_counts.csv")
    comp.round(4).to_csv(OUT / "test_set_comparison.csv", index=False)

    sig = tests[tests.p_spread_bh < 0.05].sort_values(["set", "p_spread"])
    report = [
        "# Bootstrap tests: quantile heterogeneity in FF5 loadings",
        f"Moving-block bootstrap, B = {B}, block = {BLOCK} months, same months for all portfolios.",
        "Spread = β(0.90) − β(0.10). BH = Benjamini–Hochberg adjustment within each portfolio set.",
        "", "## 1. Rejections at 5% (out of N portfolios)",
        "`rej_spread`: H0 β(0.90) = β(0.10). `rej_all_taus`: H0 β(τ) equal at all 7 quantiles.",
        counts.to_markdown(),
        "", "## 2. Joint test over all 5 factors (H0: no spread for any factor)",
        joint.groupby("set").p_value.apply(lambda p: f"{(p < 0.05).sum()} of {len(p)} rejected at 5%")
        .to_frame("result").to_markdown(),
        "", "## 3. Is heterogeneity larger for industries? (noise-corrected)",
        "`rms_true_spread` = √mean(spread² − bootstrap variance): typical size of the true spread after "
        "removing estimation noise. H_diff = industry − size/BM in mean squared true spread; "
        "one-sided p for H1: industries > size/BM.",
        comp.round(3).to_markdown(index=False),
        "", "## 4. Individual spreads significant after BH correction",
        sig[["set", "portfolio", "factor", "beta_q10", "beta_q90", "spread_90_10", "z", "p_spread_bh"]]
        .round(3).to_markdown(index=False) if len(sig) else "None.",
    ]
    (OUT / "test_results_summary.md").write_text("\n".join(report) + "\n")
    print("\n".join(report))
