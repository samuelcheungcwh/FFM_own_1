"""FF5 term-paper analysis: (1) OLS alphas + GRS, (2) quantile regression with a post-2014
interaction, (3) the same on industry and E/P portfolios.

Usage:  python src/analysis.py ols   [25|industry|ep]
        python src/analysis.py qr    [25|industry|ep] [B]
Outputs go to results/.
"""
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.regression.quantile_regression import QuantReg

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
RES.mkdir(exist_ok=True)

FACTORS = ["Mkt-RF", "SMB", "HML", "RMW", "CMA"]
BREAK = pd.Timestamp("2014-01-01")      # FF5 sample ended 2013-12; paper published 2015
TAUS = [0.1, 0.25, 0.5, 0.75, 0.9]
DATASETS = {"25": "return_25.csv", "industry": "industry_49.csv", "ep": "ep_portfolios.csv"}


def load(which):
    f = pd.read_csv(ROOT / "data/processed/five_factors.csv", index_col=0, parse_dates=True)
    r = pd.read_csv(ROOT / "data/processed/" / DATASETS[which], index_col=0, parse_dates=True)
    if which == "ep":                       # non-overlapping groups: negative-E/P + ten deciles
        r = r[["<= 0", "Lo 10"] + [f"Dec {i}" for i in range(2, 10)] + ["Hi 10"]]
    y = r.sub(f["RF"], axis=0)
    return f[FACTORS], y


# ---------------------------------------------------------------- OLS + GRS
def grs(alpha, resid, fac):
    """Gibbons-Ross-Shanken F test of H0: all alphas = 0 (needs a balanced panel)."""
    T, N = resid.shape
    K = fac.shape[1]
    S = resid.T @ resid / T
    om = np.cov(fac.T, bias=True).reshape(K, K)
    mu = fac.mean(0)
    stat = (T - N - K) / N * (alpha @ np.linalg.solve(S, alpha)) / (1 + mu @ np.linalg.solve(om, mu))
    return stat, 1 - stats.f.cdf(stat, N, T - N - K)


def ols_block(f, y, label):
    d = pd.concat([f, y], axis=1).dropna(axis=1, how="all")
    d = d.dropna() if label == "balanced" else d
    X = sm.add_constant(f.loc[y.index])
    rows, res_ = {}, {}
    for c in y.columns:
        yy = y[c].dropna()
        m = sm.OLS(yy, X.loc[yy.index]).fit(cov_type="HAC", cov_kwds={"maxlags": 6})
        rows[c] = dict(alpha=m.params["const"], t_alpha=m.tvalues["const"], p_alpha=m.pvalues["const"],
                       **{k: m.params[k] for k in FACTORS}, R2=m.rsquared, mean_excess=yy.mean())
        res_[c] = m.resid
    tab = pd.DataFrame(rows).T
    bal = pd.DataFrame(res_).dropna()
    a = tab.loc[bal.columns, "alpha"].values
    g, p = grs(a, bal.values, f.loc[bal.index].values) if bal.shape[0] > bal.shape[1] + 10 else (np.nan, np.nan)
    summ = dict(sample=label, N=len(tab), T=len(bal), GRS=g, GRS_p=p,
                mean_abs_alpha=tab.alpha.abs().mean(),
                abs_alpha_over_abs_mean=tab.alpha.abs().mean() / tab.mean_excess.abs().mean(),
                share_sig5=(tab.p_alpha < .05).mean(), mean_R2=tab.R2.mean())
    return tab, summ


def run_ols(which):
    f, y = load(which)
    out, tabs = [], {}
    for label, sl in [("full", slice(None)), ("pre-2014", slice(None, BREAK - pd.offsets.MonthBegin(1))),
                      ("post-2014", slice(BREAK, None))]:
        tab, s = ols_block(f.loc[sl], y.loc[sl], label)
        tabs[label] = tab
        out.append(s)
    summ = pd.DataFrame(out).set_index("sample")
    tabs["full"].to_csv(RES / f"ols_{which}_full.csv")
    pd.concat(tabs, axis=1)[[(k, c) for k in tabs for c in ("alpha", "t_alpha")]].to_csv(RES / f"ols_{which}_alpha_by_sample.csv")
    summ.to_csv(RES / f"ols_{which}_summary.csv")
    pd.set_option("display.width", 250)
    print(f"\n=== OLS FF5 [{which}]  HAC(6) t-stats; sample {f.index[0]:%Y-%m} to {f.index[-1]:%Y-%m}")
    print(summ.round(3).T.to_string())
    return tabs, summ


# ---------------------------------------------------------------- quantile regression
def design(f, post):
    X = f.copy()
    X.insert(0, "const", 1.0)
    X["Post"] = post
    for k in FACTORS:
        X[f"{k}:Post"] = f[k] * post
    return X


PARAMS = ["const"] + FACTORS + ["Post"] + [f"{k}:Post" for k in FACTORS]


def fit_all(Xv, Yv):
    """Point estimates, shape (N, len(TAUS)+1, P): row 0..4 = QR taus, last = OLS."""
    N, P = Yv.shape[1], Xv.shape[1]
    out = np.full((N, len(TAUS) + 1, P), np.nan)
    for j in range(N):
        ok = ~np.isnan(Yv[:, j])
        if ok.sum() < 3 * P:
            continue
        x, yv = Xv[ok], Yv[ok, j]
        out[j, -1] = np.linalg.lstsq(x, yv, rcond=None)[0]
        for i, t in enumerate(TAUS):
            try:
                out[j, i] = QuantReg(yv, x).fit(q=t, max_iter=2000).params
            except Exception:
                pass
    return out


_G = {}


def _init(Xv, Yv, block):
    _G.update(X=Xv, Y=Yv, block=block)


def _boot(seed):
    rng = np.random.default_rng(seed)
    Xv, Yv, b = _G["X"], _G["Y"], _G["block"]
    T = len(Xv)
    nb = int(np.ceil(T / b))
    idx = ((rng.integers(0, T, nb)[:, None] + np.arange(b)) % T).ravel()[:T]   # circular block bootstrap
    return fit_all(Xv[idx], Yv[idx])


def run_qr(which, B=300, block=6):
    f, y = load(which)
    post = (f.index >= BREAK).astype(float)
    X = design(f, post)[PARAMS]
    Xv, Yv = X.values, y.values
    est = fit_all(Xv, Yv)
    with Pool(initializer=_init, initargs=(Xv, Yv, block)) as pool:
        boots = np.array(pool.map(_boot, range(B), chunksize=5))        # (B, N, taus+1, P)
    np.save(RES / f"qr_{which}_boot.npy", boots)
    np.save(RES / f"qr_{which}_est.npy", est)
    cols = list(y.columns)
    se = np.nanstd(boots, axis=0)
    t = est / se
    long = []
    for j, c in enumerate(cols):
        for i, lab in enumerate([f"q{t_}" for t_ in TAUS] + ["OLS"]):
            for k, p in enumerate(PARAMS):
                long.append((c, lab, p, est[j, i, k], se[j, i, k], t[j, i, k]))
    pd.DataFrame(long, columns=["portfolio", "model", "param", "coef", "boot_se", "t"]).to_csv(
        RES / f"qr_{which}_long.csv", index=False)
    summarize_qr(which, est, boots, cols)


def summarize_qr(which, est=None, boots=None, cols=None):
    if est is None:
        est = np.load(RES / f"qr_{which}_est.npy")
        boots = np.load(RES / f"qr_{which}_boot.npy")
    labs = [f"q{t}" for t in TAUS] + ["OLS"]
    # cross-portfolio equal-weighted average of each coefficient; bootstrap CI shares draws across portfolios
    avg = np.nanmean(est, axis=0)                                  # (taus+1, P)
    avg_b = np.nanmean(boots, axis=1)                              # (B, taus+1, P)
    se = avg_b.std(0)
    se_ = pd.DataFrame(se, index=labs, columns=PARAMS)
    a = pd.DataFrame(avg, index=labs, columns=PARAMS)
    tt = a / se_
    # share of portfolios with |t|>1.96 for each Post-interaction term
    sd = np.nanstd(boots, axis=0)
    share = pd.DataFrame((np.abs(est / sd) > 1.96).mean(0), index=labs, columns=PARAMS)
    # does the slope vary across quantiles?  avg beta(0.9)-beta(0.1), pre- and post-2014
    spread = {}
    for k, p in enumerate(PARAMS):
        d = avg_b[:, 4, k] - avg_b[:, 0, k]
        d0 = avg[4, k] - avg[0, k]
        spread[p] = (d0, d.std(), d0 / d.std())
    spread = pd.DataFrame(spread, index=["q90-q10 (avg)", "boot_se", "t"]).T
    # post-period slope spread: (beta+gamma)(q90)-(beta+gamma)(q10)
    post_spread = {}
    for k, p in enumerate(FACTORS):
        kk = PARAMS.index(f"{p}:Post")
        d0 = (avg[4, k + 1] + avg[4, kk]) - (avg[0, k + 1] + avg[0, kk])
        d = (avg_b[:, 4, k + 1] + avg_b[:, 4, kk]) - (avg_b[:, 0, k + 1] + avg_b[:, 0, kk])
        post_spread[p] = (d0, d.std(), d0 / d.std())
    post_spread = pd.DataFrame(post_spread, index=["post q90-q10", "boot_se", "t"]).T
    # QR(median) vs OLS difference in interaction terms (does the median tell a different story?)
    pd.set_option("display.width", 250)
    print(f"\n=== QR [{which}]  cross-portfolio average coefficients (bootstrap t in 2nd table)")
    print(a.round(3).to_string())
    print("\nt-stats of the averages:")
    print(tt.round(2).to_string())
    print("\nShare of portfolios with |t|>1.96 (under H0 expect ~0.05):")
    print(share.round(2).to_string())
    print("\nSlope spread across quantiles (q90 - q10), average over portfolios, pre-2014 base slopes:")
    print(spread.round(3).to_string())
    print("\nSame spread in the post-2014 period (beta + gamma):")
    print(post_spread.round(3).to_string())
    a.to_csv(RES / f"qr_{which}_avg_coef.csv")
    tt.to_csv(RES / f"qr_{which}_avg_t.csv")
    share.to_csv(RES / f"qr_{which}_share_sig.csv")


if __name__ == "__main__":
    mode = sys.argv[1]
    which = sys.argv[2] if len(sys.argv) > 2 else "25"
    if mode == "ols":
        run_ols(which)
    elif mode == "qr":
        run_qr(which, B=int(sys.argv[3]) if len(sys.argv) > 3 else 300)
    elif mode == "qrsum":
        summarize_qr(which)
