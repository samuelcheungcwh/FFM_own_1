"""Shared quantile-regression and date-block bootstrap routines for steps 3 to 5.

Draw b always uses random seed b, so two models estimated on the same sample with the same block length are resampled on
exactly the same days. Their draws can therefore be subtracted (used to link step 3 with step 4).
"""
import os
import warnings
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.regression.quantile_regression import QuantReg

from vixols import bh_qvalues

TAUS = [0.05, 0.25, 0.50, 0.75, 0.95]
_S = {}


def fit_qr(X, Y, tol=1e-7):
    """Coefficients, shape (portfolios, quantiles, params)."""
    warnings.filterwarnings("ignore")
    out = np.empty((Y.shape[1], len(TAUS), X.shape[1]))
    for j in range(Y.shape[1]):
        for i, q in enumerate(TAUS):
            out[j, i] = QuantReg(Y[:, j], X).fit(q=q, max_iter=2000, p_tol=tol).params
    return out


def fit_ols(X, Y):
    """Coefficients, shape (portfolios, params)."""
    return np.linalg.lstsq(X, Y, rcond=None)[0].T


def _init(X, Y, block):
    _S.update(X=X, Y=Y, block=block)


def _draw(seed):
    rng = np.random.default_rng(seed)
    X, Y, b = _S["X"], _S["Y"], _S["block"]
    T = len(Y)
    idx = ((rng.integers(0, T, int(np.ceil(T / b)))[:, None] + np.arange(b)) % T).ravel()[:T]
    return fit_qr(X[idx], Y[idx], 1e-4), fit_ols(X[idx], Y[idx])


def bootstrap(X, Y, B=500, block=21, seed0=0):
    """Draws of QR coefficients (B, portfolios, quantiles, params) and OLS coefficients (B, portfolios, params)."""
    with ProcessPoolExecutor(max_workers=8, initializer=_init, initargs=(X, Y, block)) as ex:
        res = list(ex.map(_draw, range(seed0, seed0 + B), chunksize=4))
    return np.stack([r[0] for r in res]), np.stack([r[1] for r in res])


def test_zero(est, draws):
    """H0: est_i = 0 for every portfolio. est (N,), draws (B,N).
    Per portfolio: bootstrap se, t, BH q. Joint: sum of t^2, p from draws centred at the estimates."""
    se = draws.std(0, ddof=1)
    t = est / se
    q = bh_qvalues(2 * stats.norm.sf(np.abs(t)))
    s0 = (t ** 2).sum()
    sb = (((draws - est) / se) ** 2).sum(1)
    summ = {"sum_t2": s0, "joint_p": (1 + (sb >= s0).sum()) / (len(draws) + 1),
            "n_t>1.96": int((t > 1.96).sum()), "n_t<-1.96": int((t < -1.96).sum()), "n_q<0.10": int((q < 0.10).sum())}
    return summ, pd.DataFrame({"est": est, "se": se, "t": t, "q": q})
