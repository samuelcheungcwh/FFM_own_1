"""Core routines for the VIX-interaction OLS (step 2): one regressor of interest z, all portfolios at once.

All portfolios share the same regressors, so equation-by-equation OLS is a system (SUR) and the full N x N
covariance of the coefficients on z can be built from one score matrix. By Frisch-Waugh, the coefficient on z is
gamma_i = z~'y_i / z~'z~ with z~ = z residualised on the other regressors (Xo), and its HAC variance uses the score
u_it = z~_t * e_it:   V = HAC(u) / (z~'z~)^2   (Bartlett weights 1 - l/(L+1), same as statsmodels' HAC).
This gives joint Wald tests over all N portfolios (N << T, so the HAC matrix is well conditioned).
"""
import numpy as np
from scipy import stats


def hac_cov(u, lags, cluster=None):
    """Long-run covariance of the SUM of the score rows of u (T,N): Bartlett HAC, or one-way cluster-robust."""
    if cluster is not None:
        c = np.unique(cluster, return_inverse=True)[1]
        s = np.zeros((c.max() + 1, u.shape[1]))
        np.add.at(s, c, u)
        return s.T @ s
    S = u.T @ u
    for l in range(1, lags + 1):
        G = u[l:].T @ u[:-l]
        S += (1 - l / (lags + 1)) * (G + G.T)
    return S


def adj_r2(Y, X):
    """Adjusted R2 for each column of Y regressed on X (with constant inside X)."""
    T, k = X.shape
    B = np.linalg.lstsq(X, Y, rcond=None)[0]
    e = Y - X @ B
    r2 = 1 - (e ** 2).sum(0) / ((Y - Y.mean(0)) ** 2).sum(0)
    return 1 - (1 - r2) * (T - 1) / (T - k)


def fit(Y, Xo, z, lags=10, cluster=None):
    """Y (T,N); Xo (T,k) other regressors incl. constant; z (T,) regressor of interest.
    Returns gamma, se, t, p (N,), cov V (N,N), residuals, delta adj R2 vs the Xo-only model, all coefficients."""
    T = len(z)
    X = np.column_stack([Xo, z])
    B = np.linalg.lstsq(X, Y, rcond=None)[0]
    e = Y - X @ B
    zt = z - Xo @ np.linalg.lstsq(Xo, z, rcond=None)[0]
    szz = zt @ zt
    gamma = (zt @ Y) / szz
    V = hac_cov(zt[:, None] * e, lags, cluster) / szz ** 2
    se = np.sqrt(np.diag(V))
    t = gamma / se
    d_adj = adj_r2(Y, X) - adj_r2(Y, Xo)
    e0 = Y - Xo @ np.linalg.lstsq(Xo, Y, rcond=None)[0]
    partial = 1 - (e ** 2).sum(0) / (e0 ** 2).sum(0)          # share of the remaining variance explained by z
    return {"gamma": gamma, "se": se, "t": t, "p": 2 * stats.norm.sf(np.abs(t)), "V": V, "resid": e,
            "d_adj_R2": d_adj, "partial_R2": partial, "B": B, "zt": zt}


def wald_zero(g, V):
    """H0: all gamma_i = 0.  chi2(N)."""
    w = float(g @ np.linalg.solve(V, g))
    return w, len(g), float(stats.chi2.sf(w, len(g)))


def wald_equal(g, V):
    """H0: gamma_1 = ... = gamma_N (homogeneous response).  chi2(N-1)."""
    N = len(g)
    C = np.hstack([np.eye(N - 1), -np.ones((N - 1, 1))])
    d = C @ g
    w = float(d @ np.linalg.solve(C @ V @ C.T, d))
    return w, N - 1, float(stats.chi2.sf(w, N - 1))


def bh_qvalues(p):
    """Benjamini-Hochberg adjusted p-values (q-values)."""
    p = np.asarray(p)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)
