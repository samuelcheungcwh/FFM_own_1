"""Shared data loading and helpers. Sample 1990-01 to 2026-09; test assets: 25 size x B/M, 49 industries.

VIX regime: D_t = 1[VIX_{t-1} > c], VIX_{t-1} = previous close, so the day's regime is known before its return.
Baseline c = 80th percentile of VIX_{t-1} over the whole sample (the cut-off itself is therefore in-sample).
Fixed cut-offs 25 and 30 and mean + 1 SD are robustness checks (s5_tables.py).
"""
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data/processed"
OUT = ROOT / "output"

FACTORS = ["Mkt-RF", "SMB", "HMLO", "RMW", "CMA"]     # FF5 with HMLO in place of HML (see add_hmlo)
INTERACTIONS = ["SMB", "RMW", "CMA"]            # VIX x size, VIX x robust (profitability), VIX x investment
QUANTILES = [0.05, 0.25, 0.5, 0.75, 0.95]
BASE_PCT = 0.80                                  # baseline VIX cut-off: this quantile of lagged VIX
HAC_LAGS = {"monthly": 6, "daily": 10, "monthly_full": 6}
FILES = {
    "monthly": ("five_factors.csv", {"Size/BM 25": "return_25.csv", "Industry 49": "industry_49.csv"}),
    "monthly_full": ("full_five_factors.csv", {"Size/BM 25": "full_return_25.csv", "Industry 49": "full_industry_49.csv"}),  # 1963-07 to 2026-09
    "daily": ("daily_five_factors.csv", {"Size/BM 25": "daily_return_25.csv", "Industry 49": "daily_industry_49.csv"}),
}


def out_dir(name):
    d = OUT / name
    d.mkdir(parents=True, exist_ok=True)
    return d


def add_hmlo(f):
    """HMLO = HML minus its fitted part on the other four factors (FF 2015, eq. 6): intercept + residual of
    HML on Mkt-RF, SMB, RMW, CMA, estimated once on the full sample of that frequency. HMLO is a linear
    recombination of the same regressors, so fitted values, alphas, GRS, R2 and the VIX interaction coefficients are
    unchanged. The slope on HMLO equals the slope on HML in standard FF5; the slopes on the OTHER four factors
    (Mkt-RF, SMB, RMW, CMA) differ from standard FF5, each by (HML slope) x (that factor's coefficient in the HML
    regression). So an SMB loading here is not the standard FF5 SMB loading."""
    others = ["Mkt-RF", "SMB", "RMW", "CMA"]
    b = sm.OLS(f["HML"], sm.add_constant(f[others])).fit().params[others]
    f = f.copy()
    f["HMLO"] = f["HML"] - f[others] @ b
    return f


def load(freq):
    """(factors incl. RF, {set: excess returns}) on common dates; daily also gets VIX_lag1."""
    fac_file, sets = FILES[freq]
    f = pd.read_csv(PROC / fac_file, index_col=0, parse_dates=True)
    if freq == "daily":
        f = f.join(pd.read_csv(PROC / "daily_vix.csv", index_col=0, parse_dates=True)["VIX_lag1"]).dropna()
    raw = {k: pd.read_csv(PROC / v, index_col=0, parse_dates=True) for k, v in sets.items()}
    dates = f.index
    for df in raw.values():
        dates = dates.intersection(df.index)
    f = add_hmlo(f.loc[dates])
    return f, {k: df.loc[dates].sub(f["RF"], axis=0) for k, df in raw.items()}


def grs_test(alpha, resid, fac):
    """Gibbons-Ross-Shanken F test. alpha (N,), resid (T,N), fac (T,L)."""
    T, N = resid.shape
    L = fac.shape[1]
    sigma = resid.T @ resid / (T - L - 1)
    mu = fac.mean(0)
    omega = np.atleast_2d(np.cov(fac, rowvar=False, ddof=1))
    stat = (T / N) * ((T - N - L) / (T - L - 1)) * (alpha @ np.linalg.solve(sigma, alpha)) \
        / (1 + mu @ np.linalg.solve(omega, mu))
    return stat, 1 - stats.f.cdf(stat, N, T - N - L)


def ols_hac(y, X, lags):
    return sm.OLS(y, X).fit(cov_type="HAC", cov_kwds={"maxlags": lags})


# ---- VIX regime
def threshold_value(spec, vix_lag):
    """'p80' -> 80th percentile, '1sd' -> mean + 1 SD (both of the sample's lagged VIX), '25' -> 25, '30' -> 30."""
    if spec.startswith("p"):
        return float(vix_lag.quantile(int(spec[1:]) / 100))
    return float(vix_lag.mean() + vix_lag.std()) if spec == "1sd" else float(spec)


def base_threshold(vix_lag):
    return float(vix_lag.quantile(BASE_PCT))


def vix_dummy(vix_lag, thr):
    return (vix_lag > thr).astype(float)


def design(f, D=None, which=None, dummy=False):
    """const + FF5, plus the single interaction D x f[which] (FF5 + VIX x which). dummy=True also adds the D main effect
    (FF5 + D + VIX x which); the interaction is always the last column."""
    X = f[FACTORS].copy()
    X.insert(0, "const", 1.0)
    if which and dummy:
        X["D"] = D
    if which:
        X[f"{which}:D"] = f[which] * D
    return X


def episodes(D, gap=60, min_high=20):
    """Extended high-VIX episodes: runs of high-VIX days merged when <= `gap` trading days apart, keeping runs with
    >= `min_high` high days. Returns [(first_day, last_day, n_high_days)]."""
    hi = np.flatnonzero(D.values > 0)
    runs = np.split(hi, np.flatnonzero(np.diff(hi) > gap + 1) + 1) if len(hi) else []
    return [(D.index[r[0]], D.index[r[-1]], len(r)) for r in runs if len(r) >= min_high]
