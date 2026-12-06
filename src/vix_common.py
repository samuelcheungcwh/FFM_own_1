"""Shared helpers for the daily VIX analyses (vix_ols.py, vix_qr.py).

VIX regime: D_t = 1[VIX_{t-1} > threshold], where VIX_{t-1} is the previous trading day's close, so the
regime is known before day t's returns are realised (no look-ahead).

Test assets are the daily 25 size x B/M portfolios and 12 industries (E/P has no daily series).
All portfolios share the same trading days, so inference must resample whole days (see vix_qr.py).
"""
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data/processed"
OUT = ROOT / "output/daily_vix"

FACTORS = ["Mkt-RF", "SMB", "HML", "RMW", "CMA"]
INTERACT = {"SMB": "size", "RMW": "robust (profitability)", "CMA": "conservative (investment)"}
SETS = {"Size/BM 25": "daily_return_25.csv", "Industry 12": "daily_industry_12.csv"}
QUANTILES = [0.05, 0.25, 0.5, 0.75, 0.95]
HAC_LAGS = 10                 # trading days
THRESHOLDS = ["25", "30", "1sd"]


def load_daily():
    """Return (factors incl. RF and VIX_lag1, {set: excess returns}) on the common trading days."""
    f = pd.read_csv(PROC / "daily_five_factors.csv", index_col=0, parse_dates=True)
    v = pd.read_csv(PROC / "daily_vix.csv", index_col=0, parse_dates=True)
    sets = {k: pd.read_csv(PROC / fn, index_col=0, parse_dates=True) for k, fn in SETS.items()}
    f = f.join(v["VIX_lag1"]).dropna()
    dates = f.index
    for df in sets.values():
        dates = dates.intersection(df.index)
    f = f.loc[dates]
    return f, {k: df.loc[dates].sub(f["RF"], axis=0) for k, df in sets.items()}


def threshold_value(spec, vix_lag):
    """'25' -> 25, '30' -> 30, '1sd' -> mean + 1 standard deviation of the sample's lagged VIX."""
    if spec == "1sd":
        return float(vix_lag.mean() + vix_lag.std())
    return float(spec)


def vix_dummy(vix_lag, thr):
    return (vix_lag > thr).astype(float)


def design(f, D, interact=True):
    """const, factors [, D, factor x D]. Columns are in a fixed order (see param_names)."""
    X = f[FACTORS].copy()
    X.insert(0, "const", 1.0)
    if interact:
        X["D"] = D
        for k in FACTORS:
            X[f"{k}:D"] = f[k] * D
    return X


def param_names(interact=True):
    return ["const"] + FACTORS + (["D"] + [f"{k}:D" for k in FACTORS] if interact else [])


def episodes(D, gap=60, min_high=20):
    """Extended high-VIX episodes: runs of high-VIX days merged when separated by <= `gap` trading days,
    keeping those with >= `min_high` high days. Returns a list of (start, end, n_high_days) with
    start/end the first and last high-VIX day of the merged run."""
    hi = np.flatnonzero(D.values > 0)
    if len(hi) == 0:
        return []
    cuts = np.flatnonzero(np.diff(hi) > gap + 1)
    runs = np.split(hi, cuts + 1)
    out = [(D.index[r[0]], D.index[r[-1]], len(r)) for r in runs if len(r) >= min_high]
    return out


def ols_hac(y, X, lags=HAC_LAGS):
    return sm.OLS(y, X).fit(cov_type="HAC", cov_kwds={"maxlags": lags})
