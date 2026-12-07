"""Clean the raw Ken French and FRED files into data/processed/.

Sample: START to END (1990-01 to 2026-09), the same window for every file.
  monthly : five_factors, return_25, industry_12, industry_49, ep_10 (E/P has no daily series)
  daily   : daily_five_factors, daily_return_25, daily_industry_12, daily_industry_49, daily_vix

daily_vix.csv holds the VIX close (VIX) and the previous trading day's close (VIX_lag1). The lag
is taken on the VIX series itself, so the first day after a holiday sees the last close before it.
Days on which FRED has no VIX value keep NaN and are dropped by the analysis scripts.

Usage: python src/process_data.py
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"
OUT = ROOT / "data/processed"
START, END = "1990-01", "2026-09"


def load_ff(filename, skiprows, daily=False):
    """First (value-weighted) table of a French file, indexed by month (YYYYMM) or day (YYYYMMDD)."""
    df = pd.read_csv(RAW / filename, skiprows=skiprows, index_col=0, low_memory=False)
    width = 8 if daily else 6
    is_row = df.index.astype(str).str.strip().str.len() == width
    df = df[is_row.cumprod().astype(bool)]
    df.index = pd.to_datetime(df.index.astype(str).str.strip(), format="%Y%m%d" if daily else "%Y%m")
    df.index.name = "date"
    df.columns = df.columns.str.strip()
    return df.astype(float).loc[START:END]


def load_vix_daily():
    v = pd.read_csv(RAW / "VIXCLS_daily.csv", index_col=0, parse_dates=True)
    v = pd.to_numeric(v["VIXCLS"], errors="coerce").dropna()      # FRED marks holidays with "."
    v.index.name = "date"
    out = pd.DataFrame({"VIX": v, "VIX_lag1": v.shift(1)})        # lag over the full history, then cut
    return out.loc[START:END]


def drop_missing(df, name):
    df = df.replace([-99.99, -999], np.nan)
    bad = df.index[df.isna().any(axis=1)]
    print(f"{name}: {len(df)} rows, {df.shape[1]} columns, {len(bad)} row(s) with missing values dropped")
    return df.dropna()


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)

    monthly = {
        "five_factors": load_ff("F-F_Research_Data_5_Factors_2x3.csv", skiprows=4),
        "return_25": load_ff("25_Portfolios_5x5.csv", skiprows=15),
        "industry_12": load_ff("12_Industry_Portfolios.csv", skiprows=11),
        "industry_49": load_ff("49_Industry_Portfolios.csv", skiprows=11),
    }
    # E/P deciles; the file also holds E/P<=0, tercile and quintile columns, dropped here
    ep = load_ff("Portfolios_Formed_on_E-P.csv", skiprows=17)
    ep = ep[["Lo 10", "2-Dec", "3-Dec", "4-Dec", "5-Dec", "6-Dec", "7-Dec", "8-Dec", "9-Dec", "Hi 10"]]
    ep.columns = ["EP Lo10", "EP D2", "EP D3", "EP D4", "EP D5", "EP D6", "EP D7", "EP D8", "EP D9", "EP Hi10"]
    monthly["ep_10"] = ep

    daily = {
        "daily_five_factors": load_ff("F-F_Research_Data_5_Factors_2x3_daily.csv", skiprows=3, daily=True),
        "daily_return_25": load_ff("25_Portfolios_5x5_Daily.csv", skiprows=18, daily=True),
        "daily_industry_12": load_ff("12_Industry_Portfolios_Daily.csv", skiprows=9, daily=True),
        "daily_industry_49": load_ff("49_Industry_Portfolios_Daily.csv", skiprows=9, daily=True),
    }

    for name, df in {**monthly, **daily}.items():
        drop_missing(df, name).to_csv(OUT / f"{name}.csv")

    vix = load_vix_daily()
    print(f"daily_vix: {len(vix)} rows, {vix.VIX.isna().sum()} without a VIX close")
    vix.to_csv(OUT / "daily_vix.csv")
    print(f"Saved cleaned files for {START} to {END} to {OUT}")
