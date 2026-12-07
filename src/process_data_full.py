"""Full-sample monthly files, 1963-07 to 2026-09 (the FF5 factor data start in 1963-07).

Separate from process_data.py, which keeps the 1990-01 to 2026-09 window. Output (data/processed/):
  full_five_factors.csv, full_return_25.csv, full_industry_49.csv
Unlike process_data.py, rows with missing values are NOT dropped: some of the 49 industries have no data in the
early years (French codes them -99.99); those cells are left as NaN and each portfolio is estimated on the months
it has. GRS tests use the balanced block (months where all portfolios are observed).

Usage: python src/process_data_full.py
"""
import numpy as np

import process_data as pdta

pdta.START = "1963-07"          # load_ff reads this module-level window

FILES = {
    "full_five_factors": ("F-F_Research_Data_5_Factors_2x3.csv", 4),
    "full_return_25": ("25_Portfolios_5x5.csv", 15),
    "full_industry_49": ("49_Industry_Portfolios.csv", 11),
}

if __name__ == "__main__":
    for name, (fn, skip) in FILES.items():
        df = pdta.load_ff(fn, skiprows=skip).replace([-99.99, -999], np.nan)
        n_miss = int(df.isna().any(axis=1).sum())
        print(f"{name}: {df.index[0]:%Y-%m} to {df.index[-1]:%Y-%m}, {len(df)} months x {df.shape[1]} columns, "
              f"{n_miss} months with at least one missing cell, {int(df.isna().sum().sum())} missing cells")
        df.to_csv(pdta.OUT / f"{name}.csv")
