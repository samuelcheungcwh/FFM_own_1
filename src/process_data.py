from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

def load_ff(filename, skiprows):
    df = pd.read_csv(ROOT/"data/raw" / filename, skiprows=skiprows, index_col=0)
    is_month = df.index.astype(str).str.strip().str.len() == 6
    df = df[is_month.cumprod().astype(bool)]
    df.index = pd.to_datetime(df.index.astype(str).str.strip(), format="%Y%m")
    df.index.name = "date"
    return df.astype(float)

five_factors = load_ff("F-F_Research_Data_5_Factors_2x3.csv", skiprows=4)
return_25 = load_ff("25_Portfolios_5x5.csv", skiprows=15)   # value-weighted monthly section
return_25 = return_25.loc["1963-07":]                       # same start as the 5 factors
industry_12 = load_ff("12_Industry_Portfolios.csv", skiprows=11)  # value-weighted monthly section
industry_12 = industry_12.loc["1963-07":]
# E/P deciles (value-weighted); the file also holds E/P<=0, tercile and quintile columns, dropped here
ep_10 = load_ff("Portfolios_Formed_on_E-P.csv", skiprows=17)
ep_10 = ep_10[["Lo 10", "2-Dec", "3-Dec", "4-Dec", "5-Dec", "6-Dec", "7-Dec", "8-Dec", "9-Dec", "Hi 10"]]
ep_10.columns = ["EP Lo10", "EP D2", "EP D3", "EP D4", "EP D5", "EP D6", "EP D7", "EP D8", "EP D9", "EP Hi10"]
ep_10 = ep_10.loc["1963-07":]

# missing values:-99.99 or -999
def drop_missing(df, name):
    df = df.replace([-99.99, -999], np.nan)
    dropped_months = df.index[df.isna().any(axis=1)]
    print(f"{name}: {len(dropped_months)} month(s) with missing values {list(dropped_months.strftime('%Y-%m'))}")
    return df.dropna()

five_factors = drop_missing(five_factors, "five_factors")
return_25 = drop_missing(return_25, "return_25")
industry_12 = drop_missing(industry_12, "industry_12")
ep_10 = drop_missing(ep_10, "ep_10")

# save cleaned data
OUT = ROOT / "data/processed"
five_factors.to_csv(OUT / "five_factors.csv")
return_25.to_csv(OUT / "return_25.csv")
industry_12.to_csv(OUT / "industry_12.csv")
ep_10.to_csv(OUT / "ep_10.csv")
print(f"Saved cleaned files to {OUT}")


