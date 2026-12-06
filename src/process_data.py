import ssl
from io import BytesIO, StringIO
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

import certifi
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"
OUT = ROOT / "data/processed"
FF_URL = "https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/{}_CSV.zip"

def load_ff(name, section=None, refresh=False):
    path = RAW / f"{name}.csv"
    if refresh or not path.exists():
        ctx = ssl.create_default_context(cafile=certifi.where())
        with urlopen(FF_URL.format(name), context=ctx) as resp, ZipFile(BytesIO(resp.read())) as z:
            path.write_bytes(z.read(z.namelist()[0]))

    text = "\n".join(line.rstrip() for line in path.read_text(encoding="latin-1").splitlines())
    for block in text.split("\n\n"):
        title, found, table = ("\n" + block).partition("\n,")
        if not found:
            continue
        df = pd.read_csv(StringIO("," + table), index_col=0)
        df.index = df.index.astype(str).str.strip()
        is_monthly = (df.index.str.len() == 6).all()
        if is_monthly and (section is None or section.lower() in title.lower()):
            df.index = pd.to_datetime(df.index, format="%Y%m")
            df.columns = df.columns.str.strip()
            return df.astype(float).replace([-99.99, -999], np.nan)
    raise ValueError(f"No monthly table matching {section!r} in {path.name}")


def load_fred(path, name="VIX"):
    df = pd.read_csv(path, index_col="observation_date", parse_dates=True)
    df = df.apply(pd.to_numeric, errors="coerce")
    df.index = df.index.to_period("M").to_timestamp()
    return df.set_axis([name], axis=1)


def report_missing(df, name):
    missing = df.isna().sum()
    missing = missing[missing > 0]
    print(f"{name}: {df.shape[1]} columns, {len(df)} months"
          + (f", missing values in {missing.to_dict()}" if len(missing) else ""))
    return df

if __name__ == "__main__":
    vix = load_fred(RAW / "VIX_monthly.csv")

    datasets = {
        "five_factors": load_ff("F-F_Research_Data_5_Factors_2x3"),
        "return_25": load_ff("25_Portfolios_5x5"),
        "industry_49": load_ff("49_Industry_Portfolios"),
        "ep_portfolios": load_ff("Portfolios_Formed_on_E-P")
                         .rename(columns=lambda c: f"Dec {c[:-4]}" if c.endswith("-Dec") else c),
    }
    datasets = {"vix": vix, **datasets}

    idx = vix.index.intersection(datasets["five_factors"].index)

    OUT.mkdir(parents=True, exist_ok=True)
    for name, df in datasets.items():
        df = report_missing(df.reindex(idx), name)
        df.to_csv(OUT / f"{name}.csv")
    print(f"Saved cleaned files to {OUT}")
