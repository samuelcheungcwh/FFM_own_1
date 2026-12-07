"""Download the Ken French data files used in this project into data/raw/.

Files that already exist are skipped; pass --force to download them again.
Usage: python src/download_data.py [--force]
"""
import io
import subprocess
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"
BASE = "https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/"

# local file name -> zip on Ken French's site
FILES = {
    # monthly
    "F-F_Research_Data_5_Factors_2x3.csv": "F-F_Research_Data_5_Factors_2x3_CSV.zip",
    "25_Portfolios_5x5.csv": "25_Portfolios_5x5_CSV.zip",
    "12_Industry_Portfolios.csv": "12_Industry_Portfolios_CSV.zip",
    "49_Industry_Portfolios.csv": "49_Industry_Portfolios_CSV.zip",
    "Portfolios_Formed_on_E-P.csv": "Portfolios_Formed_on_E-P_CSV.zip",
    # daily (E/P portfolios are not published at daily frequency)
    "F-F_Research_Data_5_Factors_2x3_daily.csv": "F-F_Research_Data_5_Factors_2x3_daily_CSV.zip",
    "25_Portfolios_5x5_Daily.csv": "25_Portfolios_5x5_Daily_CSV.zip",
    "12_Industry_Portfolios_Daily.csv": "12_Industry_Portfolios_daily_CSV.zip",
    "49_Industry_Portfolios_Daily.csv": "49_Industry_Portfolios_daily_CSV.zip",
}


def main(force=False):
    RAW.mkdir(parents=True, exist_ok=True)
    for local, zname in FILES.items():
        target = RAW / local
        if target.exists() and not force:
            print(f"skip     {local} (exists)")
            continue
        # curl uses the system certificate store; python.org builds of Python often lack one
        data = subprocess.run(["curl", "-sSfL", "--max-time", "120", BASE + zname],
                              check=True, capture_output=True).stdout
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            csvs = [n for n in z.namelist() if n.lower().endswith(".csv")]
            if len(csvs) != 1:
                raise RuntimeError(f"{zname}: expected one CSV, found {csvs}")
            target.write_bytes(z.read(csvs[0]))
        print(f"download {local} ({target.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main(force="--force" in sys.argv)
