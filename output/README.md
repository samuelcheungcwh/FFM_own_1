# Output

Sample 1990-01 to 2026-09. Test assets: 25 size x B/M portfolios and 49 industries (monthly and daily).
VIX regime D = 1[VIX(t-1) > 25], the previous trading day's close. Each folder has a `summary.md` with the tables.

| Folder | Step | Contents |
|---|---|---|
| `01_baseline/` | 1. Five-factor model | CAPM / FF3 / FF5 on 25 size x B/M and 49 industries: GRS, Jensen alpha (HAC t), R2 / adjusted R2; monthly 1990-2026, daily 1990-2026, monthly 1963-2026; `appendix.md` has definitions, 5x5 grids, data notes |
| `02_ols_vix/` | 4.2 Daily OLS with VIX | FF5 + D + VIX x SMB / RMW / CMA, portfolio by portfolio (49 industries, 25 size x B/M): joint Wald + wild cluster bootstrap, BH-controlled industry lists; `verification` tables for dummy-vs-continuous and daily-data checks |
| `03_qr_vix/` | 4.3 Daily quantile regression | Base QR and FF5 + VIX x SMB at tau = 0.05 ... 0.95; test whether gamma differs across quantiles; date-block bootstrap |
| `04_robustness/` | 4.4 Robustness | VIX thresholds 25 / 30 / mean+1SD; leave-one-crisis-out |
| `archive/` | earlier work | Superseded outputs from previous versions (monthly pipeline, 12 industries, E/P, etc.) |

## Reproduce

```bash
.venv/bin/python src/download_data.py   # Ken French data (daily VIX: FRED VIXCLS -> data/raw/VIXCLS_daily.csv)
.venv/bin/python src/process_data.py    # data/processed/, 1990-01 to 2026-09
.venv/bin/python src/process_data_full.py  # full-sample monthly files, 1963-07 to 2026-09 (full_*.csv)
.venv/bin/python src/s1_baseline.py
.venv/bin/python src/s2_verify.py
.venv/bin/python src/s2_vix_ols.py --B 999   # ~10 min (bootstrap)
.venv/bin/python src/s2_report.py
.venv/bin/python src/s3_vix_qr.py --B 200     # ~10 min on 8 cores
.venv/bin/python src/s4_robustness.py --B 100
```

Shared code is in `src/common.py`. Older scripts are in `src/archive/`.

## Notes
- Each interaction model is run twice: exactly FF5 + one interaction (six factors), and with the D main effect added (FF5 + D + interaction). Step 4 uses the six-factor version.
- Alpha units: % per month (monthly) or % per trading day (daily).
- Quantile regression intercepts are not alphas.
- Bootstrap resamples blocks of 21 consecutive trading days; all portfolios keep the same days.
