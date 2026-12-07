# Output

Daily 1990-01 to 2026-09. 49 industries (main), 25 size x B/M portfolios (appendix).
VIX regime D = 1[VIX(t-1) > 25]. Every FF5 model uses HMLO in place of HML.

| Folder | Step | Main file |
|---|---|---|
| `01_baseline/` | CAPM / FF3 / FF5: GRS, alphas, R2 (monthly and daily) | summary.md |
| `02_ols_vix/` | OLS with D x SMB; RMW, CMA and 25 portfolios in appendix.md | summary.md |
| `03_qr_ff5/` | Quantile regression on plain FF5 | summary.md |
| `04_qr_vix/` | Quantile regression with D and D x SMB; link to step 3 | tables.md, qr_vs_ols_joint.csv, link_to_step3.csv |
| `05_robustness/` | VIX > 30, mean + 1 SD, dropping one high-VIX episode | summary.md |
| `archive/` | superseded versions (local only) | |

## Reproduce

```bash
.venv/bin/python src/download_data.py   # Ken French data (daily VIX: FRED VIXCLS -> data/raw/VIXCLS_daily.csv)
.venv/bin/python src/process_data.py
.venv/bin/python src/process_data_full.py
.venv/bin/python src/s1_baseline.py
.venv/bin/python src/s2_vix_ols.py
.venv/bin/python src/s3_qr_ff5.py                      # add --set "Size/BM 25" for the appendix
.venv/bin/python src/s4_qr_vix.py                      # same option
.venv/bin/python src/s4_report.py                      # add 25 for the appendix
.venv/bin/python src/s4_vs_ols.py                      # add 25 for the appendix
.venv/bin/python src/s4_link.py
.venv/bin/python src/s5_robustness.py --B-drop 0       # dropped episodes: QR point estimates only
```
.venv/bin/python src/s2_hac_check.py has the standard-error check for step 2.
