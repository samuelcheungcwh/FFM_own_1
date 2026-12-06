# Output

## How to reproduce

```bash
python -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python src/download_data.py     # Ken French data into data/raw/ (gitignored)
.venv/bin/python src/process_data.py      # cleaned monthly files into data/processed/
.venv/bin/python src/pipeline.py --freq monthly --B 999
.venv/bin/python src/paper_tables.py --freq monthly   # paper tables (5x5 grids, model comparison)
```

The monthly bootstrap (B = 999) takes a few minutes on 8 cores. Bootstrap draws are saved as
`bootstrap_draws.npz` but are not committed (see `.gitignore`).

## Folders

| Folder | Contents |
|---|---|
| `monthly/` | Current results: Size/BM 25, E/P 10 deciles, Industry 12; τ = 0.1, 0.3, 0.5, 0.7, 0.9 |
| `archive_v0/` | Earlier version: Size/BM 25 and Industry 12 only, τ = 0.05 to 0.95 (superseded) |

## Daily / VIX analysis (sample 1990-01 to 2026-09)

```bash
curl -sSfL "https://fred.stlouisfed.org/graph/fredgraph.csv?id=VIXCLS" -o data/raw/VIXCLS_daily.csv  # daily VIX
.venv/bin/python src/process_data.py      # monthly + daily files, 1990-01 to 2026-09, daily_vix.csv (VIX, VIX_lag1)
.venv/bin/python src/baseline.py          # CAPM/FF3/FF5: Jensen alpha, GRS, adj. R2 -> output/baseline/
.venv/bin/python src/verify_daily.py      # daily compounded vs monthly -> output/daily_check/
.venv/bin/python src/vix_ols.py           # 4.2 + OLS part of 4.4 -> output/daily_vix/ols_*
.venv/bin/python src/vix_qr.py --B 100    # 4.3 + QR part of 4.4 (date-block bootstrap) -> output/daily_vix/qr_*
```
D = 1[VIX(t-1) > 25]; robustness thresholds 30 and mean+1SD; leave-one-crisis-out drops one extended
high-VIX episode at a time (`ols_crisis_episodes.csv`). E/P has no daily series, so the daily work uses
Size/BM 25 and Industry 12.

## Files in `monthly/`

| File | What it holds |
|---|---|
| `tables/paper_tables.md`, `.tex` | **Paper tables**: summary stats, CAPM/FF3/FF5 comparison, 5×5 alpha and loading grids, quantile spreads (CSV per panel alongside) |
| `results_summary.md` | **Start here**: all key tables in one place |
| `grs_test.csv` | GRS statistic, p-value, mean \|α\|, mean R² per set |
| `ols_results.csv` | OLS α (HAC t), loadings with t-stats, R² per portfolio |
| `quantile_coefficients.csv` | β(τ) with SE and 95% CI, every portfolio, term and τ |
| `pseudo_r1.csv` | Koenker–Machado pseudo-R¹ per portfolio and τ |
| `test_spread_by_portfolio.csv` | β(0.9) − β(0.1), bootstrap SE and CI, p-value, BH-adjusted p |
| `test_joint_by_portfolio.csv` | Joint Wald test over all 5 factors per portfolio |
| `test_rejection_counts.csv`, `test_rejection_totals.csv` | Number of rejections per set and factor |
| `test_set_comparison.csv` | Noise-corrected comparison of quantile heterogeneity between sets |
| `figures/` | Coefficient-vs-τ plots, spread CIs, pseudo-R¹ |

Quantile intercepts are not alphas; only factor loadings are compared across τ.
