# Output

## How to reproduce

```bash
python -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python src/download_data.py     # Ken French data into data/raw/ (gitignored)
.venv/bin/python src/process_data.py      # cleaned monthly files into data/processed/
.venv/bin/python src/pipeline.py --freq monthly --B 999
```

The monthly bootstrap (B = 999) takes a few minutes on 8 cores. Bootstrap draws are saved as
`bootstrap_draws.npz` but are not committed (see `.gitignore`).

## Folders

| Folder | Contents |
|---|---|
| `monthly/` | Current results: Size/BM 25, E/P 10 deciles, Industry 12; τ = 0.1, 0.3, 0.5, 0.7, 0.9 |
| `archive_v0/` | Earlier version: Size/BM 25 and Industry 12 only, τ = 0.05 to 0.95 (superseded) |

Daily data are downloaded by `download_data.py` (FF5 factors, Size/BM 25, Industry 12; E/P has no
daily series) but are not yet processed or analysed.

## Files in `monthly/`

| File | What it holds |
|---|---|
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
