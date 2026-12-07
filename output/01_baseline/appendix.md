# Appendix to Step 1

## Definitions

- Model k regresses excess return on a constant and the factors: CAPM = Mkt-RF; FF3 = Mkt-RF, SMB, HML; FF5 = Mkt-RF, SMB, HMLO, RMW, CMA. HMLO is HML orthogonalised on the other four factors (FF 2015 eq. 6) using the full sample of each sample's window. It spans the same space as HML, so FF5 alphas, GRS and R2 are the same as with plain HML.
- **Jensen alpha** = regression intercept. `t_hac` uses Newey-West with 6 (monthly) or 10 (daily) lags; `t_ols` is the classical t. Comparing the two shows the effect of autocorrelation/heteroskedasticity (large for daily data).
- **GRS** (Gibbons-Ross-Shanken): F(N, T-N-L) test that all N alphas are jointly zero. It assumes homoskedastic, serially uncorrelated, normal errors, so for daily data its p-value is only indicative. The HAC t-statistics are the robust per-portfolio check.
- `mean_abs_alpha`: average of |alpha| across portfolios. `abs_alpha_over_abs_excess`: that average divided by the average |mean excess return| (FF 2015 metric: how much of average returns is left unexplained). `sharpe_alpha`: sqrt(alpha' S^-1 alpha) is the monthly-scale Sharpe ratio of the alpha vector, in `model_comparison.csv`.
- `R2` and `adj_R2` are per-portfolio, then averaged across portfolios (simple mean).
- Daily: alphas in the first table are % per trading day. The monthly equivalent multiplies by the average number of trading days per month in the sample (20.98); it is a linear scaling (no compounding) so it is comparable with monthly alphas.
- 1990-2026 samples: all 25 portfolios and 49 industries are observed in every period; `T_balanced` = T.
- 1963-2026: Size/BM 25 is fully observed (759 months). Some industries have missing early months (French's -99.99). Each portfolio's alpha, t and R2 use its own available months (`T_i` in the CSV); GRS uses the balanced block (687 months, all 49 present).

## Data files

- 1990-2026: `data/processed/five_factors.csv, return_25.csv, industry_49.csv` (monthly), `daily_*.csv` (daily), from `src/process_data.py`.
- 1963-2026 (new, full sample): `data/processed/full_five_factors.csv, full_return_25.csv, full_industry_49.csv`, from `src/process_data_full.py`. Missing industry cells are left as NaN.

## Daily vs monthly data check

Daily returns compounded within each month vs the monthly files (factors are long-short, so their match is only approximate).

| set         |   min_corr |   mean_abs_diff_pct |   max_abs_diff_pct |
|:------------|-----------:|--------------------:|-------------------:|
| Factors     |     0.966  |              0.0798 |             3.1679 |
| Size/BM 25  |     0.9998 |              0.0233 |             2.5368 |
| Industry 49 |     0.9978 |              0.0192 |             9.5049 |

## 5x5 size x B/M alpha grids

Cell = alpha in % per month (daily samples: monthly equivalent), with HAC t in parentheses. Rows: size small to big; columns: B/M growth (low) to value (high).

### monthly 1990-2026, CAPM

|       | Low BM       | BM2          | BM3        | BM4          | High BM      |
|:------|:-------------|:-------------|:-----------|:-------------|:-------------|
| Small | -0.72 (-3.0) | -0.06 (-0.3) | 0.01 (0.1) | 0.25 (1.2)   | 0.35 (1.4)   |
| ME2   | -0.30 (-1.7) | 0.05 (0.3)   | 0.11 (0.6) | 0.11 (0.6)   | 0.06 (0.3)   |
| ME3   | -0.27 (-1.8) | 0.08 (0.6)   | 0.02 (0.1) | 0.10 (0.5)   | 0.16 (0.7)   |
| ME4   | -0.06 (-0.4) | 0.08 (0.7)   | 0.06 (0.4) | 0.13 (0.8)   | -0.00 (-0.0) |
| Big   | 0.12 (1.4)   | 0.11 (1.3)   | 0.14 (1.2) | -0.13 (-0.6) | 0.10 (0.4)   |

### monthly 1990-2026, FF3

|       | Low BM       | BM2        | BM3          | BM4          | High BM      |
|:------|:-------------|:-----------|:-------------|:-------------|:-------------|
| Small | -0.54 (-4.0) | 0.06 (0.5) | 0.04 (0.5)   | 0.23 (3.1)   | 0.28 (2.7)   |
| ME2   | -0.14 (-1.6) | 0.10 (1.4) | 0.08 (0.9)   | 0.04 (0.6)   | -0.05 (-0.8) |
| ME3   | -0.12 (-1.6) | 0.09 (1.2) | -0.04 (-0.5) | -0.01 (-0.2) | 0.01 (0.1)   |
| ME4   | 0.06 (0.7)   | 0.04 (0.5) | -0.03 (-0.4) | 0.03 (0.3)   | -0.18 (-1.8) |
| Big   | 0.18 (3.3)   | 0.07 (0.9) | 0.04 (0.5)   | -0.30 (-2.7) | -0.10 (-0.5) |

### monthly 1990-2026, FF5

|       | Low BM       | BM2          | BM3          | BM4          | High BM      |
|:------|:-------------|:-------------|:-------------|:-------------|:-------------|
| Small | -0.30 (-3.1) | 0.24 (2.0)   | 0.11 (1.3)   | 0.26 (3.5)   | 0.27 (3.1)   |
| ME2   | 0.00 (0.0)   | 0.12 (1.7)   | 0.03 (0.3)   | 0.00 (0.1)   | -0.07 (-1.1) |
| ME3   | -0.01 (-0.2) | 0.02 (0.2)   | -0.13 (-1.8) | -0.10 (-1.5) | -0.06 (-0.7) |
| ME4   | 0.14 (1.5)   | -0.05 (-0.6) | -0.14 (-1.5) | -0.06 (-0.7) | -0.19 (-1.9) |
| Big   | 0.13 (2.4)   | -0.01 (-0.1) | 0.00 (0.0)   | -0.31 (-2.9) | 0.14 (0.9)   |

### daily 1990-2026, CAPM

|       | Low BM       | BM2        | BM3        | BM4          | High BM    |
|:------|:-------------|:-----------|:-----------|:-------------|:-----------|
| Small | -0.58 (-2.4) | 0.01 (0.1) | 0.09 (0.5) | 0.30 (1.7)   | 0.43 (2.2) |
| ME2   | -0.21 (-1.2) | 0.10 (0.7) | 0.15 (1.1) | 0.13 (0.8)   | 0.11 (0.6) |
| ME3   | -0.20 (-1.3) | 0.12 (1.1) | 0.04 (0.3) | 0.12 (0.9)   | 0.20 (1.1) |
| ME4   | -0.01 (-0.1) | 0.11 (1.2) | 0.08 (0.6) | 0.16 (1.2)   | 0.02 (0.1) |
| Big   | 0.11 (1.5)   | 0.08 (1.0) | 0.10 (0.9) | -0.16 (-1.1) | 0.12 (0.6) |

### daily 1990-2026, FF3

|       | Low BM       | BM2        | BM3          | BM4          | High BM      |
|:------|:-------------|:-----------|:-------------|:-------------|:-------------|
| Small | -0.54 (-3.9) | 0.02 (0.2) | 0.05 (0.6)   | 0.21 (3.1)   | 0.32 (3.7)   |
| ME2   | -0.14 (-1.6) | 0.10 (1.4) | 0.09 (1.2)   | 0.02 (0.3)   | -0.04 (-0.6) |
| ME3   | -0.13 (-1.5) | 0.11 (1.5) | -0.03 (-0.4) | 0.02 (0.2)   | 0.03 (0.3)   |
| ME4   | 0.05 (0.6)   | 0.09 (1.2) | 0.00 (0.0)   | 0.04 (0.5)   | -0.16 (-1.5) |
| Big   | 0.18 (3.7)   | 0.07 (1.0) | 0.03 (0.3)   | -0.32 (-3.7) | -0.10 (-0.7) |

### daily 1990-2026, FF5

|       | Low BM       | BM2          | BM3          | BM4          | High BM      |
|:------|:-------------|:-------------|:-------------|:-------------|:-------------|
| Small | -0.35 (-2.8) | 0.15 (1.5)   | 0.07 (0.9)   | 0.21 (3.1)   | 0.31 (3.6)   |
| ME2   | 0.03 (0.3)   | 0.12 (1.8)   | 0.04 (0.6)   | -0.03 (-0.5) | -0.06 (-0.9) |
| ME3   | 0.05 (0.6)   | 0.09 (1.2)   | -0.09 (-1.3) | -0.05 (-0.8) | 0.04 (0.4)   |
| ME4   | 0.21 (2.6)   | 0.04 (0.6)   | -0.08 (-1.0) | -0.01 (-0.2) | -0.12 (-1.2) |
| Big   | 0.13 (2.9)   | -0.02 (-0.2) | -0.03 (-0.3) | -0.28 (-3.3) | 0.10 (0.8)   |

### monthly 1963-2026, CAPM

|       | Low BM       | BM2        | BM3        | BM4        | High BM    |
|:------|:-------------|:-----------|:-----------|:-----------|:-----------|
| Small | -0.53 (-2.8) | 0.04 (0.3) | 0.13 (0.9) | 0.34 (2.3) | 0.47 (2.7) |
| ME2   | -0.27 (-1.9) | 0.10 (0.8) | 0.23 (1.9) | 0.28 (2.3) | 0.31 (2.0) |
| ME3   | -0.23 (-2.1) | 0.12 (1.2) | 0.13 (1.3) | 0.26 (2.3) | 0.34 (2.2) |
| ME4   | -0.08 (-0.8) | 0.00 (0.1) | 0.13 (1.3) | 0.26 (2.5) | 0.22 (1.5) |
| Big   | 0.02 (0.3)   | 0.03 (0.5) | 0.09 (1.1) | 0.02 (0.2) | 0.19 (1.2) |

### monthly 1963-2026, FF3

|       | Low BM       | BM2          | BM3          | BM4          | High BM      |
|:------|:-------------|:-------------|:-------------|:-------------|:-------------|
| Small | -0.44 (-4.7) | 0.02 (0.3)   | 0.01 (0.1)   | 0.15 (2.9)   | 0.20 (3.1)   |
| ME2   | -0.15 (-2.4) | 0.05 (1.0)   | 0.08 (1.4)   | 0.06 (1.3)   | -0.00 (-0.0) |
| ME3   | -0.10 (-1.8) | 0.06 (1.1)   | -0.03 (-0.5) | 0.02 (0.3)   | 0.01 (0.2)   |
| ME4   | 0.05 (0.8)   | -0.07 (-1.0) | -0.03 (-0.5) | 0.04 (0.7)   | -0.11 (-1.6) |
| Big   | 0.16 (3.6)   | -0.00 (-0.0) | -0.03 (-0.4) | -0.23 (-3.1) | -0.12 (-1.1) |

### monthly 1963-2026, FF5

|       | Low BM       | BM2          | BM3          | BM4          | High BM      |
|:------|:-------------|:-------------|:-------------|:-------------|:-------------|
| Small | -0.28 (-3.8) | 0.15 (1.9)   | 0.05 (0.8)   | 0.16 (3.0)   | 0.16 (2.8)   |
| ME2   | -0.06 (-1.1) | 0.05 (1.0)   | 0.04 (0.6)   | 0.03 (0.6)   | -0.02 (-0.4) |
| ME3   | -0.02 (-0.4) | 0.01 (0.2)   | -0.09 (-1.5) | -0.03 (-0.5) | -0.04 (-0.6) |
| ME4   | 0.10 (1.4)   | -0.14 (-2.3) | -0.10 (-1.6) | 0.01 (0.2)   | -0.12 (-1.6) |
| Big   | 0.12 (3.0)   | -0.08 (-1.5) | -0.07 (-1.0) | -0.23 (-3.2) | 0.04 (0.4)   |

## 49 industries

Per-industry alphas, t-stats, R2 and adjusted R2 for every model and sample: `alpha_by_portfolio.csv` (filter `set == 'Industry 49'`).
