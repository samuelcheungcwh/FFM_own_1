# FF5 OLS vs quantile regression (monthly)
Sample 1963-07 to 2026-09, T = 759. Value-weighted excess returns.
Quantiles τ = [0.1, 0.3, 0.5, 0.7, 0.9]. Bootstrap: moving blocks of 12, B = 999, same resampled periods for every portfolio. Quantile intercepts are not alphas.

## 1. OLS baseline and GRS test
HAC standard errors with 6 lags. GRS assumes normal residuals (see footnote in paper).
| set         |   N |   T |   GRS |   p_value |   mean_abs_alpha |   n_alpha_sig_5pct |   mean_R2 |
|:------------|----:|----:|------:|----------:|-----------------:|-------------------:|----------:|
| Size/BM 25  |  25 | 759 | 3.214 |     0     |            0.089 |                  6 |     0.916 |
| E/P 10      |  10 | 759 | 1.508 |     0.132 |            0.068 |                  1 |     0.875 |
| Industry 12 |  12 | 759 | 4.09  |     0     |            0.175 |                  5 |     0.698 |

Average OLS loadings by set:
| set         |   Mkt-RF |   SMB |   HML |    RMW |    CMA |
|:------------|---------:|------:|------:|-------:|-------:|
| Size/BM 25  |    1.015 | 0.554 | 0.218 | -0.003 | -0.003 |
| E/P 10      |    0.999 | 0.042 | 0.179 |  0.181 |  0.01  |
| Industry 12 |    0.984 | 0.048 | 0.086 |  0.173 |  0.103 |

## 2. Fit across quantiles (mean Koenker–Machado pseudo-R¹)
|   tau |   Size/BM 25 |   E/P 10 |   Industry 12 |
|------:|-------------:|---------:|--------------:|
|   0.1 |        0.739 |    0.668 |         0.496 |
|   0.3 |        0.728 |    0.658 |         0.481 |
|   0.5 |        0.718 |    0.649 |         0.472 |
|   0.7 |        0.71  |    0.638 |         0.463 |
|   0.9 |        0.701 |    0.625 |         0.451 |

## 3. Test of β(0.9) = β(0.1)
Each portfolio × factor tested separately; BH = Benjamini–Hochberg adjustment within each set.
| set         |   n_tests |   reject_5pct |   reject_bh |   expected_by_chance |   joint_5factor_rejections |   N_portfolios |
|:------------|----------:|--------------:|------------:|---------------------:|---------------------------:|---------------:|
| Size/BM 25  |       125 |             5 |           0 |                  6.2 |                          1 |             25 |
| E/P 10      |        50 |             3 |           0 |                  2.5 |                          2 |             10 |
| Industry 12 |        60 |             3 |           0 |                  3   |                          0 |             12 |

By factor:
|                           |   n_tests |   reject_5pct |   reject_bh |
|:--------------------------|----------:|--------------:|------------:|
| ('Size/BM 25', 'Mkt-RF')  |        25 |             0 |           0 |
| ('Size/BM 25', 'SMB')     |        25 |             3 |           0 |
| ('Size/BM 25', 'HML')     |        25 |             1 |           0 |
| ('Size/BM 25', 'RMW')     |        25 |             0 |           0 |
| ('Size/BM 25', 'CMA')     |        25 |             1 |           0 |
| ('E/P 10', 'Mkt-RF')      |        10 |             1 |           0 |
| ('E/P 10', 'SMB')         |        10 |             1 |           0 |
| ('E/P 10', 'HML')         |        10 |             0 |           0 |
| ('E/P 10', 'RMW')         |        10 |             0 |           0 |
| ('E/P 10', 'CMA')         |        10 |             1 |           0 |
| ('Industry 12', 'Mkt-RF') |        12 |             1 |           0 |
| ('Industry 12', 'SMB')    |        12 |             1 |           0 |
| ('Industry 12', 'HML')    |        12 |             1 |           0 |
| ('Industry 12', 'RMW')    |        12 |             0 |           0 |
| ('Industry 12', 'CMA')    |        12 |             0 |           0 |

## 4. Do sets differ in quantile heterogeneity? (noise-corrected)
`rms_true_spread` = √mean(spread² − bootstrap variance), the typical true spread after removing estimation noise. H_diff = A − B in mean squared true spread; two-sided p.
| set_A      | set_B       | factor      |   rms_true_spread_A |   rms_true_spread_B |   mean_abs_spread_A |   mean_abs_spread_B |   H_diff |   boot_se |      z |   p_two_sided |
|:-----------|:------------|:------------|--------------------:|--------------------:|--------------------:|--------------------:|---------:|----------:|-------:|--------------:|
| Size/BM 25 | E/P 10      | All factors |               0     |               0.029 |               0.058 |               0.066 |   -0.001 |     0.004 | -0.217 |         0.828 |
| Size/BM 25 | Industry 12 | All factors |               0     |               0.053 |               0.058 |               0.108 |   -0.003 |     0.011 | -0.275 |         0.783 |
| E/P 10     | Industry 12 | All factors |               0.029 |               0.053 |               0.066 |               0.108 |   -0.002 |     0.011 | -0.182 |         0.856 |

By factor:
| set_A      | set_B       | factor   |   rms_true_spread_A |   rms_true_spread_B |   mean_abs_spread_A |   mean_abs_spread_B |   H_diff |   boot_se |      z |   p_two_sided |
|:-----------|:------------|:---------|--------------------:|--------------------:|--------------------:|--------------------:|---------:|----------:|-------:|--------------:|
| Size/BM 25 | E/P 10      | Mkt-RF   |               0     |               0     |               0.023 |               0.036 |   -0     |     0.002 | -0.274 |         0.784 |
| Size/BM 25 | E/P 10      | SMB      |               0.054 |               0.036 |               0.063 |               0.055 |    0.002 |     0.004 |  0.379 |         0.705 |
| Size/BM 25 | E/P 10      | HML      |               0     |               0     |               0.052 |               0.064 |   -0.001 |     0.005 | -0.137 |         0.891 |
| Size/BM 25 | E/P 10      | RMW      |               0     |               0     |               0.066 |               0.071 |   -0.001 |     0.007 | -0.175 |         0.861 |
| Size/BM 25 | E/P 10      | CMA      |               0.027 |               0.068 |               0.086 |               0.106 |   -0.004 |     0.016 | -0.246 |         0.805 |
| Size/BM 25 | Industry 12 | Mkt-RF   |               0     |               0.077 |               0.023 |               0.076 |   -0.007 |     0.007 | -0.881 |         0.378 |
| Size/BM 25 | Industry 12 | SMB      |               0.054 |               0.063 |               0.063 |               0.081 |   -0.001 |     0.009 | -0.116 |         0.907 |
| Size/BM 25 | Industry 12 | HML      |               0     |               0     |               0.052 |               0.096 |    0.002 |     0.015 |  0.105 |         0.916 |
| Size/BM 25 | Industry 12 | RMW      |               0     |               0     |               0.066 |               0.101 |    0.002 |     0.018 |  0.129 |         0.898 |
| Size/BM 25 | Industry 12 | CMA      |               0.027 |               0.107 |               0.086 |               0.183 |   -0.011 |     0.041 | -0.261 |         0.794 |
| E/P 10     | Industry 12 | Mkt-RF   |               0     |               0.077 |               0.036 |               0.076 |   -0.006 |     0.007 | -0.822 |         0.411 |
| E/P 10     | Industry 12 | SMB      |               0.036 |               0.063 |               0.055 |               0.081 |   -0.003 |     0.009 | -0.302 |         0.763 |
| E/P 10     | Industry 12 | HML      |               0     |               0     |               0.064 |               0.096 |    0.002 |     0.016 |  0.143 |         0.886 |
| E/P 10     | Industry 12 | RMW      |               0     |               0     |               0.071 |               0.101 |    0.003 |     0.017 |  0.201 |         0.841 |
| E/P 10     | Industry 12 | CMA      |               0.068 |               0.107 |               0.106 |               0.183 |   -0.007 |     0.042 | -0.164 |         0.87  |

## 5. Individual spreads significant after BH correction
None.

## Figures
- `figures/avg_loading_by_tau.png`: average β(τ) per set vs average OLS beta
- `figures/spread_ci_all_portfolios.png`: every spread with its bootstrap 95% CI
- `figures/pseudo_r1_by_tau.png`: fit across quantiles
- `figures/<set>_<factor>.png`: per-portfolio β(τ) with 95% bands, OLS line and test p-value
