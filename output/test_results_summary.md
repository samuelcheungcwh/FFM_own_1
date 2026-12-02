# Bootstrap tests: quantile heterogeneity in FF5 loadings
Moving-block bootstrap, B = 999, block = 12 months, same months for all portfolios.
Spread = β(0.90) − β(0.10). BH = Benjamini–Hochberg adjustment within each portfolio set.

## 1. Rejections at 5% (out of N portfolios)
`rej_spread`: H0 β(0.90) = β(0.10). `rej_all_taus`: H0 β(τ) equal at all 7 quantiles.
|                           |   rej_spread |   rej_spread_bh |   rej_all_taus |   rej_all_taus_bh |   N |
|:--------------------------|-------------:|----------------:|---------------:|------------------:|----:|
| ('Industry 12', 'Mkt-RF') |            1 |               0 |              1 |                 0 |  12 |
| ('Industry 12', 'SMB')    |            1 |               0 |              1 |                 0 |  12 |
| ('Industry 12', 'HML')    |            1 |               0 |              0 |                 0 |  12 |
| ('Industry 12', 'RMW')    |            0 |               0 |              0 |                 0 |  12 |
| ('Industry 12', 'CMA')    |            0 |               0 |              1 |                 0 |  12 |
| ('Size/BM 25', 'Mkt-RF')  |            0 |               0 |              0 |                 0 |  25 |
| ('Size/BM 25', 'SMB')     |            3 |               0 |              1 |                 0 |  25 |
| ('Size/BM 25', 'HML')     |            1 |               0 |              1 |                 0 |  25 |
| ('Size/BM 25', 'RMW')     |            0 |               0 |              0 |                 0 |  25 |
| ('Size/BM 25', 'CMA')     |            1 |               0 |              1 |                 1 |  25 |

## 2. Joint test over all 5 factors (H0: no spread for any factor)
| set         | result                 |
|:------------|:-----------------------|
| Industry 12 | 0 of 12 rejected at 5% |
| Size/BM 25  | 1 of 25 rejected at 5% |

## 3. Is heterogeneity larger for industries? (noise-corrected)
`rms_true_spread` = √mean(spread² − bootstrap variance): typical size of the true spread after removing estimation noise. H_diff = industry − size/BM in mean squared true spread; one-sided p for H1: industries > size/BM.
| factor      |   rms_true_spread_industry |   rms_true_spread_sizeBM |   mean_abs_spread_industry |   mean_abs_spread_sizeBM |   H_diff |   boot_se |      z |   p_one_sided |
|:------------|---------------------------:|-------------------------:|---------------------------:|-------------------------:|---------:|----------:|-------:|--------------:|
| Mkt-RF      |                      0.077 |                    0     |                      0.076 |                    0.023 |    0.007 |     0.007 |  0.881 |         0.189 |
| SMB         |                      0.063 |                    0.054 |                      0.081 |                    0.063 |    0.001 |     0.009 |  0.116 |         0.454 |
| HML         |                      0     |                    0     |                      0.096 |                    0.052 |   -0.002 |     0.015 | -0.105 |         0.542 |
| RMW         |                      0     |                    0     |                      0.101 |                    0.066 |   -0.002 |     0.018 | -0.129 |         0.551 |
| CMA         |                      0.107 |                    0.027 |                      0.183 |                    0.086 |    0.011 |     0.041 |  0.261 |         0.397 |
| All factors |                      0.053 |                    0     |                      0.108 |                    0.058 |    0.003 |     0.011 |  0.275 |         0.392 |

## 4. Individual spreads significant after BH correction
None.
