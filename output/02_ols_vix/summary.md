# Step 2: OLS with D x SMB, 49 industries
Daily, 1990-01-03 to 2026-09-30, T = 9250; D = 1 on 1597 days (17.3%).
Model: r = a + b'FF5 + d D + g (D x SMB) + e. Columns: calm = loading when D = 0; gamma = change; high = calm + gamma; q = BH-adjusted p-value; partial_R2_pct and R2_increase_pp are in percent and percentage points. p_all_zero / p_all_equal are wild cluster bootstrap p-values.

![forest](fig_forest_SMB.png)

### 49 industries: joint tests
| interaction   |   wald_all_zero |   p_all_zero |   wald_all_equal |   p_all_equal |   n_|t|>1.96 |   n_q<0.10 |
|:--------------|----------------:|-------------:|-----------------:|--------------:|-------------:|-----------:|
| SMB           |         215.177 |        0.001 |          214.720 |         0.001 |           15 |         13 |

### 49 industries: fit
| interaction   |   mean_R2_FF5 |   mean_R2_FF5_D |   mean_R2_with |   mean_R2_increase_pp |   max_R2_increase_pp |   mean_partial_R2_pct |   max_partial_R2_pct |
|:--------------|--------------:|----------------:|---------------:|----------------------:|---------------------:|----------------------:|---------------------:|
| SMB           |        0.5818 |          0.5819 |         0.5824 |                0.0515 |               0.4070 |                0.1324 |               0.8798 |

### 49 industries, D x SMB: portfolios with q < 0.10, ranked by change
| portfolio              |   calm |   gamma |      t |     q |   high |   high_q |   partial_R2_pct |   R2_increase_pp |
|:-----------------------|-------:|--------:|-------:|------:|-------:|---------:|-----------------:|-----------------:|
| Entertainment          |  0.106 |   0.401 |  3.754 | 0.003 |  0.507 |    0.000 |            0.880 |            0.407 |
| Textiles               |  0.807 |   0.376 |  4.067 | 0.002 |  1.183 |    0.000 |            0.799 |            0.354 |
| Real Estate            |  0.757 |   0.263 |  3.692 | 0.003 |  1.020 |    0.000 |            0.638 |            0.213 |
| Fabricated Products    |  0.990 |   0.220 |  2.588 | 0.052 |  1.210 |    0.000 |            0.199 |            0.095 |
| Construction           |  0.593 |   0.214 |  3.661 | 0.003 |  0.808 |    0.000 |            0.307 |            0.112 |
| Autos & Trucks         |  0.205 |   0.195 |  2.251 | 0.092 |  0.400 |    0.000 |            0.165 |            0.078 |
| Apparel                |  0.430 |   0.188 |  2.963 | 0.021 |  0.618 |    0.000 |            0.323 |            0.124 |
| Rubber & Plastics      |  0.385 |   0.180 |  3.647 | 0.003 |  0.566 |    0.000 |            0.430 |            0.157 |
| Construction Materials |  0.530 |   0.138 |  2.267 | 0.092 |  0.668 |    0.000 |            0.311 |            0.073 |
| Printing & Publishing  |  0.383 |   0.133 |  2.821 | 0.029 |  0.515 |    0.000 |            0.203 |            0.074 |
| Transportation         |  0.340 |   0.099 |  2.441 | 0.072 |  0.439 |    0.000 |            0.153 |            0.044 |
| Trading                |  0.172 |  -0.180 | -3.275 | 0.009 | -0.008 |    0.870 |            0.444 |            0.088 |
| Coal                   |  0.914 |  -0.288 | -2.337 | 0.087 |  0.625 |    0.000 |            0.114 |            0.081 |
