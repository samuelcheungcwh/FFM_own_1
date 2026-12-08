# Step 1: FF5 baseline

Alphas in % per month (daily alphas x average trading days per month). Definitions: `appendix.md`.

## Data

| Item | Description |
|---|---|
| Portfolio returns | 25 size x B/M and 49 industry portfolios, value-weighted, Kenneth French Data Library |
| Factors and risk-free rate | Fama-French five factors, same source |
| Samples | Daily and monthly 1990-01 to 2026-09; monthly 1963-07 to 2026-09 |
| Dependent variable | Portfolio return minus the risk-free rate, in % |

## Model

$$
r_{it} = \alpha_i + \beta_{i1}\mathrm{MktRF}_t + \beta_{i2}\mathrm{SMB}_t + \beta_{i3}\mathrm{HMLO}_t
+ \beta_{i4}\mathrm{RMW}_t + \beta_{i5}\mathrm{CMA}_t + \varepsilon_{it}
$$

GRS tests all alphas jointly:

$$H_0: \alpha_1 = \cdots = \alpha_N = 0$$

## Table 1. 1990-2026

| set         | frequency   |   N |    T |   T_GRS |   GRS |   GRS_p |   mean_abs_alpha |   alpha_over_excess |   share_sig5 |   mean_R2 |   mean_adj_R2 |
|:------------|:------------|----:|-----:|--------:|------:|--------:|-----------------:|--------------------:|-------------:|----------:|--------------:|
| Size/BM 25  | daily       |  25 | 9250 |    9250 | 3.501 |   0.000 |            0.109 |               0.130 |        0.240 |     0.918 |         0.918 |
| Size/BM 25  | monthly     |  25 |  441 |     441 | 3.353 |   0.000 |            0.116 |               0.141 |        0.240 |     0.906 |         0.905 |
| Industry 49 | daily       |  49 | 9250 |    9250 | 1.787 |   0.001 |            0.245 |               0.312 |        0.224 |     0.582 |         0.582 |
| Industry 49 | monthly     |  49 |  441 |     441 | 1.929 |   0.000 |            0.264 |               0.347 |        0.286 |     0.561 |         0.556 |

## Table 2. 1963-2026 (monthly only)

| set         | frequency   |   N |   T |   T_GRS |   GRS |   GRS_p |   mean_abs_alpha |   alpha_over_excess |   share_sig5 |   mean_R2 |   mean_adj_R2 |
|:------------|:------------|----:|----:|--------:|------:|--------:|-----------------:|--------------------:|-------------:|----------:|--------------:|
| Size/BM 25  | monthly     |  25 | 759 |     759 | 3.214 |   0.000 |            0.089 |               0.117 |        0.240 |     0.916 |         0.915 |
| Industry 49 | monthly     |  49 | 759 |     687 | 2.295 |   0.000 |            0.228 |               0.346 |        0.347 |     0.596 |         0.594 |

## Table 3. Daily vs monthly correlations, 1990-2026

| set         |   return_corr_mean |   return_corr_min |   alpha_corr |
|:------------|-------------------:|------------------:|-------------:|
| Size/BM 25  |             1.0000 |            0.9998 |       0.9466 |
| Industry 49 |             0.9999 |            0.9978 |       0.9557 |

## Table 4. Alphas of the 25 size x B/M portfolios, monthly 1990-2026: alpha (HAC t)

|       | Low BM       | BM2          | BM3          | BM4          | High BM      |
|:------|:-------------|:-------------|:-------------|:-------------|:-------------|
| Small | -0.30 (-3.1) | 0.24 (2.0)   | 0.11 (1.3)   | 0.26 (3.5)   | 0.27 (3.1)   |
| ME2   | 0.00 (0.0)   | 0.12 (1.7)   | 0.03 (0.3)   | 0.00 (0.1)   | -0.07 (-1.1) |
| ME3   | -0.01 (-0.2) | 0.02 (0.2)   | -0.13 (-1.8) | -0.10 (-1.5) | -0.06 (-0.7) |
| ME4   | 0.14 (1.5)   | -0.05 (-0.6) | -0.14 (-1.5) | -0.06 (-0.7) | -0.19 (-1.9) |
| Big   | 0.13 (2.4)   | -0.01 (-0.1) | 0.00 (0.0)   | -0.31 (-2.9) | 0.14 (0.9)   |

## Figure 1. Industry alphas

![10 lowest and 10 highest industry alphas](fig_industry_alpha.png)
