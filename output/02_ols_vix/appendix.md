# Appendix to Step 2

## Definitions and method

- Model for interaction X: `r = a + b'FF5 + d D + g D X + e`, D = 1[VIX(t-1) > 25] (previous trading day's close, no look-ahead). FF5 uses HMLO.
- Estimation: OLS portfolio by portfolio. All portfolios share the regressors, so the joint covariance of the 49 (or 25) gammas is built from the HAC covariance of the score `z~_t e_it` (z~ = interaction residualised on the other regressors); individual t-stats equal statsmodels' HAC (checked). Bartlett kernel, 21 lags (about one month) in step 2 (step 1 alphas use 10).
- Wald (all g = 0): chi2(N). Wald (all g equal): chi2(N-1), tests a common response. Bootstrap: wild cluster bootstrap, Rademacher weights drawn per calendar month and applied to all portfolios, on the restricted model (g = 0, or g_i = mean g), 999 draws, p = (1 + #{W* >= W}) / 1000.
- BH q-value: Benjamini-Hochberg adjusted p within one set x interaction. Partial R2 = 1 - SSE(FF5 + D + interaction) / SSE(FF5 + D).
- Terciles: sorted on calm-day loading estimated on one half of the years (even/odd), gamma estimated on the other half, averaged both ways.

## Verification tables

### Regime description (daily, % per day)

| series   |   mean_calm |   mean_high |   t_diff_mean |   sd_calm |   sd_high |   sd_ratio |
|:---------|------------:|------------:|--------------:|----------:|----------:|-----------:|
| Mkt-RF   |      0.0266 |      0.0863 |        1.1509 |    0.8333 |    2.037  |     2.4444 |
| SMB      |      0.0088 |     -0.03   |       -1.7522 |    0.5459 |    0.8496 |     1.5561 |
| HMLO     |      0.0005 |     -0.0254 |       -1.0352 |    0.4679 |    0.9745 |     2.0829 |
| RMW      |      0.0139 |      0.019  |        0.2718 |    0.4465 |    0.7127 |     1.5961 |
| CMA      |      0.0119 |     -0.0109 |       -1.4028 |    0.3881 |    0.6238 |     1.6073 |

Other regime facts: lag1_autocorr_D = 0.873; VIX_mean = 19.432; VIX_sd = 7.724; days_VIX_gt20 = 0.370; days_VIX_gt30 = 0.079; corr(D, D*SMB) = -0.032; corr(D, D*RMW) = 0.024; corr(D, D*CMA) = -0.016.

### Specifications compared (joint Wald over all portfolios of the coefficient named)

M1: FF5 + D x X. M2: FF5 + D + D x X (primary). M3: FF5 + z x X with z = standardised lagged VIX. M3w: z winsorised at 1/99%. M4: FF5 + z + z x X. M5: tests z x X after D x X. M6: tests the D main effect in M2 (chi2(N)).

| set         | interaction   | spec                                            |     wald |   df |   wald_p |   share_sig5 |   mean_abs_t |   mean_gamma |   mean_dAdjR2_vs_FF5 |
|:------------|:--------------|:------------------------------------------------|---------:|-----:|---------:|-------------:|-------------:|-------------:|---------------------:|
| Size/BM 25  | SMB           | M1: D x X                                       |  48.1347 |   25 |   0.0036 |       0.08   |       0.9206 |      -0.0053 |               0      |
| Size/BM 25  | SMB           | M2: D + D x X                                   |  47.9704 |   25 |   0.0038 |       0.08   |       0.9204 |      -0.0052 |               0      |
| Size/BM 25  | SMB           | M3: z x X                                       | 263.371  |   25 |   0      |       0.24   |       1.3421 |      -0.003  |               0.0001 |
| Size/BM 25  | SMB           | M4: z + z x X                                   | 263.376  |   25 |   0      |       0.24   |       1.3319 |      -0.0029 |               0.0001 |
| Size/BM 25  | SMB           | M3w: z(winsorised 1/99) x X                     | 147.858  |   25 |   0      |       0.2    |       1.2621 |      -0.0052 |               0.0001 |
| Size/BM 25  | SMB           | M5: D x X, plus z x X (tests z x X given D x X) | 235.888  |   25 |   0      |       0.16   |       1.2881 |      -0.0041 |               0.0001 |
| Size/BM 25  | SMB           | M6: D x X plus D (tests D main effect in M2)    |  39.2448 |   25 |   0.0348 |       0.28   |       1.1251 |       0.0067 |               0      |
| Size/BM 25  | RMW           | M1: D x X                                       |  79.5362 |   25 |   0      |       0.32   |       1.4809 |       0.0096 |               0.0001 |
| Size/BM 25  | RMW           | M2: D + D x X                                   |  80.2358 |   25 |   0      |       0.36   |       1.486  |       0.0092 |               0.0001 |
| Size/BM 25  | RMW           | M3: z x X                                       |  90.3852 |   25 |   0      |       0.28   |       1.5926 |       0.0039 |               0.0001 |
| Size/BM 25  | RMW           | M4: z + z x X                                   |  93.9118 |   25 |   0      |       0.28   |       1.5953 |       0.0037 |               0.0002 |
| Size/BM 25  | RMW           | M3w: z(winsorised 1/99) x X                     |  87.8441 |   25 |   0      |       0.48   |       1.7358 |       0.0075 |               0.0001 |
| Size/BM 25  | RMW           | M5: D x X, plus z x X (tests z x X given D x X) |  67.7957 |   25 |   0      |       0.16   |       1.1715 |       0.0021 |               0.0002 |
| Size/BM 25  | RMW           | M6: D x X plus D (tests D main effect in M2)    |  39.5334 |   25 |   0.0326 |       0.24   |       1.1443 |       0.0066 |               0.0001 |
| Size/BM 25  | CMA           | M1: D x X                                       |  88.3899 |   25 |   0      |       0.36   |       1.5291 |       0.0013 |               0.0001 |
| Size/BM 25  | CMA           | M2: D + D x X                                   |  88.4912 |   25 |   0      |       0.36   |       1.5292 |       0.0013 |               0.0001 |
| Size/BM 25  | CMA           | M3: z x X                                       | 186.07   |   25 |   0      |       0.32   |       1.5303 |      -0.0068 |               0.0001 |
| Size/BM 25  | CMA           | M4: z + z x X                                   | 188.071  |   25 |   0      |       0.36   |       1.5365 |      -0.0067 |               0.0001 |
| Size/BM 25  | CMA           | M3w: z(winsorised 1/99) x X                     | 176.079  |   25 |   0      |       0.32   |       1.7596 |      -0.004  |               0.0001 |
| Size/BM 25  | CMA           | M5: D x X, plus z x X (tests z x X given D x X) | 135.662  |   25 |   0      |       0.16   |       1.1039 |      -0.0149 |               0.0002 |
| Size/BM 25  | CMA           | M6: D x X plus D (tests D main effect in M2)    |  39.0091 |   25 |   0.0368 |       0.28   |       1.1315 |       0.0068 |               0.0001 |
| Industry 49 | SMB           | M1: D x X                                       | 200.086  |   49 |   0      |       0.3061 |       1.5506 |       0.0369 |               0.0005 |
| Industry 49 | SMB           | M2: D + D x X                                   | 200.054  |   49 |   0      |       0.3061 |       1.5478 |       0.037  |               0.0005 |
| Industry 49 | SMB           | M3: z x X                                       | 843.804  |   49 |   0      |       0.2449 |       1.4588 |       0.0067 |               0.0007 |
| Industry 49 | SMB           | M4: z + z x X                                   | 835.412  |   49 |   0      |       0.2449 |       1.4441 |       0.0067 |               0.0007 |
| Industry 49 | SMB           | M3w: z(winsorised 1/99) x X                     | 458.073  |   49 |   0      |       0.3061 |       1.5939 |       0.0081 |               0.0006 |
| Industry 49 | SMB           | M5: D x X, plus z x X (tests z x X given D x X) | 398.14   |   49 |   0      |       0.1224 |       0.9478 |      -0.0011 |               0.0008 |
| Industry 49 | SMB           | M6: D x X plus D (tests D main effect in M2)    |  46.6305 |   49 |   0.5697 |       0      |       0.7237 |       0.0038 |               0.0005 |
| Industry 49 | RMW           | M1: D x X                                       | 181.589  |   49 |   0      |       0.2653 |       1.5378 |       0.0014 |               0.0005 |
| Industry 49 | RMW           | M2: D + D x X                                   | 181.521  |   49 |   0      |       0.2653 |       1.5404 |       0.0013 |               0.0006 |
| Industry 49 | RMW           | M3: z x X                                       | 446.743  |   49 |   0      |       0.3265 |       1.712  |      -0.0018 |               0.0007 |
| Industry 49 | RMW           | M4: z + z x X                                   | 445.013  |   49 |   0      |       0.3265 |       1.7174 |      -0.0018 |               0.0007 |
| Industry 49 | RMW           | M3w: z(winsorised 1/99) x X                     | 305.323  |   49 |   0      |       0.3674 |       1.7917 |       0.0061 |               0.0006 |
| Industry 49 | RMW           | M5: D x X, plus z x X (tests z x X given D x X) | 291.897  |   49 |   0      |       0.2041 |       1.2193 |      -0.0045 |               0.0009 |
| Industry 49 | RMW           | M6: D x X plus D (tests D main effect in M2)    |  47.805  |   49 |   0.5216 |       0      |       0.7202 |       0.0032 |               0.0006 |
| Industry 49 | CMA           | M1: D x X                                       | 171.996  |   49 |   0      |       0.2449 |       1.3744 |      -0.0397 |               0.0004 |
| Industry 49 | CMA           | M2: D + D x X                                   | 171.808  |   49 |   0      |       0.2449 |       1.3742 |      -0.0396 |               0.0004 |
| Industry 49 | CMA           | M3: z x X                                       | 518.485  |   49 |   0      |       0.2857 |       1.5033 |      -0.0331 |               0.0007 |
| Industry 49 | CMA           | M4: z + z x X                                   | 517.677  |   49 |   0      |       0.2857 |       1.5034 |      -0.0332 |               0.0007 |
| Industry 49 | CMA           | M3w: z(winsorised 1/99) x X                     | 381.879  |   49 |   0      |       0.3469 |       1.5485 |      -0.0319 |               0.0006 |
| Industry 49 | CMA           | M5: D x X, plus z x X (tests z x X given D x X) | 374.481  |   49 |   0      |       0.1837 |       1.2532 |      -0.044  |               0.0009 |
| Industry 49 | CMA           | M6: D x X plus D (tests D main effect in M2)    |  46.6131 |   49 |   0.5704 |       0      |       0.7276 |       0.0031 |               0.0004 |

Correlation across portfolios of the t-stats between specifications:

| set         | interaction   |   corr_t(M1,M2) |   corr_t(M2,M4) |   corr_t(M1,M3) |   corr_t(M1,M3w) |
|:------------|:--------------|----------------:|----------------:|----------------:|-----------------:|
| Size/BM 25  | SMB           |               1 |           0.77  |           0.766 |            0.879 |
| Size/BM 25  | RMW           |               1 |           0.853 |           0.852 |            0.907 |
| Size/BM 25  | CMA           |               1 |           0.903 |           0.905 |            0.964 |
| Industry 49 | SMB           |               1 |           0.88  |           0.884 |            0.954 |
| Industry 49 | RMW           |               1 |           0.876 |           0.876 |            0.919 |
| Industry 49 | CMA           |               1 |           0.842 |           0.843 |            0.926 |

### Standard-error methods (D + D x X, 49 industries)

| interaction   | se_method        |   share_sig5 |   mean_abs_t |    wald |   wald_p |
|:--------------|:-----------------|-------------:|-------------:|--------:|---------:|
| SMB           | White (0 lags)   |        0.347 |        1.708 | 192.241 |        0 |
| SMB           | HAC 5            |        0.326 |        1.605 | 192.782 |        0 |
| SMB           | HAC 10 (used)    |        0.306 |        1.548 | 200.054 |        0 |
| SMB           | HAC 21           |        0.306 |        1.487 | 215.177 |        0 |
| SMB           | HAC 63           |        0.286 |        1.411 | 252.71  |        0 |
| SMB           | cluster by month |        0.286 |        1.472 | 267.915 |        0 |
| RMW           | White (0 lags)   |        0.347 |        1.796 | 234.13  |        0 |
| RMW           | HAC 5            |        0.286 |        1.634 | 195.111 |        0 |
| RMW           | HAC 10 (used)    |        0.265 |        1.54  | 181.521 |        0 |
| RMW           | HAC 21           |        0.184 |        1.422 | 188.128 |        0 |
| RMW           | HAC 63           |        0.163 |        1.277 | 276.796 |        0 |
| RMW           | cluster by month |        0.204 |        1.43  | 259.221 |        0 |
| CMA           | White (0 lags)   |        0.306 |        1.607 | 189.188 |        0 |
| CMA           | HAC 5            |        0.286 |        1.458 | 173.87  |        0 |
| CMA           | HAC 10 (used)    |        0.245 |        1.374 | 171.808 |        0 |
| CMA           | HAC 21           |        0.224 |        1.282 | 177.792 |        0 |
| CMA           | HAC 63           |        0.204 |        1.174 | 213.004 |        0 |
| CMA           | cluster by month |        0.245 |        1.297 | 184.973 |        0 |

### Daily data checks

Residual diagnostics of FF5 (49 industries):

| statistic                     |   value |
|:------------------------------|--------:|
| mean_resid_AC1                |  0.0118 |
| share_AC1_sig5                |  0.4898 |
| share_LjungBox10_reject5      |  0.8163 |
| mean_resid_sd_ratio_high_calm |  1.5074 |
| mean_resid_AC1_25             |  0.0081 |

Daily vs monthly FF5 loadings (calm and stressed days pooled):

| set         | factor   |   corr_daily_monthly |   mean_daily |   mean_monthly |   slope_monthly_on_daily |
|:------------|:---------|---------------------:|-------------:|---------------:|-------------------------:|
| Industry 49 | Mkt-RF   |                0.926 |        0.992 |          1.043 |                    1.056 |
| Industry 49 | SMB      |                0.959 |        0.265 |          0.265 |                    0.911 |
| Industry 49 | HMLO     |                0.936 |        0.118 |          0.142 |                    0.985 |
| Industry 49 | RMW      |                0.876 |        0.193 |          0.294 |                    1.133 |
| Industry 49 | CMA      |                0.942 |        0.219 |          0.236 |                    0.929 |
| Size/BM 25  | Mkt-RF   |                0.887 |        1.015 |          1.031 |                    1.092 |
| Size/BM 25  | SMB      |                0.985 |        0.607 |          0.589 |                    1.018 |
| Size/BM 25  | HMLO     |                0.99  |        0.217 |          0.244 |                    1.012 |
| Size/BM 25  | RMW      |                0.947 |       -0.027 |          0.06  |                    1.242 |
| Size/BM 25  | CMA      |                0.984 |        0.21  |          0.225 |                    1.148 |

Dimson check on Mkt-RF (two lags): mean_Mkt_beta_plain = 0.9919, mean_sum_Mkt_beta_dimson_2lags = 1.0161, mean_lag1_beta = 0.0235, mean_lag2_beta = -0.0017.

Monthly cross-check of the interaction:

| set         | interaction   |   months |   high_months |   corr_gamma_daily_monthly |   corr_t_daily_monthly |   sign_agree |   monthly_share_sig5 |   daily_share_sig5 |   monthly_mean_gamma |   daily_mean_gamma |
|:------------|:--------------|---------:|--------------:|---------------------------:|-----------------------:|-------------:|---------------------:|-------------------:|---------------------:|-------------------:|
| Industry 49 | SMB           |      441 |            80 |                      0.648 |                  0.526 |        0.694 |                0.082 |              0.306 |                0.127 |              0.037 |
| Industry 49 | RMW           |      441 |            80 |                      0.459 |                  0.386 |        0.551 |                0.163 |              0.265 |               -0.074 |              0.001 |
| Industry 49 | CMA           |      441 |            80 |                     -0.293 |                 -0.084 |        0.51  |                0.02  |              0.245 |               -0.077 |             -0.04  |
| Size/BM 25  | SMB           |      441 |            80 |                     -0.022 |                  0.11  |        0.48  |                0     |              0.08  |                0.042 |             -0.005 |
| Size/BM 25  | RMW           |      441 |            80 |                      0.289 |                  0.149 |        0.44  |                0.12  |              0.36  |               -0.075 |              0.009 |
| Size/BM 25  | CMA           |      441 |            80 |                      0.089 |                  0.298 |        0.48  |                0     |              0.36  |               -0.049 |              0.001 |

## Industry names (Fama-French 49)

Agric = Agriculture, Food = Food Products, Soda = Candy & Soda, Beer = Beer & Liquor, Smoke = Tobacco, Toys = Recreation, Fun = Entertainment, Books = Printing & Publishing, Hshld = Consumer Goods, Clths = Apparel, Hlth = Healthcare, MedEq = Medical Equipment, Drugs = Pharmaceuticals, Chems = Chemicals, Rubbr = Rubber & Plastics, Txtls = Textiles, BldMt = Construction Materials, Cnstr = Construction, Steel = Steel Works, FabPr = Fabricated Products, Mach = Machinery, ElcEq = Electrical Equipment, Autos = Autos & Trucks, Aero = Aircraft, Ships = Shipbuilding & Rail Equip., Guns = Defense, Gold = Precious Metals, Mines = Metal Mining, Coal = Coal, Oil = Petroleum & Gas, Util = Utilities, Telcm = Communication, PerSv = Personal Services, BusSv = Business Services, Hardw = Computers, Softw = Software, Chips = Electronic Equipment, LabEq = Measuring & Control Equip., Paper = Business Supplies, Boxes = Shipping Containers, Trans = Transportation, Whlsl = Wholesale, Rtail = Retail, Meals = Restaurants & Hotels, Banks = Banking, Insur = Insurance, RlEst = Real Estate, Fin = Trading, Other = Other

## 5x5 grids: gamma (t) from FF5 + D + D x X, 25 size x B/M

Rows: size small to big; columns: B/M low to high.

### VIX x SMB

|       | Low BM        | BM2           | BM3           | BM4           | High BM       |
|:------|:--------------|:--------------|:--------------|:--------------|:--------------|
| Small | -0.004 (-0.1) | 0.012 (0.3)   | -0.003 (-0.1) | 0.057 (1.8)   | -0.021 (-0.7) |
| ME2   | -0.027 (-1.2) | -0.019 (-0.9) | 0.001 (0.1)   | -0.004 (-0.2) | 0.029 (1.2)   |
| ME3   | -0.016 (-0.7) | 0.018 (0.9)   | -0.046 (-1.6) | 0.014 (0.4)   | -0.007 (-0.2) |
| ME4   | -0.019 (-0.8) | 0.015 (0.6)   | -0.024 (-0.7) | 0.021 (0.6)   | -0.067 (-1.3) |
| Big   | 0.023 (1.8)   | -0.023 (-1.3) | -0.026 (-0.9) | -0.063 (-2.1) | 0.048 (1.1)   |

### VIX x RMW

|       | Low BM        | BM2           | BM3           | BM4           | High BM       |
|:------|:--------------|:--------------|:--------------|:--------------|:--------------|
| Small | 0.005 (0.1)   | 0.034 (0.6)   | 0.135 (2.7)   | 0.077 (2.4)   | 0.073 (2.3)   |
| ME2   | -0.066 (-1.7) | 0.038 (1.0)   | 0.038 (0.9)   | 0.044 (1.6)   | 0.003 (0.1)   |
| ME3   | -0.088 (-3.0) | -0.029 (-1.1) | -0.006 (-0.2) | 0.063 (1.6)   | -0.042 (-0.8) |
| ME4   | -0.161 (-3.7) | 0.003 (0.1)   | 0.061 (1.4)   | 0.068 (1.7)   | -0.096 (-1.8) |
| Big   | 0.030 (1.7)   | 0.072 (1.9)   | 0.011 (0.3)   | -0.053 (-1.0) | 0.015 (0.2)   |

### VIX x CMA

|       | Low BM        | BM2           | BM3           | BM4           | High BM       |
|:------|:--------------|:--------------|:--------------|:--------------|:--------------|
| Small | 0.002 (0.0)   | 0.081 (1.4)   | 0.100 (2.0)   | 0.045 (1.3)   | 0.030 (0.6)   |
| ME2   | -0.080 (-1.5) | 0.043 (1.2)   | 0.061 (2.3)   | 0.026 (0.8)   | -0.038 (-1.2) |
| ME3   | -0.152 (-4.0) | -0.086 (-2.5) | -0.016 (-0.5) | -0.017 (-0.5) | -0.051 (-1.3) |
| ME4   | -0.090 (-2.1) | -0.001 (-0.0) | 0.001 (0.0)   | 0.071 (1.2)   | -0.039 (-0.9) |
| Big   | 0.065 (3.4)   | 0.086 (1.9)   | -0.093 (-2.1) | -0.034 (-0.4) | 0.118 (1.9)   |
