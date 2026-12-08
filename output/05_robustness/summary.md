# Step 5: robustness (49 industries, daily 1990-01 to 2026-09)

$D_t = 1[\mathrm{VIX}_{t-1} > c]$; $\gamma$ is the coefficient on $D \times \mathrm{SMB}$. Baseline: $c$ = 80th percentile.
Cells are joint p-values over all 49 industries; brackets give the number of industries with q < 0.10.

## A. VIX cut-offs

### Table A1. Regimes

| | 80th pct (baseline) | VIX > 25 | VIX > 30 | Mean + 1 SD |
|:---|---:|---:|---:|---:|
| Cut-off | 24.17 | 25.00 | 30.00 | 27.16 |
| High-VIX days | 1,847 | 1,597 | 734 | 1,167 |
| Share of days | 20.0% | 17.3% | 7.9% | 12.6% |

### Table A2. Is gamma zero?

| Estimator | 80th pct (baseline) | VIX > 25 | VIX > 30 | Mean + 1 SD |
|:---|---:|---:|---:|---:|
| OLS | 0.001 (11) | 0.001 (13) | 0.003 (12) | 0.001 (11) |
| QR 0.05 | 0.012 (2) | 0.002 (4) | 0.054 (2) | 0.018 (2) |
| QR 0.25 | 0.002 (12) | 0.002 (10) | 0.004 (7) | 0.002 (9) |
| QR 0.50 | 0.002 (12) | 0.002 (14) | 0.002 (6) | 0.002 (9) |
| QR 0.75 | 0.004 (5) | 0.002 (7) | 0.010 (5) | 0.002 (6) |
| QR 0.95 | 0.014 (1) | 0.112 (1) | 0.379 (0) | 0.216 (0) |

### Table A3. Tail difference: gamma(0.95) = gamma(0.05)

| | 80th pct (baseline) | VIX > 25 | VIX > 30 | Mean + 1 SD |
|:---|---:|---:|---:|---:|
| Joint p (q < 0.10) | 0.022 (1) | 0.198 (1) | 0.433 (0) | 0.423 (0) |

### Table A4. QR gamma = OLS gamma (joint p)

| Quantile | 80th pct (baseline) | VIX > 25 | VIX > 30 | Mean + 1 SD |
|:---|---:|---:|---:|---:|
| 0.05 | 0.481 | 0.683 | 0.705 | 0.802 |
| 0.25 | 0.094 | 0.283 | 0.750 | 0.473 |
| 0.50 | 0.230 | 0.483 | 0.643 | 0.449 |
| 0.75 | 0.826 | 0.277 | 0.591 | 0.499 |
| 0.95 | 0.020 | 0.150 | 0.405 | 0.275 |

### Table A5. OLS gamma by industry (HAC t, 21 lags): the 11 with q < 0.10 at the baseline

| Industry | VIX > 80th pct | VIX > 25 | VIX > 30 | VIX > mean+1SD |
|:---|---:|---:|---:|---:|
| Trading | -0.216 (-4.61) | -0.180 (-3.27) | -0.146 (-2.28) | -0.118 (-1.82) |
| Entertainment | 0.370 (3.66) | 0.401 (3.75) | 0.487 (3.24) | 0.434 (3.47) |
| Rubber & Plastics | 0.155 (3.27) | 0.180 (3.65) | 0.168 (2.51) | 0.143 (2.53) |
| Real Estate | 0.217 (3.11) | 0.263 (3.69) | 0.332 (3.52) | 0.307 (4.02) |
| Textiles | 0.286 (3.10) | 0.376 (4.07) | 0.402 (3.41) | 0.405 (3.94) |
| Printing & Publishing | 0.119 (2.74) | 0.133 (2.82) | 0.134 (2.11) | 0.087 (1.56) |
| Fabricated Products | 0.216 (2.72) | 0.220 (2.59) | 0.229 (2.28) | 0.214 (2.29) |
| Apparel | 0.156 (2.62) | 0.188 (2.96) | 0.246 (3.01) | 0.213 (3.13) |
| Construction | 0.143 (2.52) | 0.214 (3.66) | 0.185 (2.47) | 0.168 (2.65) |
| Coal | -0.290 (-2.44) | -0.288 (-2.34) | -0.365 (-2.51) | -0.322 (-2.45) |
| Steel Works | -0.137 (-2.31) | -0.128 (-2.08) | -0.161 (-1.99) | -0.188 (-2.73) |

OLS p-values: wild bootstrap clustered by month (999 draws). QR p-values: block bootstrap (21 days, 500 draws).

## B. Leave one high-VIX episode out (baseline cut-off)

All days from the start to the end of the episode are removed. Episode dates: `../../data/summary/high_vix_episodes.md`.

### Table B1. OLS joint results

| Dropped episode | High-VIX days left | OLS joint p | q < 0.10 | Baseline 11 still q < 0.10 | Correlation with baseline |
|:---|---:|---:|---:|---:|---:|
| 1990-08 to 1991-01 | 1756 | 0.002 | 10 | 10 | 0.998 |
| 1997-08 to 2000-05 | 1504 | 0.002 | 15 | 10 | 0.954 |
| 2000-10 to 2002-02 | 1662 | 0.002 | 11 | 9 | 0.991 |
| 2002-06 to 2003-04 | 1639 | 0.002 | 12 | 10 | 0.993 |
| 2007-08 to 2008-04 | 1766 | 0.002 | 10 | 10 | 0.999 |
| 2008-07 to 2010-09 | 1485 | 0.002 | 5 | 4 | 0.859 |
| 2011-08 to 2011-12 | 1749 | 0.002 | 13 | 11 | 0.993 |
| 2015-08 to 2016-02 | 1815 | 0.002 | 9 | 9 | 0.999 |
| 2020-02 to 2021-05 | 1663 | 0.002 | 13 | 10 | 0.935 |
| 2021-09 to 2023-03 | 1689 | 0.002 | 5 | 5 | 0.991 |
| 2024-12 to 2025-05 | 1821 | 0.002 | 11 | 11 | 0.999 |

### Table B2. OLS gamma for the 11 baseline industries over the 11 re-estimations

t-statistics are unadjusted.

| Industry | Baseline gamma | Lowest | Highest | abs(t) > 1.96 |
|:---|---:|---:|---:|---:|
| Trading | -0.216 | -0.235 | -0.189 | 11 of 11 |
| Entertainment | 0.370 | 0.191 | 0.445 | 11 of 11 |
| Rubber & Plastics | 0.155 | 0.114 | 0.218 | 11 of 11 |
| Real Estate | 0.217 | 0.153 | 0.299 | 11 of 11 |
| Textiles | 0.286 | 0.205 | 0.386 | 10 of 11 |
| Printing & Publishing | 0.119 | 0.096 | 0.148 | 11 of 11 |
| Fabricated Products | 0.216 | 0.171 | 0.295 | 11 of 11 |
| Apparel | 0.156 | 0.081 | 0.221 | 10 of 11 |
| Construction | 0.143 | 0.118 | 0.163 | 11 of 11 |
| Coal | -0.290 | -0.361 | -0.220 | 9 of 11 |
| Steel Works | -0.137 | -0.200 | -0.108 | 9 of 11 |

### Table B3. QR gamma: correlation with the full-sample estimates

Point estimates only, no standard errors.

| Dropped episode | 0.05 | 0.25 | 0.50 | 0.75 | 0.95 | Tail difference |
|:---|---:|---:|---:|---:|---:|---:|
| 1990-08 to 1991-01 | 0.981 | 0.992 | 0.994 | 0.994 | 0.993 | 0.971 |
| 1997-08 to 2000-05 | 0.963 | 0.944 | 0.939 | 0.933 | 0.878 | 0.839 |
| 2000-10 to 2002-02 | 0.979 | 0.985 | 0.985 | 0.983 | 0.990 | 0.971 |
| 2002-06 to 2003-04 | 0.955 | 0.981 | 0.988 | 0.984 | 0.982 | 0.967 |
| 2007-08 to 2008-04 | 0.992 | 0.996 | 0.997 | 0.997 | 0.994 | 0.985 |
| 2008-07 to 2010-09 | 0.789 | 0.839 | 0.855 | 0.853 | 0.806 | 0.763 |
| 2011-08 to 2011-12 | 0.986 | 0.975 | 0.971 | 0.986 | 0.990 | 0.979 |
| 2015-08 to 2016-02 | 0.996 | 0.996 | 0.998 | 0.998 | 0.994 | 0.990 |
| 2020-02 to 2021-05 | 0.837 | 0.922 | 0.952 | 0.953 | 0.927 | 0.799 |
| 2021-09 to 2023-03 | 0.965 | 0.975 | 0.980 | 0.980 | 0.977 | 0.949 |
| 2024-12 to 2025-05 | 0.994 | 0.997 | 0.995 | 0.998 | 0.995 | 0.988 |
