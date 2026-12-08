# Step 6: bootstrap sensitivity (49 industries, daily 1990-01 to 2026-09)

Each cell: joint bootstrap p-value (number of industries with q < 0.10). 500 draws per column; smallest possible p = 0.002. Near p = 0.05 the simulation error alone is about +/- 0.02.

| Test (null holds in every industry)                     | main (block 21)   | new draws (block 21)   | block 5    | block 63   |
|:--------------------------------------------------------|:------------------|:-----------------------|:-----------|:-----------|
| Step 3, CMA: 0.95 minus 0.05                            | 0.589 (0)         | 0.525 (0)              | 0.627 (0)  | 0.607 (0)  |
| Step 3, CMA: equal at all five quantiles                | 0.002 (4)         | 0.002 (3)              | 0.002 (4)  | 0.066 (3)  |
| Step 3, HMLO: 0.95 minus 0.05                           | 0.044 (0)         | 0.042 (0)              | 0.048 (0)  | 0.072 (0)  |
| Step 3, HMLO: equal at all five quantiles               | 0.030 (4)         | 0.016 (4)              | 0.002 (5)  | 0.170 (1)  |
| Step 3, Mkt-RF: 0.95 minus 0.05                         | 0.020 (0)         | 0.030 (0)              | 0.034 (0)  | 0.028 (0)  |
| Step 3, Mkt-RF: equal at all five quantiles             | 0.002 (16)        | 0.002 (16)             | 0.002 (20) | 0.006 (12) |
| Step 3, RMW: 0.95 minus 0.05                            | 0.144 (0)         | 0.126 (0)              | 0.106 (0)  | 0.124 (0)  |
| Step 3, RMW: equal at all five quantiles                | 0.002 (17)        | 0.002 (16)             | 0.002 (19) | 0.004 (11) |
| Step 3, SMB: 0.95 minus 0.05                            | 0.495 (1)         | 0.499 (1)              | 0.481 (1)  | 0.513 (1)  |
| Step 3, SMB: equal at all five quantiles                | 0.046 (6)         | 0.046 (7)              | 0.006 (8)  | 0.134 (3)  |
| Step 4, calm-day SMB slope: equal at all five quantiles | 0.002 (5)         | 0.004 (2)              | 0.004 (7)  | 0.018 (4)  |
| Step 4, gamma(0.05) = 0                                 | 0.012 (2)         | 0.026 (2)              | 0.002 (2)  | 0.042 (2)  |
| Step 4, gamma(0.05) = OLS gamma                         | 0.481 (0)         | 0.459 (0)              | 0.525 (0)  | 0.457 (0)  |
| Step 4, gamma(0.25) = 0                                 | 0.002 (12)        | 0.004 (11)             | 0.002 (14) | 0.008 (8)  |
| Step 4, gamma(0.25) = OLS gamma                         | 0.094 (0)         | 0.082 (0)              | 0.072 (0)  | 0.128 (0)  |
| Step 4, gamma(0.50) = 0                                 | 0.002 (12)        | 0.002 (12)             | 0.002 (14) | 0.004 (11) |
| Step 4, gamma(0.50) = OLS gamma                         | 0.230 (1)         | 0.293 (0)              | 0.255 (0)  | 0.212 (2)  |
| Step 4, gamma(0.75) = 0                                 | 0.004 (5)         | 0.002 (6)              | 0.002 (9)  | 0.018 (2)  |
| Step 4, gamma(0.75) = OLS gamma                         | 0.826 (0)         | 0.826 (0)              | 0.866 (0)  | 0.798 (0)  |
| Step 4, gamma(0.95) = 0                                 | 0.014 (1)         | 0.004 (1)              | 0.004 (1)  | 0.038 (1)  |
| Step 4, gamma(0.95) = OLS gamma                         | 0.020 (1)         | 0.016 (1)              | 0.010 (1)  | 0.040 (0)  |
| Step 4, gamma(0.95) minus gamma(0.05)                   | 0.022 (1)         | 0.028 (1)              | 0.020 (1)  | 0.050 (1)  |
| Step 4, gamma: equal at all five quantiles              | 0.353 (2)         | 0.375 (0)              | 0.373 (0)  | 0.317 (0)  |

## Median bootstrap standard error of gamma(tau), relative to the main run

| Bootstrap            | tau = 0.05   | tau = 0.25   | tau = 0.50   | tau = 0.75   | tau = 0.95   |
|:---------------------|:-------------|:-------------|:-------------|:-------------|:-------------|
| main (block 21)      | 1.000        | 1.000        | 1.000        | 1.000        | 1.000        |
| new draws (block 21) | 1.013        | 1.019        | 0.994        | 0.984        | 1.002        |
| block 5              | 0.960        | 0.924        | 0.909        | 0.909        | 0.973        |
| block 63             | 1.045        | 1.125        | 1.139        | 1.123        | 1.053        |
