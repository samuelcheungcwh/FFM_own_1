Alpha units: % per month (monthly) or % per trading day (daily). t-stats are HAC (6 lags monthly, 10 lags daily). GRS_p is the F-test p-value; a rejection means the model leaves jointly significant alphas. Sample 1990-01 to 2026-09.

| freq    | set         | model   |   N |    T |    GRS |   GRS_p |   mean_abs_alpha |   abs_alpha_over_abs_mean_ret |   share_sig_5pct |   mean_adj_R2 |
|:--------|:------------|:--------|----:|-----:|-------:|--------:|-----------------:|------------------------------:|-----------------:|--------------:|
| monthly | Size/BM 25  | CAPM    |  25 |  441 | 3.8777 |  0      |           0.1438 |                        0.175  |           0.04   |        0.6954 |
| monthly | Size/BM 25  | FF3     |  25 |  441 | 3.8198 |  0      |           0.1146 |                        0.1394 |           0.2    |        0.8977 |
| monthly | Size/BM 25  | FF5     |  25 |  441 | 3.3525 |  0      |           0.1156 |                        0.1406 |           0.24   |        0.905  |
| monthly | Industry 12 | CAPM    |  12 |  441 | 2.5883 |  0.0025 |           0.1594 |                        0.219  |           0.0833 |        0.581  |
| monthly | Industry 12 | FF3     |  12 |  441 | 3.0421 |  0.0004 |           0.1668 |                        0.2292 |           0.25   |        0.6339 |
| monthly | Industry 12 | FF5     |  12 |  441 | 3.2505 |  0.0002 |           0.1942 |                        0.2669 |           0.3333 |        0.6625 |
| monthly | E/P 10      | CAPM    |  10 |  441 | 1.181  |  0.3015 |           0.1187 |                        0.1464 |           0.1    |        0.7636 |
| monthly | E/P 10      | FF3     |  10 |  441 | 1.0306 |  0.4164 |           0.0665 |                        0.082  |           0.1    |        0.8351 |
| monthly | E/P 10      | FF5     |  10 |  441 | 1.1889 |  0.2962 |           0.0795 |                        0.098  |           0.1    |        0.8523 |
| daily   | Size/BM 25  | CAPM    |  25 | 9254 | 3.7713 |  0      |           0.0071 |                        0.1768 |           0.08   |        0.7474 |
| daily   | Size/BM 25  | FF3     |  25 | 9254 | 3.9093 |  0      |           0.0055 |                        0.1368 |           0.2    |        0.9125 |
| daily   | Size/BM 25  | FF5     |  25 | 9254 | 3.5058 |  0      |           0.0052 |                        0.1291 |           0.24   |        0.9178 |
| daily   | Industry 12 | CAPM    |  12 | 9254 | 2.0542 |  0.0167 |           0.0068 |                        0.187  |           0.0833 |        0.6495 |
| daily   | Industry 12 | FF3     |  12 | 9254 | 2.6683 |  0.0014 |           0.0074 |                        0.2033 |           0.1667 |        0.6867 |
| daily   | Industry 12 | FF5     |  12 | 9254 | 2.8438 |  0.0007 |           0.0089 |                        0.2459 |           0.3333 |        0.7112 |
