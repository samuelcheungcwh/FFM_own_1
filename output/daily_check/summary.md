# Daily vs monthly data check (1990-01 to 2026-09)

Average trading days per month: 21.0.

## Compounded daily vs monthly returns (% per month)
| set         |   min_corr |   mean_abs_diff |   worst_abs_diff |
|:------------|-----------:|----------------:|-----------------:|
| Factors     |     0.966  |          0.0798 |           3.1679 |
| Industry 12 |     0.9999 |          0.016  |           1.0341 |
| Size/BM 25  |     0.9998 |          0.0233 |           2.5368 |

Factors are long-short, so compounding daily factor returns only approximates the monthly factor; the portfolios are long-only and should match closely.

## FF5 on monthly vs daily data
| set         | data                       |    T |   alpha_per_month |   mean_abs_alpha_per_month |   avg_Mkt-RF |   avg_SMB |   avg_HML |   avg_RMW |   avg_CMA |    GRS |   GRS_p |
|:------------|:---------------------------|-----:|------------------:|---------------------------:|-------------:|----------:|----------:|----------:|----------:|-------:|--------:|
| Size/BM 25  | monthly                    |  441 |            0.0007 |                     0.1156 |       1.006  |    0.5565 |    0.2437 |   -0.0157 |   -0.0068 | 3.3525 |  0      |
| Size/BM 25  | daily compounded to months |  441 |            0.0191 |                     0.1235 |       1.0031 |    0.5593 |    0.2348 |   -0.0225 |    0.004  | 3.6307 |  0      |
| Size/BM 25  | daily                      | 9254 |            0.0187 |                     0.1091 |       0.9987 |    0.567  |    0.2173 |   -0.0626 |    0.0284 | 3.5058 |  0      |
| Industry 12 | monthly                    |  441 |           -0.0909 |                     0.1942 |       0.9751 |    0.0566 |    0.1019 |    0.1708 |    0.1176 | 3.2505 |  0.0002 |
| Industry 12 | daily compounded to months |  441 |           -0.09   |                     0.1953 |       0.9785 |    0.0506 |    0.0993 |    0.1608 |    0.1233 | 3.2113 |  0.0002 |
| Industry 12 | daily                      | 9254 |           -0.0811 |                     0.1871 |       0.9639 |    0.0469 |    0.092  |    0.1519 |    0.1524 | 2.8438 |  0.0007 |
