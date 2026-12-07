# Step 2: daily OLS, FF5 + VIX regime interaction

Daily data, 1990-01-03 to 2026-09-30, T = 9250. D = 1[VIX(t-1) > 25] on 1597 days (17.3%), which come in only 10 separate episodes (D has daily autocorrelation 0.87). Primary model, one per interaction X in {SMB, RMW, CMA}, estimated portfolio by portfolio:

`r_it = a_i + b_i'FF5_t + d_i D_t + g_i D_t X_t + e_it`;  g_i = change in the loading on X after a high-VIX close; beta_high = beta_calm + g_i. HAC t-stats with 21 lags. Details, verification tables and the 5x5 grids: `appendix.md`. Every portfolio's numbers: `gamma_by_portfolio.csv`.

## 1. Specification and data checks (what we verified first)

**Do we need the VIX dummy, or is VIX x factor enough?**

- The regime is informative. On high-VIX days the market's daily volatility is 2.4x higher (SMB 1.6x, RMW 1.6x, CMA 1.6x), but mean factor returns do not differ significantly (|t| <= 1.8).
- The dummy's main effect (D alone, an intercept shift on high-VIX days) is not needed for the industries: joint Wald p = 0.57 / 0.52 / 0.57 (SMB / RMW / CMA models), 0 of 49 industries individually significant, mean shift 0.0038 % per day. For the 25 portfolios it is marginal (p about 0.03). Adding D leaves the interaction t-stats unchanged (correlation 1.000). We keep D in the primary model (it is the standard way to enter an interaction and costs nothing).
- A continuous interaction (standardised lagged VIX x factor) gives t-stats correlated 0.77-0.91 with the dummy version across portfolios. It has more statistical power but is driven by the 2008 and 2020 spikes; with VIX winsorised at 1/99% the correlation rises to 0.88-0.96. The dummy is the cleaner, regime-based statement; the continuous version is kept as robustness (appendix).
- Binary and continuous are not redundant: z x X still adds significantly given D x X (industry Wald p < 0.001 in all three; asymptotic p-value), , so the loading responds to the level of VIX, not only to the 25 cut-off. This is a reason to treat the 25 threshold as one convenient summary (threshold robustness is Step 4).

**Is daily data reasonable?**

- Daily and monthly FF5 loadings agree: correlation across industries 0.88-0.96, with similar means (Mkt-RF 0.99 daily vs 1.04 monthly). Compounded daily returns match the monthly files (Step 1). Non-synchronous trading is small for these value-weighted portfolios: adding two lags of Mkt-RF moves the average market beta only from 0.992 to 1.016.
- Residuals show little serial correlation in size (average AC1 0.012) but it is detectable with 9,250 days (AC1 significant in 49% of industries) and residual volatility is 1.5x higher on high-VIX days. So HAC standard errors are needed. With one regime of ~10 episodes, the effective sample for gamma is far smaller than 9,250, so we use 21 HAC lags and confirm with month-clustered errors and a wild cluster bootstrap.
- Share of the 49 industries with a significant gamma (5%) by standard-error method (more lags = more conservative, the pattern is stable):

| interaction   |   White (0 lags) |   HAC 5 |   HAC 10 |   HAC 21 |   HAC 63 |   cluster by month |
|:--------------|-----------------:|--------:|---------:|---------:|---------:|-------------------:|
| SMB           |             0.35 |    0.33 |     0.31 |     0.31 |     0.29 |               0.29 |
| RMW           |             0.35 |    0.29 |     0.27 |     0.18 |     0.16 |               0.2  |
| CMA           |             0.31 |    0.29 |     0.24 |     0.22 |     0.2  |               0.24 |

- Monthly cross-check (D = 1 if the VIX close at the end of the previous month was above 25; only 80 high months): industry SMB gammas correlate 0.65 with the daily ones (69% same sign), RMW 0.46, CMA -0.29. Monthly data have little power for this question and the regime definition differs, so this is a loose check: SMB is reproduced, RMW partly, CMA is not.

## 2. Does the VIX interaction improve the model?

Tests use all portfolios at once (a joint test, so no averaging of different loadings and no multiple-testing issue). `Wald (all g=0)` asks whether any portfolio's loading changes in high-VIX regimes; `Wald (all g equal)` asks whether the response is the same across portfolios. p_asy is the HAC chi-square p-value, p_boot a wild cluster bootstrap by calendar month (999 draws), which is the one to trust with ~10 high-VIX episodes: the asymptotic p-value is too small for the 25 portfolios (e.g. SMB 0.011 vs bootstrap 0.231). For the industries the bootstrap p-values sit at the floor of the 999 draws (0.001), so the rejection is not a small-sample artefact.

| set         | interaction   | Wald (all g=0)   | p_asy / p_boot    | Wald (all g equal)   | p_asy / p_boot    |
|:------------|:--------------|:-----------------|:------------------|:---------------------|:------------------|
| Size/BM 25  | SMB           | 44.1 (df 25)     | 0.011 / 0.231     | 43.7 (df 24)         | 0.008 / 0.202     |
| Size/BM 25  | RMW           | 84.4 (df 25)     | <=0.001 / 0.002   | 76.8 (df 24)         | <=0.001 / 0.003   |
| Size/BM 25  | CMA           | 74.4 (df 25)     | <=0.001 / 0.011   | 70.2 (df 24)         | <=0.001 / 0.014   |
| Industry 49 | SMB           | 215.2 (df 49)    | <=0.001 / <=0.001 | 214.7 (df 48)        | <=0.001 / <=0.001 |
| Industry 49 | RMW           | 188.1 (df 49)    | <=0.001 / <=0.001 | 187.9 (df 48)        | <=0.001 / <=0.001 |
| Industry 49 | CMA           | 177.8 (df 49)    | <=0.001 / <=0.001 | 170.7 (df 48)        | <=0.001 / <=0.001 |

Size of the effect (economic relevance), per portfolio then summarised. Partial R2 = share of the residual variance of FF5 + D that the interaction explains; null expectation for |t| is 0.80 and for the share significant is 5%.

| set         | interaction   |   share |t|>1.96 |   # sig + |   # sig - |   # BH q<0.10 |   mean_abs_t |   mean_abs_gamma |   mean_gamma |   mean d adjR2 (pp) |   mean partial R2 (%) |   max partial R2 (%) |
|:------------|:--------------|-----------------:|----------:|----------:|--------------:|-------------:|-----------------:|-------------:|--------------------:|----------------------:|---------------------:|
| Size/BM 25  | SMB           |            0.04  |         0 |         1 |             0 |        0.863 |            0.024 |       -0.005 |               0.003 |                 0.052 |                0.23  |
| Size/BM 25  | RMW           |            0.2   |         3 |         2 |             4 |        1.355 |            0.052 |        0.009 |               0.013 |                 0.168 |                0.908 |
| Size/BM 25  | CMA           |            0.24  |         2 |         4 |             2 |        1.397 |            0.057 |        0.001 |               0.01  |                 0.15  |                0.653 |
| Industry 49 | SMB           |            0.306 |        12 |         3 |            13 |        1.487 |            0.102 |        0.037 |               0.047 |                 0.132 |                0.88  |
| Industry 49 | RMW           |            0.184 |         4 |         5 |             9 |        1.422 |            0.124 |        0.001 |               0.054 |                 0.141 |                1.274 |
| Industry 49 | CMA           |            0.224 |         3 |         8 |             9 |        1.282 |            0.134 |       -0.04  |               0.043 |                 0.122 |                1.119 |

### R2 and adjusted R2 with and without the VIX interaction (cross-portfolio means, daily)

Gains are in percentage points of R2 (0.05 pp = R2 0.5818 -> 0.5823). The last row puts all three interactions in one model (`src/s2_r2.py`; per-portfolio values in `r2_by_portfolio.csv`).

| set         | model                         |   k |   mean_R2 |   mean_adjR2 |   gain R2 (pp) |   gain adjR2 (pp) |   max gain adjR2 (pp) |   share improved |
|:------------|:------------------------------|----:|----------:|-------------:|---------------:|------------------:|----------------------:|-----------------:|
| Size/BM 25  | FF5                           |   6 |    0.9178 |       0.9178 |         0      |            0      |                0      |           0      |
| Size/BM 25  | FF5 + D                       |   7 |    0.9178 |       0.9178 |         0.0028 |            0.002  |                0.0173 |           0.6    |
| Size/BM 25  | FF5 + D + D x SMB             |   8 |    0.9179 |       0.9178 |         0.007  |            0.0053 |                0.0184 |           0.84   |
| Size/BM 25  | FF5 + D + D x RMW             |   8 |    0.918  |       0.9179 |         0.0165 |            0.0147 |                0.0829 |           0.88   |
| Size/BM 25  | FF5 + D + D x CMA             |   8 |    0.918  |       0.9179 |         0.0139 |            0.0121 |                0.0439 |           0.92   |
| Size/BM 25  | FF5 + D + D x (SMB, RMW, CMA) |  10 |    0.9181 |       0.918  |         0.03   |            0.0265 |                0.095  |           0.92   |
| Industry 49 | FF5                           |   6 |    0.5818 |       0.5816 |         0      |            0      |                0      |           0      |
| Industry 49 | FF5 + D                       |   7 |    0.5819 |       0.5816 |         0.0051 |            0.0006 |                0.0327 |           0.4286 |
| Industry 49 | FF5 + D + D x SMB             |   8 |    0.5824 |       0.5821 |         0.0565 |            0.0475 |                0.3995 |           0.7551 |
| Industry 49 | FF5 + D + D x RMW             |   8 |    0.5825 |       0.5822 |         0.0639 |            0.0549 |                0.582  |           0.8163 |
| Industry 49 | FF5 + D + D x CMA             |   8 |    0.5824 |       0.582  |         0.0526 |            0.0436 |                0.2254 |           0.7143 |
| Industry 49 | FF5 + D + D x (SMB, RMW, CMA) |  10 |    0.5834 |       0.583  |         0.1514 |            0.1335 |                0.8564 |           0.9796 |

## 3. Which industries respond (49 industries)

Reported by evidence, not averaged: industries with a Benjamini-Hochberg q < 0.10 within each interaction (false-discovery control across the 49), sorted by |t|. beta_calm is the loading on calm days, beta_high = beta_calm + gamma. Plot of all 49: `fig_industry_gamma.png`. Industry names: appendix.

![industry gammas](fig_industry_gamma.png)

### VIX x SMB: 13 of 49 industries with q < 0.10 (11 up, 2 down)

| portfolio   |   beta_calm |   gamma |   beta_high |      t |     p |   q_BH |   partial R2 (%) |
|:------------|------------:|--------:|------------:|-------:|------:|-------:|-----------------:|
| Txtls       |       0.807 |   0.376 |       1.183 |  4.067 | 0     |  0.002 |            0.799 |
| Fun         |       0.106 |   0.401 |       0.507 |  3.754 | 0     |  0.003 |            0.88  |
| RlEst       |       0.757 |   0.263 |       1.02  |  3.692 | 0     |  0.003 |            0.638 |
| Cnstr       |       0.593 |   0.214 |       0.808 |  3.661 | 0     |  0.003 |            0.307 |
| Rubbr       |       0.385 |   0.18  |       0.566 |  3.647 | 0     |  0.003 |            0.43  |
| Fin         |       0.172 |  -0.18  |      -0.008 | -3.275 | 0.001 |  0.009 |            0.444 |
| Clths       |       0.43  |   0.188 |       0.618 |  2.963 | 0.003 |  0.021 |            0.323 |
| Books       |       0.383 |   0.133 |       0.515 |  2.821 | 0.005 |  0.029 |            0.203 |
| FabPr       |       0.99  |   0.22  |       1.21  |  2.588 | 0.01  |  0.052 |            0.199 |
| Trans       |       0.34  |   0.099 |       0.439 |  2.441 | 0.015 |  0.072 |            0.153 |
| Coal        |       0.914 |  -0.288 |       0.625 | -2.337 | 0.019 |  0.087 |            0.114 |
| BldMt       |       0.53  |   0.138 |       0.668 |  2.267 | 0.023 |  0.092 |            0.311 |
| Autos       |       0.205 |   0.195 |       0.4   |  2.251 | 0.024 |  0.092 |            0.165 |

### VIX x RMW: 9 of 49 industries with q < 0.10 (4 up, 5 down)

| portfolio   |   beta_calm |   gamma |   beta_high |      t |     p |   q_BH |   partial R2 (%) |
|:------------|------------:|--------:|------------:|-------:|------:|-------:|-----------------:|
| Fun         |      -0.03  |  -0.581 |      -0.611 | -4.808 | 0     |  0     |            1.274 |
| Other       |       0.225 |  -0.279 |      -0.054 | -3.958 | 0     |  0.002 |            0.539 |
| Guns        |       0.131 |   0.324 |       0.455 |  3.405 | 0.001 |  0.008 |            0.372 |
| Gold        |      -0.271 |   0.607 |       0.336 |  3.366 | 0.001 |  0.008 |            0.344 |
| Fin         |      -0.174 |  -0.232 |      -0.407 | -3.331 | 0.001 |  0.008 |            0.507 |
| Beer        |       0.558 |   0.221 |       0.779 |  3.252 | 0.001 |  0.009 |            0.337 |
| Insur       |       0.251 |  -0.188 |       0.063 | -2.949 | 0.003 |  0.022 |            0.437 |
| Hshld       |       0.481 |   0.136 |       0.617 |  2.531 | 0.011 |  0.07  |            0.198 |
| BusSv       |       0.038 |  -0.122 |      -0.085 | -2.475 | 0.013 |  0.073 |            0.351 |

### VIX x CMA: 9 of 49 industries with q < 0.10 (2 up, 7 down)

| portfolio   |   beta_calm |   gamma |   beta_high |      t |     p |   q_BH |   partial R2 (%) |
|:------------|------------:|--------:|------------:|-------:|------:|-------:|-----------------:|
| Fin         |       0.198 |  -0.393 |      -0.195 | -4.279 | 0     |  0.001 |            1.119 |
| Guns        |       0.278 |   0.308 |       0.586 |  3.127 | 0.002 |  0.032 |            0.259 |
| Util        |       0.514 |   0.244 |       0.759 |  3.095 | 0.002 |  0.032 |            0.448 |
| Banks       |       0.514 |  -0.242 |       0.273 | -2.998 | 0.003 |  0.033 |            0.526 |
| Clths       |       0.141 |  -0.222 |      -0.081 | -2.879 | 0.004 |  0.039 |            0.239 |
| Cnstr       |       0.255 |  -0.307 |      -0.052 | -2.82  | 0.005 |  0.039 |            0.334 |
| Books       |       0.305 |  -0.172 |       0.133 | -2.53  | 0.011 |  0.08  |            0.181 |
| Other       |       0.336 |  -0.241 |       0.095 | -2.37  | 0.018 |  0.099 |            0.31  |
| Fun         |      -0.065 |  -0.357 |      -0.423 | -2.361 | 0.018 |  0.099 |            0.371 |

## 4. Structure across industries

Industries have different loadings, so we do not average gammas over all 49. Instead we group industries by their own calm-day loading on the factor (terciles). To avoid sorting and testing on the same noise, the loading used to sort is estimated on even years and gamma on odd years, and vice versa; the table averages the two directions.

| interaction   | group (by calm loading)   |   mean_calm_loading |   mean_gamma |   mean_t |
|:--------------|:--------------------------|--------------------:|-------------:|---------:|
| SMB           | low loading               |              -0.055 |        0.007 |    0.052 |
| SMB           | middle                    |               0.245 |        0.01  |    0.229 |
| SMB           | high loading              |               0.583 |        0.109 |    1.404 |
| RMW           | low loading               |              -0.091 |       -0.041 |   -0.479 |
| RMW           | middle                    |               0.238 |       -0.024 |   -0.282 |
| RMW           | high loading              |               0.426 |        0.025 |    0.262 |
| CMA           | low loading               |              -0.105 |       -0.059 |   -0.356 |
| CMA           | middle                    |               0.306 |       -0.071 |   -0.461 |
| CMA           | high loading              |               0.512 |        0.019 |    0.164 |

Do the same industries react on several factors? Correlation across the portfolios of their gammas (and t-stats):

| set         | pair       |   corr_gamma |   corr_t |
|:------------|:-----------|-------------:|---------:|
| Size/BM 25  | SMB vs RMW |        0.409 |    0.354 |
| Size/BM 25  | SMB vs CMA |        0.398 |    0.342 |
| Size/BM 25  | RMW vs CMA |        0.746 |    0.76  |
| Industry 49 | SMB vs RMW |       -0.386 |   -0.201 |
| Industry 49 | SMB vs CMA |       -0.125 |   -0.134 |
| Industry 49 | RMW vs CMA |        0.658 |    0.616 |

## 5. 25 size x B/M portfolios

Same tests (joint tests are in the table of section 2). Their loadings are strongly tied to SMB/HML by construction, so we treat them as secondary. 5x5 grids of gamma (t): `appendix.md`. Share of the 25 with |t| > 1.96: SMB 4%, RMW 20%, CMA 24%.
