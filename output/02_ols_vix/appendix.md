# Step 2 appendix

## Data

| Item | Description |
|---|---|
| Portfolio returns | 49 industry portfolios (appendix: 25 size x B/M), value-weighted, daily, Kenneth French Data Library |
| Factors and risk-free rate | Fama-French five factors, daily, same source |
| VIX | Daily close, FRED series VIXCLS |
| Sample | 1990-01-03 to 2026-09-30, T = 9250 trading days |
| Dependent variable | Portfolio return minus the risk-free rate, in % per day |
| High-VIX days | D = 1 on 1847 days (20.0% of the sample), cut-off c = 24.17 (80th percentile) |

**How to read the columns**

| Column | Meaning |
|---|---|
| Calm loading | $\beta_{i,X}$: loading on factor $X$ when $D_t = 0$ |
| Change γ | $\gamma_i$: how much the loading changes when $D_t = 1$ |
| t (γ) | t statistic of $\gamma_i$, HAC standard errors with 21 lags |
| q (γ) | p-value of $H_0: \gamma_i = 0$, Benjamini-Hochberg adjusted across portfolios |
| High-VIX loading | $\beta_{i,X} + \gamma_i$: loading when $D_t = 1$ |
| q (high) | Adjusted p-value of $H_0: \beta_{i,X} + \gamma_i = 0$, that is, whether the high-VIX loading itself is zero. It does **not** test the change |
| Partial R² (%) | Share of the variance left by FF5 + D that the interaction explains |
| ΔR² (pp) | Rise in R² from adding the interaction, in percentage points |

## A. 49 industries, D x SMB: full ranking

| Portfolio                  |   Calm loading |   Change γ |   t (γ) |   q (γ) |   High-VIX loading |   q (high) |   Partial R² (%) |   ΔR² (pp) |
|:---------------------------|---------------:|-----------:|--------:|--------:|-------------------:|-----------:|-----------------:|-----------:|
| Entertainment              |          0.102 |      0.370 |   3.664 |   0.006 |              0.472 |      0.000 |            0.789 |      0.365 |
| Textiles                   |          0.826 |      0.286 |   3.103 |   0.019 |              1.113 |      0.000 |            0.487 |      0.216 |
| Real Estate                |          0.764 |      0.217 |   3.114 |   0.019 |              0.981 |      0.000 |            0.455 |      0.152 |
| Fabricated Products        |          0.983 |      0.216 |   2.721 |   0.045 |              1.199 |      0.000 |            0.202 |      0.096 |
| Apparel                    |          0.435 |      0.156 |   2.617 |   0.054 |              0.590 |      0.000 |            0.232 |      0.089 |
| Rubber & Plastics          |          0.388 |      0.155 |   3.271 |   0.017 |              0.543 |      0.000 |            0.333 |      0.122 |
| Construction               |          0.612 |      0.143 |   2.522 |   0.064 |              0.755 |      0.000 |            0.143 |      0.052 |
| Autos & Trucks             |          0.222 |      0.130 |   1.409 |   0.350 |              0.352 |      0.000 |            0.077 |      0.036 |
| Printing & Publishing      |          0.383 |      0.119 |   2.745 |   0.045 |              0.502 |      0.000 |            0.172 |      0.063 |
| Aircraft                   |          0.141 |      0.117 |   1.494 |   0.350 |              0.258 |      0.002 |            0.125 |      0.051 |
| Restaurants & Hotels       |          0.174 |      0.099 |   1.572 |   0.334 |              0.273 |      0.000 |            0.134 |      0.056 |
| Personal Services          |          0.480 |      0.096 |   2.067 |   0.135 |              0.576 |      0.000 |            0.110 |      0.042 |
| Measuring & Control Equip. |          0.141 |      0.069 |   1.330 |   0.350 |              0.210 |      0.000 |            0.078 |      0.019 |
| Recreation                 |          0.479 |      0.064 |   0.924 |   0.527 |              0.543 |      0.000 |            0.025 |      0.013 |
| Construction Materials     |          0.556 |      0.056 |   0.953 |   0.527 |              0.612 |      0.000 |            0.054 |      0.013 |
| Healthcare                 |          0.373 |      0.053 |   0.805 |   0.573 |              0.426 |      0.000 |            0.025 |      0.013 |
| Candy & Soda               |         -0.078 |      0.052 |   0.722 |   0.623 |             -0.026 |      0.684 |            0.015 |      0.011 |
| Business Services          |          0.270 |      0.048 |   1.705 |   0.270 |              0.318 |      0.000 |            0.082 |      0.013 |
| Transportation             |          0.357 |      0.047 |   1.237 |   0.365 |              0.403 |      0.000 |            0.036 |      0.010 |
| Tobacco                    |         -0.142 |      0.046 |   0.632 |   0.663 |             -0.097 |      0.128 |            0.010 |      0.008 |
| Wholesale                  |          0.372 |      0.038 |   1.317 |   0.350 |              0.411 |      0.000 |            0.047 |      0.010 |
| Medical Equipment          |          0.131 |      0.036 |   0.904 |   0.527 |              0.168 |      0.000 |            0.018 |      0.007 |
| Electrical Equipment       |          0.293 |      0.021 |   0.289 |   0.880 |              0.315 |      0.000 |            0.005 |      0.001 |
| Other                      |          0.021 |      0.019 |   0.292 |   0.880 |              0.041 |      0.550 |            0.004 |      0.002 |
| Software                   |         -0.092 |      0.017 |   0.475 |   0.777 |             -0.076 |      0.024 |            0.005 |      0.001 |
| Machinery                  |          0.361 |      0.016 |   0.370 |   0.850 |              0.377 |      0.000 |            0.004 |      0.001 |
| Shipbuilding & Rail Equip. |          0.559 |      0.016 |   0.207 |   0.893 |              0.575 |      0.000 |            0.002 |      0.001 |
| Beer & Liquor              |         -0.234 |      0.013 |   0.242 |   0.893 |             -0.220 |      0.000 |            0.002 |      0.001 |
| Utilities                  |         -0.074 |      0.010 |   0.204 |   0.893 |             -0.064 |      0.177 |            0.001 |      0.001 |
| Electronic Equipment       |         -0.109 |      0.002 |   0.027 |   0.993 |             -0.108 |      0.042 |            0.000 |      0.000 |
| Shipping Containers        |          0.329 |     -0.001 |  -0.009 |   0.993 |              0.329 |      0.000 |            0.000 |      0.000 |
| Petroleum & Gas            |          0.204 |     -0.010 |  -0.109 |   0.952 |              0.194 |      0.044 |            0.001 |      0.000 |
| Business Supplies          |          0.177 |     -0.046 |  -0.926 |   0.527 |              0.131 |      0.012 |            0.038 |      0.013 |
| Defense                    |          0.017 |     -0.047 |  -0.643 |   0.663 |             -0.031 |      0.670 |            0.012 |      0.009 |
| Retail                     |          0.005 |     -0.050 |  -1.063 |   0.470 |             -0.045 |      0.394 |            0.042 |      0.013 |
| Food Products              |         -0.046 |     -0.052 |  -1.462 |   0.350 |             -0.098 |      0.002 |            0.050 |      0.024 |
| Insurance                  |          0.021 |     -0.058 |  -1.287 |   0.350 |             -0.037 |      0.449 |            0.063 |      0.016 |
| Consumer Goods             |         -0.081 |     -0.060 |  -1.365 |   0.350 |             -0.142 |      0.001 |            0.059 |      0.027 |
| Communication              |         -0.106 |     -0.065 |  -1.364 |   0.350 |             -0.171 |      0.000 |            0.073 |      0.024 |
| Metal Mining               |          0.590 |     -0.066 |  -0.817 |   0.573 |              0.524 |      0.000 |            0.021 |      0.010 |
| Chemicals                  |          0.308 |     -0.070 |  -1.392 |   0.350 |              0.238 |      0.000 |            0.073 |      0.021 |
| Pharmaceuticals            |         -0.113 |     -0.082 |  -1.926 |   0.177 |             -0.194 |      0.000 |            0.091 |      0.040 |
| Computers                  |         -0.065 |     -0.084 |  -1.282 |   0.350 |             -0.149 |      0.024 |            0.052 |      0.018 |
| Banking                    |          0.151 |     -0.104 |  -2.086 |   0.135 |              0.047 |      0.404 |            0.193 |      0.032 |
| Steel Works                |          0.708 |     -0.137 |  -2.306 |   0.094 |              0.571 |      0.000 |            0.110 |      0.040 |
| Agriculture                |          0.375 |     -0.162 |  -2.104 |   0.135 |              0.213 |      0.005 |            0.132 |      0.088 |
| Trading                    |          0.193 |     -0.216 |  -4.606 |   0.000 |             -0.023 |      0.636 |            0.669 |      0.133 |
| Precious Metals            |          0.360 |     -0.242 |  -1.454 |   0.350 |              0.118 |      0.495 |            0.083 |      0.080 |
| Coal                       |          0.926 |     -0.290 |  -2.439 |   0.072 |              0.636 |      0.000 |            0.121 |      0.086 |

## B. 49 industries, D x RMW and D x CMA (one interaction at a time)

## Model

For each portfolio $i$, estimated by OLS, one portfolio at a time:

$$
r_{it} = \alpha_i + \beta_i' F_t + \delta_i D_t + \gamma_i \left(D_t \times X_t\right) + \varepsilon_{it},
\qquad D_t = \mathbf{1}\left[\mathrm{VIX}_{t-1} > c\right]
$$

$$
F_t = \left(\mathrm{MktRF}_t,\ \mathrm{SMB}_t,\ \mathrm{HMLO}_t,\ \mathrm{RMW}_t,\ \mathrm{CMA}_t\right)'
$$

- $r_{it}$ is the excess return. HMLO is HML orthogonalised on the other four factors, so the X loading differs from the standard FF5 loading; $\gamma_i$ does not.
- $c$ is the 80th percentile of lagged VIX over the whole sample (value in the data table).
- The X loading is $\beta_{i,X}$ on calm days and $\beta_{i,X} + \gamma_i$ on high-VIX days.
- VIX is lagged one day, so the regime is known before the return is realised.

with $X \in \{\mathrm{RMW}, \mathrm{CMA}\}$.

### 49 industries: joint tests

$$H_0^{\text{zero}}: \gamma_1 = \cdots = \gamma_N = 0 \qquad H_0^{\text{equal}}: \gamma_1 = \cdots = \gamma_N$$

| Interaction   | Null hypothesis   |   Wald statistic |   Restrictions |   Bootstrap p | At 5%   |
|:--------------|:------------------|-----------------:|---------------:|--------------:|:--------|
| D x RMW       | all γ = 0         |          161.300 |             49 |         0.002 | reject  |
| D x RMW       | all γ equal       |          160.300 |             48 |         0.001 | reject  |
| D x CMA       | all γ = 0         |          159.600 |             49 |         0.001 | reject  |
| D x CMA       | all γ equal       |          159.500 |             48 |         0.001 | reject  |

Wald statistics use the HAC covariance across all portfolios. p-values come from a wild cluster bootstrap (clusters = calendar months, 999 draws).

| Interaction   |   Portfolios |   Significant one at a time (t above 1.96 in size) |   Still significant after adjustment (q < 0.10) |
|:--------------|-------------:|---------------------------------------------------:|------------------------------------------------:|
| D x RMW       |           49 |                                                 18 |                                               8 |
| D x CMA       |           49 |                                                  8 |                                               4 |

### 49 industries: fit

| Interaction   |   Mean R² FF5 |   Mean R² FF5+D |   Mean R² with interaction |   Mean ΔR² (pp) |   Max ΔR² (pp) |   Mean partial R² (%) |   Max partial R² (%) |
|:--------------|--------------:|----------------:|---------------------------:|----------------:|---------------:|----------------------:|---------------------:|
| RMW           |        0.5818 |          0.5819 |                     0.5825 |          0.0613 |         0.5333 |                0.1461 |               1.1525 |
| CMA           |        0.5818 |          0.5819 |                     0.5824 |          0.0464 |         0.2995 |                0.1139 |               0.9088 |

### 49 industries, D x RMW: portfolios with q < 0.10, ranked by change

| Portfolio            |   Calm loading |   Change γ |   t (γ) |   q (γ) |   High-VIX loading |   q (high) |   Partial R² (%) |   ΔR² (pp) |
|:---------------------|---------------:|-----------:|--------:|--------:|-------------------:|-----------:|-----------------:|-----------:|
| Precious Metals      |         -0.289 |      0.569 |   3.463 |   0.009 |              0.280 |      0.062 |            0.321 |      0.307 |
| Defense              |          0.106 |      0.344 |   3.902 |   0.002 |              0.450 |      0.000 |            0.446 |      0.333 |
| Electrical Equipment |         -0.097 |      0.287 |   2.409 |   0.098 |              0.190 |      0.065 |            0.605 |      0.182 |
| Beer & Liquor        |          0.562 |      0.182 |   2.775 |   0.054 |              0.744 |      0.000 |            0.244 |      0.141 |
| Consumer Goods       |          0.460 |      0.171 |   3.348 |   0.010 |              0.631 |      0.000 |            0.333 |      0.151 |
| Trading              |         -0.189 |     -0.163 |  -2.601 |   0.076 |             -0.352 |      0.000 |            0.266 |      0.053 |
| Other                |          0.202 |     -0.182 |  -2.459 |   0.098 |              0.020 |      0.773 |            0.244 |      0.103 |
| Entertainment        |         -0.015 |     -0.536 |  -4.522 |   0.000 |             -0.552 |      0.000 |            1.153 |      0.533 |

### 49 industries, D x CMA: portfolios with q < 0.10, ranked by change

| Portfolio   |   Calm loading |   Change γ |   t (γ) |   q (γ) |   High-VIX loading |   q (high) |   Partial R² (%) |   ΔR² (pp) |
|:------------|---------------:|-----------:|--------:|--------:|-------------------:|-----------:|-----------------:|-----------:|
| Defense     |          0.267 |      0.306 |   3.213 |   0.021 |              0.573 |      0.000 |            0.268 |      0.200 |
| Utilities   |          0.494 |      0.274 |   3.654 |   0.006 |              0.768 |      0.000 |            0.587 |      0.299 |
| Apparel     |          0.142 |     -0.202 |  -2.662 |   0.095 |             -0.060 |      0.432 |            0.206 |      0.079 |
| Trading     |          0.196 |     -0.346 |  -3.670 |   0.006 |             -0.151 |      0.108 |            0.909 |      0.180 |

## C. 25 size x B/M portfolios (SMB exposure is partly built into these)

Same model, with $X \in \{\mathrm{SMB}, \mathrm{RMW}, \mathrm{CMA}\}$.

### 25 portfolios: joint tests

$$H_0^{\text{zero}}: \gamma_1 = \cdots = \gamma_N = 0 \qquad H_0^{\text{equal}}: \gamma_1 = \cdots = \gamma_N$$

| Interaction   | Null hypothesis   |   Wald statistic |   Restrictions |   Bootstrap p | At 5%          |
|:--------------|:------------------|-----------------:|---------------:|--------------:|:---------------|
| D x SMB       | all γ = 0         |           47.800 |             25 |         0.131 | fail to reject |
| D x SMB       | all γ equal       |           47.700 |             24 |         0.090 | fail to reject |
| D x RMW       | all γ = 0         |           81.900 |             25 |         0.002 | reject         |
| D x RMW       | all γ equal       |           78.000 |             24 |         0.002 | reject         |
| D x CMA       | all γ = 0         |           79.900 |             25 |         0.003 | reject         |
| D x CMA       | all γ equal       |           73.300 |             24 |         0.003 | reject         |

Wald statistics use the HAC covariance across all portfolios. p-values come from a wild cluster bootstrap (clusters = calendar months, 999 draws).

| Interaction   |   Portfolios |   Significant one at a time (t above 1.96 in size) |   Still significant after adjustment (q < 0.10) |
|:--------------|-------------:|---------------------------------------------------:|------------------------------------------------:|
| D x SMB       |           25 |                                                  2 |                                               0 |
| D x RMW       |           25 |                                                 10 |                                              10 |
| D x CMA       |           25 |                                                  8 |                                               7 |

### 25 portfolios: fit

| Interaction   |   Mean R² FF5 |   Mean R² FF5+D |   Mean R² with interaction |   Mean ΔR² (pp) |   Max ΔR² (pp) |   Mean partial R² (%) |   Max partial R² (%) |
|:--------------|--------------:|----------------:|---------------------------:|----------------:|---------------:|----------------------:|---------------------:|
| SMB           |        0.9178 |          0.9179 |                     0.9179 |          0.0046 |         0.0225 |                0.0568 |               0.2295 |
| RMW           |        0.9178 |          0.9179 |                     0.9180 |          0.0194 |         0.1083 |                0.2402 |               1.2569 |
| CMA           |        0.9178 |          0.9179 |                     0.9180 |          0.0128 |         0.0492 |                0.1707 |               0.7282 |

### 25 portfolios, D x SMB: portfolios with q < 0.10, ranked by change

None.

### 25 portfolios, D x RMW: portfolios with q < 0.10, ranked by change

| Portfolio   |   Calm loading |   Change γ |   t (γ) |   q (γ) |   High-VIX loading |   q (high) |   Partial R² (%) |   ΔR² (pp) |
|:------------|---------------:|-----------:|--------:|--------:|-------------------:|-----------:|-----------------:|-----------:|
| ME1 BM3     |         -0.164 |      0.155 |   3.103 |   0.016 |             -0.009 |      0.864 |            0.935 |      0.084 |
| ME3 BM4     |          0.175 |      0.095 |   2.667 |   0.032 |              0.270 |      0.000 |            0.455 |      0.032 |
| ME4 BM3     |          0.140 |      0.094 |   2.372 |   0.049 |              0.234 |      0.000 |            0.363 |      0.037 |
| ME5 BM2     |          0.088 |      0.094 |   2.684 |   0.032 |              0.183 |      0.000 |            0.486 |      0.043 |
| ME4 BM4     |          0.155 |      0.085 |   2.434 |   0.049 |              0.240 |      0.000 |            0.284 |      0.028 |
| SMALL HiBM  |         -0.018 |      0.078 |   2.716 |   0.032 |              0.059 |      0.025 |            0.211 |      0.023 |
| ME1 BM4     |         -0.008 |      0.073 |   2.394 |   0.049 |              0.065 |      0.016 |            0.274 |      0.019 |
| BIG LoBM    |          0.083 |      0.035 |   2.107 |   0.088 |              0.118 |      0.000 |            0.189 |      0.005 |
| ME3 BM1     |         -0.341 |     -0.095 |  -3.217 |   0.016 |             -0.436 |      0.000 |            0.353 |      0.024 |
| ME4 BM1     |         -0.268 |     -0.184 |  -4.381 |   0.000 |             -0.452 |      0.000 |            1.257 |      0.108 |

### 25 portfolios, D x CMA: portfolios with q < 0.10, ranked by change

| Portfolio   |   Calm loading |   Change γ |   t (γ) |   q (γ) |   High-VIX loading |   q (high) |   Partial R² (%) |   ΔR² (pp) |
|:------------|---------------:|-----------:|--------:|--------:|-------------------:|-----------:|-----------------:|-----------:|
| ME1 BM3     |          0.126 |      0.118 |   2.289 |   0.082 |              0.244 |      0.000 |            0.411 |      0.037 |
| ME5 BM2     |          0.148 |      0.112 |   2.473 |   0.082 |              0.260 |      0.000 |            0.522 |      0.046 |
| ME2 BM3     |          0.179 |      0.069 |   2.672 |   0.063 |              0.248 |      0.000 |            0.250 |      0.012 |
| BIG LoBM    |         -0.308 |      0.069 |   3.765 |   0.002 |             -0.239 |      0.000 |            0.555 |      0.015 |
| ME3 BM2     |          0.019 |     -0.075 |  -2.274 |   0.082 |             -0.056 |      0.085 |            0.258 |      0.016 |
| ME4 BM1     |         -0.378 |     -0.099 |  -2.344 |   0.082 |             -0.477 |      0.000 |            0.276 |      0.024 |
| ME3 BM1     |         -0.438 |     -0.157 |  -4.233 |   0.001 |             -0.595 |      0.000 |            0.728 |      0.049 |
