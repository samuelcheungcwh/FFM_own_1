# Step 2: OLS with a VIX regime interaction on SMB, 49 industries

## Data

| Item | Description |
|---|---|
| Portfolio returns | 49 industry portfolios (appendix: 25 size x B/M), value-weighted, daily, Kenneth French Data Library |
| Factors and risk-free rate | Fama-French five factors, daily, same source |
| VIX | Daily close, FRED series VIXCLS |
| Sample | 1990-01-03 to 2026-09-30, T = 9250 trading days |
| Dependent variable | Portfolio return minus the risk-free rate, in % per day |
| High-VIX days | D = 1 on 1847 days (20.0% of the sample), cut-off c = 24.17 (80th percentile) |

## Model

For each portfolio $i$, estimated by OLS, one portfolio at a time:

$$
r_{it} = \alpha_i + \beta_i' F_t + \delta_i D_t + \gamma_i \left(D_t \times \mathrm{SMB}_t\right) + \varepsilon_{it},
\qquad D_t = \mathbf{1}\left[\mathrm{VIX}_{t-1} > c\right]
$$

$$
F_t = \left(\mathrm{MktRF}_t,\ \mathrm{SMB}_t,\ \mathrm{HMLO}_t,\ \mathrm{RMW}_t,\ \mathrm{CMA}_t\right)'
$$

- $r_{it}$ is the excess return. HMLO is HML orthogonalised on the other four factors, so the SMB loading differs from the standard FF5 loading; $\gamma_i$ does not.
- $c$ is the 80th percentile of lagged VIX over the whole sample (value in the data table).
- The SMB loading is $\beta_{i,SMB}$ on calm days and $\beta_{i,SMB} + \gamma_i$ on high-VIX days.
- VIX is lagged one day, so the regime is known before the return is realised.

## Joint tests across the 49 industries

$$H_0^{\text{zero}}: \gamma_1 = \cdots = \gamma_N = 0 \qquad H_0^{\text{equal}}: \gamma_1 = \cdots = \gamma_N$$

| Interaction   | Null hypothesis   |   Wald statistic |   Restrictions |   Bootstrap p | At 5%   |
|:--------------|:------------------|-----------------:|---------------:|--------------:|:--------|
| D x SMB       | all γ = 0         |          249.000 |             49 |         0.001 | reject  |
| D x SMB       | all γ equal       |          236.900 |             48 |         0.001 | reject  |

Wald statistics use the HAC covariance across all portfolios. p-values come from a wild cluster bootstrap (clusters = calendar months, 999 draws).

| Interaction   |   Portfolios |   Significant one at a time (t above 1.96 in size) |   Still significant after adjustment (q < 0.10) |
|:--------------|-------------:|---------------------------------------------------:|------------------------------------------------:|
| D x SMB       |           49 |                                                 14 |                                              11 |

## Model fit

| Interaction   |   Mean R² FF5 |   Mean R² FF5+D |   Mean R² with interaction |   Mean ΔR² (pp) |   Max ΔR² (pp) |   Mean partial R² (%) |   Max partial R² (%) |
|:--------------|--------------:|----------------:|---------------------------:|----------------:|---------------:|----------------------:|---------------------:|
| SMB           |        0.5818 |          0.5819 |                     0.5823 |          0.0437 |         0.3649 |                0.1133 |               0.7887 |

## 10 industries with the largest change in SMB exposure

Ranked by the size of γ, either sign. All 49 are in `appendix.md`.

| Portfolio           |   Calm loading |   Change γ |   t (γ) |   q (γ) |   High-VIX loading |   q (high) |   Partial R² (%) |   ΔR² (pp) |
|:--------------------|---------------:|-----------:|--------:|--------:|-------------------:|-----------:|-----------------:|-----------:|
| Entertainment       |          0.102 |      0.370 |   3.664 |   0.006 |              0.472 |      0.000 |            0.789 |      0.365 |
| Coal                |          0.926 |     -0.290 |  -2.439 |   0.072 |              0.636 |      0.000 |            0.121 |      0.086 |
| Textiles            |          0.826 |      0.286 |   3.103 |   0.019 |              1.113 |      0.000 |            0.487 |      0.216 |
| Precious Metals     |          0.360 |     -0.242 |  -1.454 |   0.350 |              0.118 |      0.495 |            0.083 |      0.080 |
| Real Estate         |          0.764 |      0.217 |   3.114 |   0.019 |              0.981 |      0.000 |            0.455 |      0.152 |
| Trading             |          0.193 |     -0.216 |  -4.606 |   0.000 |             -0.023 |      0.636 |            0.669 |      0.133 |
| Fabricated Products |          0.983 |      0.216 |   2.721 |   0.045 |              1.199 |      0.000 |            0.202 |      0.096 |
| Agriculture         |          0.375 |     -0.162 |  -2.104 |   0.135 |              0.213 |      0.005 |            0.132 |      0.088 |
| Apparel             |          0.435 |      0.156 |   2.617 |   0.054 |              0.590 |      0.000 |            0.232 |      0.089 |
| Rubber & Plastics   |          0.388 |      0.155 |   3.271 |   0.017 |              0.543 |      0.000 |            0.333 |      0.122 |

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

![10 largest changes in SMB exposure](fig_forest_SMB.png)
