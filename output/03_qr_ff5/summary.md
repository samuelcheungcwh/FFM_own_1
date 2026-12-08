# Step 3: quantile regression on plain FF5 (Industry 49, daily 1990-01 to 2026-09, bootstrap 500 draws)

## Model

For each portfolio $i$ and quantile $\tau \in \{0.05, 0.25, 0.50, 0.75, 0.95\}$:

$$
Q_\tau(r_{it} \mid F_t) = \alpha_i(\tau) + \beta_i(\tau)' F_t,
\qquad F_t = (\mathrm{MktRF}_t, \mathrm{SMB}_t, \mathrm{HMLO}_t, \mathrm{RMW}_t, \mathrm{CMA}_t)'
$$

$r_{it}$ is the daily return in excess of the risk-free rate. Data: Kenneth French Data Library.

For each factor $k$, over all $N$ portfolios jointly:

$$
\text{Table 1: } H_0: \beta_{ik}(\tau_{high}) - \beta_{ik}(\tau_{low}) = 0 \ \forall i
\qquad
\text{Table 2: } H_0: \beta_{ik}(\tau) - \beta_{ik}^{OLS} = 0 \ \forall i
$$

p-values come from a bootstrap that resamples blocks of 21 trading days.

## Table 1. Does each loading differ across quantiles?

| Factor   | p, 95-05   | p, 75-25   | q<0.10, 95-05   | q<0.10, 75-25   |
|:---------|:-----------|:-----------|:----------------|:----------------|
| Mkt-RF   | 0.020      | 0.010      | 0               | 3               |
| SMB      | 0.495      | 0.699      | 1               | 0               |
| HMLO     | 0.044      | 0.208      | 0               | 0               |
| RMW      | 0.144      | 0.202      | 0               | 0               |
| CMA      | 0.589      | 0.128      | 0               | 2               |

| Column | Meaning |
|---|---|
| p, 95-05 | Joint bootstrap p-value for $H_0: \beta_{ik}(0.95) - \beta_{ik}(0.05) = 0$ for all $i$ |
| p, 75-25 | Same for $\beta_{ik}(0.75) - \beta_{ik}(0.25)$ |
| q<0.10 | Number of portfolios still significant one at a time after Benjamini-Hochberg adjustment |

![Tail difference in each loading](fig_spread_by_factor.png)

## Table 2. QR loading = OLS loading for every portfolio? Joint bootstrap p

| factor   |   0.05 |   0.25 |   0.5 |   0.75 |   0.95 |
|:---------|-------:|-------:|------:|-------:|-------:|
| Mkt-RF   |  0.146 |  0.004 | 0.002 |  0.002 |  0.002 |
| SMB      |  0.325 |  0.048 | 0.002 |  0.046 |  0.361 |
| HMLO     |  0.082 |  0.006 | 0.002 |  0.018 |  0.046 |
| RMW      |  0.463 |  0.002 | 0.002 |  0.002 |  0.004 |
| CMA      |  0.174 |  0.004 | 0.002 |  0.002 |  0.621 |

## Table 3. Number of portfolios whose QR loading differs from OLS (q < 0.10)

| factor   |   0.05 |   0.25 |   0.5 |   0.75 |   0.95 |
|:---------|-------:|-------:|------:|-------:|-------:|
| Mkt-RF   |      0 |      5 |    13 |      7 |      9 |
| SMB      |      0 |      4 |     8 |      0 |      0 |
| HMLO     |      1 |      1 |    13 |      1 |      2 |
| RMW      |      0 |      8 |    24 |      9 |      1 |
| CMA      |      1 |      3 |    17 |      9 |      0 |

## Table 4. Slope equality across all five quantiles

For each factor $k$:

$$H_0: \beta_{ik}(0.05) = \beta_{ik}(0.25) = \beta_{ik}(0.50) = \beta_{ik}(0.75) = \beta_{ik}(0.95) \quad \forall i$$

Each portfolio gets a Wald statistic (4 restrictions, bootstrap covariance). The joint statistic is their sum, with a
bootstrap p-value. q is the Benjamini-Hochberg adjusted chi-square p-value of each portfolio. This is a bootstrap,
multi-portfolio version of the Koenker-Bassett (1982) slope equality test.

| Factor   | Joint p   | Portfolios with q<0.10   |
|:---------|:----------|:-------------------------|
| Mkt-RF   | 0.002     | 16                       |
| SMB      | 0.046     | 6                        |
| HMLO     | 0.030     | 4                        |
| RMW      | 0.002     | 17                       |
| CMA      | 0.002     | 4                        |

## Table 5. Fit: quantile regression against OLS slopes

Koenker and Machado (1999), with $\rho_\tau(u) = u(\tau - \mathbf{1}[u<0])$:

$$R^1(\tau) = 1 - \frac{\sum_t \rho_\tau\left(r_{it} - \hat Q_\tau(r_{it} \mid F_t)\right)}{\sum_t \rho_\tau\left(r_{it} - \hat q_\tau\right)}$$

$\hat q_\tau$ is the unconditional quantile. Values are averages across portfolios.

| Column | Meaning |
|---|---|
| OLS adj. R² | Usual adjusted R² of the OLS regression (squared errors). Shown for reference; **not comparable** with pseudo R² |
| QR pseudo R² | $R^1$ of the quantile regression |
| OLS slopes, pseudo R² | Same measure using the OLS slopes, with only the intercept moved to quantile $\tau$ |
| Gain from QR | Difference of the two pseudo R², in percentage points. In sample it cannot be negative before rounding, because QR minimises this loss |

| Quantile   | OLS adj. R²   | QR pseudo R²   | OLS slopes, pseudo R²   | Gain from QR (pp)   | Largest gain (pp)   | Industry with largest gain   |
|:-----------|:--------------|:---------------|:------------------------|:--------------------|:--------------------|:-----------------------------|
| 0.05       | 0.582         | 0.3805         | 0.3793                  | 0.12                | 0.29                | Beer & Liquor                |
| 0.25       | 0.582         | 0.3720         | 0.3711                  | 0.09                | 0.33                | Banking                      |
| 0.50       | 0.582         | 0.3625         | 0.3610                  | 0.15                | 0.55                | Banking                      |
| 0.75       | 0.582         | 0.3569         | 0.3560                  | 0.10                | 0.42                | Computers                    |
| 0.95       | 0.582         | 0.3564         | 0.3548                  | 0.16                | 0.54                | Insurance                    |

## SMB loadings by quantile

Portfolios with q<0.10 for SMB in the slope equality test (Table 4).

![SMB loadings by quantile](fig_selected_vs_ols.png)
