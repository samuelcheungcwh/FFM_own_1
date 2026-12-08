# Step 3: quantile regression on plain FF5 (Size/BM 25, daily 1990-01 to 2026-09, bootstrap 500 draws)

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
| Mkt-RF   | 0.112      | 0.080      | 0               | 0               |
| SMB      | 0.182      | 0.709      | 1               | 0               |
| HMLO     | 0.150      | 0.044      | 1               | 1               |
| RMW      | 0.381      | 0.176      | 0               | 0               |
| CMA      | 0.942      | 0.184      | 0               | 0               |

| Column | Meaning |
|---|---|
| p, 95-05 | Joint bootstrap p-value for $H_0: \beta_{ik}(0.95) - \beta_{ik}(0.05) = 0$ for all $i$ |
| p, 75-25 | Same for $\beta_{ik}(0.75) - \beta_{ik}(0.25)$ |
| q<0.10 | Number of portfolios still significant one at a time after Benjamini-Hochberg adjustment |

![Tail difference in each loading](fig_spread_by_factor.png)

## Table 2. QR loading = OLS loading for every portfolio? Joint bootstrap p

| factor   |   0.05 |   0.25 |   0.5 |   0.75 |   0.95 |
|:---------|-------:|-------:|------:|-------:|-------:|
| Mkt-RF   |  0.062 |  0.004 | 0.002 |  0.204 |  0.074 |
| SMB      |  0.038 |  0.044 | 0.004 |  0.010 |  0.144 |
| HMLO     |  0.056 |  0.002 | 0.002 |  0.002 |  0.022 |
| RMW      |  0.395 |  0.040 | 0.024 |  0.034 |  0.283 |
| CMA      |  0.086 |  0.002 | 0.002 |  0.002 |  0.048 |

## Table 3. Number of portfolios whose QR loading differs from OLS (q < 0.10)

| factor   |   0.05 |   0.25 |   0.5 |   0.75 |   0.95 |
|:---------|-------:|-------:|------:|-------:|-------:|
| Mkt-RF   |      0 |      7 |     4 |      0 |      0 |
| SMB      |      2 |      0 |     8 |      2 |      1 |
| HMLO     |      1 |      7 |     6 |      4 |      2 |
| RMW      |      0 |      1 |     3 |      2 |      0 |
| CMA      |      1 |     12 |    12 |      1 |      0 |

## Table 4. Slope equality across all five quantiles

For each factor $k$:

$$H_0: \beta_{ik}(0.05) = \beta_{ik}(0.25) = \beta_{ik}(0.50) = \beta_{ik}(0.75) = \beta_{ik}(0.95) \quad \forall i$$

Each portfolio gets a Wald statistic (4 restrictions, bootstrap covariance). The joint statistic is their sum, with a
bootstrap p-value. q is the Benjamini-Hochberg adjusted chi-square p-value of each portfolio. This is a bootstrap,
multi-portfolio version of the Koenker-Bassett (1982) slope equality test.

| Factor   | Joint p   | Portfolios with q<0.10   |
|:---------|:----------|:-------------------------|
| Mkt-RF   | 0.002     | 4                        |
| SMB      | 0.008     | 3                        |
| HMLO     | 0.002     | 7                        |
| RMW      | 0.078     | 1                        |
| CMA      | 0.002     | 6                        |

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

| Quantile   | OLS adj. R²   | QR pseudo R²   | OLS slopes, pseudo R²   | Gain from QR (pp)   | Largest gain (pp)   | Portfolio with largest gain   |
|:-----------|:--------------|:---------------|:------------------------|:--------------------|:--------------------|:------------------------------|
| 0.05       | 0.918         | 0.7374         | 0.7368                  | 0.06                | 0.35                | ME5 BM2                       |
| 0.25       | 0.918         | 0.7169         | 0.7163                  | 0.06                | 0.22                | ME5 BM4                       |
| 0.50       | 0.918         | 0.7042         | 0.7034                  | 0.08                | 0.27                | ME5 BM4                       |
| 0.75       | 0.918         | 0.7025         | 0.7020                  | 0.05                | 0.15                | SMALL HiBM                    |
| 0.95       | 0.918         | 0.7134         | 0.7126                  | 0.08                | 0.22                | ME1 BM2                       |

## Largest QR vs OLS differences

Picked after estimation, so these are illustrations, not tests.

![Largest QR vs OLS differences](fig_selected_vs_ols.png)
