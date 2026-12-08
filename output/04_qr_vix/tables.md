# Step 4: quantile regression with the VIX regime (Industry 49, daily 1990-01 to 2026-09, bootstrap 500 draws)

## Model

For each portfolio $i$ and quantile $\tau \in \{0.05, 0.25, 0.50, 0.75, 0.95\}$:

$$
Q_\tau(r_{it} \mid F_t, D_t) = \alpha_i(\tau) + b_i(\tau)' F_t + \delta_i(\tau) D_t + \gamma_i(\tau)\, D_t \mathrm{SMB}_t,
\qquad D_t = \mathbf{1}[\mathrm{VIX}_{t-1} > c]
$$

$F_t = (\mathrm{MktRF}_t, \mathrm{SMB}_t, \mathrm{HMLO}_t, \mathrm{RMW}_t, \mathrm{CMA}_t)'$, and $\beta_i(\tau)$ is the SMB element of $b_i(\tau)$.
$c$ is the 80th percentile of lagged VIX over the whole sample. HMLO is HML orthogonalised on the other four factors, so
$\beta_i(\tau)$ differs from the standard FF5 SMB loading; $\gamma_i(\tau)$ does not.

p-values and standard errors come from a bootstrap that resamples blocks of 21 trading days. N = 49 portfolios, T = 9,250 days, of which 1,847 are high-VIX (cut-off c = 24.17). The smallest possible p is 0.002.

| Column | Meaning |
|---|---|
| Joint p | Bootstrap p-value for the null holding in every portfolio at once (sum of squared t, or of Wald statistics) |
| t > 1.96, t < -1.96 | Number of portfolios above or below the unadjusted 5% critical value |
| q < 0.10 | Number of portfolios still significant after Benjamini-Hochberg adjustment |

## Table 1a. Is the SMB slope unchanged on high-VIX days?

$H_0: \gamma_i(\tau) = 0 \ \forall i$

| Quantile   |   Joint p |   t > 1.96 |   t < -1.96 |   q < 0.10 |
|:-----------|----------:|-----------:|------------:|-----------:|
| 0.05       |     0.012 |          5 |           0 |          2 |
| 0.25       |     0.002 |         13 |           2 |         12 |
| 0.50       |     0.002 |         13 |           1 |         12 |
| 0.75       |     0.004 |          8 |           3 |          5 |
| 0.95       |     0.014 |          1 |           6 |          1 |

## Table 1b. Is the quantile intercept unchanged on high-VIX days?

$H_0: \delta_i(\tau) = 0 \ \forall i$

| Quantile   |   Joint p |   t > 1.96 |   t < -1.96 |   q < 0.10 |
|:-----------|----------:|-----------:|------------:|-----------:|
| 0.05       |     0.002 |          0 |          49 |         49 |
| 0.25       |     0.002 |          0 |          49 |         49 |
| 0.50       |     0.389 |          1 |           3 |          0 |
| 0.75       |     0.002 |         49 |           0 |         49 |
| 0.95       |     0.002 |         49 |           0 |         49 |

## Table 2. Slope equality across all five quantiles

$H_0$: the slope is the same at $\tau$ = 0.05, 0.25, 0.50, 0.75 and 0.95, for every $i$. Wald statistic with 4 restrictions per portfolio, bootstrap covariance (as in step 3, Table 4).

| Slope                    |   Joint p |   q < 0.10 |
|:-------------------------|----------:|-----------:|
| Calm-day SMB slope β     |     0.002 |          5 |
| High-VIX shift γ         |     0.353 |          2 |
| High-VIX SMB slope β + γ |     0.591 |          1 |

## Table 3. Differences between quantiles

$H_0$: the difference is zero for every $i$.

| Difference                   |   Joint p |   t > 1.96 |   t < -1.96 |   q < 0.10 |
|:-----------------------------|----------:|-----------:|------------:|-----------:|
| γ(0.95) − γ(0.05)            |     0.022 |          0 |           4 |          1 |
| γ(0.75) − γ(0.25)            |     0.166 |          0 |           5 |          0 |
| β(0.95) − β(0.05), calm days |     0.028 |          6 |           1 |          1 |

## Table 4. QR shift against OLS shift

$H_0: \gamma_i(\tau) = \gamma_i^{OLS} \ \forall i$

| Quantile   |   Joint p |   q < 0.10 |
|:-----------|----------:|-----------:|
| 0.05       |     0.481 |          0 |
| 0.25       |     0.094 |          0 |
| 0.50       |     0.230 |          1 |
| 0.75       |     0.826 |          0 |
| 0.95       |     0.020 |          1 |

## Table 5. Fit: adjusted pseudo R², average across portfolios

Koenker and Machado (1999) $R^1(\tau)$ with a degrees-of-freedom adjustment (step 3 Table 5 reports it unadjusted, so the FF5 column differs slightly). pp = percentage points. These are descriptive, not tests.

| Quantile   |    FF5 |    + D |   + D, D×SMB |   Gain from D (pp) |   Gain from D×SMB (pp) |
|:-----------|-------:|-------:|-------------:|-------------------:|-----------------------:|
| 0.05       | 0.3802 | 0.3970 |       0.3975 |              1.685 |                  0.049 |
| 0.25       | 0.3717 | 0.3749 |       0.3752 |              0.317 |                  0.030 |
| 0.50       | 0.3621 | 0.3621 |       0.3624 |             -0.001 |                  0.030 |
| 0.75       | 0.3566 | 0.3596 |       0.3598 |              0.300 |                  0.027 |
| 0.95       | 0.3561 | 0.3735 |       0.3740 |              1.742 |                  0.053 |

## Table 6. Link to step 3

$H_0$: the row quantity is zero for every $i$.

| SMB slope, τ = 0.95 minus 0.05   |   Joint p |   t > 1.96 |   t < -1.96 |   q < 0.10 |   Negative estimates |
|:---------------------------------|----------:|-----------:|------------:|-----------:|---------------------:|
| Plain FF5 (step 3)               |     0.495 |          0 |           2 |          1 |                   24 |
| Calm days                        |     0.028 |          6 |           1 |          1 |                    7 |
| High-VIX days                    |     0.359 |          0 |           2 |          0 |                   36 |
| Calm days minus plain            |     0.020 |          8 |           0 |          0 |                    3 |
| High-VIX minus calm days         |     0.022 |          0 |           4 |          1 |                   41 |

## Table 7. Ten portfolios with the largest absolute t for γ(0.95) − γ(0.05)

Picked after estimation. OLS γ has absolute t above 1.96 in 14 of 49 portfolios.

| Portfolio                  |   γ(0.05) |   γ(0.50) |   γ(0.95) |   Difference |     t |     q |   OLS γ |   OLS t |
|:---------------------------|----------:|----------:|----------:|-------------:|------:|------:|--------:|--------:|
| Trading                    |     0.007 |    -0.207 |    -0.434 |       -0.441 | -3.88 | 0.005 |  -0.216 |   -4.79 |
| Beer & Liquor              |     0.192 |    -0.003 |    -0.203 |       -0.396 | -2.53 | 0.279 |   0.013 |    0.24 |
| Precious Metals            |     0.118 |    -0.217 |    -0.703 |       -0.821 | -2.05 | 0.364 |  -0.242 |   -1.41 |
| Entertainment              |     0.672 |     0.299 |     0.295 |       -0.378 | -2.00 | 0.364 |   0.370 |    3.74 |
| Electrical Equipment       |     0.102 |     0.063 |    -0.184 |       -0.285 | -1.91 | 0.364 |   0.021 |    0.28 |
| Medical Equipment          |     0.085 |     0.054 |    -0.133 |       -0.218 | -1.91 | 0.364 |   0.036 |    0.87 |
| Shipbuilding & Rail Equip. |     0.097 |     0.156 |    -0.229 |       -0.326 | -1.90 | 0.364 |   0.016 |    0.20 |
| Construction               |     0.222 |     0.151 |    -0.109 |       -0.331 | -1.88 | 0.364 |   0.143 |    2.44 |
| Other                      |     0.050 |     0.063 |    -0.218 |       -0.268 | -1.82 | 0.375 |   0.019 |    0.29 |
| Banking                    |    -0.031 |    -0.083 |    -0.245 |       -0.214 | -1.74 | 0.380 |  -0.104 |   -2.02 |

## Figures

![Tail difference in the high-VIX shift](fig_forest_q95_minus_q05.png)

![Quantile shift against OLS](fig_gamma_tau_vs_ols.png)
