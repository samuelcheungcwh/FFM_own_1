# Step 4: quantile regression with the VIX regime (Size/BM 25, daily 1990-01 to 2026-09, bootstrap 500 draws)

## Model

For each portfolio $i$ and quantile $\tau \in \{0.05, 0.25, 0.50, 0.75, 0.95\}$:

$$
Q_\tau(r_{it} \mid F_t, D_t) = \alpha_i(\tau) + b_i(\tau)' F_t + \delta_i(\tau) D_t + \gamma_i(\tau)\, D_t \mathrm{SMB}_t,
\qquad D_t = \mathbf{1}[\mathrm{VIX}_{t-1} > c]
$$

$F_t = (\mathrm{MktRF}_t, \mathrm{SMB}_t, \mathrm{HMLO}_t, \mathrm{RMW}_t, \mathrm{CMA}_t)'$, and $\beta_i(\tau)$ is the SMB element of $b_i(\tau)$.
$c$ is the 80th percentile of lagged VIX over the whole sample. HMLO is HML orthogonalised on the other four factors, so
$\beta_i(\tau)$ differs from the standard FF5 SMB loading; $\gamma_i(\tau)$ does not.

p-values and standard errors come from a bootstrap that resamples blocks of 21 trading days. N = 25 portfolios, T = 9,250 days, of which 1,847 are high-VIX (cut-off c = 24.17). The smallest possible p is 0.002.

| Column | Meaning |
|---|---|
| Joint p | Bootstrap p-value for the null holding in every portfolio at once (sum of squared t, or of Wald statistics) |
| t > 1.96, t < -1.96 | Number of portfolios above or below the unadjusted 5% critical value |
| q < 0.10 | Number of portfolios still significant after Benjamini-Hochberg adjustment |

## Table 1a. Is the SMB slope unchanged on high-VIX days?

$H_0: \gamma_i(\tau) = 0 \ \forall i$

| Quantile   |   Joint p |   t > 1.96 |   t < -1.96 |   q < 0.10 |
|:-----------|----------:|-----------:|------------:|-----------:|
| 0.05       |     0.880 |          0 |           0 |          0 |
| 0.25       |     0.557 |          1 |           0 |          0 |
| 0.50       |     0.228 |          2 |           0 |          0 |
| 0.75       |     0.303 |          0 |           1 |          0 |
| 0.95       |     0.054 |          0 |           2 |          1 |

## Table 1b. Is the quantile intercept unchanged on high-VIX days?

$H_0: \delta_i(\tau) = 0 \ \forall i$

| Quantile   |   Joint p |   t > 1.96 |   t < -1.96 |   q < 0.10 |
|:-----------|----------:|-----------:|------------:|-----------:|
| 0.05       |     0.002 |          0 |          25 |         25 |
| 0.25       |     0.002 |          0 |          24 |         25 |
| 0.50       |     0.014 |          3 |           2 |          1 |
| 0.75       |     0.002 |         25 |           0 |         25 |
| 0.95       |     0.002 |         25 |           0 |         25 |

## Table 2. Slope equality across all five quantiles

$H_0$: the slope is the same at $\tau$ = 0.05, 0.25, 0.50, 0.75 and 0.95, for every $i$. Wald statistic with 4 restrictions per portfolio, bootstrap covariance (as in step 3, Table 4).

| Slope                    |   Joint p |   q < 0.10 |
|:-------------------------|----------:|-----------:|
| Calm-day SMB slope β     |     0.002 |         11 |
| High-VIX shift γ         |     0.204 |          4 |
| High-VIX SMB slope β + γ |     0.289 |          1 |

## Table 3. Differences between quantiles

$H_0$: the difference is zero for every $i$.

| Difference                   |   Joint p |   t > 1.96 |   t < -1.96 |   q < 0.10 |
|:-----------------------------|----------:|-----------:|------------:|-----------:|
| γ(0.95) − γ(0.05)            |     0.122 |          0 |           3 |          1 |
| γ(0.75) − γ(0.25)            |     0.170 |          0 |           1 |          1 |
| β(0.95) − β(0.05), calm days |     0.012 |          7 |           0 |          6 |

## Table 4. QR shift against OLS shift

$H_0: \gamma_i(\tau) = \gamma_i^{OLS} \ \forall i$

| Quantile   |   Joint p |   q < 0.10 |
|:-----------|----------:|-----------:|
| 0.05       |     0.739 |          0 |
| 0.25       |     0.080 |          1 |
| 0.50       |     0.216 |          0 |
| 0.75       |     0.866 |          0 |
| 0.95       |     0.012 |          4 |

## Table 5. Fit: adjusted pseudo R², average across portfolios

Koenker and Machado (1999) $R^1(\tau)$ with a degrees-of-freedom adjustment (step 3 Table 5 reports it unadjusted, so the FF5 column differs slightly). pp = percentage points. These are descriptive, not tests.

| Quantile   |    FF5 |    + D |   + D, D×SMB |   Gain from D (pp) |   Gain from D×SMB (pp) |
|:-----------|-------:|-------:|-------------:|-------------------:|-----------------------:|
| 0.05       | 0.7373 | 0.7447 |       0.7447 |              0.736 |                  0.005 |
| 0.25       | 0.7168 | 0.7183 |       0.7183 |              0.152 |                  0.002 |
| 0.50       | 0.7040 | 0.7040 |       0.7041 |              0.002 |                  0.003 |
| 0.75       | 0.7023 | 0.7042 |       0.7042 |              0.185 |                  0.006 |
| 0.95       | 0.7133 | 0.7228 |       0.7231 |              0.955 |                  0.029 |

## Table 6. Ten portfolios with the largest absolute t for γ(0.95) − γ(0.05)

Picked after estimation. OLS γ has absolute t above 1.96 in 2 of 25 portfolios.

| Portfolio   |   γ(0.05) |   γ(0.50) |   γ(0.95) |   Difference |     t |     q |   OLS γ |   OLS t |
|:------------|----------:|----------:|----------:|-------------:|------:|------:|--------:|--------:|
| ME5 BM4     |     0.025 |    -0.028 |    -0.214 |       -0.240 | -3.23 | 0.031 |  -0.067 |   -2.36 |
| ME2 BM5     |     0.066 |     0.052 |    -0.055 |       -0.121 | -2.45 | 0.180 |   0.029 |    1.23 |
| ME5 BM2     |     0.039 |    -0.033 |    -0.069 |       -0.108 | -2.14 | 0.272 |  -0.036 |   -1.97 |
| ME1 BM2     |     0.061 |     0.035 |    -0.093 |       -0.154 | -1.75 | 0.377 |   0.010 |    0.29 |
| ME4 BM2     |     0.014 |     0.018 |    -0.073 |       -0.086 | -1.73 | 0.377 |   0.012 |    0.49 |
| ME5 BM3     |    -0.013 |    -0.005 |    -0.116 |       -0.102 | -1.69 | 0.377 |  -0.032 |   -1.16 |
| ME4 BM4     |     0.001 |     0.057 |    -0.088 |       -0.088 | -1.31 | 0.672 |   0.024 |    0.69 |
| ME2 BM3     |     0.006 |     0.001 |    -0.058 |       -0.064 | -1.24 | 0.672 |  -0.017 |   -0.72 |
| ME1 BM3     |    -0.012 |    -0.005 |    -0.063 |       -0.051 | -0.97 | 0.803 |  -0.019 |   -0.55 |
| ME2 BM2     |    -0.025 |    -0.009 |    -0.064 |       -0.039 | -0.88 | 0.803 |  -0.027 |   -1.20 |

## Figures

![Tail difference in the high-VIX shift](fig_forest_q95_minus_q05.png)

![Quantile shift against OLS](fig_gamma_tau_vs_ols.png)
