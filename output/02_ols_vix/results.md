# Step 2 results: does the VIX regime change factor loadings? (49 industries, daily 1990-2026)

Model for each industry and each X in {SMB, RMW, CMA}: `r = a + b'FF5 + d D + g D X + e`, D = 1 if the previous day's VIX close is above 25 (17% of days).
gamma = change in the loading on X on those days. The 25 size x B/M portfolios are not used as a main result: their SMB and HML loadings are built
into the portfolios, so a change in them is partly mechanical (their results are in `summary.md`, secondary).

## Table 1. Joint evidence and fit

| Interaction   |   Joint Wald, all gamma = 0 (df 49) | Bootstrap p   | Industries with |t|>1.96 (chance: 5% = 2.5 of 49)   | R2                 | Adj. R2            |
|:--------------|------------------------------------:|:--------------|:----------------------------------------------------|:-------------------|:-------------------|
| VIX x SMB     |                                 215 | <=0.001       | 31% (15)                                            | 0.5824 (+0.057 pp) | 0.5821 (+0.048 pp) |
| VIX x RMW     |                                 188 | <=0.001       | 18% (9)                                             | 0.5825 (+0.064 pp) | 0.5822 (+0.055 pp) |
| VIX x CMA     |                                 178 | <=0.001       | 22% (11)                                            | 0.5824 (+0.053 pp) | 0.5820 (+0.044 pp) |

- Joint Wald: do the 49 gammas jointly differ from zero? Bootstrap p: wild cluster bootstrap by calendar month (999 draws), robust to there being only about 10 high-VIX episodes.
- R2 and adjusted R2 are averages over the 49 industries. FF5 alone: R2 0.5818, adjusted R2 0.5816. Brackets: gain in percentage points.
- Reading: the loadings clearly do change (far more than 2.5 industries would by chance), but fit improves by only about 0.05 percentage points.

## Figure 1. Industries with the lowest and highest SMB response

![forest](fig_forest_SMB_top_bottom.png)

The five largest increases are Entertainment, Textiles, Real Estate, Fabricated Products and Construction; the five lowest (largest decreases) are
Coal (Coal), Gold (Precious Metals), Fin (Trading), Steel (Steel Works), Hardw (Computers). Of the ten, 7 have a BH q < 0.10 (q-value: p-value adjusted for testing 49 industries at once; below 0.10 means we expect at most about 10% of such flagged industries to be false discoveries).

## Why the gain is small, and why average pricing errors do not change

The interaction only changes the slope on factor X, and only on the 17% of days when VIX was high. Two things limit what that can do:

1. Fit: on those days the extra explained part is gamma x X_t, small relative to each industry's own daily noise (R2 is only about 0.58 for industries), so the explained variance rises by about 0.05 pp on average (largest single industry 0.4 pp for SMB).
2. Pricing errors (alpha): a pricing error is an average return not explained by the factors. Changing a loading only changes the average return by gamma x mean(D x X), and the factor itself averages almost zero on high-VIX days:

| Interaction   |   mean factor return on high-VIX days (%/day) |   mean of D x X (%/day) |   mean |gamma| |   largest |gamma| |   mean |gamma x mean(D x X)| per month (%) |   largest per month (%) |
|:--------------|----------------------------------------------:|------------------------:|---------------:|------------------:|-------------------------------------------:|------------------------:|
| VIX x SMB     |                                       -0.03   |                 -0.0052 |         0.1018 |            0.4009 |                                     0.0111 |                  0.0436 |
| VIX x RMW     |                                        0.019  |                  0.0033 |         0.1238 |            0.6072 |                                     0.0085 |                  0.0417 |
| VIX x CMA     |                                       -0.0109 |                 -0.0019 |         0.1337 |            0.447  |                                     0.0053 |                  0.0177 |

Even the largest gamma changes the average monthly return by well under 0.04% (the mean absolute FF5 alpha of industries is about 0.245% per month). So the VIX interaction says how industries' exposures move in stressed markets (a risk-exposure story), not why average returns differ from the model.
Consistently, mean absolute alpha does not fall when the interaction is added (monthly equivalent 0.245 -> 0.260 for SMB; with D in the model alpha is the calm-day alpha).
