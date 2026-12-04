# FF5 post-publication analysis: results and evaluation

Data: Ken French library only. Sample 1963-07 to 2026-09 (759 months). Break date 2014-01 (the FF5 sample ended 2013-12; paper published 2015). Code: `src/analysis.py`. Outputs: `results/`.

## 1) Standard FF5 alphas (OLS, HAC(6) t-stats)

| 25 size x B/M portfolios | Full | Pre-2014 | Post-2014 |
|---|---|---|---|
| GRS statistic | 3.21 (p<0.001) | 3.12 (p<0.001) | 1.35 (p=0.14) |
| Mean abs alpha (%/month) | 0.089 | 0.094 | 0.124 |
| Share of alphas significant at 5% | 24% | 32% | 8% |

- Alpha is not zero over the full sample: GRS rejects, so FF5 does not fully explain the 25 portfolios.
- The rejection comes from the corners. Small-growth alpha -0.28 (t=-3.8); small B/M quintile 4 and highest-B/M alphas positive (t=3.0, 2.8); big-growth +0.12 (t=3.0); big B/M quintile 4 -0.23 (t=-3.2).
- Post-2014 GRS no longer rejects, but mean abs alpha is larger (0.124 vs 0.094). Most likely lost power with 153 months, not better fit.

Other datasets (OLS):

| | GRS full (p) | GRS post-2014 (p) | Share sig. alpha full / post |
|---|---|---|---|
| E/P (11 portfolios) | 1.38 (0.18) | 1.58 (0.11) | 9% / 9% |
| 49 industries (balanced 687 months) | 2.08 (<0.001) | 1.45 (0.06) | 35% / 14% |

## 2) Quantile regression with post-2014 interaction

Model: excess return on the five factors, a Post dummy and factor x Post interactions, at tau = 0.1, 0.25, 0.5, 0.75, 0.9. Standard errors: circular block bootstrap (block 6, 300 draws), same dates resampled across portfolios. Statistics are cross-portfolio averages.

25 portfolios:
- Mkt-RF loading flat across quantiles (~1.02); falls ~0.03 after 2014 at tau <= 0.5 (t -2.3 to -2.6).
- SMB loading rises ~0.09 to 0.11 after 2014 at all quantiles (t 2.2 to 3.9).
- RMW loading falls ~0.10 to 0.14 after 2014 (t -1.6 to -3.0), largest at tau = 0.9.
- HML, CMA: no reliable change.
- Slopes almost identical across quantiles; only SMB shows a small spread (q90-q10 = 0.06, t=2.5).

## 3) Robustness: E/P and 49 industries

- Mkt-RF decline reproduced in both (t about -2).
- RMW decline reproduced in both; in industries larger at upper quantiles (t -2.2 at tau 0.75 and 0.9).
- SMB increase does NOT replicate in E/P or industries: it appears only where SMB is part of how the test assets are built, so treat as partly mechanical.
- Cross-quantile slope spreads are insignificant in both (largest: industry CMA 0.15, t=1.8).

## Evaluation

Does quantile regression add information? Mostly no. Slopes are nearly flat across quantiles and the interactions track OLS. The one possible addition is that the RMW decline is concentrated in upper quantiles, but the cross-quantile difference is not significant. Present this as a negative result.

Design caveats to state in the paper:
1. The QR intercept is a residual quantile, not a pricing alpha. Alpha analysis belongs to OLS/median.
2. Power: only 153 post-2014 months (about 15 below the tau=0.1 quantile) with 12 parameters; tails are noisy.
3. Multiple testing: 25 x 5 x 6 coefficients; rely on cross-portfolio averages, not single portfolios.
4. A beta break after 2014 is not evidence of a publication effect. Changes in factor premia and the Post intercept are separate channels not tested by the beta interactions.
5. SMB/HML are built from the same sorts as the 25 test assets, so high R2 (0.92) and those loadings are partly mechanical.
6. Avoid the claim of "tail betas"; the data support only: betas look stable across the return distribution, shifting after 2014 mainly for Mkt-RF and RMW.

Known issue: `src/FF5 model.py` has a bug (`row["p(alpha)"]` vs `p_alpha`); superseded by `src/analysis.py`.
