# FF5 post-publication analysis: results and evaluation

Data: Ken French library only. Sample 1963-07 to 2026-09 (759 months). Break date 2014-01 (the FF5 sample ended 2013-12; paper published 2015). Code: `src/analysis.py`. Outputs: `results/`. Factors: Mkt-RF, SMB, HMLO, RMW, CMA, where HMLO (FF 2015, eq. 6) is HML orthogonalised against the other four factors, with the regression fitted once on 1963-07 to 2013-12 and applied to all months. Alphas, GRS and R2 are identical to the plain-HML model; slopes on RMW and CMA differ (HML is redundant for average returns: its alpha on the other four factors is -0.01%/month, t=-0.07 pre-2014 and +0.04%, t=0.15 post-2014). Plain-HML runs: `SPEC=HML python src/analysis.py ...` (outputs in `results/hml_spec/`). Pre-2014 replication of FF 2015 Table 7: `results/result_table (pre_2014).md` (CMA slopes within 0.09 of the paper in every cell).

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
- RMW loading falls ~0.08 to 0.15 after 2014 (t -1.5 to -3.0), largest at tau = 0.9.
- HMLO, CMA: no reliable change (|t| < 1.3). Base CMA slope is positive (about 0.2, t about 7) and flat across quantiles.
- Slopes almost identical across quantiles; SMB shows a small spread (q90-q10 = 0.06, t=2.5). Given the number of coefficients tested (caveat 3), treat this as one marginal result, not evidence of quantile-dependent slopes.

Intercepts (cross-portfolio averages, % per month):

| | q0.1 | q0.5 (median) | q0.9 | OLS |
|---|---|---|---|---|
| 25 portfolios, const | -1.80 | -0.05 (t=-2.1) | 1.73 | -0.03 (t=-1.3) |
| 25 portfolios, Post shift | -0.12 (t=-0.9) | 0.05 (t=1.1) | 0.24 (t=1.7) | 0.06 (t=1.5) |

- The q0.1 and q0.9 intercepts are roughly symmetric around the median because they mostly measure the residual quantiles, not mispricing. The median intercept is the robust alpha and is close to OLS (E/P: -0.04 vs -0.05; industries: -0.20 vs -0.16).
- The Post intercept shift is not significantly different from zero at any quantile (|t| < 1.8), in line with the OLS post-2014 result.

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
4. A beta break after 2014 is not evidence of a publication effect. Changes in factor premia are a separate channel not tested by the beta interactions, and the Post intercept shift is insignificant but not a test of a publication effect either.
5. SMB/HML are built from the same sorts as the 25 test assets, so high R2 (0.92) and those loadings are partly mechanical.
6. Avoid the claim of "tail betas"; the data support only: betas look stable across the return distribution, shifting after 2014 mainly for Mkt-RF and RMW.
