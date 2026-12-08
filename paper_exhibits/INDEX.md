# Exhibits: numbering, sources, number check

- `tables/` one LaTeX file per table; `all_tables.pdf` shows them all
- `figures/` PNG copies
- Rebuild: `python paper_exhibits/build_exhibits.py`
- In Overleaf: `\usepackage{booktabs,longtable,adjustbox,caption}`, upload `tables/`, then `\input{tables/T01_ff5_summary.tex}`
- Captions are short labels. Write your own table notes.
- All source paths are under `output/` unless shown otherwise.

## Main text

| New number | Your draft calls it | File | Source |
|---|---|---|---|
| Table 1 | Table 1 | T01 | 01_baseline/summary.md, Table 1 |
| Table 2 | Table 2 | T02 | estimated in build_exhibits.py (no earlier file for 1990-2026) |
| Table 3 | Table 3 | T03 | 02_ols_vix/summary.md |
| Table 4 | Table 4 | T04 | 02_ols_vix/summary.md |
| Figure 1 | "Figure 4" | F01 | 02_ols_vix/fig_forest_SMB.png |
| Table 5 | first "Table ?" in 4.3 (quantile spreads) | T05 | 03_qr_ff5/summary.md, Table 1 |
| Table 6 | "Table?" QR vs OLS p, and counts | T06 | 03_qr_ff5/summary.md, Tables 2-3 |
| Table 7 | Wald slope equality | T07 | 03_qr_ff5/summary.md, Table 4 |
| Figure 2 | "Plot?" (6 industries) | F02 | 03_qr_ff5/fig_selected_vs_ols.png |
| Figure 3 | "Figure ?" tail difference in each loading | F03 | 03_qr_ff5/fig_spread_by_factor.png |
| Table 8 A-D | "Table ?a, ?b, ?C" | T08 | 04_qr_vix/tables.md, Tables 1a, 1b, 2, 3 |
| Table 9 | (not in draft; the 10 industries) | T09 | 04_qr_vix/tables.md, Table 7 |
| Figure 4 | "figure ?" tail difference (shows all 49) | F04 | 04_qr_vix/fig_forest_q95_minus_q05.png |
| Figure 5 | "figure?" QR vs OLS gamma | F05 | 04_qr_vix/fig_gamma_tau_vs_ols.png |
| Table 10 | (4.4, no table in draft) | T10 | 05_robustness/summary.md, A1-A3 |

## Appendix

| Number | Content | Source |
|---|---|---|
| A1 | 5x5 alphas, monthly | 01_baseline/summary.md |
| A2 | Daily vs monthly correlations | 01_baseline/summary.md |
| A3 | D x SMB, all 49 | 02_ols_vix/appendix.md |
| A4 | D x RMW, D x CMA (equations 4, 5) | 02_ols_vix/appendix.md |
| A5 | 25 portfolios, joint tests | 02_ols_vix/appendix.md |
| A6 | Pseudo R2 | 03 summary.md, 04 tables.md |
| A7 | QR gamma vs OLS gamma; link to FF5 QR | 04_qr_vix/tables.md |
| A8 | Cut-offs, detail | 05_robustness/summary.md |
| A9 | Leave one episode out | 05_robustness/summary.md |
| A10 | Block length sensitivity | 06_boot_sensitivity/summary.md |
| A11 | Episode dates | data/summary/high_vix_episodes.md |
| X1 | Alternative Table 2 with standard HML (use T2 or X1, not both unlabelled) | estimated |
| Figure A1 | Industry alphas | 01_baseline |
| Figures A2-A5 | 25-portfolio versions | 03, 04 size_bm25 |

## Markdown tables converted to LaTeX

All tables except T02 and X01 were markdown and are now LaTeX: T01, T03-T10, A01-A11.
Changes in conversion: T01 and A02 keep or rename selected columns; the model-fit panels in T03 and A04 are
transposed; A11 drops the other cut-off columns. Values are unchanged.

## Number check against the draft

### 4.1 FF5

| Draft | Output says |
|---|---|
| Monthly mean abs alpha 0.08 / 0.23 (25 / 49) | 0.12 / 0.26. The 0.08-0.09 / 0.23 figures are the 1963-2026 sample |
| Daily 0.12 / 0.26 | 0.11 / 0.24 |
| Largest abs alpha is small growth | Monthly: Big-BM4 -0.31, small growth -0.30. Daily: small growth -0.35 |
| Other corners (small value, big growth) high | Small value 0.27, big growth 0.13; Big-BM4 is larger than both |
| SMB size effect falls as B/M rises | Small row 1.14, 1.18, 1.03, 1.09, 1.05: no steady fall |
| All five big portfolios negative on SMB | Yes; three of the five have abs t below 1.96 |
| RMW: small growth -0.5, big value -0.28, big growth +0.16 | These are 1963-2026 values. 1990-2026, T2 (HMLO): -0.72, -0.02 (t -0.2), 0.05. X1 (HML): -0.61, -0.38, 0.14 |
| CMA near zero except big value negative | T2 (HMLO): runs from -0.59 to 0.81, big value +0.62. X1 (HML): mostly near zero, big value -0.49. The draft's finding depends on the HML choice |
| Factor "CMW" | CMA |
| FF5 written with HML | Every estimate uses HMLO (orthogonalised HML). State it in the model section |

### 4.2 VIX x OLS

| Draft | Output says |
|---|---|
| 10 episodes | 11 |
| "asymmetric p value" | asymptotic |
| BH q < 10 | q < 0.10 |
| 13, 9, 9 industries | SMB 11, RMW 8, CMA 4 (13 is the SMB count at VIX > 25) |
| Adj. R2 0.5818 to 0.5823 | These are R2, not adjusted R2. Mean gain 0.04 percentage points |
| Fit improves 36.5% and 21.6% (Entertainment, Textiles) | 0.365 and 0.216 percentage points of R2. Partial R2: 0.79% and 0.49% |
| 10 largest changes | Precious Metals (q 0.35) and Agriculture (q 0.135) are not significant |
| Dummy kept to check lagged VIX alone does not predict | No table reports the OLS dummy coefficient |

### 4.3 Quantile regression, FF5

| Draft | Output says |
|---|---|
| Spread tau(0.95) - tau(0.5) | 0.95 - 0.05 |
| "Fail to reject ... except market and value" | Market rejects both spreads (0.020, 0.010). HMLO only 95-05 (0.044), not 75-25 (0.208) |
| Return distribution increases with market return | The test is about the market loading differing between quantiles, not this |
| BH: 3 market, 2 investment at 75-25 | Correct. SMB also has 1 at 95-05 |
| SMB: 0 at 0.05 and 0.95; 4 and 8 elsewhere | Correct (4 at 0.25, 8 at 0.50; 0 at 0.75) |
| 6 of 49 reject SMB slope equality | Correct |
| All factors: QR = OLS not rejected at 0.05 and 0.95 | Wrong at 0.95: rejected for Mkt-RF 0.002, HMLO 0.046, RMW 0.004. Not rejected: SMB, CMA |
| OLS = QR paragraph | Appears twice in the draft |
| Positive loading at upper tail | Positive spread count of 49: Mkt 36, SMB 25, HMLO 45, RMW 43, CMA 29. Not true for SMB or CMA in general |

### 4.3 Quantile regression, VIX

| Draft | Output says |
|---|---|
| Reject gamma = 0 and delta = 0 except median intercept | Correct |
| Fail to reject gamma equality across quantiles | Correct (0.353), but gamma(0.95) - gamma(0.05) does reject (0.022). Report both |
| Trading: +0.007 at 0.05, -0.4 at 0.95 | gamma = 0.007 and -0.434: these are changes in the SMB loading on high-VIX days, not return changes from VIX |
| About twice the OLS gamma | Correct (-0.216) |
| Figure shows industries with the largest difference in gamma | It shows the 6 with most quantiles outside the OLS band |
| Diamonds | Outside the OLS 95% band. This is visual, not a test; the test is Table A7 |

### 4.4 Robustness

| Draft | Output says |
|---|---|
| Re-estimate equations (3), (5), (6) | Only D x SMB (OLS and QR) was re-estimated |
| Results sensitive to cut-off | OLS gamma = 0 rejects at all four (11, 13, 12, 11 industries). The sensitive ones are QR 0.95 and the tail difference |
| 7.9% and 12.6% | Correct (VIX > 30, mean + 1 SD = 27.16). VIX > 25 is 17.3% |
| Rerun with 21-day blocks | 21 is the main run. The checks are 5, 63 and new draws |
| At 63 days errors are large, results not applicable | Median SEs rise 5-14%. At 5%, these stop rejecting: CMA equality (0.066), HMLO 95-05 (0.072), HMLO equality (0.170), SMB equality (0.134). Tail difference of gamma is borderline (0.050) |
| "2 month block" | 63 trading days is about 3 months |

### Claims with no output behind them

- "First paper to combine VIX interaction with quantile regression"
- "Millions of dollars"
- "Consistent with Fama and French (2015)": check against the paper's own tables

## Tables you are missing

1. **Summary statistics** (not built): mean, SD, skewness, kurtosis of the factors, the portfolios and VIX. Needed for the data section and for the non-normality argument for quantile regression.
2. **Robustness** (T10): section 4.4 currently cites no table.
3. **Tail difference top 10** (T9): section 4.3 discusses it with no table.
4. **25-portfolio VIX result** (A5): D x SMB is not rejected there (p 0.131). Disclose it.
