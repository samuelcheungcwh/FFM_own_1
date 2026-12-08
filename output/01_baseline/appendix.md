# Appendix to Step 1

- FF5: excess return on Mkt-RF, SMB, HMLO, RMW, CMA. HMLO is HML orthogonalised on the other four factors; alphas, GRS and R2 are the same as with HML. Slopes on Mkt-RF, SMB, RMW and CMA therefore differ from standard FF5 slopes.
- t statistics: Newey-West, 6 lags (monthly) or 10 lags (daily).
- GRS: joint test that all alphas are zero. It assumes homoskedastic, serially uncorrelated, normal errors, so read it with care for daily data.
- alpha_over_excess: mean |alpha| divided by mean |average excess return|. share_sig5: share with |t| > 1.96.
- R2 and adjusted R2 are averages across portfolios.
- 1963-2026: some industries start late. Each alpha uses that industry's own months; GRS uses only months where all are present (T_GRS).
- Return correlation: daily returns compounded within each month against the monthly file, per portfolio. Alpha correlation: across portfolios, daily-based against monthly-based FF5 alpha.
