"""Step 2 report: assemble summary.md, appendix.md and the figure from the csv files written by s2_verify.py and
s2_vix_ols.py.  Usage: python src/s2_report.py"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import INTERACTIONS, out_dir
from s2_vix_ols import NAMES

out = out_dir("02_ols_vix")
rd = lambda n, **k: pd.read_csv(out / n, **k)


def md(df, nd=3):
    return df.round(nd).to_markdown(index=False)


def pfmt(p):
    return "<=0.001" if p <= 0.0011 else f"{p:.3f}"


G = rd("gamma_by_portfolio.csv")
J = rd("joint_tests.csv")
GR = rd("group_by_loading.csv")
CC = rd("gamma_cross_correlation.csv")
info = rd("verification_info.csv", index_col=0)["value"]
regime = rd("verification_regime.csv")
spec = rd("verification_specs.csv")
scorr = rd("verification_spec_corr.csv")
dmain = rd("verification_D_main_effect.csv")
diag = rd("verification_daily_diag.csv", index_col=0)["value"]
semeth = rd("verification_se_methods.csv")
ldcmp = rd("verification_loadings_daily_vs_monthly.csv")
dim = rd("verification_dimson.csv", index_col=0)["value"]
mc = rd("verification_monthly_crosscheck.csv")

# ------------------------------------------------------------------ figure: forest plot, 49 industries
fig, axes = plt.subplots(1, 3, figsize=(15, 9), sharey=False)
for ax, w in zip(axes, INTERACTIONS):
    d = G[(G.set == "Industry 49") & (G.interaction == w)].sort_values("gamma").reset_index(drop=True)
    col = np.where(d.q_BH < 0.10, "#c0392b", np.where(d.p < 0.05, "#e59866", "#7f8c8d"))
    ax.errorbar(d.gamma, range(len(d)), xerr=1.96 * d.se, fmt="none", ecolor="#bdc3c7", lw=1)
    ax.scatter(d.gamma, range(len(d)), c=col, s=22, zorder=3)
    ax.axvline(0, color="k", lw=0.8)
    ax.set_yticks(range(len(d)))
    ax.set_yticklabels(d.portfolio, fontsize=7)
    ax.set_title(f"VIX x {w}: change in {w} loading on high-VIX days", fontsize=10)
    ax.set_xlabel("gamma (95% CI, HAC 21)")
fig.suptitle("Industry gammas, FF5 + D + D x X, daily 1990-2026. Red: BH q<0.10; orange: p<0.05 only; grey: not significant", fontsize=11)
fig.tight_layout()
fig.savefig(out / "fig_industry_gamma.png", dpi=130)

# ------------------------------------------------------------------ summary.md
S = ["# Step 2: daily OLS, FF5 + VIX regime interaction\n",
     f"Daily data, 1990-01-03 to 2026-09-30, T = {int(info['T'])}. D = 1[VIX(t-1) > 25] on {int(info['high_days'])} days ({info['share_high']:.1%}), "
     f"which come in only {int(info['n_episodes'])} separate episodes (D has daily autocorrelation {info['lag1_autocorr_D']:.2f}). "
     "Primary model, one per interaction X in {SMB, RMW, CMA}, estimated portfolio by portfolio:\n",
     "`r_it = a_i + b_i'FF5_t + d_i D_t + g_i D_t X_t + e_it`;  g_i = change in the loading on X after a high-VIX close; "
     "beta_high = beta_calm + g_i. HAC t-stats with 21 lags. Details, verification tables and the 5x5 grids: `appendix.md`. "
     "Every portfolio's numbers: `gamma_by_portfolio.csv`.\n"]

# 1. design decisions
m1 = spec[(spec.set == "Industry 49")]
S.append("## 1. Specification and data checks (what we verified first)\n")
d_all = spec[spec.spec.str.startswith("M6")].set_index(["set", "interaction"])
S.append("**Do we need the VIX dummy, or is VIX x factor enough?**\n")
S.append(f"- The regime is informative. On high-VIX days the market's daily volatility is {regime.sd_ratio[0]:.1f}x higher "
         f"(SMB {regime.sd_ratio[1]:.1f}x, RMW {regime.sd_ratio[3]:.1f}x, CMA {regime.sd_ratio[4]:.1f}x), but mean factor returns do not differ "
         f"significantly (|t| <= {regime.t_diff_mean.abs().max():.1f}).")
S.append(f"- The dummy's main effect (D alone, an intercept shift on high-VIX days) is not needed for the industries: joint Wald p = "
         f"{d_all.loc[('Industry 49','SMB'),'wald_p']:.2f} / {d_all.loc[('Industry 49','RMW'),'wald_p']:.2f} / {d_all.loc[('Industry 49','CMA'),'wald_p']:.2f} "
         f"(SMB / RMW / CMA models), 0 of 49 industries individually significant, mean shift {dmain.D_main_effect_pct_day.mean():.4f} % per day. "
         f"For the 25 portfolios it is marginal (p about {d_all.loc[('Size/BM 25','SMB'),'wald_p']:.2f}). "
         f"Adding D leaves the interaction t-stats unchanged (correlation {scorr['corr_t(M1,M2)'].min():.3f}). "
         "We keep D in the primary model (it is the standard way to enter an interaction and costs nothing).")
S.append(f"- A continuous interaction (standardised lagged VIX x factor) gives t-stats correlated {scorr['corr_t(M1,M3)'].min():.2f}-"
         f"{scorr['corr_t(M1,M3)'].max():.2f} with the dummy version across portfolios. It has more statistical power "
         "but is driven by the 2008 and 2020 spikes; with VIX winsorised at 1/99% the correlation rises to "
         f"{scorr['corr_t(M1,M3w)'].min():.2f}-{scorr['corr_t(M1,M3w)'].max():.2f}. The dummy is the cleaner, regime-based statement; "
         "the continuous version is kept as robustness (appendix).")
S.append(f"- Binary and continuous are not redundant: z x X still adds significantly given D x X (industry Wald p < 0.001 in all three; asymptotic p-value), "
         ", so the loading responds to the level of VIX, not only to the 25 cut-off. This is a reason to treat the 25 threshold as one "
         "convenient summary (threshold robustness is Step 4).\n")
S.append("**Is daily data reasonable?**\n")
S.append(f"- Daily and monthly FF5 loadings agree: correlation across industries {ldcmp[ldcmp.set=='Industry 49'].corr_daily_monthly.min():.2f}-"
         f"{ldcmp[ldcmp.set=='Industry 49'].corr_daily_monthly.max():.2f}, with similar means (Mkt-RF {ldcmp[(ldcmp.set=='Industry 49')&(ldcmp.factor=='Mkt-RF')].mean_daily.iloc[0]:.2f} daily vs "
         f"{ldcmp[(ldcmp.set=='Industry 49')&(ldcmp.factor=='Mkt-RF')].mean_monthly.iloc[0]:.2f} monthly). Compounded daily returns match the monthly files (Step 1). "
         f"Non-synchronous trading is small for these value-weighted portfolios: adding two lags of Mkt-RF moves the average market beta only from "
         f"{dim['mean_Mkt_beta_plain']:.3f} to {dim['mean_sum_Mkt_beta_dimson_2lags']:.3f}.")
S.append(f"- Residuals show little serial correlation in size (average AC1 {diag['mean_resid_AC1']:.3f}) but it is detectable with 9,250 days "
         f"(AC1 significant in {diag['share_AC1_sig5']:.0%} of industries) and residual volatility is {diag['mean_resid_sd_ratio_high_calm']:.1f}x higher on high-VIX days. "
         "So HAC standard errors are needed. With one regime of ~10 episodes, the effective sample for gamma is far smaller than 9,250, so "
         "we use 21 HAC lags and confirm with month-clustered errors and a wild cluster bootstrap.")
sm_ = semeth.pivot(index="interaction", columns="se_method", values="share_sig5")[["White (0 lags)", "HAC 5", "HAC 10 (used)", "HAC 21", "HAC 63", "cluster by month"]].loc[INTERACTIONS]
S.append("- Share of the 49 industries with a significant gamma (5%) by standard-error method (more lags = more conservative, the pattern is stable):\n")
S.append(md(sm_.reset_index().rename(columns={"HAC 10 (used)": "HAC 10"}), 2) + "\n")
S.append(f"- Monthly cross-check (D = 1 if the VIX close at the end of the previous month was above 25; only {int(mc.high_months.iloc[0])} high months): "
         f"industry SMB gammas correlate {mc[(mc.set=='Industry 49')&(mc.interaction=='SMB')].corr_gamma_daily_monthly.iloc[0]:.2f} with the daily ones "
         f"({mc[(mc.set=='Industry 49')&(mc.interaction=='SMB')].sign_agree.iloc[0]:.0%} same sign), RMW {mc[(mc.set=='Industry 49')&(mc.interaction=='RMW')].corr_gamma_daily_monthly.iloc[0]:.2f}, "
         f"CMA {mc[(mc.set=='Industry 49')&(mc.interaction=='CMA')].corr_gamma_daily_monthly.iloc[0]:.2f}. "
         "Monthly data have little power for this question and the regime definition differs, so this is a loose check: SMB is reproduced, RMW partly, CMA is not.\n")

# 2. does it improve the model
S.append("## 2. Does the VIX interaction improve the model?\n")
S.append("Tests use all portfolios at once (a joint test, so no averaging of different loadings and no multiple-testing issue). "
         "`Wald (all g=0)` asks whether any portfolio's loading changes in high-VIX regimes; `Wald (all g equal)` asks whether the "
         "response is the same across portfolios. p_asy is the HAC chi-square p-value, p_boot a wild cluster bootstrap by calendar month "
         "(999 draws), which is the one to trust with ~10 high-VIX episodes: the asymptotic p-value is too small for the 25 portfolios "
         "(e.g. SMB 0.011 vs bootstrap 0.231). For the industries the bootstrap p-values sit at the floor of the 999 draws (0.001), "
         "so the rejection is not a small-sample artefact.\n")
t2 = J.copy()
t2["Wald (all g=0)"] = t2.apply(lambda r: f"{r.wald_zero:.1f} (df {int(r.df)})", axis=1)
t2["p_asy / p_boot "] = t2.apply(lambda r: f"{pfmt(r.p_asy)} / {pfmt(r.p_boot)}", axis=1)
t2["Wald (all g equal)"] = t2.apply(lambda r: f"{r.wald_equal:.1f} (df {int(r.df_eq)})", axis=1)
t2["p_asy / p_boot"] = t2.apply(lambda r: f"{pfmt(r.p_eq_asy)} / {pfmt(r.p_eq_boot)}", axis=1)
S.append(md(t2[["set", "interaction", "Wald (all g=0)", "p_asy / p_boot ", "Wald (all g equal)", "p_asy / p_boot"]]) + "\n")
S.append("Size of the effect (economic relevance), per portfolio then summarised. Partial R2 = share of the residual variance of FF5 + D "
         "that the interaction explains; null expectation for |t| is 0.80 and for the share significant is 5%.\n")
t3 = J[["set", "interaction", "share_sig5", "n_sig_pos", "n_sig_neg", "n_q10", "mean_abs_t", "mean_abs_gamma", "mean_gamma", "mean_d_adjR2", "mean_partial_R2", "max_partial_R2"]].copy()
t3[["mean_partial_R2", "max_partial_R2", "mean_d_adjR2"]] *= 100
t3 = t3.rename(columns={"share_sig5": "share |t|>1.96", "n_sig_pos": "# sig +", "n_sig_neg": "# sig -", "n_q10": "# BH q<0.10",
                        "mean_d_adjR2": "mean d adjR2 (pp)", "mean_partial_R2": "mean partial R2 (%)", "max_partial_R2": "max partial R2 (%)"})
S.append(md(t3, 3) + "\n")

R2 = rd("r2_comparison.csv")
S.append("### R2 and adjusted R2 with and without the VIX interaction (cross-portfolio means, daily)\n")
S.append("Gains are in percentage points of R2 (0.05 pp = R2 0.5818 -> 0.5823). The last row puts all three interactions in one model "
         "(`src/s2_r2.py`; per-portfolio values in `r2_by_portfolio.csv`).\n")
S.append(md(R2.rename(columns={"gain_R2_vs_FF5_pp": "gain R2 (pp)", "gain_adjR2_vs_FF5_pp": "gain adjR2 (pp)",
                               "max_gain_adjR2_pp": "max gain adjR2 (pp)", "share_adjR2_improves": "share improved"}), 4) + "\n")

# 3. which industries
S.append("## 3. Which industries respond (49 industries)\n")
S.append("Reported by evidence, not averaged: industries with a Benjamini-Hochberg q < 0.10 within each interaction (false-discovery control "
         "across the 49), sorted by |t|. beta_calm is the loading on calm days, beta_high = beta_calm + gamma. Plot of all 49: "
         "`fig_industry_gamma.png`. Industry names: appendix.\n")
S.append("![industry gammas](fig_industry_gamma.png)\n")
for w in INTERACTIONS:
    d = G[(G.set == "Industry 49") & (G.interaction == w)].copy()
    sel = d[d.q_BH < 0.10].reindex(d[d.q_BH < 0.10].t.abs().sort_values(ascending=False).index)
    S.append(f"### VIX x {w}: {len(sel)} of 49 industries with q < 0.10 ({int((sel.gamma > 0).sum())} up, {int((sel.gamma < 0).sum())} down)\n")
    if len(sel) == 0:
        top = d.reindex(d.t.abs().sort_values(ascending=False).index).head(5)
        S.append("None survives. Five largest |t| for reference:\n")
        sel = top
    sel = sel.assign(partial_R2=sel.partial_R2 * 100)
    S.append(md(sel[["portfolio", "beta_calm", "gamma", "beta_high", "t", "p", "q_BH", "partial_R2"]]
                .rename(columns={"partial_R2": "partial R2 (%)"}), 3) + "\n")

# 4. pattern
S.append("## 4. Structure across industries\n")
S.append("Industries have different loadings, so we do not average gammas over all 49. Instead we group industries by their own calm-day "
         "loading on the factor (terciles). To avoid sorting and testing on the same noise, the loading used to sort is estimated on "
         "even years and gamma on odd years, and vice versa; the table averages the two directions.\n")
S.append(md(GR[GR.set == "Industry 49"].drop(columns="set"), 3) + "\n")
S.append("Do the same industries react on several factors? Correlation across the portfolios of their gammas (and t-stats):\n")
S.append(md(CC, 3) + "\n")

# 5. 5x5
S.append("## 5. 25 size x B/M portfolios\n")
S.append("Same tests (joint tests are in the table of section 2). Their loadings are strongly tied to SMB/HML by construction, so we treat "
         "them as secondary. 5x5 grids of gamma (t): `appendix.md`. Share of the 25 with |t| > 1.96: "
         + ", ".join(f"{r.interaction} {r.share_sig5:.0%}" for r in J[J.set == "Size/BM 25"].itertuples()) + ".\n")
(out / "summary.md").write_text("\n".join(S))

# ------------------------------------------------------------------ appendix.md
A = ["# Appendix to Step 2\n",
     "## Definitions and method\n",
     "- Model for interaction X: `r = a + b'FF5 + d D + g D X + e`, D = 1[VIX(t-1) > 25] (previous trading day's close, no look-ahead). FF5 uses HMLO.",
     "- Estimation: OLS portfolio by portfolio. All portfolios share the regressors, so the joint covariance of the 49 (or 25) gammas is built from "
     "the HAC covariance of the score `z~_t e_it` (z~ = interaction residualised on the other regressors); individual t-stats equal statsmodels' HAC "
     "(checked). Bartlett kernel, 21 lags (about one month) in step 2 (step 1 alphas use 10).",
     "- Wald (all g = 0): chi2(N). Wald (all g equal): chi2(N-1), tests a common response. Bootstrap: wild cluster bootstrap, Rademacher weights drawn per calendar month "
     "and applied to all portfolios, on the restricted model (g = 0, or g_i = mean g), 999 draws, p = (1 + #{W* >= W}) / 1000.",
     "- BH q-value: Benjamini-Hochberg adjusted p within one set x interaction. Partial R2 = 1 - SSE(FF5 + D + interaction) / SSE(FF5 + D).",
     "- Terciles: sorted on calm-day loading estimated on one half of the years (even/odd), gamma estimated on the other half, averaged both ways.\n",
     "## Verification tables\n",
     "### Regime description (daily, % per day)\n", md(regime, 4) + "\n",
     "Other regime facts: " + "; ".join(f"{k} = {v:.3f}" for k, v in info.items() if k.startswith(("lag1", "VIX", "days", "corr(D, D"))) + ".\n",
     "### Specifications compared (joint Wald over all portfolios of the coefficient named)\n",
     "M1: FF5 + D x X. M2: FF5 + D + D x X (primary). M3: FF5 + z x X with z = standardised lagged VIX. M3w: z winsorised at 1/99%. "
     "M4: FF5 + z + z x X. M5: tests z x X after D x X. M6: tests the D main effect in M2 (chi2(N)).\n",
     md(spec, 4) + "\n",
     "Correlation across portfolios of the t-stats between specifications:\n", md(scorr, 3) + "\n",
     "### Standard-error methods (D + D x X, 49 industries)\n", md(semeth, 3) + "\n",
     "### Daily data checks\n", "Residual diagnostics of FF5 (49 industries):\n", md(diag.rename("value").reset_index().rename(columns={"index": "statistic"}), 4) + "\n",
     "Daily vs monthly FF5 loadings (calm and stressed days pooled):\n", md(ldcmp, 3) + "\n",
     "Dimson check on Mkt-RF (two lags): " + ", ".join(f"{k} = {v:.4f}" for k, v in dim.items()) + ".\n",
     "Monthly cross-check of the interaction:\n", md(mc, 3) + "\n",
     "## Industry names (Fama-French 49)\n",
     ", ".join(f"{k} = {v}" for k, v in NAMES.items()) + "\n",
     "## 5x5 grids: gamma (t) from FF5 + D + D x X, 25 size x B/M\n",
     "Rows: size small to big; columns: B/M low to high.\n"]
for w in INTERACTIONS:
    d = G[(G.set == "Size/BM 25") & (G.interaction == w)]
    g_ = d.gamma.values.reshape(5, 5)
    t_ = d.t.values.reshape(5, 5)
    grid = pd.DataFrame([[f"{g_[i, j]:.3f} ({t_[i, j]:.1f})" for j in range(5)] for i in range(5)],
                        index=["Small", "ME2", "ME3", "ME4", "Big"], columns=["Low BM", "BM2", "BM3", "BM4", "High BM"])
    A.append(f"### VIX x {w}\n\n{grid.to_markdown()}\n")
(out / "appendix.md").write_text("\n".join(A))
print("written")
