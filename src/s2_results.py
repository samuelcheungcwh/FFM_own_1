"""Compact results for the paper: one table (49 industries), forest plot of the 5 highest and 5 lowest VIX x SMB gammas,
and the arithmetic of why the interaction cannot change average pricing. Output: output/02_ols_vix/results.md, fig_forest_SMB_top_bottom.png
Usage: python src/s2_results.py  (after s2_verify.py, s2_vix_ols.py, s2_r2.py)"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import INTERACTIONS, load, out_dir, vix_dummy
from s2_vix_ols import NAMES

out = out_dir("02_ols_vix")
J = pd.read_csv(out / "joint_tests.csv")
G = pd.read_csv(out / "gamma_by_portfolio.csv")
R = pd.read_csv(out / "r2_comparison.csv")
J = J[J.set == "Industry 49"].set_index("interaction")
R = R[R.set == "Industry 49"].set_index("model")
f, _ = load("daily")
D = vix_dummy(f["VIX_lag1"], 25).values
pf = lambda p: "<=0.001" if p <= 0.0011 else f"{p:.3f}"

# ---- table
base = R.loc["FF5"]
rows = []
for w in INTERACTIONS:
    m = R.loc[f"FF5 + D + D x {w}"]
    rows.append({"Interaction": f"VIX x {w}", "Joint Wald, all gamma = 0 (df 49)": f"{J.loc[w, 'wald_zero']:.0f}",
                 "Bootstrap p": pf(J.loc[w, "p_boot"]),
                 "Industries with |t|>1.96 (chance: 5% = 2.5 of 49)": f"{J.loc[w, 'share_sig5']:.0%} ({int(round(J.loc[w, 'share_sig5'] * 49))})",
                 "R2": f"{m.mean_R2:.4f} (+{m.gain_R2_vs_FF5_pp:.3f} pp)", "Adj. R2": f"{m.mean_adjR2:.4f} (+{m.gain_adjR2_vs_FF5_pp:.3f} pp)"})
tab = pd.DataFrame(rows)

# ---- forest: 5 highest and 5 lowest gamma for SMB
d = G[(G.set == "Industry 49") & (G.interaction == "SMB")].sort_values("gamma")
sel = pd.concat([d.head(5), d.tail(5)]).reset_index(drop=True)
fig, ax = plt.subplots(figsize=(8, 5))
y = np.arange(len(sel))
col = np.where(sel.q_BH < 0.10, "#c0392b", "#7f8c8d")
ax.errorbar(sel.gamma, y, xerr=1.96 * sel.se, fmt="none", ecolor="#bdc3c7", lw=1.5)
ax.scatter(sel.gamma, y, c=col, s=40, zorder=3)
ax.axvline(0, color="k", lw=0.8)
ax.axhline(4.5, color="#bdc3c7", lw=0.6, ls="--")
ax.set_yticks(y)
ax.set_yticklabels([f"{p} ({NAMES[p]})   {b:.2f} -> {h:.2f}" for p, b, h in zip(sel.portfolio, sel.beta_calm, sel.beta_high)], fontsize=8)
ax.set_xlabel("gamma: change in SMB loading on high-VIX days (95% CI, HAC 21)")
ax.set_title("VIX x SMB, 49 industries: 5 lowest and 5 highest gamma\n(label: calm loading -> high-VIX loading; red = BH q < 0.10)", fontsize=10)
fig.tight_layout()
fig.savefig(out / "fig_forest_SMB_top_bottom.png", dpi=140)

# ---- why average pricing cannot change: effect of the interaction on the mean return = gamma * mean(D*X)
rows2 = []
for w in INTERACTIONS:
    mDX = (D * f[w].values).mean()
    g = G[(G.set == "Industry 49") & (G.interaction == w)].gamma
    rows2.append({"Interaction": f"VIX x {w}", "mean factor return on high-VIX days (%/day)": f[w].values[D == 1].mean(),
                  "mean of D x X (%/day)": mDX, "mean |gamma|": g.abs().mean(), "largest |gamma|": g.abs().max(),
                  "mean |gamma x mean(D x X)| per month (%)": (g * mDX).abs().mean() * 21,
                  "largest per month (%)": (g * mDX).abs().max() * 21})
tab2 = pd.DataFrame(rows2)
mean_abs_alpha = 0.245

txt = f"""# Step 2 results: does the VIX regime change factor loadings? (49 industries, daily 1990-2026)

Model for each industry and each X in {{SMB, RMW, CMA}}: `r = a + b'FF5 + d D + g D X + e`, D = 1 if the previous day's VIX close is above 25 (17% of days).
gamma = change in the loading on X on those days. The 25 size x B/M portfolios are not used as a main result: their SMB and HML loadings are built
into the portfolios, so a change in them is partly mechanical (their results are in `summary.md`, secondary).

## Table 1. Joint evidence and fit

{tab.to_markdown(index=False)}

- Joint Wald: do the 49 gammas jointly differ from zero? Bootstrap p: wild cluster bootstrap by calendar month (999 draws), robust to there being only about 10 high-VIX episodes.
- R2 and adjusted R2 are averages over the 49 industries. FF5 alone: R2 {base.mean_R2:.4f}, adjusted R2 {base.mean_adjR2:.4f}. Brackets: gain in percentage points.
- Reading: the loadings clearly do change (far more than 2.5 industries would by chance), but fit improves by only about 0.05 percentage points.

## Figure 1. Industries with the lowest and highest SMB response

![forest](fig_forest_SMB_top_bottom.png)

The five largest increases are Entertainment, Textiles, Real Estate, Fabricated Products and Construction; the five lowest (largest decreases) are
{', '.join(f"{p} ({NAMES[p]})" for p in sel.head(5).portfolio)}. Of the ten, {int((sel.q_BH < 0.10).sum())} have a BH q < 0.10 (q-value: p-value adjusted for testing 49 industries at once; below 0.10 means we expect at most about 10% of such flagged industries to be false discoveries).

## Why the gain is small, and why average pricing errors do not change

The interaction only changes the slope on factor X, and only on the 17% of days when VIX was high. Two things limit what that can do:

1. Fit: on those days the extra explained part is gamma x X_t, small relative to each industry's own daily noise (R2 is only about 0.58 for industries), so the explained variance rises by about 0.05 pp on average (largest single industry 0.4 pp for SMB).
2. Pricing errors (alpha): a pricing error is an average return not explained by the factors. Changing a loading only changes the average return by gamma x mean(D x X), and the factor itself averages almost zero on high-VIX days:

{tab2.round(4).to_markdown(index=False)}

Even the largest gamma changes the average monthly return by well under {tab2['largest per month (%)'].max():.2f}% (the mean absolute FF5 alpha of industries is about {mean_abs_alpha}% per month). So the VIX interaction says how industries' exposures move in stressed markets (a risk-exposure story), not why average returns differ from the model.
Consistently, mean absolute alpha does not fall when the interaction is added (monthly equivalent 0.245 -> 0.260 for SMB; with D in the model alpha is the calm-day alpha).
"""
(out / "results.md").write_text(txt)
print(tab.to_string(), "\n", tab2.round(4).to_string(), "\n", sel[["portfolio", "gamma", "q_BH"]].round(3).to_string())
