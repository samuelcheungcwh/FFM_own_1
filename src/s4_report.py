"""Step 4 report: figures and tables from output/04_qr_vix/ (run s4_qr_vix.py first)."""
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import out_dir

TAUS = [0.05, 0.25, 0.50, 0.75, 0.95]
out = out_dir("04_qr_vix" if len(sys.argv) < 2 else "04_qr_vix/size_bm25")
res = pd.read_csv(out / "gamma_by_industry.csv")
se_t = pd.read_csv(out / "se_gamma_tau.csv", index_col=0)
jt = pd.read_csv(out / "joint_tests.csv")
prof = pd.read_csv(out / "gamma_tau_profile.csv")

# ---- Figure 1: forest of q95 - q05 for all 49 industries
r = res.sort_values("delta_g").reset_index(drop=True)
fig, ax = plt.subplots(figsize=(7, 10))
y = np.arange(len(r))
sig = r.delta_q < 0.10
ax.errorbar(r.delta_g, y, xerr=1.96 * r.delta_se, fmt="none", ecolor="#bbbbbb", lw=1)
ax.scatter(r.delta_g[~sig], y[~sig], s=22, color="#777777", label="q ≥ 0.10")
ax.scatter(r.delta_g[sig], y[sig], s=34, color="#c0392b", label="q < 0.10 (FDR)")
ax.axvline(0, color="k", lw=0.8)
ax.set_yticks(y)
ax.set_yticklabels(r.industry, fontsize=7)
ax.set_xlabel("γ(0.95) − γ(0.05), 95% band\n(extra SMB slope on high-VIX days: upper tail minus lower tail)")
ax.set_title("Does the high-VIX shift in SMB exposure differ between the tails?", fontsize=10)
ax.legend(loc="upper left", fontsize=8)
plt.tight_layout()
plt.savefig(out / "fig_forest_q95_minus_q05.png", dpi=170)
plt.close()

# ---- Figure 2: gamma(tau) against the OLS gamma and its 95% band. Rule: a QR point outside the OLS band differs from OLS.
# Six industries: most QR points outside the OLS band, ties broken by |t| of q95 - q05.
G_ = np.column_stack([res[f"g_{q:.2f}"] for q in TAUS])
lo_o, hi_o = (res.ols_gamma - 1.96 * res.ols_se).values[:, None], (res.ols_gamma + 1.96 * res.ols_se).values[:, None]
res["n_outside"] = ((G_ > hi_o) | (G_ < lo_o)).sum(1)
sel = res.assign(a=res.delta_t.abs()).sort_values(["n_outside", "a"], ascending=False).head(6)
fig, axs = plt.subplots(2, 3, figsize=(11.5, 6.6), sharex=True)
for ax, (_, row) in zip(axs.ravel(), sel.iterrows()):
    g = np.array([row[f"g_{q:.2f}"] for q in TAUS])
    s = se_t.loc[row.industry].values.astype(float)
    lo, hi = row.ols_gamma - 1.96 * row.ols_se, row.ols_gamma + 1.96 * row.ols_se
    ax.axhspan(lo, hi, color="#2c6fbb", alpha=0.25, lw=0, label="OLS 95% band")
    ax.axhline(row.ols_gamma, color="#2c6fbb", lw=1.8, label="OLS γ")
    ax.fill_between(TAUS, g - 1.96 * s, g + 1.96 * s, color="#c0392b", alpha=0.13, lw=0)
    ax.plot(TAUS, g, "-", color="#c0392b", lw=1.5)
    out_ = (g > hi) | (g < lo)
    ax.scatter(np.array(TAUS)[~out_], g[~out_], s=40, facecolor="white", edgecolor="#c0392b", zorder=3, label="QR γ(τ), inside OLS band")
    ax.scatter(np.array(TAUS)[out_], g[out_], s=70, color="#c0392b", marker="D", zorder=3, label="QR γ(τ), outside OLS band")
    ax.axhline(0, color="k", lw=0.6)
    ax.set_title(f"{row.industry}   {int(row.n_outside)} of 5 outside   Δ={row.delta_g:+.2f} (t={row.delta_t:+.1f})", fontsize=8.5)
    ax.set_xticks(TAUS)
h, l = axs[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=4, fontsize=8.5, frameon=False)
for ax in axs[1]:
    ax.set_xlabel("quantile τ of the return given the factors")
for ax in axs[:, 0]:
    ax.set_ylabel("extra SMB slope on high-VIX days")
fig.suptitle("Where quantile regression says something different from OLS", fontsize=11.5)
fig.text(0.5, 0.045, "Red shade: 95% bootstrap band of the QR slope. Blue shade: 95% band of the OLS slope. A diamond means the QR slope lies outside the OLS band.",
         ha="center", fontsize=8, color="#444")
plt.tight_layout(rect=(0, 0.08, 1, 0.96))
plt.savefig(out / "fig_gamma_tau_vs_ols.png", dpi=170)
plt.close()

# ---- tables
def row_str(d):
    return d.round(3)


top = res.reindex(res.delta_t.abs().sort_values(ascending=False).index).head(10)
tab = top[["industry", "g_0.05", "g_0.50", "g_0.95", "delta_g", "delta_t", "delta_q", "ols_gamma", "ols_t"]].rename(columns={
    "g_0.05": "γ(.05)", "g_0.50": "γ(.50)", "g_0.95": "γ(.95)", "delta_g": "γ(.95)−γ(.05)", "delta_t": "t",
    "delta_q": "q", "ols_gamma": "OLS γ", "ols_t": "OLS t"})
jt2 = jt.rename(columns={"sum_t2": "sum of t²", "boot_p_joint": "joint bootstrap p", "share_|t|>1.96": "share |t|>1.96",
                         "n_q<0.10": "n with q<0.10", "n_pos": "n t>+1.96", "n_neg": "n t<−1.96"})
prof2 = prof.rename(columns={"share_|t|>1.96": "share |t|>1.96", "n_pos": "n t>+1.96", "n_neg": "n t<−1.96"})
n_diff = int((res.delta_q < 0.10).sum())
ols_sig = int((res.ols_t.abs() > 1.96).sum())
(out / "tables.md").write_text(
    "## Joint tests\n" + jt2.round(3).to_markdown(index=False) + "\n\n## γ(τ) by quantile (share of 49 industries significant)\n"
    + prof2.to_markdown(index=False) + "\n\n## Ten industries with the largest |t| for γ(0.95) − γ(0.05)\n"
    + tab.round(3).to_markdown(index=False) + f"\n\nIndustries with q<0.10 on q95−q05: {n_diff}. OLS |t|>1.96: {ols_sig}.\n")
print((out / "tables.md").read_text())
