"""Step 4 report: figures and tables.md. Run s3_qr_ff5.py, s4_qr_vix.py, s4_vs_ols.py and s4_link.py first."""
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import FACTORS, base_threshold, design, load, out_dir, vix_dummy
from qrboot import fit_qr, test_zero
from s2_vix_ols import NAMES
from s3_qr_ff5 import pseudo_r2, slope_equality
from s4_qr_vix import BS, G, PARAMS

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

# ---- tables (no "|" inside any cell or header: markdown reads it as a column break)
main_set = len(sys.argv) < 2
set_name = "Industry 49" if main_set else "Size/BM 25"
step3 = out_dir("03_qr_ff5" if main_set else "03_qr_ff5/size_bm25")
est = np.load(out / "est_all.npy")                              # (N,5,8)
dr = np.load(out / "bootstrap_draws.npz")["dr"]                 # (B,N,5,8)
N = len(res)
DI = PARAMS.index("D")


def md(d):
    return d.to_markdown(index=False, disable_numparse=True,
                         colalign=("left",) + ("right",) * (d.shape[1] - 1))


def f3(x):
    return f"{x:.3f}"


def counts(s):
    return {"Joint p": f3(s["joint_p"]), "t > 1.96": s["n_t>1.96"], "t < -1.96": s["n_t<-1.96"], "q < 0.10": s["n_q<0.10"]}


# Table 1: is the coefficient zero for every portfolio, quantile by quantile
t1 = {}
for lab, j in [("γ", G), ("δ", DI)]:
    t1[lab] = pd.DataFrame([{"Quantile": f"{q:.2f}", **counts(test_zero(est[:, k, j], dr[:, :, k, j])[0])}
                            for k, q in enumerate(TAUS)])

# Table 2: slope equality across the five quantiles
t2, per_equal = [], []
for lab, e_, d_ in [("Calm-day SMB slope β", est[:, :, BS], dr[:, :, :, BS]),
                    ("High-VIX shift γ", est[:, :, G], dr[:, :, :, G]),
                    ("High-VIX SMB slope β + γ", est[:, :, BS] + est[:, :, G], dr[:, :, :, BS] + dr[:, :, :, G])]:
    p, W, q = slope_equality(e_, d_)
    t2.append({"Slope": lab, "Joint p": f3(p), "q < 0.10": int((q < 0.10).sum())})
    per_equal.append(pd.DataFrame({"coefficient": lab, "industry": res.industry, "wald": W, "q": q}))
pd.concat(per_equal).round(5).to_csv(out / "slope_equality.csv", index=False)

# Table 3: tail and quartile differences
t3 = []
for lab, j, hi, lo in [("γ(0.95) − γ(0.05)", G, 4, 0), ("γ(0.75) − γ(0.25)", G, 3, 1),
                       ("β(0.95) − β(0.05), calm days", BS, 4, 0)]:
    t3.append({"Difference": lab, **counts(test_zero(est[:, hi, j] - est[:, lo, j], dr[:, :, hi, j] - dr[:, :, lo, j])[0])})

# Table 4: QR gamma against OLS gamma (from s4_vs_ols.py)
vs = pd.read_csv(out / "qr_vs_ols_joint.csv")
t4 = pd.DataFrame({"Quantile": [f"{q:.2f}" for q in vs.tau], "Joint p": vs.joint_boot_p.map(f3),
                   "q < 0.10": vs["n_q<0.10"].astype(int)})

# Table 5: fit with and without the VIX terms
f, sets = load("daily")
ex = sets[set_name]
assert [NAMES.get(c, c) for c in ex.columns] == list(res.industry)
CUT = base_threshold(f["VIX_lag1"])
D = vix_dummy(f["VIX_lag1"], CUT)
Y = ex.values
X0, X2 = design(f).values, design(f, D, "SMB", True).values
X1 = X2[:, :-1]                                                  # FF5 + D, no interaction
e0, e1 = np.load(step3 / "est_all.npy"), fit_qr(X1, Y)
T = len(Y)
r0, r1, r2 = [1 - (1 - pseudo_r2(X, Y, e)) * (T - 1) / (T - X.shape[1]) for X, e in [(X0, e0), (X1, e1), (X2, est)]]
pd.DataFrame({"industry": np.repeat(res.industry.values, len(TAUS)), "tau": np.tile(TAUS, N), "ff5": r0.ravel(),
              "ff5_D": r1.ravel(), "ff5_D_DxSMB": r2.ravel()}).round(6).to_csv(out / "pseudo_r2.csv", index=False)
t5 = pd.DataFrame({"Quantile": [f"{q:.2f}" for q in TAUS],
                   "FF5": [f"{v:.4f}" for v in r0.mean(0)],
                   "+ D": [f"{v:.4f}" for v in r1.mean(0)],
                   "+ D, D×SMB": [f"{v:.4f}" for v in r2.mean(0)],
                   "Gain from D (pp)": [f"{v:.3f}" for v in 100 * (r1 - r0).mean(0)],
                   "Gain from D×SMB (pp)": [f"{v:.3f}" for v in 100 * (r2 - r1).mean(0)]})

# Table 6: link to step 3 (49 industries only, from s4_link.py)
t6 = None
if main_set:
    lk = pd.read_csv(out / "link_to_step3.csv")
    t6 = pd.DataFrame({"SMB slope, τ = 0.95 minus 0.05": ["Plain FF5 (step 3)", "Calm days", "High-VIX days",
                                                          "Calm days minus plain", "High-VIX minus calm days"],
                       "Joint p": lk.joint_p.map(f3), "t > 1.96": lk["n_t>1.96"], "t < -1.96": lk["n_t<-1.96"],
                       "q < 0.10": lk["n_q<0.10"], "Negative estimates": lk.industries_negative})

# Table 7: individual portfolios
top = res.reindex(res.delta_t.abs().sort_values(ascending=False).index).head(10)
t7 = pd.DataFrame({"Portfolio": top.industry,
                   **{f"γ({q:.2f})": top[f"g_{q:.2f}"].map(f3) for q in (0.05, 0.50, 0.95)},
                   "Difference": top.delta_g.map(f3), "t": top.delta_t.map("{:.2f}".format), "q": top.delta_q.map(f3),
                   "OLS γ": top.ols_gamma.map(f3), "OLS t": top.ols_t.map("{:.2f}".format)})

MODEL = r"""## Model

For each portfolio $i$ and quantile $\tau \in \{0.05, 0.25, 0.50, 0.75, 0.95\}$:

$$
Q_\tau(r_{it} \mid F_t, D_t) = \alpha_i(\tau) + b_i(\tau)' F_t + \delta_i(\tau) D_t + \gamma_i(\tau)\, D_t \mathrm{SMB}_t,
\qquad D_t = \mathbf{1}[\mathrm{VIX}_{t-1} > c]
$$

$F_t = (\mathrm{MktRF}_t, \mathrm{SMB}_t, \mathrm{HMLO}_t, \mathrm{RMW}_t, \mathrm{CMA}_t)'$, and $\beta_i(\tau)$ is the SMB element of $b_i(\tau)$.
$c$ is the 80th percentile of lagged VIX over the whole sample. HMLO is HML orthogonalised on the other four factors, so
$\beta_i(\tau)$ differs from the standard FF5 SMB loading; $\gamma_i(\tau)$ does not."""

KEY = """| Column | Meaning |
|---|---|
| Joint p | Bootstrap p-value for the null holding in every portfolio at once (sum of squared t, or of Wald statistics) |
| t > 1.96, t < -1.96 | Number of portfolios above or below the unadjusted 5% critical value |
| q < 0.10 | Number of portfolios still significant after Benjamini-Hochberg adjustment |"""

parts = [f"# Step 4: quantile regression with the VIX regime ({set_name}, daily 1990-01 to 2026-09, bootstrap {len(dr)} draws)",
         MODEL,
         f"p-values and standard errors come from a bootstrap that resamples blocks of 21 trading days. N = {N} portfolios, "
         f"T = {T:,} days, of which {int(D.sum()):,} are high-VIX (cut-off c = {CUT:.2f}). The smallest possible p is {1 / (len(dr) + 1):.3f}.",
         KEY,
         "## Table 1a. Is the SMB slope unchanged on high-VIX days?", r"$H_0: \gamma_i(\tau) = 0 \ \forall i$", md(t1["γ"]),
         "## Table 1b. Is the quantile intercept unchanged on high-VIX days?", r"$H_0: \delta_i(\tau) = 0 \ \forall i$", md(t1["δ"]),
         "## Table 2. Slope equality across all five quantiles",
         r"$H_0$: the slope is the same at $\tau$ = 0.05, 0.25, 0.50, 0.75 and 0.95, for every $i$. Wald statistic with 4 "
         "restrictions per portfolio, bootstrap covariance (as in step 3, Table 4).",
         md(pd.DataFrame(t2)),
         "## Table 3. Differences between quantiles", r"$H_0$: the difference is zero for every $i$.", md(pd.DataFrame(t3)),
         "## Table 4. QR shift against OLS shift", r"$H_0: \gamma_i(\tau) = \gamma_i^{OLS} \ \forall i$", md(t4),
         "## Table 5. Fit: adjusted pseudo R², average across portfolios",
         "Koenker and Machado (1999) $R^1(\\tau)$ with a degrees-of-freedom adjustment (step 3 Table 5 reports it unadjusted, "
         "so the FF5 column differs slightly). pp = percentage "
         "points. These are descriptive, not tests.",
         md(t5)]
if t6 is not None:
    parts += ["## Table 6. Link to step 3", r"$H_0$: the row quantity is zero for every $i$.", md(t6)]
parts += [f"## Table {7 if main_set else 6}. Ten portfolios with the largest absolute t for γ(0.95) − γ(0.05)",
          f"Picked after estimation. OLS γ has absolute t above 1.96 in {int((res.ols_t.abs() > 1.96).sum())} of {N} portfolios.",
          md(t7),
          "## Figures", "![Tail difference in the high-VIX shift](fig_forest_q95_minus_q05.png)",
          "![Quantile shift against OLS](fig_gamma_tau_vs_ols.png)"]
(out / "tables.md").write_text("\n\n".join(parts) + "\n")
print((out / "tables.md").read_text())
