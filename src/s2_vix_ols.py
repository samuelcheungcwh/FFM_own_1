"""Step 2: daily OLS with a VIX regime interaction, portfolio by portfolio.

    r_it = a_i + b_i'FF5_t + d_i D_t + g_i D_t X_t + e_it,     D_t = 1[VIX(t-1) > 80th percentile]
Main: 49 industries, X = SMB. Appendix: RMW and CMA (one interaction at a time) and the 25 size x B/M portfolios.
SMB-type loading is b_X on calm days and b_X + g on high-VIX days. FF5 uses HMLO.
Partial R2 = share of the variance left by FF5 + D that D x X explains. R2 increase = R2(with) - R2(without D x X).
HAC se with 21 lags; joint Wald tests with wild cluster (calendar month) bootstrap p-values; BH q-values across portfolios.
Output: output/02_ols_vix/  (summary.md, appendix.md, results_by_portfolio.csv, joint_tests.csv, fig_forest_SMB.png)
Usage: python src/s2_vix_ols.py [--B 999]
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from common import FACTORS, INTERACTIONS, base_threshold, load, out_dir, vix_dummy
from vixols import bh_qvalues, fit, wald_equal, wald_zero

LAGS = 21
NAMES = {"Agric": "Agriculture", "Food": "Food Products", "Soda": "Candy & Soda", "Beer": "Beer & Liquor", "Smoke": "Tobacco",
         "Toys": "Recreation", "Fun": "Entertainment", "Books": "Printing & Publishing", "Hshld": "Consumer Goods",
         "Clths": "Apparel", "Hlth": "Healthcare", "MedEq": "Medical Equipment", "Drugs": "Pharmaceuticals",
         "Chems": "Chemicals", "Rubbr": "Rubber & Plastics", "Txtls": "Textiles", "BldMt": "Construction Materials",
         "Cnstr": "Construction", "Steel": "Steel Works", "FabPr": "Fabricated Products", "Mach": "Machinery",
         "ElcEq": "Electrical Equipment", "Autos": "Autos & Trucks", "Aero": "Aircraft", "Ships": "Shipbuilding & Rail Equip.",
         "Guns": "Defense", "Gold": "Precious Metals", "Mines": "Metal Mining", "Coal": "Coal", "Oil": "Petroleum & Gas",
         "Util": "Utilities", "Telcm": "Communication", "PerSv": "Personal Services", "BusSv": "Business Services",
         "Hardw": "Computers", "Softw": "Software", "Chips": "Electronic Equipment", "LabEq": "Measuring & Control Equip.",
         "Paper": "Business Supplies", "Boxes": "Shipping Containers", "Trans": "Transportation", "Whlsl": "Wholesale",
         "Rtail": "Retail", "Meals": "Restaurants & Hotels", "Banks": "Banking", "Insur": "Insurance", "RlEst": "Real Estate",
         "Fin": "Trading", "Other": "Other"}

def boot_pvalue(Y, Xo, z, cl, mode, W_obs, B, seed=0):
    gbar = None
    if mode == "zero":
        B0 = np.linalg.lstsq(Xo, Y, rcond=None)[0]
        fit0 = Xo @ B0
    else:
        gbar = fit(Y, Xo, z, LAGS)["gamma"].mean()
        Yr = Y - gbar * z[:, None]
        B0 = np.linalg.lstsq(Xo, Yr, rcond=None)[0]
        fit0 = Xo @ B0 + gbar * z[:, None]
    e0 = Y - fit0
    codes = np.unique(cl, return_inverse=True)[1]
    rng = np.random.default_rng(seed)
    W = np.empty(B)
    for i in range(B):                                     # one fit is ~0.02 s, so serial is fast enough
        w = rng.choice([-1.0, 1.0], codes.max() + 1)[codes]
        r = fit(fit0 + w[:, None] * e0, Xo, z, LAGS)
        W[i] = (wald_zero if mode == "zero" else wald_equal)(r["gamma"], r["V"])[0]
    return (1 + (W >= W_obs).sum()) / (B + 1)


def r2(Y, X):
    e = Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]
    return 1 - (e ** 2).sum(0) / ((Y - Y.mean(0)) ** 2).sum(0)


def estimate(f, ex, D, w, B):
    """Per-portfolio results and joint tests for one interaction."""
    Y = ex.values
    ff5 = np.column_stack([np.ones(len(f)), f[FACTORS].values])
    base = np.column_stack([ff5, D])
    z = D * f[w].values
    r = fit(Y, base, z, LAGS)
    full = np.column_stack([base, z])
    b = r["B"][1 + FACTORS.index(w)]
    # b + g and its se: same model with the regressor split into calm-day and high-VIX-day parts
    split = base.copy()
    split[:, 1 + FACTORS.index(w)] = (1 - D) * f[w].values
    hi = fit(Y, split, z, LAGS)
    names = [NAMES.get(c, c) for c in ex.columns]
    tab = pd.DataFrame({"portfolio": names, "interaction": w, "calm": b, "gamma": r["gamma"], "se": r["se"], "t": r["t"],
                        "q": bh_qvalues(r["p"]), "high": hi["gamma"], "high_se": hi["se"],
                        "high_q": bh_qvalues(hi["p"]), "partial_R2_pct": 100 * r["partial_R2"],
                        "R2_with": r2(Y, full), "R2_increase_pp": 100 * (r2(Y, full) - r2(Y, base))})
    cl = f.index.to_period("M").astype(str).values
    W0, We = wald_zero(r["gamma"], r["V"])[0], wald_equal(r["gamma"], r["V"])[0]
    joint = {"interaction": w, "N": Y.shape[1], "wald_all_zero": W0, "p_all_zero": boot_pvalue(Y, base, z, cl, "zero", W0, B),
             "wald_all_equal": We, "p_all_equal": boot_pvalue(Y, base, z, cl, "equal", We, B),
             "n_|t|>1.96": int((np.abs(r["t"]) > 1.96).sum()), "n_q<0.10": int((tab.q < 0.10).sum()),
             "mean_R2_FF5": r2(Y, ff5).mean(), "mean_R2_FF5_D": r2(Y, base).mean(), "mean_R2_with": tab.R2_with.mean(),
             "mean_R2_increase_pp": tab.R2_increase_pp.mean(), "max_R2_increase_pp": tab.R2_increase_pp.max(),
             "mean_partial_R2_pct": tab.partial_R2_pct.mean(), "max_partial_R2_pct": tab.partial_R2_pct.max()}
    return tab, joint


COLS = {"portfolio": "Portfolio", "calm": "Calm loading", "gamma": "Change γ", "t": "t (γ)", "q": "q (γ)",
        "high": "High-VIX loading", "high_q": "q (high)", "partial_R2_pct": "Partial R² (%)", "R2_increase_pp": "ΔR² (pp)"}

DATA = """## Data

| Item | Description |
|---|---|
| Portfolio returns | 49 industry portfolios (appendix: 25 size x B/M), value-weighted, daily, Kenneth French Data Library |
| Factors and risk-free rate | Fama-French five factors, daily, same source |
| VIX | Daily close, FRED series VIXCLS |
| Sample | {start} to {end}, T = {T} trading days |
| Dependent variable | Portfolio return minus the risk-free rate, in % per day |
| High-VIX days | D = 1 on {days} days ({share:.1f}% of the sample), cut-off c = {cut:.2f} (80th percentile) |
"""

MODEL = r"""## Model

For each portfolio $i$, estimated by OLS, one portfolio at a time:

$$
r_{{it}} = \alpha_i + \beta_i' F_t + \delta_i D_t + \gamma_i \left(D_t \times {x}_t\right) + \varepsilon_{{it}},
\qquad D_t = \mathbf{{1}}\left[\mathrm{{VIX}}_{{t-1}} > c\right]
$$

$$
F_t = \left(\mathrm{{MktRF}}_t,\ \mathrm{{SMB}}_t,\ \mathrm{{HMLO}}_t,\ \mathrm{{RMW}}_t,\ \mathrm{{CMA}}_t\right)'
$$

- $r_{{it}}$ is the excess return. HMLO is HML orthogonalised on the other four factors, so the {name} loading differs from the standard FF5 loading; $\gamma_i$ does not.
- $c$ is the 80th percentile of lagged VIX over the whole sample (value in the data table).
- The {name} loading is $\beta_{{i,{name}}}$ on calm days and $\beta_{{i,{name}}} + \gamma_i$ on high-VIX days.
- VIX is lagged one day, so the regime is known before the return is realised.
"""

KEY = r"""**How to read the columns**

| Column | Meaning |
|---|---|
| Calm loading | $\beta_{i,X}$: loading on factor $X$ when $D_t = 0$ |
| Change γ | $\gamma_i$: how much the loading changes when $D_t = 1$ |
| t (γ) | t statistic of $\gamma_i$, HAC standard errors with 21 lags |
| q (γ) | p-value of $H_0: \gamma_i = 0$, Benjamini-Hochberg adjusted across portfolios |
| High-VIX loading | $\beta_{i,X} + \gamma_i$: loading when $D_t = 1$ |
| q (high) | Adjusted p-value of $H_0: \beta_{i,X} + \gamma_i = 0$, that is, whether the high-VIX loading itself is zero. It does **not** test the change |
| Partial R² (%) | Share of the variance left by FF5 + D that the interaction explains |
| ΔR² (pp) | Rise in R² from adding the interaction, in percentage points |
"""


def md_table(df, fmt=".3f"):
    return df.to_markdown(index=False, floatfmt=fmt)


def portfolio_table(t):
    return md_table(t[list(COLS)].rename(columns=COLS))


def joint_block(joints):
    """Joint tests written as hypotheses, one row per interaction and null."""
    rows = []
    for _, j in joints.iterrows():
        for null, key, df in [("all γ = 0", "zero", int(j.N)), ("all γ equal", "equal", int(j.N) - 1)]:
            rows.append({"Interaction": f"D x {j.interaction}", "Null hypothesis": null,
                         "Wald statistic": f"{j[f'wald_all_{key}']:.1f}", "Restrictions": df,
                         "Bootstrap p": f"{j[f'p_all_{key}']:.3f}",
                         "At 5%": "reject" if j[f"p_all_{key}"] < 0.05 else "fail to reject"})
    counts = pd.DataFrame({"Interaction": "D x " + joints.interaction, "Portfolios": joints.N,
                           "Significant one at a time (t above 1.96 in size)": joints["n_|t|>1.96"],
                           "Still significant after adjustment (q < 0.10)": joints["n_q<0.10"]})
    return "\n".join([
        r"$$H_0^{\text{zero}}: \gamma_1 = \cdots = \gamma_N = 0 \qquad H_0^{\text{equal}}: \gamma_1 = \cdots = \gamma_N$$", "",
        md_table(pd.DataFrame(rows)), "",
        "Wald statistics use the HAC covariance across all portfolios. p-values come from a wild cluster bootstrap "
        "(clusters = calendar months, 999 draws).", "", md_table(counts)])


def fit_block(joints):
    t = joints[["interaction", "mean_R2_FF5", "mean_R2_FF5_D", "mean_R2_with", "mean_R2_increase_pp",
                "max_R2_increase_pp", "mean_partial_R2_pct", "max_partial_R2_pct"]]
    t.columns = ["Interaction", "Mean R² FF5", "Mean R² FF5+D", "Mean R² with interaction", "Mean ΔR² (pp)",
                 "Max ΔR² (pp)", "Mean partial R² (%)", "Max partial R² (%)"]
    return md_table(t, ".4f")


def blocks(tabs, joints, label, interactions):
    out = [f"\n### {label}: joint tests\n\n" + joint_block(joints), f"\n### {label}: fit\n\n" + fit_block(joints)]
    for w in interactions:
        t = tabs[(tabs.interaction == w) & (tabs.q < 0.10)].sort_values("gamma", ascending=False)
        out.append(f"\n### {label}, D x {w}: portfolios with q < 0.10, ranked by change\n\n"
                   + (portfolio_table(t) if len(t) else "None."))
    return out


def top_changes(t, n=10):
    """The n portfolios with the largest change in absolute value, largest first."""
    return t.reindex(t.gamma.abs().sort_values(ascending=False).index).head(n)


def forest(t, path):
    t = top_changes(t).iloc[::-1].reset_index(drop=True)
    y, sig = np.arange(len(t)), (t.q < 0.10).values
    fig, ax = plt.subplots(figsize=(7.5, 10))
    ax.errorbar(t.gamma, y, xerr=1.96 * t.se, fmt="none", ecolor="#999999", lw=1)
    ax.scatter(t.gamma[sig], y[sig], color="#c0392b", zorder=3, label="q < 0.10")
    ax.scatter(t.gamma[~sig], y[~sig], facecolors="white", edgecolors="#555555", zorder=3, label="q ≥ 0.10")
    ax.axvline(0, color="k", lw=0.8)
    ax.set_yticks(y, t.portfolio)
    ax.set_xlabel("change in SMB loading on high-VIX days (γ), with 95% interval")
    ax.set_title("10 industries with the largest change in SMB exposure", fontsize=10)
    ax.legend(loc="lower left", fontsize=8)
    plt.tight_layout()
    plt.savefig(path, dpi=170)
    plt.close()


def main(B):
    out = out_dir("02_ols_vix")
    f, sets = load("daily")
    cut = base_threshold(f["VIX_lag1"])
    D = vix_dummy(f["VIX_lag1"], cut).values
    res = {}
    for s, ex in sets.items():
        pairs = [estimate(f, ex, D, w, B) for w in INTERACTIONS]
        res[s] = (pd.concat([p[0] for p in pairs]), pd.DataFrame([p[1] for p in pairs]))
        print(s, "done", flush=True)
    pd.concat([t.assign(set=s) for s, (t, _) in res.items()]).round(5).to_csv(out / "results_by_portfolio.csv", index=False)
    pd.concat([j.assign(set=s) for s, (_, j) in res.items()]).round(5).to_csv(out / "joint_tests.csv", index=False)
    tabs, joints = res["Industry 49"]
    smb, j_smb = tabs[tabs.interaction == "SMB"], joints[joints.interaction == "SMB"]
    forest(smb, out / "fig_forest_SMB.png")
    data = DATA.format(start=f"{f.index[0]:%Y-%m-%d}", end=f"{f.index[-1]:%Y-%m-%d}", T=len(f), days=int(D.sum()),
                       share=100 * D.mean(), cut=cut)
    md = ["# Step 2: OLS with a VIX regime interaction on SMB, 49 industries\n", data,
          MODEL.format(x=r"\mathrm{SMB}", name="SMB"),
          "## Joint tests across the 49 industries\n", joint_block(j_smb),
          "\n## Model fit\n", fit_block(j_smb),
          "\n## 10 industries with the largest change in SMB exposure\n",
          "Ranked by the size of γ, either sign. All 49 are in `appendix.md`.\n", portfolio_table(top_changes(smb)), "",
          KEY, "![10 largest changes in SMB exposure](fig_forest_SMB.png)"]
    (out / "summary.md").write_text("\n".join(md) + "\n")
    ap = ["# Step 2 appendix\n", data, KEY,
          "## A. 49 industries, D x SMB: full ranking\n", portfolio_table(smb.sort_values("gamma", ascending=False)),
          "\n## B. 49 industries, D x RMW and D x CMA (one interaction at a time)\n",
          MODEL.format(x="X", name="X") + "\nwith $X \\in \\{\\mathrm{RMW}, \\mathrm{CMA}\\}$."]
    rest = ["RMW", "CMA"]
    ap += blocks(tabs[tabs.interaction.isin(rest)], joints[joints.interaction.isin(rest)], "49 industries", rest)
    t25, j25 = res["Size/BM 25"]
    ap += ["\n## C. 25 size x B/M portfolios (SMB exposure is partly built into these)\n",
           "Same model, with $X \\in \\{\\mathrm{SMB}, \\mathrm{RMW}, \\mathrm{CMA}\\}$."]
    ap += blocks(t25, j25, "25 portfolios", INTERACTIONS)
    (out / "appendix.md").write_text("\n".join(ap) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--B", type=int, default=999)
    main(ap.parse_args().B)
