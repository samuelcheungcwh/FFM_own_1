"""Step 2: daily OLS with a VIX regime interaction, portfolio by portfolio.

    r_it = a_i + b_i'FF5_t + d_i D_t + g_i D_t X_t + e_it,     D_t = 1[VIX(t-1) > 25]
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

from common import FACTORS, INTERACTIONS, load, out_dir, vix_dummy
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


TESTS = ["interaction", "wald_all_zero", "p_all_zero", "wald_all_equal", "p_all_equal", "n_|t|>1.96", "n_q<0.10"]
FIT = ["interaction", "mean_R2_FF5", "mean_R2_FF5_D", "mean_R2_with", "mean_R2_increase_pp", "max_R2_increase_pp",
       "mean_partial_R2_pct", "max_partial_R2_pct"]
COLS = ["portfolio", "calm", "gamma", "t", "q", "high", "high_q", "partial_R2_pct", "R2_increase_pp"]


def md_table(df, cols, fmt=".3f"):
    return df[cols].to_markdown(index=False, floatfmt=fmt)


def blocks(tabs, joints, label, interactions, full_list=False):
    out = [f"\n### {label}: joint tests\n" + md_table(joints, TESTS), f"\n### {label}: fit\n" + md_table(joints, FIT, ".4f")]
    for w in interactions:
        t = tabs[tabs.interaction == w].sort_values("gamma", ascending=False)
        title = "all portfolios, ranked by change" if full_list else "portfolios with q < 0.10, ranked by change"
        if not full_list:
            t = t[t.q < 0.10]
        out.append(f"\n### {label}, D x {w}: {title}\n" + (md_table(t, COLS) if len(t) else "None."))
    return out


def forest(t, path):
    t = t.sort_values("gamma").reset_index(drop=True)
    y, sig = np.arange(len(t)), (t.q < 0.10).values
    fig, ax = plt.subplots(figsize=(7, 10))
    ax.errorbar(t.gamma, y, xerr=1.96 * t.se, fmt="none", ecolor="#bbbbbb", lw=1)
    ax.scatter(t.gamma[~sig], y[~sig], s=22, color="#777777", label="q ≥ 0.10")
    ax.scatter(t.gamma[sig], y[sig], s=34, color="#c0392b", label="q < 0.10")
    ax.axvline(0, color="k", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(t.portfolio, fontsize=7)
    ax.set_ylim(-1, len(t))
    ax.set_xlabel("change in SMB loading on high-VIX days (γ), with 95% band")
    ax.set_title("49 industries ranked by the change in SMB exposure", fontsize=10)
    ax.legend(loc="lower right", fontsize=8)
    plt.tight_layout()
    plt.savefig(path, dpi=170)
    plt.close()


def main(B):
    out = out_dir("02_ols_vix")
    f, sets = load("daily")
    D = vix_dummy(f["VIX_lag1"], 25).values
    res = {}
    for s, ex in sets.items():
        pairs = [estimate(f, ex, D, w, B) for w in INTERACTIONS]
        res[s] = (pd.concat([p[0] for p in pairs]), pd.DataFrame([p[1] for p in pairs]))
        print(s, "done", flush=True)
    pd.concat([t.assign(set=s) for s, (t, _) in res.items()]).round(5).to_csv(out / "results_by_portfolio.csv", index=False)
    pd.concat([j.assign(set=s) for s, (_, j) in res.items()]).round(5).to_csv(out / "joint_tests.csv", index=False)
    tabs, joints = res["Industry 49"]
    smb = tabs[tabs.interaction == "SMB"]
    forest(smb, out / "fig_forest_SMB.png")
    info = (f"Daily, {f.index[0]:%Y-%m-%d} to {f.index[-1]:%Y-%m-%d}, T = {len(f)}; D = 1 on {int(D.sum())} days "
            f"({100 * D.mean():.1f}%).")
    key = ("Columns: calm = loading when D = 0; gamma = change; high = calm + gamma; q = BH-adjusted p-value; "
           "partial_R2_pct and R2_increase_pp are in percent and percentage points. "
           "p_all_zero / p_all_equal are wild cluster bootstrap p-values.")
    md = ["# Step 2: OLS with D x SMB, 49 industries", info, "Model: r = a + b'FF5 + d D + g (D x SMB) + e. " + key,
          "\n![forest](fig_forest_SMB.png)"]
    md += blocks(smb, joints[joints.interaction == "SMB"], "49 industries", ["SMB"])
    (out / "summary.md").write_text("\n".join(md) + "\n")
    ap = ["# Step 2 appendix", info, key, "\n## A. 49 industries, D x SMB: full ranking",
          md_table(smb.sort_values("gamma", ascending=False), COLS), "\n## B. 49 industries, D x RMW and D x CMA"]
    rest = ["RMW", "CMA"]
    ap += blocks(tabs[tabs.interaction.isin(rest)], joints[joints.interaction.isin(rest)], "49 industries", rest)
    t25, j25 = res["Size/BM 25"]
    ap += ["\n## C. 25 size x B/M portfolios (SMB exposure is partly built into these)"]
    ap += blocks(t25, j25, "25 portfolios", INTERACTIONS)
    (out / "appendix.md").write_text("\n".join(ap) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--B", type=int, default=999)
    main(ap.parse_args().B)
