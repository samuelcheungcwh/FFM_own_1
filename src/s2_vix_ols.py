"""Step 2: daily OLS, FF5 + VIX-regime interaction, portfolio by portfolio (49 industries, 25 size x B/M).

Primary model (one per interaction X in SMB, RMW, CMA):   r_it = a_i + b_i'FF5_t + d_i D_t + g_i D_t X_t + e_it
with D_t = 1[VIX(t-1) > 25].  g_i = change in the loading on X after a high-VIX close; beta_high = b_iX + g_i.
Why this specification: see output/02_ols_vix/appendix.md (verification).  HAC with 21 lags (about one month).

For each set and interaction: gamma, HAC se, t, BH q-value, partial R2 for every portfolio; joint Wald tests over ALL
portfolios (H0: all gamma = 0; H0: all gamma equal), with wild cluster bootstrap p-values (cluster = calendar month,
same weights for all portfolios) because the high-VIX regime consists of only ~10 episodes.
Output: output/02_ols_vix/  (summary.md, appendix.md, gamma_by_portfolio.csv, joint_tests.csv, figure)
Usage: python src/s2_vix_ols.py [--B 499]        (run src/s2_verify.py first for the verification tables)
"""
import argparse

import numpy as np
import pandas as pd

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


def group_gamma(Y, f, D, w, idx_sort, idx_est):
    """Sort portfolios on the calm-day loading b estimated on days idx_sort, estimate gamma on the other days idx_est."""
    F = f[FACTORS].values
    c1 = np.ones((len(f), 1))
    base = np.column_stack([c1, F, D])
    z = D * f[w].values
    b = np.linalg.lstsq(np.column_stack([base, z])[idx_sort], Y[idx_sort], rcond=None)[0][1 + FACTORS.index(w)]
    r = fit(Y[idx_est], base[idx_est], z[idx_est], LAGS)
    return b, r["gamma"], r["se"]


def main(B):
    out = out_dir("02_ols_vix")
    f, sets = load("daily")
    D = vix_dummy(f["VIX_lag1"], 25).values
    F = f[FACTORS].values
    base = np.column_stack([np.ones(len(f)), F, D])        # const, FF5, D (main effect)
    cl = f.index.to_period("M").astype(str).values
    yr = f.index.year.values
    rows, joint, grp = [], [], []
    for sname, ex in sets.items():
        Y = ex.values
        for w in INTERACTIONS:
            z = D * f[w].values
            r = fit(Y, base, z, LAGS)
            beta = np.linalg.lstsq(np.column_stack([base, z]), Y, rcond=None)[0]
            bw = beta[1 + FACTORS.index(w)]                # calm-day loading on w
            q = bh_qvalues(r["p"])
            tab = pd.DataFrame({"set": sname, "interaction": w, "portfolio": ex.columns, "alpha": beta[0],
                                "beta_calm": bw, "gamma": r["gamma"], "beta_high": bw + r["gamma"], "se": r["se"], "t": r["t"],
                                "p": r["p"], "q_BH": q, "partial_R2": r["partial_R2"], "d_adjR2": r["d_adj_R2"]})
            rows.append(tab)
            W0, d0, p0 = wald_zero(r["gamma"], r["V"])
            We, de, pe = wald_equal(r["gamma"], r["V"])
            pb0 = boot_pvalue(Y, base, z, cl, "zero", W0, B)
            pbe = boot_pvalue(Y, base, z, cl, "equal", We, B)
            sig = np.abs(r["t"]) > 1.96
            joint.append({"set": sname, "interaction": w, "N": Y.shape[1], "wald_zero": W0, "df": d0, "p_asy": p0, "p_boot": pb0,
                          "wald_equal": We, "df_eq": de, "p_eq_asy": pe, "p_eq_boot": pbe,
                          "share_sig5": sig.mean(), "n_sig_pos": int((sig & (r["gamma"] > 0)).sum()),
                          "n_sig_neg": int((sig & (r["gamma"] < 0)).sum()), "n_q10": int((q < 0.10).sum()),
                          "mean_abs_t": np.abs(r["t"]).mean(), "mean_gamma": r["gamma"].mean(), "sd_gamma": r["gamma"].std(),
                          "mean_abs_gamma": np.abs(r["gamma"]).mean(),
                          "mean_d_adjR2": r["d_adj_R2"].mean(), "mean_partial_R2": r["partial_R2"].mean(),
                          "max_partial_R2": r["partial_R2"].max()})
            # terciles of calm loading, sorted on one half of the years, gamma estimated on the other half (and swapped)
            even, odd = np.flatnonzero(yr % 2 == 0), np.flatnonzero(yr % 2 == 1)
            gm = np.zeros((2, 3)); tm = np.zeros((2, 3)); bm = np.zeros((2, 3))
            for k, (a, b_) in enumerate([(even, odd), (odd, even)]):
                bsort, g_est, se_est = group_gamma(Y, f, D, w, a, b_)
                gr = pd.qcut(pd.Series(bsort).rank(method="first"), 3, labels=False).values
                for j in range(3):
                    m = gr == j
                    gm[k, j], bm[k, j] = g_est[m].mean(), bsort[m].mean()
                    tm[k, j] = (g_est[m] / se_est[m]).mean()
            for j, lab in enumerate(["low loading", "middle", "high loading"]):
                grp.append({"set": sname, "interaction": w, "group (by calm loading)": lab,
                            "mean_calm_loading": bm[:, j].mean(), "mean_gamma": gm[:, j].mean(), "mean_t": tm[:, j].mean()})
            print(sname, w, f"Wald0 {W0:.1f} p_boot {pb0:.3f}; equal {We:.1f} p_boot {pbe:.3f}; share sig {sig.mean():.2f}; n_q10 {(q < 0.10).sum()}", flush=True)
    G = pd.concat(rows)
    G.round(5).to_csv(out / "gamma_by_portfolio.csv", index=False)
    J = pd.DataFrame(joint)
    J.round(5).to_csv(out / "joint_tests.csv", index=False)
    pd.DataFrame(grp).round(5).to_csv(out / "group_by_loading.csv", index=False)
    # cross-interaction correlation of gammas / t across portfolios
    cc = []
    for s in sets:
        piv = G[G.set == s].pivot(index="portfolio", columns="interaction", values="gamma")
        pt = G[G.set == s].pivot(index="portfolio", columns="interaction", values="t")
        for a, b in [("SMB", "RMW"), ("SMB", "CMA"), ("RMW", "CMA")]:
            cc.append({"set": s, "pair": f"{a} vs {b}", "corr_gamma": piv[a].corr(piv[b]), "corr_t": pt[a].corr(pt[b])})
    pd.DataFrame(cc).round(4).to_csv(out / "gamma_cross_correlation.csv", index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--B", type=int, default=999)
    main(ap.parse_args().B)
