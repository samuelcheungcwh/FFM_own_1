"""Step 2 verification: (A) is the VIX regime informative and which specification (dummy / continuous / main effect),
(B) is daily data reasonable for these tests.  Output: output/02_ols_vix/verification.csv files + printed tables;
the write-up is assembled by s2_vix_ols.py from verification_*.csv.
Usage: python src/s2_verify.py
"""
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

from common import FACTORS, HAC_LAGS, PROC, episodes, load, out_dir, vix_dummy
from vixols import adj_r2, fit, wald_zero

L = HAC_LAGS["daily"]
INTER = ["SMB", "RMW", "CMA"]


def main():
    out = out_dir("02_ols_vix")
    f, sets = load("daily")
    D = vix_dummy(f["VIX_lag1"], 25).values
    vz = ((f["VIX_lag1"] - f["VIX_lag1"].mean()) / f["VIX_lag1"].std()).values
    vw = np.clip(vz, *np.percentile(vz, [1, 99]))          # winsorised continuous VIX (limits leverage of 2008 / 2020 spikes)
    F = f[FACTORS].values
    c1 = np.ones((len(f), 1))
    base = np.column_stack([c1, F])
    res = {}

    # ---- A1: is the regime informative / what does it look like
    ep = episodes(pd.Series(D, index=f.index))
    rows = []
    for k in ["Mkt-RF", "SMB", "HMLO", "RMW", "CMA"]:
        x = f[k].values
        rows.append({"series": k, "mean_calm": x[D == 0].mean(), "mean_high": x[D == 1].mean(),
                     "t_diff_mean": stats.ttest_ind(x[D == 1], x[D == 0], equal_var=False).statistic,
                     "sd_calm": x[D == 0].std(), "sd_high": x[D == 1].std(), "sd_ratio": x[D == 1].std() / x[D == 0].std()})
    reg = pd.DataFrame(rows)
    reg.round(4).to_csv(out / "verification_regime.csv", index=False)
    info = {"T": len(f), "high_days": int(D.sum()), "share_high": D.mean(), "n_episodes": len(ep),
            "lag1_autocorr_D": pd.Series(D).autocorr(1), "VIX_mean": f["VIX_lag1"].mean(), "VIX_sd": f["VIX_lag1"].std(),
            "days_VIX_gt20": float((f["VIX_lag1"] > 20).mean()), "days_VIX_gt30": float((f["VIX_lag1"] > 30).mean())}
    for k in INTER:
        info[f"corr(D, D*{k})"] = np.corrcoef(D, D * f[k].values)[0, 1]
        info[f"corr(D*{k}, z*{k})"] = np.corrcoef(D * f[k].values, vz * f[k].values)[0, 1]
    pd.Series(info).to_csv(out / "verification_info.csv", header=["value"])
    print(reg.round(3).to_string(), "\n", pd.Series(info).round(3).to_string())

    # ---- A2: specifications, per set and interaction
    rows, tmat = [], {}
    for sname, ex in sets.items():
        Y = ex.values
        ar0 = adj_r2(Y, base)
        for w in INTER:
            x = f[w].values
            specs = {
                "M1: D x X": (base, D * x),
                "M2: D + D x X": (np.column_stack([base, D]), D * x),
                "M3: z x X": (base, vz * x),
                "M4: z + z x X": (np.column_stack([base, vz]), vz * x),
                "M3w: z(winsorised 1/99) x X": (base, vw * x),
                "M5: D x X, plus z x X (tests z x X given D x X)": (np.column_stack([base, D * x]), vz * x),
                "M6: D x X plus D (tests D main effect in M2)": (np.column_stack([base, D * x]), D),
            }
            for name, (Xo, z) in specs.items():
                r = fit(Y, Xo, z, L)
                W, dfw, pw = wald_zero(r["gamma"], r["V"])
                tmat[(sname, w, name)] = r["t"]
                rows.append({"set": sname, "interaction": w, "spec": name, "wald": W, "df": dfw, "wald_p": pw,
                             "share_sig5": (np.abs(r["t"]) > 1.96).mean(), "mean_abs_t": np.abs(r["t"]).mean(),
                             "mean_gamma": r["gamma"].mean(), "mean_dAdjR2_vs_FF5": (adj_r2(Y, np.column_stack([Xo, z])) - ar0).mean()})
    spec = pd.DataFrame(rows)
    spec.round(5).to_csv(out / "verification_specs.csv", index=False)
    cr = []
    for sname in sets:
        for w in INTER:
            t = lambda m: tmat[(sname, w, m)]
            cr.append({"set": sname, "interaction": w,
                       "corr_t(M1,M2)": np.corrcoef(t("M1: D x X"), t("M2: D + D x X"))[0, 1],
                       "corr_t(M2,M4)": np.corrcoef(t("M2: D + D x X"), t("M4: z + z x X"))[0, 1],
                       "corr_t(M1,M3)": np.corrcoef(t("M1: D x X"), t("M3: z x X"))[0, 1],
                       "corr_t(M1,M3w)": np.corrcoef(t("M1: D x X"), t("M3w: z(winsorised 1/99) x X"))[0, 1]})
    corr = pd.DataFrame(cr)
    corr.round(4).to_csv(out / "verification_spec_corr.csv", index=False)
    print(spec.round(4).to_string(), "\n", corr.round(3).to_string())

    # D main effect: size (alpha shift in % per day) for industries
    ex = sets["Industry 49"]
    xo = np.column_stack([base, D * f["SMB"].values])
    r = fit(ex.values, xo, D, L)
    pd.DataFrame({"portfolio": ex.columns, "D_main_effect_pct_day": r["gamma"], "t": r["t"]}).round(4).to_csv(
        out / "verification_D_main_effect.csv", index=False)
    print("D main effect (industries, ctrl D x SMB): mean %.4f %%/day, share sig %.2f, mean |t| %.2f" %
          (r["gamma"].mean(), (np.abs(r["t"]) > 1.96).mean(), np.abs(r["t"]).mean()))

    # ---- B: daily-data checks (industries, M2 with SMB, plus FF5 residual diagnostics)
    Y = sets["Industry 49"].values
    e = Y - base @ np.linalg.lstsq(base, Y, rcond=None)[0]
    T = len(e)
    ac = np.array([[np.corrcoef(e[k:, j], e[:-k, j])[0, 1] for j in range(e.shape[1])] for k in range(1, 11)])
    Q = T * (T + 2) * ((ac ** 2) / (T - np.arange(1, 11))[:, None]).sum(0)
    diag = {"mean_resid_AC1": ac[0].mean(), "share_AC1_sig5": (np.abs(ac[0]) > 1.96 / np.sqrt(T)).mean(),
            "share_LjungBox10_reject5": (stats.chi2.sf(Q, 10) < 0.05).mean(),
            "mean_resid_sd_ratio_high_calm": np.mean([e[D == 1, j].std() / e[D == 0, j].std() for j in range(e.shape[1])])}
    ex25 = sets["Size/BM 25"].values
    e25 = ex25 - base @ np.linalg.lstsq(base, ex25, rcond=None)[0]
    diag["mean_resid_AC1_25"] = np.mean([np.corrcoef(e25[1:, j], e25[:-1, j])[0, 1] for j in range(25)])
    pd.Series(diag).to_csv(out / "verification_daily_diag.csv", header=["value"])
    print(pd.Series(diag).round(4).to_string())

    # HAC lag sensitivity (M2, SMB, industries) and month-clustered
    xo = np.column_stack([base, D])
    cl = f.index.to_period("M").astype(str).values
    rows = []
    for w in INTER:
        z = D * f[w].values
        for name, kw in [("White (0 lags)", dict(lags=0)), ("HAC 5", dict(lags=5)), ("HAC 10 (used)", dict(lags=10)),
                         ("HAC 21", dict(lags=21)), ("HAC 63", dict(lags=63)), ("cluster by month", dict(cluster=cl))]:
            r = fit(Y, xo, z, **kw)
            W, dfw, pw = wald_zero(r["gamma"], r["V"])
            rows.append({"interaction": w, "se_method": name, "share_sig5": (np.abs(r["t"]) > 1.96).mean(),
                         "mean_abs_t": np.abs(r["t"]).mean(), "wald": W, "wald_p": pw})
    lag = pd.DataFrame(rows)
    lag.round(4).to_csv(out / "verification_se_methods.csv", index=False)
    print(lag.round(3).to_string())

    # daily vs monthly loadings (FF5, no VIX), industries and 25
    fm, setm = load("monthly")
    rows = []
    for sname in ["Industry 49", "Size/BM 25"]:
        bd = np.linalg.lstsq(base, sets[sname].values, rcond=None)[0]
        Xm = np.column_stack([np.ones(len(fm)), fm[FACTORS].values])
        bm = np.linalg.lstsq(Xm, setm[sname].values, rcond=None)[0]
        for i, k in enumerate(["alpha"] + FACTORS):
            if k == "alpha":
                continue
            rows.append({"set": sname, "factor": k, "corr_daily_monthly": np.corrcoef(bd[i], bm[i])[0, 1],
                         "mean_daily": bd[i].mean(), "mean_monthly": bm[i].mean(),
                         "slope_monthly_on_daily": np.polyfit(bd[i], bm[i], 1)[0]})
    # Dimson-type check on the market loading: add 1 and 2 lags of Mkt-RF (nonsynchronous trading)
    mk = f["Mkt-RF"].values
    Xd = np.column_stack([base[2:], mk[1:-1], mk[:-2]])
    bdim = np.linalg.lstsq(Xd, Y[2:], rcond=None)[0]
    dim = {"mean_Mkt_beta_plain": np.linalg.lstsq(base, Y, rcond=None)[0][1].mean(),
           "mean_sum_Mkt_beta_dimson_2lags": (bdim[1] + bdim[-2] + bdim[-1]).mean(),
           "mean_lag1_beta": bdim[-2].mean(), "mean_lag2_beta": bdim[-1].mean()}
    load_cmp = pd.DataFrame(rows)
    load_cmp.round(4).to_csv(out / "verification_loadings_daily_vs_monthly.csv", index=False)
    pd.Series(dim).round(4).to_csv(out / "verification_dimson.csv", header=["value"])
    print(load_cmp.round(3).to_string(), "\n", pd.Series(dim).round(4).to_string())

    # monthly cross-check: D_m = 1[VIX close on last trading day of the previous month > 25]
    v = pd.read_csv(PROC / "daily_vix.csv", index_col=0, parse_dates=True)["VIX"].dropna()
    me = v.groupby(v.index.to_period("M")).last()
    Dm_all = (me.shift(1) > 25).astype(float)
    Dm_all.index = Dm_all.index.to_timestamp()
    Dm = Dm_all.reindex(fm.index)
    ok = Dm.notna().values
    fm2, Dm = fm[ok], Dm[ok].values
    Xm0 = np.column_stack([np.ones(len(fm2)), fm2[FACTORS].values, Dm])
    rows = []
    for sname in ["Industry 49", "Size/BM 25"]:
        Ym = setm[sname][ok].values
        for w in INTER:
            rm = fit(Ym, Xm0, Dm * fm2[w].values, HAC_LAGS["monthly"])
            xo_d = np.column_stack([base, D])
            rd = fit(sets[sname].values, xo_d, D * f[w].values, L)
            Wm = wald_zero(rm["gamma"], rm["V"]) if sname == "Size/BM 25" else (np.nan, 0, np.nan)
            rows.append({"set": sname, "interaction": w, "months": len(fm2), "high_months": int(Dm.sum()),
                         "corr_gamma_daily_monthly": np.corrcoef(rm["gamma"], rd["gamma"])[0, 1],
                         "corr_t_daily_monthly": np.corrcoef(rm["t"], rd["t"])[0, 1],
                         "sign_agree": (np.sign(rm["gamma"]) == np.sign(rd["gamma"])).mean(),
                         "monthly_share_sig5": (np.abs(rm["t"]) > 1.96).mean(), "daily_share_sig5": (np.abs(rd["t"]) > 1.96).mean(),
                         "monthly_mean_gamma": rm["gamma"].mean(), "daily_mean_gamma": rd["gamma"].mean()})
    mc = pd.DataFrame(rows)
    mc.round(4).to_csv(out / "verification_monthly_crosscheck.csv", index=False)
    print(mc.round(3).to_string())


if __name__ == "__main__":
    main()
