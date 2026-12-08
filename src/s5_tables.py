"""Step 5 tables: (a) VIX cut-offs 25, 30 and mean+1SD against the baseline 80th percentile; (b) dropping one
high-VIX episode at a time (baseline cut-off), with its own estimates. 49 industries, daily. Model as in steps 2 and 4 (D and D x SMB).
No coefficient is averaged across industries.
Writes data/summary/high_vix_episodes.{csv,md} and output/05_robustness/{thresholds,drop_episodes}.md
Usage: python src/s5_tables.py [--B 500]   (QR bootstrap draws are cached in output/05_robustness/draws_*.npz)
"""
import argparse

import numpy as np
import pandas as pd

from common import INTERACTIONS, ROOT, design, episodes, load, out_dir, threshold_value, vix_dummy
from qrboot import TAUS, bootstrap, fit_ols, fit_qr, test_zero
from s2_vix_ols import LAGS, NAMES, boot_pvalue
from s4_qr_vix import G
from vixols import bh_qvalues, fit, wald_zero

BASE = "VIX > 80th pct"
THRESHOLDS = [(BASE, "p80"), ("VIX > 25", "25"), ("VIX > 30", "30"), ("VIX > mean+1SD", "1sd")]


def md(d):
    return d.to_markdown(index=False, disable_numparse=True, colalign=("left",) + ("right",) * (d.shape[1] - 1))


def ols(f, Y, D, w, B):
    base = np.column_stack([design(f).values, D.values])
    z = D.values * f[w].values
    r = fit(Y, base, z, LAGS)
    cl = f.index.to_period("M").astype(str).values
    r["joint_p"] = boot_pvalue(Y, base, z, cl, "zero", wald_zero(r["gamma"], r["V"])[0], B)
    r["q"] = bh_qvalues(r["p"])
    return r


def ols_row(r, b):
    sig = b["q"] < 0.10
    return {"Joint p": f"{r['joint_p']:.3f}", "t > 1.96": int((r["t"] > 1.96).sum()),
            "t < -1.96": int((r["t"] < -1.96).sum()), "q < 0.10": int((r["q"] < 0.10).sum()),
            "Same sign as baseline": int((np.sign(r["gamma"]) == np.sign(b["gamma"])).sum()),
            "Correlation with baseline": f"{np.corrcoef(r['gamma'], b['gamma'])[0, 1]:.3f}",
            f"Baseline {int(sig.sum())}: still q < 0.10": int((r["q"][sig] < 0.10).sum())}


def cell(r, i):
    return f"{r['gamma'][i]:.3f} ({r['t'][i]:.2f})"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--B", type=int, default=500)
    a = ap.parse_args()
    out = out_dir("05_robustness")
    summ = ROOT / "data/summary"
    summ.mkdir(parents=True, exist_ok=True)
    f, sets = load("daily")
    ex = sets["Industry 49"]
    names = np.array([NAMES.get(c, c) for c in ex.columns])
    Y, vix = ex.values, f["VIX_lag1"]
    D = {lab: vix_dummy(vix, threshold_value(s, vix)) for lab, s in THRESHOLDS}
    eps = episodes(D[BASE])
    labels = [f"{x:%Y-%m} to {y:%Y-%m}" for x, y, _ in eps]

    # ---- episode table -> data/summary
    ep = pd.DataFrame([{"Episode": k + 1, "Start": f"{x:%Y-%m-%d}", "End": f"{y:%Y-%m-%d}",
                        "Trading days": len(vix.loc[x:y]), f"Days with {BASE}": n,
                        **{f"Days with {lab}": int(D[lab].loc[x:y].sum()) for lab, _ in THRESHOLDS[1:]},
                        "Peak VIX": f"{vix.loc[x:y].max():.1f}"} for k, (x, y, n) in enumerate(eps)])
    ep.to_csv(summ / "high_vix_episodes.csv", index=False)
    outside = int(D[BASE].sum()) - sum(n for _, _, n in eps)
    (summ / "high_vix_episodes.md").write_text(
        f"# High-VIX episodes (previous-day VIX above its 80th percentile, {threshold_value('p80', vix):.2f}; daily 1990-01 to 2026-09)\n\n"
        "An episode joins high-VIX days no more than 60 trading days apart and is listed if it has at least 20 of them. "
        f"{outside} of the {int(D[BASE].sum())} high-VIX days fall outside the listed episodes.\n\n" + md(ep) + "\n")

    # ---- (a) thresholds
    regime = pd.DataFrame([{"Scenario": lab, "Cut-off": f"{threshold_value(s, vix):.2f}",
                            "High-VIX days": int(D[lab].sum()), "Share of days": f"{D[lab].mean():.1%}"}
                           for lab, s in THRESHOLDS])
    res = {(lab, w): ols(f, Y, D[lab], w, 999) for lab, _ in THRESHOLDS for w in INTERACTIONS}
    base = res[BASE, "SMB"]
    t_ols = pd.DataFrame([{"Scenario": lab, **ols_row(res[lab, "SMB"], base)} for lab, _ in THRESHOLDS])
    t_other = pd.DataFrame([{"Scenario": lab,
                             **{f"{w}: joint p": f"{res[lab, w]['joint_p']:.3f}" for w in ["RMW", "CMA"]},
                             **{f"{w}: q < 0.10": int((res[lab, w]['q'] < 0.10).sum()) for w in ["RMW", "CMA"]}}
                            for lab, _ in THRESHOLDS])
    sig = np.flatnonzero(base["q"] < 0.10)
    sig = sig[np.argsort(-np.abs(base["t"][sig]))]
    t_ind = pd.DataFrame([{"Industry": names[i], **{lab: cell(res[lab, "SMB"], i) for lab, _ in THRESHOLDS}} for i in sig])

    q_zero, q_nq, q_tail, q_vs, base_est = [], [], [], [], None
    for lab, spec in THRESHOLDS:
        X = design(f, D[lab], "SMB", True).values
        est, bols = fit_qr(X, Y), fit_ols(X, Y)
        if lab == BASE:
            z = np.load(out_dir("04_qr_vix") / "bootstrap_draws.npz")
            dr, dg = z["dr"], z["dols"]
            base_est = est
        else:
            cache = out / f"draws_{spec}.npz"
            if cache.exists():
                z = np.load(cache)
                dr, dg = z["dr"], z["dols"]
            else:
                dr, dols = bootstrap(X, Y, a.B)
                dg = dols[:, :, G]
                np.savez_compressed(cache, dr=dr, dols=dg)
        zero = [test_zero(est[:, k, G], dr[:, :, k, G])[0] for k in range(len(TAUS))]
        q_zero.append({"Scenario": lab, **{f"τ = {q:.2f}": f"{s['joint_p']:.3f}" for q, s in zip(TAUS, zero)}})
        q_nq.append({"Scenario": lab, **{f"τ = {q:.2f}": f"{s['n_t>1.96']} / {s['n_t<-1.96']} / {s['n_q<0.10']}"
                                         for q, s in zip(TAUS, zero)}})
        delta = est[:, 4, G] - est[:, 0, G]
        s = test_zero(delta, dr[:, :, 4, G] - dr[:, :, 0, G])[0]
        bdelta = base_est[:, 4, G] - base_est[:, 0, G]
        q_tail.append({"Scenario": lab, "Joint p": f"{s['joint_p']:.3f}", "q < 0.10": s["n_q<0.10"],
                       "Negative estimates": int((delta < 0).sum()),
                       "Correlation with baseline": f"{np.corrcoef(delta, bdelta)[0, 1]:.3f}"})
        q_vs.append({"Scenario": lab, **{f"τ = {q:.2f}": f"{test_zero(est[:, k, G] - bols[:, G], dr[:, :, k, G] - dg)[0]['joint_p']:.3f}"
                                         for k, q in enumerate(TAUS)}})
        print(lab, "done", flush=True)

    parts = ["# Robustness A: VIX thresholds (49 industries, daily 1990-01 to 2026-09)",
             "γ is the coefficient on D × SMB; D = 1 if previous-day VIX is above the cut-off. Joint p: all 49 "
             "coefficients are zero. q: Benjamini-Hochberg adjusted. The mean and SD of VIX are full-sample values.",
             "## A1. Regimes", md(regime),
             "## A2. OLS, D × SMB", "Joint p from a wild bootstrap clustered by month (999 draws).", md(t_ols),
             "## A3. OLS, D × RMW and D × CMA (one interaction at a time)", md(t_other),
             f"## A4. OLS γ (t) for the {len(sig)} industries with q < 0.10 at the baseline",
             f"HAC t-statistics, {LAGS} lags.", md(t_ind),
             f"## A5. Quantile regression: joint p for γ(τ) = 0 in every industry",
             f"Block bootstrap over dates, 21-day blocks, {a.B} draws.", md(pd.DataFrame(q_zero)),
             "## A6. Quantile regression: industries with t > 1.96 / t < -1.96 / q < 0.10", md(pd.DataFrame(q_nq)),
             "## A7. Tail difference γ(0.95) − γ(0.05)", md(pd.DataFrame(q_tail)),
             "## A8. Joint p for QR γ(τ) = OLS γ in every industry", md(pd.DataFrame(q_vs))]
    (out / "thresholds.md").write_text("\n\n".join(parts) + "\n")

    # ---- (b) drop one episode at a time, baseline cut-off
    drops, d_ols, d_qr = {}, [], []
    for lab, (x, y, _) in zip(labels, eps):
        keep = ~((f.index >= x) & (f.index <= y))
        fk, Yk = f[keep], Y[keep]
        Dk = D[BASE][keep]
        r = drops[lab] = ols(fk, Yk, Dk, "SMB", 499)
        shift = np.abs(r["gamma"] - base["gamma"]) / base["se"]
        d_ols.append({"Dropped episode": lab, "Days removed": int((~keep).sum()), "High-VIX days left": int(Dk.sum()),
                      **ols_row(r, base), "Largest change in γ (baseline SEs)": f"{shift.max():.2f} ({names[shift.argmax()]})"})
        est = fit_qr(design(fk, Dk, "SMB", True).values, Yk)
        delta, bdelta = est[:, 4, G] - est[:, 0, G], base_est[:, 4, G] - base_est[:, 0, G]
        d_qr.append({"Dropped episode": lab,
                     **{f"corr, τ = {q:.2f}": f"{np.corrcoef(est[:, k, G], base_est[:, k, G])[0, 1]:.3f}"
                        for k, q in enumerate(TAUS)},
                     "Tail difference: negative": int((delta < 0).sum()),
                     "Tail difference: corr": f"{np.corrcoef(delta, bdelta)[0, 1]:.3f}"})
        print("drop", lab, "done", flush=True)

    def block(cols):
        return pd.DataFrame([{"Industry": names[i], "None (baseline)": cell(base, i),
                              **{c: cell(drops[c], i) for c in cols}} for i in sig])

    parts = ["# Robustness B: dropping one high-VIX episode at a time (baseline 80th-percentile cut-off, 49 industries)",
             "All days from the start to the end of the episode are removed, calm days inside it included. Episode "
             "dates: data/summary/high_vix_episodes.md.",
             "## B1. OLS, D × SMB, re-estimated without each episode", "Joint p from a wild bootstrap clustered by "
             "month (499 draws).", md(pd.DataFrame(d_ols)),
             f"## B2. OLS γ (t) for the {len(sig)} baseline industries, episodes 1 to 5", md(block(labels[:5])),
             f"## B3. Same, episodes 6 to {len(labels)}", md(block(labels[5:])),
             "## B4. Quantile regression without each episode (point estimates only, no standard errors)",
             "Correlations are across the 49 industries, between γ(τ) with the episode removed and γ(τ) on the full sample.",
             md(pd.DataFrame(d_qr))]
    (out / "drop_episodes.md").write_text("\n\n".join(parts) + "\n")
    print((summ / "high_vix_episodes.md").read_text())
    print((out / "thresholds.md").read_text())
    print((out / "drop_episodes.md").read_text())


if __name__ == "__main__":
    main()
