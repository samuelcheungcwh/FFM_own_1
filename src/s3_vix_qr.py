"""Step 3 (4.3): daily quantile regression, tau = 0.05, 0.25, 0.5, 0.75, 0.95.

  Base:         r = a(tau) + b(tau)'FF5
  Interaction:  r = a(tau) + b(tau)'FF5 + g(tau) * D * SMB,    D = 1[VIX(t-1) > 25]

Tests (cross-portfolio averages):
  - does g differ across quantiles?  g(0.95) - g(0.05), g(0.75) - g(0.25), and Wald "g equal at all five quantiles"
  - are quantile differences just a high-VIX effect?  SMB loading spread q95 - q05 in the base model vs the calm-day
    loading (b_SMB) and the high-VIX loading (b_SMB + g) in the interaction model.
Inference: circular block bootstrap over DATES. Blocks of consecutive trading days are resampled and every portfolio
keeps the same days (portfolios share days, so they are not independent clusters). Averages across portfolios are
computed inside each draw, so cross-portfolio correlation is in the standard errors.
Output: output/03_qr_vix/
Usage: python src/s3_vix_qr.py [--B 200] [--block 21]
"""
import argparse
import time
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.regression.quantile_regression import QuantReg

from common import FACTORS, QUANTILES, design, load, out_dir, threshold_value, vix_dummy

THR = "25"
NQ = len(QUANTILES)
Q05, Q25, Q50, Q75, Q95 = range(NQ)
SMB = 1 + FACTORS.index("SMB")      # column of SMB in the design (after const)
VARIANTS = {"FF5 + VIX x SMB": (False, 6), "FF5 + D + VIX x SMB": (True, 7)}   # (dummy?, column of D x SMB)


def fit_qr(X, Y, tol=1e-7):
    """Coefficients, shape (portfolios, quantiles, params)."""
    warnings.filterwarnings("ignore")
    out = np.empty((Y.shape[1], NQ, X.shape[1]))
    for j in range(Y.shape[1]):
        for i, q in enumerate(QUANTILES):
            out[j, i] = QuantReg(Y[:, j], X).fit(q=q, max_iter=2000, p_tol=tol).params
    return out


_G = {}


def _init(Xb, Xis, Y, block):
    _G.update(Xb=Xb, Xis=Xis, Y=Y, block=block)


def _draw(seed):
    rng = np.random.default_rng(seed)
    T, b = len(_G["Y"]), _G["block"]
    idx = ((rng.integers(0, T, int(np.ceil(T / b)))[:, None] + np.arange(b)) % T).ravel()[:T]   # same days for all portfolios
    Y = _G["Y"][idx]
    base = fit_qr(_G["Xb"][idx], Y, 1e-4) if _G["Xb"] is not None else None
    return base, [fit_qr(X[idx], Y, 1e-4) for X in _G["Xis"]]


def bootstrap(Xb, Xis, Y, block, B, seed0=0):
    """Xb: base design (or None); Xis: list of interaction designs. Returns (base draws, [draws per design])."""
    with Pool(initializer=_init, initargs=(Xb, Xis, Y, block)) as pool:
        res = pool.map(_draw, range(seed0, seed0 + B), chunksize=2)
    base = np.stack([r[0] for r in res]) if Xb is not None else None
    return base, [np.stack([r[1][v] for r in res]) for v in range(len(Xis))]


def wald_equal(est, draws):
    """H0: a coefficient is equal at all quantiles (contrasts with the median). est (NQ,), draws (B, NQ)."""
    c = [i for i in range(NQ) if i != Q50]
    d0, db = est[c] - est[Q50], draws[:, c] - draws[:, [Q50]]
    w = d0 @ np.linalg.pinv(np.cov(db, rowvar=False)) @ d0
    return w, 1 - stats.chi2.cdf(w, len(c))


def diff(label, point, boot):
    se = boot.std(ddof=1)
    return {"test": label, "estimate": point, "boot_se": se, "t": point / se,
            "p": 2 * (1 - stats.norm.cdf(abs(point / se)))}


def analyse_variant(ab, bb, ai, bi, ei, di, gam):
    """Tests for one interaction design. ab/bb: base average (NQ,P) and draws (B,NQ,P); ai/bi/ei/di: same for the
    interaction model, ei/di per portfolio; gam: column of D x SMB."""
    rows = []
    for hi, lo, lab in [(Q95, Q05, "q95 - q05"), (Q75, Q25, "q75 - q25")]:
        rows.append(diff(f"gamma(SMB x VIX): {lab}", ai[hi, gam] - ai[lo, gam], bi[:, hi, gam] - bi[:, lo, gam]))
    w, p = wald_equal(ai[:, gam], bi[:, :, gam])
    rows.append({"test": "gamma equal at all 5 quantiles (Wald chi2(4))", "estimate": w, "boot_se": np.nan, "t": np.nan, "p": p})
    rows.append(diff("SMB loading q95 - q05, base model", ab[Q95, SMB] - ab[Q05, SMB], bb[:, Q95, SMB] - bb[:, Q05, SMB]))
    rows.append(diff("SMB loading q95 - q05, calm days", ai[Q95, SMB] - ai[Q05, SMB], bi[:, Q95, SMB] - bi[:, Q05, SMB]))
    rows.append(diff("SMB loading q95 - q05, high-VIX days (b + g)",
                     ai[Q95, SMB] + ai[Q95, gam] - ai[Q05, SMB] - ai[Q05, gam],
                     bi[:, Q95, SMB] + bi[:, Q95, gam] - bi[:, Q05, SMB] - bi[:, Q05, gam]))
    rows.append(diff("base spread minus calm-day spread (SMB, q95 - q05)",
                     (ab[Q95, SMB] - ab[Q05, SMB]) - (ai[Q95, SMB] - ai[Q05, SMB]),
                     (bb[:, Q95, SMB] - bb[:, Q05, SMB]) - (bi[:, Q95, SMB] - bi[:, Q05, SMB])))
    se_p = (di[:, :, Q95, gam] - di[:, :, Q05, gam]).std(0, ddof=1)
    share = (np.abs((ei[:, Q95, gam] - ei[:, Q05, gam]) / se_p) > 1.96).mean()
    rows.append({"test": "share of portfolios rejecting gamma(q95) = gamma(q05) at 5%", "estimate": share,
                 "boot_se": np.nan, "t": np.nan, "p": np.nan})
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--B", type=int, default=200)
    ap.add_argument("--block", type=int, default=21)
    a = ap.parse_args()
    out = out_dir("03_qr_vix")
    f, sets = load("daily")
    D = vix_dummy(f["VIX_lag1"], threshold_value(THR, f["VIX_lag1"]))
    Xb = design(f).values
    Xis = [design(f, D, "SMB", dummy).values for dummy, _ in VARIANTS.values()]
    coefs, tests, md = [], [], []
    for s, ex in sets.items():
        t0 = time.time()
        Y = ex.values
        eb = fit_qr(Xb, Y)
        db, dis = bootstrap(Xb, Xis, Y, a.block, a.B)
        print(f"[{s}] B={a.B}: {time.time() - t0:.0f}s")
        ab, bb = eb.mean(0), db.mean(1)
        base_tab = None
        md.append(f"## {s}")
        for k, (name, (dummy, gam)) in enumerate(VARIANTS.items()):
            ei = fit_qr(Xis[k], Y)
            ai, bi = ei.mean(0), dis[k].mean(1)
            names = ["const"] + FACTORS + (["D"] if dummy else []) + ["SMB:D"]
            for model, avg, dr, nm in [("base", ab, bb, ["const"] + FACTORS), (name, ai, bi, names)]:
                if model == "base" and k > 0:
                    continue
                for j, n in enumerate(nm):
                    se = dr[:, :, j].std(0, ddof=1)
                    for i, q in enumerate(QUANTILES):
                        coefs.append({"set": s, "model": model, "param": n, "tau": q, "coef": avg[i, j],
                                      "boot_se": se[i], "t": avg[i, j] / se[i]})
            t = analyse_variant(ab, bb, ai, bi, ei, dis[k], gam)
            tests.append(t.assign(set=s, model=name))
            g = pd.DataFrame([c for c in coefs if c["set"] == s and c["model"] == name and c["param"] == "SMB:D"]
                             ).set_index("tau")[["coef", "boot_se", "t"]]
            if k == 0:
                bt = pd.DataFrame([c for c in coefs if c["set"] == s and c["model"] == "base"]).pivot(
                    index="param", columns="tau", values="coef").reindex(["const"] + FACTORS)
                md.append("### Base QR, average coefficient by quantile\n" + bt.round(3).to_markdown() + "\n")
            md += [f"### {name}: gamma(tau)\n" + g.round(4).to_markdown(),
                   f"\n### {name}: tests\n" + t.round(4).to_markdown(index=False) + "\n"]
    pd.DataFrame(coefs).round(5).to_csv(out / "coefficients.csv", index=False)
    pd.concat(tests).round(5).to_csv(out / "tests.csv", index=False)
    head = (f"# Step 3 (4.3): daily quantile regression, FF5 + VIX x SMB\n\nSample {f.index[0]:%Y-%m-%d} to "
            f"{f.index[-1]:%Y-%m-%d}, D = 1[VIX(t-1) > 25]. Two interaction models: exactly FF5 + D x SMB, and with the D "
            f"main effect added. Block bootstrap over dates (block {a.block} days, B = {a.B}), all portfolios resampled "
            "on the same days; cross-portfolio averages.\n\n")
    (out / "summary.md").write_text(head + "\n".join(md))


if __name__ == "__main__":
    main()
