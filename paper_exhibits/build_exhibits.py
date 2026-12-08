"""Collect the paper's tables (LaTeX) and figures (PNG) into paper_exhibits/.

Table numbers are copied from the markdown files in output/, not retyped.
Table 2 (5x5 coefficients, monthly 1990-2026) is estimated here.
Usage, from the project root: python paper_exhibits/build_exhibits.py
"""
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from common import FACTORS, HAC_LAGS, load, ols_hac  # noqa: E402

OUT = ROOT / "output"
HERE = ROOT / "paper_exhibits"
TAB, FIG = HERE / "tables", HERE / "figures"

S1, S2, S2A = "01_baseline/summary.md", "02_ols_vix/summary.md", "02_ols_vix/appendix.md"
S3, S4 = "03_qr_ff5/summary.md", "04_qr_vix/tables.md"
S5, S6 = "05_robustness/summary.md", "06_boot_sensitivity/summary.md"


def md_tables(path, base=OUT):
    """[(nearest headings joined, rows)] for every pipe table in a markdown file."""
    found, heads, block = [], {}, []
    for line in (base / path).read_text().splitlines() + [""]:
        if line.startswith("|"):
            block.append(line)
            continue
        if block:
            rows = [[c.strip() for c in re.split(r"(?<!\\)\|", r.strip()[1:-1])] for r in block]
            del rows[1]                                            # the |---| separator
            found.append((" / ".join(heads[k] for k in sorted(heads)), rows))
            block = []
        m = re.match(r"(#+)\s+(.*)", line)
        if m:
            level = len(m.group(1))
            heads = {k: v for k, v in heads.items() if k < level}
            heads[level] = m.group(2)
    return found


def pick(path, heading, nth=0, base=OUT):
    hits = [rows for h, rows in md_tables(path, base) if heading in h]
    return hits[nth]


def tex(s):
    for a, b in [("\\", ""), ("%", r"\%"), ("&", r"\&"), ("_", r"\_"), ("#", r"\#"),
                 ("γ", r"$\gamma$"), ("β", r"$\beta$"), ("δ", r"$\delta$"), ("τ", r"$\tau$"),
                 ("α", r"$\alpha$"), ("Δ", r"$\Delta$"), ("R²", r"$R^2$"), ("×", r"$\times$"),
                 ("−", "$-$"), ("<", r"$<$"), (">", r"$>$"), ("|", r"$|$")]:
        s = s.replace(a, b)
    return re.sub(r"^-(?=\d)", "$-$", s)


def tabular(rows, long=False):
    align = "l" + "r" * (len(rows[0]) - 1)
    head = " & ".join(tex(c) for c in rows[0]) + r" \\"
    body = [" & ".join(tex(c) for c in r) + r" \\" for r in rows[1:]]
    if long:
        return "\n".join([r"\footnotesize\setlength{\tabcolsep}{3pt}", rf"\begin{{longtable}}{{{align}}}", r"\toprule", head, r"\midrule", r"\endhead",
                          *body, r"\bottomrule", r"\end{longtable}"])
    return "\n".join([r"\adjustbox{max width=\textwidth}{%", rf"\begin{{tabular}}{{{align}}}", r"\toprule",
                      head, r"\midrule", *body, r"\bottomrule", r"\end{tabular}}"])


def columns(rows, keep, names=None):
    idx = [rows[0].index(k) for k in keep]
    out = [[r[i] for i in idx] for r in rows]
    if names:
        out[0] = names
    return out


def transpose(rows):
    return [list(r) for r in zip(*rows)]


def grid(fac_names):
    """Panels of 5x5 coefficients with HAC t: alpha, SMB, RMW, CMA."""
    f, sets = load("monthly")
    ex = sets["Size/BM 25"]
    fits = [ols_hac(ex[p], sm.add_constant(f[fac_names]), HAC_LAGS["monthly"]) for p in ex]
    panels = []
    for key, label in [("const", "α (% per month)"), ("SMB", "SMB"), ("RMW", "RMW"), ("CMA", "CMA")]:
        cells = np.array([f"{m.params[key]:.2f} ({m.tvalues[key]:.1f})" for m in fits]).reshape(5, 5)
        cells = np.char.replace(cells, "-0.00 ", "0.00 ")
        rows = [["", "Low B/M", "2", "3", "4", "High B/M"]]
        rows += [[n, *cells[i]] for i, n in enumerate(["Small", "2", "3", "4", "Big"])]
        panels.append((label, rows))
    return panels


def build_tables():
    """{file stem: (caption, [(panel title, rows)], long, source)}"""
    t = {}
    base_cols = ["set", "frequency", "N", "T", "GRS", "GRS_p", "mean_abs_alpha", "mean_adj_R2"]
    base_names = ["Portfolios", "Frequency", "N", "T", "GRS", "p(GRS)", "Mean |α|", "Mean adj. R²"]
    t["T01_ff5_summary"] = ("FF5 summary, 1990-2026 (alphas in % per month)",
                            [("", columns(pick(S1, "Table 1."), base_cols, base_names))], False, S1)
    t["T02_ff5_25_coefficients"] = ("25 size x B/M portfolios, monthly 1990-2026: coefficient (HAC t), HMLO model",
                                    grid(FACTORS), False, "estimated in build_exhibits.py")
    t["T03_vix_ols_summary"] = ("D x SMB, 49 industries: joint tests, counts and fit", [
        ("A. Joint tests", pick(S2, "Joint tests", 0)),
        ("B. Industries significant", pick(S2, "Joint tests", 1)),
        ("C. Model fit", transpose(pick(S2, "Model fit")))], False, S2)
    t["T04_vix_ols_top10"] = ("Ten industries with the largest change in SMB exposure",
                              [("", pick(S2, "10 industries"))], False, S2)
    t["T05_qr_ff5_spreads"] = ("Quantile regression on FF5: do loadings differ between quantiles?",
                               [("", pick(S3, "Table 1."))], False, S3)
    t["T06_qr_ff5_vs_ols"] = ("Quantile regression loadings against OLS loadings", [
        ("A. Joint bootstrap p", pick(S3, "Table 2.")),
        ("B. Number of industries with q < 0.10", pick(S3, "Table 3."))], False, S3)
    t["T07_qr_ff5_slope_equality"] = ("Slope equality across five quantiles, FF5",
                                      [("", pick(S3, "Table 4."))], False, S3)
    t["T08_qr_vix_tests"] = ("Quantile regression with D and D x SMB: joint tests", [
        ("A. γ(τ) = 0", pick(S4, "Table 1a.")), ("B. δ(τ) = 0", pick(S4, "Table 1b.")),
        ("C. Slope equality across quantiles", pick(S4, "Table 2.")),
        ("D. Differences between quantiles", pick(S4, "Table 3."))], False, S4)
    t["T09_qr_vix_top10"] = ("Ten industries with the largest |t| for γ(0.95) − γ(0.05)",
                             [("", pick(S4, "Table 7."))], False, S4)
    t["T10_robust_cutoffs"] = ("Alternative VIX cut-offs: joint p (industries with q < 0.10)", [
        ("A. Regimes", pick(S5, "Table A1.")), ("B. γ = 0", pick(S5, "Table A2.")),
        ("C. γ(0.95) = γ(0.05)", pick(S5, "Table A3."))], False, S5)

    t["A01_alpha_grids"] = ("FF5 alphas of the 25 portfolios, monthly 1990-2026: alpha (HAC t)",
                            [("", pick(S1, "Table 4."))], False, S1)
    t["A02_daily_vs_monthly"] = ("Daily against monthly data, 1990-2026",
                                 [("", columns(pick(S1, "Table 3."), ["set", "return_corr_mean", "return_corr_min", "alpha_corr"],
                                               ["Portfolios", "Return corr. (mean)", "Return corr. (min)",
                                                "Alpha corr."]))], False, S1)
    t["A03_vix_smb_all49"] = ("D x SMB, all 49 industries", [("", pick(S2A, "full ranking"))], True, S2A)
    t["A04_vix_rmw_cma"] = ("D x RMW and D x CMA, 49 industries", [
        ("A. Joint tests", pick(S2A, "49 industries: joint tests", 0)),
        ("B. Industries significant", pick(S2A, "49 industries: joint tests", 1)),
        ("C. Model fit", transpose(pick(S2A, "49 industries: fit"))),
        ("D. D x RMW, q < 0.10", pick(S2A, "49 industries, D x RMW")),
        ("E. D x CMA, q < 0.10", pick(S2A, "49 industries, D x CMA"))], False, S2A)
    t["A05_vix_25_portfolios"] = ("VIX interactions, 25 size x B/M portfolios", [
        ("A. Joint tests", pick(S2A, "25 portfolios: joint tests", 0)),
        ("B. Portfolios significant", pick(S2A, "25 portfolios: joint tests", 1))], False, S2A)
    t["A06_qr_fit"] = ("Fit of the quantile regressions", [
        ("A. FF5: QR against OLS slopes", pick(S3, "Table 5.", 1)),
        ("B. Adding D and D x SMB (adjusted pseudo R²)", pick(S4, "Table 5."))], False, S3 + ", " + S4)
    t["A07_qr_vix_vs_ols"] = ("QR γ against OLS γ, and link to the FF5 quantile results", [
        ("A. γ(τ) = OLS γ", pick(S4, "Table 4.")),
        ("B. SMB slope, 0.95 minus 0.05", pick(S4, "Table 6."))], False, S4)
    t["A08_robust_cutoffs_detail"] = ("Alternative cut-offs: further results", [
        ("A. QR γ = OLS γ (joint p)", pick(S5, "Table A4.")),
        ("B. OLS γ by industry (t)", pick(S5, "Table A5."))], False, S5)
    t["A09_leave_one_episode_out"] = ("Leaving out one high-VIX episode at a time", [
        ("A. OLS joint results", pick(S5, "Table B1.")), ("B. OLS γ, range", pick(S5, "Table B2.")),
        ("C. QR γ: correlation with full sample", pick(S5, "Table B3."))], False, S5)
    t["A10_bootstrap_sensitivity"] = ("Block length and random draws: joint p (industries with q < 0.10)", [
        ("A. Tests", pick(S6, "Step 6", 0)),
        ("B. Median standard error relative to main run", pick(S6, "Median bootstrap"))], False, S6)
    episodes = "data/summary/high_vix_episodes.md"
    t["A11_high_vix_episodes"] = ("High-VIX episodes", [("", columns(pick(episodes, "High-VIX", base=ROOT), ["Episode", "Start", "End", "Trading days",
                                        "Days with VIX > 80th pct", "Peak VIX"],
                                   ["Episode", "Start", "End", "Days", "High-VIX days", "Peak VIX"]))],
                                  False, episodes)
    t["X01_ff5_25_coefficients_standard_HML"] = (
        "ALTERNATIVE to Table 2: standard HML instead of HMLO", grid(["Mkt-RF", "SMB", "HML", "RMW", "CMA"]),
        False, "estimated in build_exhibits.py")
    return t


FIGURES = {
    "F01_vix_ols_smb_change": "02_ols_vix/fig_forest_SMB.png",
    "F02_qr_ff5_smb_selected": "03_qr_ff5/fig_selected_vs_ols.png",
    "F03_qr_ff5_tail_difference": "03_qr_ff5/fig_spread_by_factor.png",
    "F04_qr_vix_tail_difference": "04_qr_vix/fig_forest_q95_minus_q05.png",
    "F05_qr_vix_gamma_vs_ols": "04_qr_vix/fig_gamma_tau_vs_ols.png",
    "FA1_industry_alphas": "01_baseline/fig_industry_alpha.png",
    "FA2_25port_qr_ff5_selected": "03_qr_ff5/size_bm25/fig_selected_vs_ols.png",
    "FA3_25port_qr_ff5_tail_difference": "03_qr_ff5/size_bm25/fig_spread_by_factor.png",
    "FA4_25port_qr_vix_tail_difference": "04_qr_vix/size_bm25/fig_forest_q95_minus_q05.png",
    "FA5_25port_qr_vix_gamma_vs_ols": "04_qr_vix/size_bm25/fig_gamma_tau_vs_ols.png",
}

PREAMBLE = r"""\documentclass[11pt]{article}
\usepackage[margin=1in]{geometry}
\usepackage{booktabs,longtable,adjustbox,caption}
\captionsetup{labelformat=empty,justification=raggedright,singlelinecheck=false}
\begin{document}
\small
"""


def main():
    TAB.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    includes = []
    for stem, (caption, panels, long, _) in build_tables().items():
        number = stem.split("_")[0]
        prefix = {"T": "Table ", "A": "Table A", "X": "Table X"}[number[0]] + str(int(number[1:]))
        parts = []
        for title, rows in panels:
            if title:
                parts.append(rf"\par\medskip\textit{{{tex(title)}}}\par\smallskip")
            parts.append(tabular(rows, long))
        title = rf"{prefix}. {tex(caption)}"
        if long:
            body = "\n".join([rf"\textbf{{{title}}}\par", *parts])
        else:
            body = "\n".join([r"\begin{table}[!htbp]", rf"\caption{{{title}}}", r"\centering", *parts,
                              r"\end{table}"])
        (TAB / f"{stem}.tex").write_text(body + "\n")
        includes.append(rf"\input{{tables/{stem}.tex}}" + "\n" + r"\clearpage")
    for stem, src in FIGURES.items():
        shutil.copy2(OUT / src, FIG / f"{stem}.png")
    (HERE / "all_tables.tex").write_text(PREAMBLE + "\n".join(includes) + "\n\\end{document}\n")
    for _ in range(2):                                             # twice: longtable column widths
        run = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "all_tables.tex"],
                             cwd=HERE, capture_output=True, text=True, errors="replace")
        if run.returncode:
            sys.exit(run.stdout[-2000:])
    for ext in ("aux", "log"):
        (HERE / f"all_tables.{ext}").unlink(missing_ok=True)
    print(len(includes), "tables,", len(FIGURES), "figures")


if __name__ == "__main__":
    main()
