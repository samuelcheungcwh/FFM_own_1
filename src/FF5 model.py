"""Monthly FF5 on the 25 size x B/M portfolios, 1990-01 to 2026-09 (quick look; step 1 is the full version)."""
import pandas as pd
import statsmodels.api as sm

from common import FACTORS, load

factors, sets = load("monthly")
returns = sets["Size/BM 25"]          # already in excess of the risk-free rate
results = {}

def stars(p):
    if p < 0.01:
        return "***"
    elif p < 0.05:
        return "**"
    elif p < 0.1:
        return "*"
    else:
        return ""

# FF5 (HMLO in place of HML), Newey-West standard errors with 6 lags
X = sm.add_constant(factors[FACTORS])
for portfolio in returns.columns:
    model = sm.OLS(returns[portfolio], X).fit(cov_type="HAC", cov_kwds={"maxlags": 6})
    row = model.params.rename(lambda k: "alpha" if k == "const" else k).to_dict()
    row["p_alpha"] = model.pvalues["const"]
    row["significance"] = stars(row["p_alpha"])
    row["R2"] = model.rsquared
    results[portfolio] = row

# present results in a table
table = pd.DataFrame(results).T
num = table.columns.drop("significance")
table[num] = table[num].astype(float).round(3)
print(table.to_string())
print(f"Average R2: {table['R2'].mean():.3f}")
