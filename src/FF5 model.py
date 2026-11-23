from pathlib import Path
import pandas as pd
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
factors = pd.read_csv(ROOT / "data/processed/five_factors.csv", index_col=0, parse_dates=True)
returns = pd.read_csv(ROOT / "data/processed/return_25.csv", index_col=0, parse_dates=True)

# Set up variables
rf = factors["RF"]
X = {name: factors[name] for name in ["Mkt-RF", "SMB", "HML", "RMW", "CMA"]}
X = sm.add_constant(pd.DataFrame(X))

# set up regression model
results = {}
for portfolio in returns.columns:
    y = returns[portfolio] - rf
    model = sm.OLS(y,X).fit()
    row = model.params.rename(lambda k: "alpha" if k == "const" else k).to_dict()
    row["t(alpha)"] = model.tvalues["const"]
    row["R2"] = model.rsquared
    results[portfolio] = row

def stars(p):
    if p < 0.01:
        return "***"
    elif p < 0.05:
        return "**"
    elif p < 0.1:
        return "*"
    else:
        return ""

for portfolio in returns.columns:
    y = returns[portfolio] - rf
    model = sm.OLS(y, X).fit(cov_type="HAC", cov_kwds={"maxlags": 6})

    row = model.params.rename(lambda k: "alpha" if k == "const" else k).to_dict()
    row["p_alpha"] = model.pvalues["const"]
    row["significance"] = stars(row["p(alpha)"])
    row["R2"] = model.rsquared
    results[portfolio] = row

# present results in a table
table = pd.DataFrame(results).T.round(3)
print(table.to_string())
print(f"Average R2: {table['R2'].mean():.3f}")
