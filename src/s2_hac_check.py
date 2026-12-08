"""Step 2 appendix check: do the D x SMB results depend on the standard-error choice? (49 industries)
Same model as s2_vix_ols.py; the estimates do not change, only the standard errors.
Output: output/02_ols_vix/appendix_hac.md
"""
import numpy as np
import pandas as pd
from scipy import stats

from common import base_threshold, design, load, out_dir, vix_dummy
from vixols import bh_qvalues, fit

f, sets = load("daily")
Y = sets["Industry 49"].values
D = vix_dummy(f["VIX_lag1"], base_threshold(f["VIX_lag1"])).values
base = np.column_stack([design(f).values, D])
z = D * f["SMB"].values
month = f.index.to_period("M").astype(str).values
rows = []
for label, lags, cluster in [("White (0 lags)", 0, None), ("HAC 5", 5, None), ("HAC 10", 10, None),
                             ("HAC 21 (used)", 21, None), ("HAC 63", 63, None), ("clustered by month", 0, month)]:
    r = fit(Y, base, z, lags, cluster)
    rows.append({"standard errors": label, "industries |t|>1.96": int((np.abs(r["t"]) > 1.96).sum()),
                 "industries q<0.10": int((bh_qvalues(2 * stats.norm.sf(np.abs(r["t"]))) < 0.10).sum())})
md = "# D x SMB: sensitivity to the standard-error choice (49 industries)\n\n" + pd.DataFrame(rows).to_markdown(index=False) + "\n"
(out_dir("02_ols_vix") / "appendix_hac.md").write_text(md)
print(md)
