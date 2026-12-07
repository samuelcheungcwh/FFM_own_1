"""Link step 3 to step 4: is the tail tilt of the SMB loading specific to high-VIX days? (49 industries)

For each industry, spread = SMB slope at tau 0.95 minus at tau 0.05:
    plain (step 3), calm days (step 4: b), high-VIX days (step 4: b + gamma).
Both steps resample the same days in draw b (same seed, sample and block length), so the spreads can be subtracted.
Usage: python src/s4_link.py   (run s3_qr_ff5.py and s4_qr_vix.py first)
"""
import numpy as np
import pandas as pd

from common import out_dir
from qrboot import test_zero
from s4_qr_vix import BS, G

a, b = out_dir("03_qr_ff5"), out_dir("04_qr_vix")
e3, e4 = np.load(a / "est_all.npy"), np.load(b / "est_all.npy")
d3, d4 = np.load(a / "bootstrap_draws.npz")["dr"], np.load(b / "bootstrap_draws.npz")["dr"]
assert len(d3) == len(d4), "steps 3 and 4 need the same number of draws"
SMB3 = 2                                                    # const, Mkt-RF, SMB, ...


def spread(e):
    return e[..., 4, :] - e[..., 0, :]


plain = spread(e3)[:, SMB3], spread(d3)[:, :, SMB3]
calm = spread(e4)[:, BS], spread(d4)[:, :, BS]
high = calm[0] + spread(e4)[:, G], calm[1] + spread(d4)[:, :, G]
rows = []
for lab, (e, d) in [("plain spread (step 3)", plain), ("calm-day spread", calm), ("high-VIX spread", high),
                    ("calm-day minus plain", (calm[0] - plain[0], calm[1] - plain[1])),
                    ("high-VIX minus calm-day (= gamma tail difference)", (high[0] - calm[0], high[1] - calm[1]))]:
    s, _ = test_zero(e, d)
    rows.append({"SMB slope, tau .95 minus .05": lab, **s, "industries_negative": int((e < 0).sum())})
tab = pd.DataFrame(rows)
tab.round(4).to_csv(b / "link_to_step3.csv", index=False)
print(tab.to_markdown(index=False, floatfmt=".3f"))
