"""(A2) stretching: a mouse with a missing arc fitted alone vs inside the joint fit, both against the full-coverage coordinate.
(B2) busulfan fitted alone (its own axis) vs on the joint axis."""
import numpy as np, pandas as pd
from testis_eval import load, fit, best_cut

b = fit(load(["0305", "0525"])); ref = b.obs["pseudostructure"]
def err(t):  # median |t - ref| on shared tubules, allowing the direction to flip
    r = ref.reindex(t.index); return min(np.nanmedian(np.abs(t - r)), np.nanmedian(np.abs((1 - t) - r)))
rows = []
for lo, hi in [(0, 120), (120, 240), (240, 360), (60, 240)]:
    j = load(["0305", "0525"]); drop = (j.obs["sample"] == "0305") & j.obs["AngleFromOrder"].between(lo, hi)
    j = fit(j[~drop.to_numpy()].copy()); tj = j.obs.loc[j.obs["sample"] == "0305", "pseudostructure"]
    s = load(["0305"]); s = fit(s[~s.obs["AngleFromOrder"].between(lo, hi).to_numpy()].copy()); ts = s.obs["pseudostructure"]
    rows.append((f"{lo}-{hi}", err(tj), err(ts)))
print(pd.DataFrame(rows, columns=["arc missing in 0305", "joint fit: median |error|", "fit alone: median |error|"]).round(3).to_string())
pd.DataFrame(rows, columns=["arc", "joint_err", "alone_err"]).to_csv("out/stress_stretch.csv", index=False)
for ms in (["0225", "0407"], ["0225"], ["0407"]):
    s = fit(load(ms))
    for m in ms:
        k = (s.obs["sample"] == m).to_numpy()
        print(f"busulfan fit on {ms}, {m}: rho {best_cut(s.obs['pseudostructure'].to_numpy()[k], s.obs['AngleFromOrder'].to_numpy()[k])[0]:.3f}")
