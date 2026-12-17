"""COAST side of the partial-coverage comparison with scPrisma (testis_scprisma_stress.py): the same arcs deleted from
mouse 0305, joint and alone fits, positions saved so both methods can be scored the same way."""
import pandas as pd
from testis_eval import load, fit

ARCS = [(0, 120), (120, 240), (240, 360), (60, 240)]
cols = {"full|None|0": fit(load(["0305", "0525"])).obs["pseudostructure"]}
for lo, hi in ARCS:
    j = load(["0305", "0525"]); drop = (j.obs["sample"] == "0305") & j.obs["AngleFromOrder"].between(lo, hi)
    cols[f"joint|{lo}-{hi}|0"] = fit(j[~drop.to_numpy()].copy()).obs["pseudostructure"]
    s = load(["0305"]); cols[f"alone|{lo}-{hi}|0"] = fit(s[~s.obs["AngleFromOrder"].between(lo, hi).to_numpy()].copy()).obs["pseudostructure"]
pd.concat(cols, axis=1).to_csv("out/coast_stress_positions.csv")
