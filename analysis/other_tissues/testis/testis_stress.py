"""Stress tests: (A) one mouse missing a stage arc (specimen-dependent coverage); (B) busulfan germ-cell-depleted testes on a joint axis."""
import numpy as np, pandas as pd
from testis_eval import load, fit, best_cut, GERM, germ_rank

def align_error(a, m, ref):
    """For tubules of mouse m: |coordinate - median coordinate of mouse ref's tubules within +-10 deg of the same angle|."""
    o = a.obs; R = o[o["sample"] == ref]; out = []
    for _, row in o[o["sample"] == m].iterrows():
        d = np.abs((R["AngleFromOrder"] - row["AngleFromOrder"] + 180) % 360 - 180)
        if (d <= 10).sum() >= 3: out.append(abs(row["pseudostructure"] - R.loc[d <= 10, "pseudostructure"].median()))
    return np.median(out)

rows = []
base = fit(load(["0305", "0525"]))
rows.append(("full coverage", "-", base.n_obs, best_cut(base.obs["pseudostructure"].to_numpy(), base.obs["AngleFromOrder"].to_numpy())[0], align_error(base, "0305", "0525")))
for lo, hi in [(0, 120), (120, 240), (240, 360), (60, 240)]:
    a = load(["0305", "0525"])
    drop = (a.obs["sample"] == "0305") & a.obs["AngleFromOrder"].between(lo, hi)
    a = fit(a[~drop.to_numpy()].copy())
    t, ang = a.obs["pseudostructure"].to_numpy(), a.obs["AngleFromOrder"].to_numpy()
    rows.append((f"mouse 0305 missing {lo}-{hi} deg", f"{hi-lo} deg", a.n_obs, best_cut(t, ang)[0], align_error(a, "0305", "0525")))
    # the same mouse fitted on its own: how much its partial arc is stretched
    s = load(["0305"]); s = fit(s[~s.obs["AngleFromOrder"].between(lo, hi).to_numpy()].copy())
    print(f"  alone, missing {lo}-{hi}: rho {best_cut(s.obs['pseudostructure'].to_numpy(), s.obs['AngleFromOrder'].to_numpy())[0]:.3f}")
print(pd.DataFrame(rows, columns=["test", "arc removed", "tubules", "rho_angle", "median |coord - matched 0525|"]).round(3).to_string())
pd.DataFrame(rows, columns=["test", "arc_removed", "tubules", "rho_angle", "align_err"]).to_csv("out/stress_partial.csv", index=False)

b = fit(load(["0305", "0525", "0225", "0407"]))
b.obs[["sample", "AngleFromOrder", "pseudostructure"]].to_csv("out/untreated_busulfan_coast.csv")
for m in ["0305", "0525", "0225", "0407"]:
    k = (b.obs["sample"] == m).to_numpy()
    print(f"joint untreated+busulfan, {m}: n={k.sum()} rho vs its angle {best_cut(b.obs['pseudostructure'].to_numpy()[k], b.obs['AngleFromOrder'].to_numpy()[k])[0]:.3f}")
