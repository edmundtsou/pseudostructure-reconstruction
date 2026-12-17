"""Partial coverage, COAST vs scPrisma (the original method), scored identically. Mouse 0305 loses an arc of stages; its
remaining tubules are placed either jointly with the complete mouse 0525 or alone. Each method's coordinate is read as
a stage through mouse 0525: a 0305 tubule gets the circular median Tubule Angle (paper's) of the k nearest 0525 tubules
in coordinate. Joint fits use that fit's own 0525 tubules; alone fits have none, so they are read through the method's
full-data fit, allowing the best flip (COAST) or rotation and flip (scPrisma, cyclic). Error = median circular distance
to the paper's angle, as a fraction of the cycle. Inputs: testis_stress_positions.py, testis_scprisma_stress.py."""
import numpy as np, pandas as pd
from testis_eval import load

K = 7
ang = load(["0305", "0525"]).obs["AngleFromOrder"] / 360

def read(x, ref_x, ref_a, cyclic):
    """Stage (fraction of the cycle) for each x: circular median angle of the K nearest reference tubules."""
    d = np.abs(x[:, None] - ref_x[None, :]); d = np.minimum(d, 1 - d) if cyclic else d
    nn = np.argsort(d, 1)[:, :K]; z = np.exp(2j * np.pi * ref_a[nn]).mean(1)
    return (np.angle(z) / (2 * np.pi)) % 1

def err(pred, truth):
    d = np.abs(pred - truth) % 1; return np.median(np.minimum(d, 1 - d))

rows = []
for meth, f, cyclic in [("COAST", "out/coast_stress_positions.csv", False), ("scPrisma", "out/scprisma_positions.csv", True)]:
    P = pd.read_csv(f, index_col=0)
    for c in P:
        k, arc, seed = c.split("|")
        p = P[c].dropna(); a = p[p.index.str.endswith("_0305")]; truth = ang.reindex(a.index).to_numpy()
        if k in ("joint", "full"):
            r = p[p.index.str.endswith("_0525")]
            e = err(read(a.to_numpy(), r.to_numpy(), ang.reindex(r.index).to_numpy(), cyclic), truth)
        else:
            full = P[f"full|None|{seed}"].dropna(); r = full[full.index.str.endswith("_0525")]
            ra = ang.reindex(r.index).to_numpy()
            moves = [(s, c0) for s in (1, -1) for c0 in (np.linspace(0, 1, 72, endpoint=False) if cyclic else [0.0])]
            x = a.to_numpy()
            e = min(err(read((s * x + c0) % 1 if cyclic else (x if s == 1 else 1 - x), r.to_numpy(), ra, cyclic), truth) for s, c0 in moves)
        rows.append((meth, arc, k, seed, e))
res = pd.DataFrame(rows, columns=["method", "arc", "fit", "seed", "err"])
res.to_csv("out/partial_compare.csv", index=False)
print(res.groupby(["arc", "method", "fit"])["err"].median().unstack(["method", "fit"]).round(3).to_string())
