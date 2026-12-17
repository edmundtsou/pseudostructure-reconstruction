"""The original method under partial coverage. Chakravorty 2026 order tubules with scPrisma (de novo cyclic,
reconstruction_cyclic, iterNum=2000) and turn the order into evenly spaced angles. Same stress as testis_stress2.py:
delete an arc of stages from mouse 0305, then place its remaining tubules (a) with mouse 0525 (joint) and (b) alone.
Input = the Sertoli per-tubule pseudobulks COAST uses; preprocessing as the paper's tubule level (normalise to 10,000,
log1p, ComBat by mouse). Error = median circular distance to the full-data position, as a fraction of the cycle, after
the best rotation and direction (a free alignment COAST does not get). scPrisma is stochastic: 3 seeds per fit.
Needs scPrisma (github.com/nitzanlab/scPrisma) importable; it is not on PyPI."""
import numpy as np, pandas as pd, scanpy as sc
from joblib import Parallel, delayed
from scipy.stats import spearmanr
from testis_eval import load

ARCS = [(0, 120), (120, 240), (240, 360), (60, 240)]
SEEDS = [0, 1, 2]

def prisma(names, seed):
    """scPrisma cyclic order of the given tubules -> evenly spaced position in [0, 1) per tubule."""
    import os; os.environ.setdefault("NUMBA_NUM_THREADS", "2")
    from scPrisma.algorithms import reconstruction_cyclic, e_to_range
    a = load(["0305", "0525"]); a = a[a.obs_names.isin(names)].copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    if a.obs["sample"].nunique() > 1: sc.pp.combat(a, key="sample")
    np.random.seed(seed)
    _, Er = reconstruction_cyclic(a.X, iterNum=2000, verbose=False)
    order = e_to_range(Er)                                  # row indices in cycle order
    pos = np.empty(len(order)); pos[order] = np.arange(len(order)) / len(order)
    return pd.Series(pos, index=a.obs_names)

def circ_err(t, ref):
    """Median circular |t - ref| (fraction of the cycle) after the best rotation and direction."""
    ref = ref.reindex(t.index).to_numpy(); best = np.inf
    for s in (1, -1):
        for c in np.linspace(0, 1, 360, endpoint=False):
            d = np.abs((s * t.to_numpy() + c - ref) % 1); best = min(best, np.median(np.minimum(d, 1 - d)))
    return best

if __name__ == "__main__":
    a = load(["0305", "0525"]); ang = a.obs["AngleFromOrder"]; m = a.obs["sample"]
    jobs = [("full", None, s, list(a.obs_names)) for s in SEEDS]
    for lo, hi in ARCS:
        keep = ~((m == "0305") & ang.between(lo, hi))
        jobs += [("joint", f"{lo}-{hi}", s, list(a.obs_names[keep.to_numpy()])) for s in SEEDS]
        jobs += [("alone", f"{lo}-{hi}", s, list(a.obs_names[(keep & (m == "0305")).to_numpy()])) for s in SEEDS]
    out = Parallel(n_jobs=len(jobs))(delayed(prisma)(n, s) for _, _, s, n in jobs)
    pd.concat({f"{k}|{arc}|{s}": o for (k, arc, s, _), o in zip(jobs, out)}, axis=1).to_csv("out/scprisma_positions.csv")
    refs = [o for (k, _, _, _), o in zip(jobs, out) if k == "full"]
    for i, r in enumerate(refs):   # sanity: the reference against the paper's angle (circular)
        print(f"full seed {i}: circular error vs paper angle {circ_err(r, ang / 360):.3f}")
    ref = refs[0]
    rows = []
    for (k, arc, s, _), o in zip(jobs, out):
        if k == "full": continue
        t = o[m.reindex(o.index) == "0305"]
        rows.append((arc, k, s, circ_err(t, ref), circ_err(t, ang / 360)))
    res = pd.DataFrame(rows, columns=["arc", "fit", "seed", "err_vs_full_scprisma", "err_vs_paper_angle"])
    res.to_csv("out/scprisma_stress.csv", index=False)
    print(res.groupby(["arc", "fit"])[["err_vs_full_scprisma", "err_vs_paper_angle"]].median().round(3).to_string())
