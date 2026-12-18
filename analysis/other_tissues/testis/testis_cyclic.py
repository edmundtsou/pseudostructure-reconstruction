"""Open vs cyclic COAST (also writes out/pace_coast_vs_modelfree.csv, the open-curve steps used by fig_supp_testis_pace.py) on the untreated testis (cyclic=True: closed elastic curve, COAST branch 'cyclic').
Each coordinate is measured from stage-I onset (scPrisma angle 0) in the direction of the angle. Compared on:
order (median circular |difference| to the scPrisma angle), pace per germ-stage step and per 30 deg window
against the measured pace (testis_speed.py; Sertoli-enriched genes, split-half de-noised).
Group positions are circular means: a window or stage that straddles the coordinate's 0/1 join would get a wrong
plain median (this broke the 330-0 deg step in an earlier version)."""
import numpy as np, pandas as pd, anndata as ad, coast
from testis_eval import load

def fit(cyclic):
    a = coast.pp.filter_units(load(["0305", "0525"]), min_counts=500); coast.pp.normalize(a)
    coast.pp.integrate(a, batch_key="sample"); coast.tl.pseudostructure(a, n_starts=7, n_jobs=7, cyclic=cyclic)
    return a

def from_stage_I(t, ang):
    """Rotate/flip a [0,1) coordinate so it starts at stage-I onset and runs with the scPrisma angle."""
    best = None
    for f in (1, -1):
        x = (f * t) % 1; t0 = np.angle(np.mean(np.exp(2j * np.pi * (x - ang / 360)))) / (2 * np.pi)
        y = (x - t0) % 1; d = np.abs(y - ang / 360); e = np.median(np.minimum(d, 1 - d))
        if best is None or e < best[0]: best = (e, y)
    return best

S = ["I-III", "IV-VI", "VII-VIII", "IX-X", "XI-XII"]
import os
open_ = ad.read_h5ad("out/untreated_fit.h5ad")
if os.path.exists("out/untreated_fit_cyclic.h5ad"): cyc = ad.read_h5ad("out/untreated_fit_cyclic.h5ad")
else: cyc = fit(True); cyc.write_h5ad("out/untreated_fit_cyclic.h5ad")
assert (cyc.obs_names == open_.obs_names).all()
ang, m = open_.obs["AngleFromOrder"].to_numpy(), open_.obs["sample"].to_numpy()
g = pd.read_csv("out/germ_stage.csv", index_col=0)["germ_stage"].reindex(open_.obs_names).to_numpy()
t = open_.obs["pseudostructure"].to_numpy(); t0 = np.median(t[(ang < 10) | (ang > 350)])
coords = {"open": ((t0 - t) % 1), "cyclic": from_stage_I(cyc.obs["pseudostructure"].to_numpy(), ang)[1]}
for k, v in coords.items():
    d = np.abs(v * 360 - ang); print(k, "median |diff| to scPrisma angle (deg):", round(np.median(np.minimum(d, 360 - d)), 1))
# measured pace per germ-stage step (Sertoli-enriched genes), and each coordinate's pace
C = open_.layers["counts"]; C = C.toarray() if hasattr(C, "toarray") else np.asarray(C)
spec = pd.read_csv("out/sertoli_vs_germ.csv", index_col=0).iloc[:, 0].reindex(open_.var_names)
X = np.log1p(C / C.sum(1, keepdims=True) * 1e4)[:, (spec > 1).to_numpy() & (C.sum(0) >= 200)]; X = (X - X.mean(0)) / X.std(0)
rng = np.random.default_rng(0); rows = []
for k in ["0305", "0525"]:
    idx = [np.flatnonzero((m == k) & (g == st)) for st in S]; f = np.array([len(i) for i in idx]) / sum(map(len, idx))
    dt = np.array([(f[b] + f[(b + 1) % 5]) / 2 for b in range(5)]); cen = [X[i].mean(0) for i in idx]
    nz = [np.mean([np.linalg.norm(X[p[:len(p)//2]].mean(0) - X[p[len(p)//2:]].mean(0)) / 2 for p in (rng.permutation(i) for _ in range(200))]) for i in idx]
    d = np.array([np.sqrt(max(np.linalg.norm(cen[(b+1)%5] - cen[b])**2 - nz[b]**2 - nz[(b+1)%5]**2, 0)) for b in range(5)])
    out = {"measured": d / d.sum() / dt}
    for name, v in coords.items():
        sm = np.array([np.angle(np.mean(np.exp(2j * np.pi * v[i]))) / (2 * np.pi) % 1 for i in idx])
        ds = np.array([(sm[(b+1)%5] - sm[b]) % 1 for b in range(5)]); out[name] = ds / ds.sum() / dt
    for b in range(5): rows.append((k, f"{S[b]}->{S[(b+1)%5]}", *[out[n][b] for n in ["measured", "open", "cyclic"]]))
st = pd.DataFrame(rows, columns=["mouse", "step", "measured", "open", "cyclic"]); st.to_csv("out/pace_stage_open_vs_cyclic.csv", index=False)
print(st.groupby("step", sort=False)[["measured", "open", "cyclic"]].mean().round(2).to_string())
for n in ["open", "cyclic"]:
    print(n, "| stage steps: r =", round(np.corrcoef(st[n], st["measured"])[0, 1], 2), " mean |diff| =", round(np.mean(np.abs(st[n] - st["measured"])), 2))
# 30 deg windows: each coordinate's step between window medians vs measured share (testis_speed.py)
sp = pd.read_csv("out/sertoli_speed.csv", dtype={"mouse": str}); wr = []
for k in ["0305", "0525"]:
    e = np.arange(0, 361, 30); meas = sp[sp.mouse == k]["speed"].to_numpy(); meas = meas / meas.sum()
    row = {"measured": meas}
    for name, v in coords.items():
        med = np.array([np.angle(np.mean(np.exp(2j * np.pi * v[(m == k) & (ang >= a) & (ang < b)]))) / (2 * np.pi) % 1 for a, b in zip(e[:-1], e[1:])])
        row[name] = (np.roll(med, -1) - med) % 1
    for b in range(12): wr.append((k, (e[b] + 30) % 360, row["measured"][b], row["open"][b], row["cyclic"][b]))
w = pd.DataFrame(wr, columns=["mouse", "boundary", "measured", "open", "cyclic"]); w.to_csv("out/pace_window_open_vs_cyclic.csv", index=False)
print(w.groupby("boundary")[["measured", "open", "cyclic"]].mean().round(3).to_string())
for n in ["open", "cyclic"]:
    print(n, "| 30 deg windows: r =", round(np.corrcoef(w[n], w["measured"])[0, 1], 2), " mean |diff| =", round(np.mean(np.abs(w[n] - w["measured"])), 3))
w.assign(speed=sp["speed"].to_numpy(), coast_step=w["open"])[["mouse", "boundary", "coast_step", "speed"]].to_csv("out/pace_coast_vs_modelfree.csv", index=False)
