"""Focused literature-derived transport and inositol tests on the current HVM COAST run.

Use --fit all to generate a joint-exclusion full-pool fit and five independent
half-pool fits; then run without --fit for the section-level analysis. Target
exclusion is from integration features (the marker/label machinery is retained).
Outputs are descriptive: two mice and two cortical sections of one human donor.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import warnings

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold
import statsmodels.api as sm
from statsmodels.tools.sm_exceptions import PerfectSeparationWarning

from fig4_screen import quantile_axis
from fig5_aki_last_row import _poly_design, _radial_boundary_depth
from fig5_hvm_inositol_audit import centroid_audit, SAMPLES, PT, REPO

SYSTEMS = {
    "glycine": ["Slc36a2", "Slc6a18", "Slc6a19", "Slc6a20", "Cltrn"],
    "phosphate": ["Slc34a1", "Slc34a3", "Slc20a2", "Pth1r", "Slc9a3r1"],
    "glucose": ["Slc5a2", "Slc5a1", "Slc2a1", "Slc2a2"],
    "inositol": ["Slc5a11", "Miox", "Dcxr"],
    "osmolyte": ["Nfat5", "Slc5a3", "Slc6a12", "Slc6a6", "Impa1"],
}
GENES = list(dict.fromkeys(g for gs in SYSTEMS.values() for g in gs))
PAIRS = {
    "PAT2_B0AT3": ("Slc36a2", "Slc6a18"),
    "NaPiIIc_IIa": ("Slc34a3", "Slc34a1"),
    "SGLT1_2": ("Slc5a1", "Slc5a2"),
    "MIOX_DCXR": ("Miox", "Dcxr"),
}
FIT_NAMES = ["joint_full", *[f"joint_half_{i}" for i in range(5)]]
WINDOWS = {"full": (.15, .90), "S1": (.15, .38), "S2": (.38, .64), "S3": (.68, .90)}


def fit(args, out, name):
    from fig3_robustness import run_job

    qc = ad.read_h5ad(args.results_root / "coast_runs/hvm/02_qc/units_qc.h5ad", backed="r")
    pool = qc.var_names[~qc.var.exclude_from_harmony_hvg].to_numpy(str)
    qc.file.close()
    missing = sorted(set(GENES) - set(pool))
    if name == "joint_full":
        withdrawn = sorted(set(GENES) & set(pool))
    else:
        seed = int(name.rsplit("_", 1)[1])
        perm = np.random.default_rng([4, seed]).permutation(len(pool))
        # Remove all outcomes, even if they would otherwise be offered by this half.
        withdrawn = sorted(set(pool[perm[len(pool)//2:]]) | (set(GENES) & set(pool)))
    print(f"{name}: excluding {len(withdrawn)} genes; unmeasured: {missing}", flush=True)
    run_job(argparse.Namespace(run="hvm", results_root=args.results_root, threads=args.threads),
            name, out, {"condition": "exclude", "fraction": 1., "seed": 0,
                        "half": "", "genes": withdrawn})


def load(args, out):
    ref = pd.read_parquet(args.results_root / "coast_runs/hvm/04_pseudospace/pseudospace.parquet")
    ref = ref[ref.segment_class.isin(PT)].copy()
    qc = ad.read_h5ad(args.results_root / "coast_runs/hvm/02_qc/units_qc.h5ad")
    centroids = centroid_audit(qc.obs, args.data_root)
    depth = pd.Series(index=qc.obs_names, dtype=float)
    tile = pd.Series(index=qc.obs_names, dtype=object)
    for sample, obs in qc.obs.groupby("sample", observed=True):
        xy = obs[["x_centroid", "y_centroid"]].to_numpy(float)
        depth.loc[obs.index] = _radial_boundary_depth(xy)
        # Pixel calibration from the same morphology columns used by the round-8 audit.
        um_per_px = np.sqrt(np.median(obs.area_um2 / obs.area_pixels))
        xy_tile = np.floor(xy * um_per_px / 500).astype(int)
        tile.loc[obs.index] = [f"{sample}_{a}_{b}" for a, b in xy_tile]
    q = qc[ref.index]
    if not np.array_equal(q.obs["sample"].astype(str), ref["sample"].astype(str)):
        raise ValueError("QC and COAST samples differ")
    counts = q.layers["counts"].tocsr()
    keep_genes = [g for g in GENES if g in q.var_names]
    raw = pd.DataFrame(counts[:, q.var_names.get_indexer(keep_genes)].toarray(),
                       index=ref.index, columns=keep_genes)
    lib = np.asarray(counts[:, ~q.var.mt.to_numpy(bool)].sum(1)).ravel()
    ref["lib"] = lib
    ref["mito"] = 1 - lib / np.asarray(counts.sum(1)).ravel()
    ref["log_area"] = np.log(q.obs.area_um2)
    ref["coverage"] = q.obs.bin_coverage
    ref["depth"] = depth.loc[ref.index]
    ref["tile"] = pd.factorize(tile.loc[ref.index])[0]
    mouse = ref["sample"].isin(SAMPLES[:2]).to_numpy()
    ref["reference"] = quantile_axis(ref.pseudospace.to_numpy(float), mouse)
    del qc, q, counts
    axes = {"reference": (ref.reference.to_numpy(), ref.segment_class.to_numpy())}
    old = args.results_root / "paper_figures/fig5/inositol_candidate/target_withheld_current.parquet"
    paths = [("prior_73", old), *[(n, out / f"{n}.parquet") for n in FIT_NAMES]]
    excluded = {}
    quality = []
    for name, path in paths:
        if not path.exists():
            continue
        meta = json.loads(path.with_suffix(".json").read_text())
        off = set(meta["genes"])
        if name != "prior_73" and not set(keep_genes) <= off:
            raise ValueError(f"{name} does not exclude all measured outcomes")
        b = pd.read_parquet(path).reindex(ref.index)
        t = b.t.to_numpy(float)
        ok = np.isfinite(t) & b.segment_class.isin(PT).to_numpy()
        aligned = np.full(len(ref), np.nan)
        aligned[ok] = quantile_axis(t[ok], mouse[ok])
        label_medians = b.loc[ok].groupby("segment_class", observed=True).t.median()
        rho = spearmanr(ref.reference.to_numpy()[ok], aligned[ok]).statistic
        ordered = all(g in label_medians for g in PT) and bool(np.all(np.diff(label_medians.loc[PT]) > 0))
        quality.append(dict(axis=name, n_pt=int(ok.sum()), rho_reference=rho,
                            label_agreement=float((b.segment_class[ok] == ref.segment_class[ok]).mean()),
                            pt_ordered=ordered, segment_order_rho=meta["segment_order_rho"]))
        axes[name] = (aligned, b.segment_class.to_numpy())
        excluded[name] = sorted(off & set(keep_genes))
    pd.DataFrame(quality).to_csv(out/"axis_quality.csv",index=False)
    return ref, raw, axes, excluded, centroids


def tile_residual(v, x, tiles):
    d = pd.DataFrame({"v": v, "tile": tiles})
    y = v - d.groupby("tile").v.transform("mean").to_numpy()
    xd = x - pd.DataFrame(x).groupby(tiles).transform("mean").to_numpy()
    multi = d.groupby("tile").v.transform("size").to_numpy() > 1
    # Singleton tiles contribute no within-tile information. Very small residual
    # degrees of freedom can create meaningless correlations close to +/-1.
    resid = np.full(len(v), np.nan)
    if multi.sum() >= 30 and multi.sum() - len(np.unique(tiles[multi])) - np.linalg.matrix_rank(xd[multi]) >= 20:
        resid[multi] = y[multi] - xd[multi] @ np.linalg.lstsq(xd[multi], y[multi], rcond=None)[0]
    return resid


def ols_gain(y, x, t, folds):
    sse = np.zeros(2)
    for train, test in folds:
        for j, design in enumerate((x, np.column_stack([x, t]))):
            coef = np.linalg.lstsq(design[train], y[train], rcond=None)[0]
            error = y[test] - design[test] @ coef
            sse[j] += error @ error
    return 100 * (1 - sse[1]/sse[0]) if sse[0] > 0 else np.nan


def composition_gain(y, x, t, tiles):
    # A binomial conditional count model avoids pseudocount ratios per tubule.
    keep = y.sum(1) > 0
    y, x, t, tiles = y[keep], x[keep], t[keep], tiles[keep]
    if min(y.sum(0)) < 20 or keep.sum() < 30 or len(np.unique(tiles)) < 5:
        return np.nan, np.nan
    dev = np.zeros(2)
    augmented = np.column_stack([x, t])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", PerfectSeparationWarning)
        for train, test in GroupKFold(5).split(t, groups=tiles):
            if min(y[train].sum(0)) == 0:
                return np.nan, np.nan
            for j, design in enumerate((x, augmented)):
                model = sm.GLM(y[train], design[train], family=sm.families.Binomial()).fit(maxiter=60)
                if not model.converged:
                    return np.nan, np.nan
                pred = np.clip(model.predict(design[test]), 1e-8, 1 - 1e-8)
                n = y[test].sum(1)
                dev[j] += sm.families.Binomial().deviance(y[test, 0]/n, pred, freq_weights=n)
        model = sm.GLM(y, augmented, family=sm.families.Binomial()).fit(maxiter=60)
        if not model.converged or any(issubclass(w.category, PerfectSeparationWarning) for w in caught):
            return np.nan, np.nan
    gain = 100 * (1-dev[1]/dev[0]) if dev[0] > 0 else np.nan
    return gain, float(model.params[-1] / np.log(2))  # log2 odds change per axis unit


def design(d, use_label):
    x = np.column_stack([np.ones(len(d)), np.log1p(d.lib), d.mito, d.log_area,
                         d.coverage, _poly_design(d.depth.to_numpy())])
    if "n_pt_cells" in d:
        x = np.column_stack([x, np.log1p(d.n_pt_cells)])
    if use_label:
        x = np.column_stack([x, pd.get_dummies(d.segment_class, drop_first=True, dtype=float)])
    return x


def score_tests(ref, raw, axes, excluded):
    rows = []
    profiles = []
    counts_table = []
    contrasts = []
    log = np.log1p(1e4 * raw.div(ref.lib, axis=0))
    scores = log.copy()
    scores["inositol_score"] = log[SYSTEMS["inositol"]].mean(1)
    scores["inositol_sum"] = np.log1p(1e4 * raw[SYSTEMS["inositol"]].sum(1)/ref.lib)
    # For each withheld axis, compare it against the reference on exactly its same units.
    for axis, (t, labels) in axes.items():
        if axis == "reference":
            continue
        allowed = set(excluded[axis])
        targets = [g for g in raw if g in allowed]
        if set(SYSTEMS["inositol"]) <= allowed:
            targets += ["inositol_score", "inositol_sum"]
        for subset, (lo, hi) in WINDOWS.items():
            common = (np.isfinite(t) & (t >= lo) & (t <= hi) &
                      ref.reference.between(lo, hi).to_numpy() &
                      (labels == ref.segment_class.to_numpy()))
            if subset != "full":
                common &= ref.segment_class.eq("PT-" + subset).to_numpy()
            for sample in SAMPLES:
                k = common & ref["sample"].eq(sample).to_numpy()
                d = ref.loc[k]
                if len(d) < 30 or d.tile.nunique() < 5:
                    continue
                x = design(d, subset == "full")
                tiles = d.tile.to_numpy()
                folds = list(GroupKFold(5).split(d, groups=tiles))
                for fit_name, pos in [(axis, t[k]), ("reference", d.reference.to_numpy())]:
                    tres = tile_residual(pos, x, tiles)
                    for target in targets:
                        y = scores.loc[k, target].to_numpy()
                        yres = tile_residual(y, x, tiles)
                        rho = spearmanr(tres, yres, nan_policy="omit").statistic if np.isfinite(yres).any() and np.nanstd(yres) > 1e-12 else np.nan
                        members = SYSTEMS["inositol"] if target.startswith("inositol_") else [target]
                        reads = raw.loc[k, members].sum(1)
                        rows.append(dict(axis=axis, fit=fit_name, sample=sample, subset=subset,
                                         target=target, n=len(d), tiles=d.tile.nunique(),
                                         reads=int(reads.sum()), detected=float((reads > 0).mean()),
                                         rho=rho, cv_gain=ols_gain(y, x, pos, folds)))
                    for name, pair in PAIRS.items():
                        if not set(pair) <= allowed:
                            continue
                        y = raw.loc[k, list(pair)].to_numpy()
                        gain, slope = composition_gain(y, x, pos, tiles)
                        counts_table.append(dict(axis=axis, fit=fit_name, sample=sample, subset=subset,
                                                 pair=name, n=len(d), numerator_reads=int(y[:,0].sum()),
                                                 denominator_reads=int(y[:,1].sum()),
                                                 cv_gain=gain, log2_odds_slope=slope))
                if subset == "full":
                    for fit_name, pos in [(axis, t[k]), ("reference", d.reference.to_numpy())]:
                        for l, h in zip(np.linspace(lo,hi,11)[:-1], np.linspace(lo,hi,11)[1:]):
                            idx = d.index[(pos >= l) & (pos < h)]
                            if len(idx) < 15:
                                continue
                            totals = raw.loc[idx].sum(0)
                            lib = ref.loc[idx, "lib"].sum()
                            for target in targets:
                                if target.startswith("inositol_"):
                                    continue
                                profiles.append(dict(axis=axis, fit=fit_name, sample=sample,
                                                     position=(l+h)/2, n=len(idx), target=target,
                                                     reads=int(totals[target]), cpm=1e6*totals[target]/lib))
                    # Native matched-label segment aggregates: no per-unit pseudo-ratio.
                    for label in PT:
                        idx = d.index[d.segment_class == label]
                        if len(idx) < 15:
                            continue
                        c = raw.loc[idx].sum(0)
                        library = ref.loc[idx,"lib"].sum()
                        for target in targets:
                            if target.startswith("inositol_"):
                                continue
                            contrasts.append(dict(axis=axis, sample=sample, segment=label, target=target,
                                                  n=len(idx), reads=int(c[target]), cpm=1e6*c[target]/library))
    return [pd.DataFrame(v) for v in (rows, counts_table, profiles, contrasts)]


def coupling(ref, raw, axes, excluded):
    # Test a specific glucose/MIOX connection after controlling for continuous
    # position. This is a transcript association conditional on the axis.
    genes = ["Miox", "Slc5a2", "Slc5a1", "Slc2a1", "Slc2a2", "Slc5a11", "Dcxr"]
    log = np.log1p(1e4 * raw[genes].div(ref.lib, axis=0))
    rows = []
    for axis, (t, labels) in axes.items():
        if axis == "reference" or not set(genes) <= set(excluded[axis]):
            continue
        for subset, (lo, hi) in {"full": WINDOWS["full"], "S2": WINDOWS["S2"]}.items():
            common = np.isfinite(t) & (t >= lo) & (t <= hi) & ref.reference.between(lo, hi).to_numpy()
            common &= labels == ref.segment_class.to_numpy()
            if subset == "S2":
                common &= ref.segment_class.eq("PT-S2").to_numpy()
            for sample in SAMPLES:
                k = common & ref["sample"].eq(sample).to_numpy()
                d = ref.loc[k]
                if len(d) < 30 or d.tile.nunique() < 5:
                    continue
                pos = t[k]
                x = np.column_stack([design(d, subset == "full"), pos, pos*pos])
                y = log.loc[k, "Miox"].to_numpy()
                tiles = d.tile.to_numpy()
                folds = list(GroupKFold(5).split(d, groups=tiles))
                yr = tile_residual(y, x, tiles)
                for gene in genes[1:]:
                    pred = log.loc[k, gene].to_numpy()
                    gr = tile_residual(pred, x, tiles)
                    rho = spearmanr(yr, gr, nan_policy="omit").statistic if np.isfinite(gr).any() and np.nanstd(gr) > 1e-12 else np.nan
                    rows.append(dict(axis=axis, subset=subset, sample=sample, predictor=gene,
                                     n=len(d), rho=rho, cv_gain=ols_gain(y,x,pred,folds)))
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results-root", type=Path, default=Path(os.environ.get("PSEUDOSPACE_RESULTS_ROOT", REPO/"results")))
    p.add_argument("--data-root", type=Path, default=Path(os.environ.get("PSEUDOSPACE_DATA_ROOT", REPO/"data")))
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--fit", choices=["all", *FIT_NAMES])
    args = p.parse_args()
    out = args.results_root / "paper_figures/fig5/literature_hypotheses"
    out.mkdir(parents=True, exist_ok=True)
    if args.fit == "all":
        env = {**os.environ, **{k: str(args.threads) for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS")}}
        jobs = []
        for name in FIT_NAMES:
            path = out / f"{name}.parquet"
            if path.exists():
                continue
            with (out/f"{name}.log").open("w") as log:
                jobs.append(subprocess.Popen([sys.executable, str(Path(__file__).resolve()),
                    "--results-root", str(args.results_root), "--data-root", str(args.data_root),
                    "--threads", str(args.threads), "--fit", name], stdout=log, stderr=subprocess.STDOUT, env=env))
        if any(code != 0 for code in [job.wait() for job in jobs]):
            raise RuntimeError("At least one COAST refit failed; see per-fit logs")
    elif args.fit:
        fit(args, out, args.fit)
    else:
        ref, raw, axes, excluded, centroids = load(args, out)
        tables = score_tests(ref, raw, axes, excluded)
        for name, table in zip(("score_tests", "pair_prediction", "profiles", "segment_expression"), tables):
            table.to_csv(out/f"{name}.csv", index=False)
        coupling(ref, raw, axes, excluded).to_csv(out/"miox_coupling.csv", index=False)
        (out/"provenance.json").write_text(json.dumps({"axes":list(axes), "excluded_targets":excluded,
            "unmeasured":sorted(set(GENES)-set(raw)), "centroids":centroids,
            "samples":ref.groupby("sample", observed=True).size().to_dict()}, indent=2)+"\n")


if __name__ == "__main__":
    main()
