"""Symmetric cross-species audit of PT transporter localization and function.

Compare gene-level axial shape conservation on the measured ortholog universe.
Independent QuickGO localization in both species and Reactome functional sets
define groups; strict localization excludes either-species conflicting evidence.
The omitted-feature refits and donor-level segment profiles test robustness.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import requests
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
import statsmodels.api as sm

from common import roots, load_run, reference_quantile, rate_profile, CTRL, HUMAN, PT
from stcompare_axis import make_scope, corr
from hvm_functional_hypotheses import describe, coverage_sensitivity

GO_TERMS = {
    "apical": "0016324", "basolateral": "0016323", "transporter": "0005215",
    "plasma": "0005886", "organelle": "0031090", "catalytic": "0003824",
    "mitochondrial": "0005739", "er": "0005783", "cytosol": "0005829",
    "aa_transport": "0006865", "aa_metabolism": "0006520",
}
QUICKGO_URL = "https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch"
REACTOME_IDS = {
    "SLC transport": "R-HSA-425407", "Amino acid transport": "R-HSA-352230",
    "Amino acid metabolism": "R-HSA-71291", "Carbohydrate metabolism": "R-HSA-71387",
    "Lipid metabolism": "R-HSA-556833", "Biological oxidations": "R-HSA-211859",
    "Small molecule transport": "R-HSA-382551", "Vesicle transport": "R-HSA-5653656",
    "Cell junction": "R-HSA-446728",
}
PAIR_NAMES = [
    ("Plasma transporters", "Organelle transporters"),
    ("Plasma transporters (consensus)", "Organelle transporters (consensus)"),
    ("Apical transporters", "Basolateral transporters"),
    ("Plasma SLCs", "Organelle SLCs"),
    ("Plasma transporters", "Plasma catalytic"),
    ("Organelle transporters", "Organelle catalytic"),
    ("Transport activity", "Catalytic activity"),
    ("Reactome SLC transport", "Reactome metabolism"),
    ("Reactome AA transport", "Reactome AA metabolism"),
    ("GO AA transport", "GO AA metabolic enzymes"),
    ("SLC genes", "Metabolic enzymes"),
    ("Reactome SLC transport", "Lipid metabolism"),
    ("Reactome SLC transport", "Amino acid metabolism"),
    ("Reactome SLC transport", "Carbohydrate metabolism"),
    ("Nutrient transport", "Organic ion transport"),
    ("Membrane trafficking", "Reactome metabolism"),
]


def quickgo(data, out, taxon, go):
    old = data / "external/quickgo_2026-12-19" / f"{taxon}_GO_{go}.tsv"
    path = old if old.exists() else out / f"{taxon}_GO_{go}.tsv"
    if not path.exists():
        response = requests.get(QUICKGO_URL, params={
            "goId": f"GO:{go}", "goUsage": "descendants",
            "goUsageRelationships": "is_a,part_of,occurs_in", "taxonId": taxon,
            "taxonUsage": "exact", "geneProductType": "protein",
            "selectedFields": ["symbol", "goId", "evidenceCode", "qualifier"],
            "downloadLimit": 200000,
        }, headers={"Accept": "text/tsv"}, timeout=120)
        response.raise_for_status()
        if "SYMBOL" not in response.text[:250]:
            raise ValueError(f"Unexpected QuickGO response for {taxon} {go}")
        path.write_text(response.text)
    table = pd.read_csv(path, sep="\t")
    if len(table) in {50000, 200000}:
        raise ValueError(f"Possibly truncated QuickGO annotation {path.name}")
    symbols = table.loc[~table.QUALIFIER.astype(str).str.contains(r"\bNOT\b"), "SYMBOL"].dropna()
    return set(symbols.astype(str)), dict(taxon=taxon, go=go, rows=len(table),
        sha256=hashlib.sha256(path.read_bytes()).hexdigest(), file=path.name)


def annotation_groups(data, results, out, genes):
    ortho = pd.read_csv(results / "package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv")
    ortho = ortho.loc[ortho.mouse_symbol.isin(genes), ["mouse_symbol", "human_symbol"]].drop_duplicates()
    assert ortho.mouse_symbol.is_unique and ortho.human_symbol.is_unique
    h2m = dict(zip(ortho.human_symbol.str.upper(), ortho.mouse_symbol))
    mapped = lambda symbols: {h2m[s.upper()] for s in symbols if s.upper() in h2m}
    mouse, human, sources = {}, {}, []
    for key, go in GO_TERMS.items():
        m, source_m = quickgo(data, out, "10090", go)
        h, source_h = quickgo(data, out, "9606", go)
        mouse[key], human[key] = set(genes) & m, mapped(h)
        sources.extend([source_m, source_h])
    (out / "quickgo_provenance.json").write_text(json.dumps(sources, indent=2) + "\n")
    both = {k: mouse[k] & human[k] for k in GO_TERMS}
    union = {k: mouse[k] | human[k] for k in GO_TERMS}
    tr = both["transporter"]
    # Exclude conflicting localization in either species, and compare with the
    # slightly less restrictive consensus-only definition.
    plasma = both["plasma"] - union["organelle"]
    organelle = both["organelle"] - union["plasma"]
    apical = both["apical"] - union["basolateral"]
    basolateral = both["basolateral"] - union["apical"]
    slc = set(ortho.loc[ortho.mouse_symbol.str.startswith("Slc") & ortho.human_symbol.str.startswith("SLC"), "mouse_symbol"])
    cat = both["catalytic"] - tr
    reactome = json.loads((data / "mouse_vs_human/pathway_gene_sets/Reactome_2022.json").read_text())
    react = {name: mapped(next(v for k, v in reactome.items() if k.endswith(rid)))
             for name, rid in REACTOME_IDS.items()}
    metabolic = set.union(*(react[k] for k in ["Amino acid metabolism", "Carbohydrate metabolism",
                                                "Lipid metabolism", "Biological oxidations"]))
    go_bp = json.loads((data / "mouse_vs_human/pathway_gene_sets/GO_Biological_Process_2023.json").read_text())
    def bp(go_terms):
        return set.union(*(mapped(next(v for k, v in go_bp.items() if k.endswith(f"(GO:{go})"))) for go in go_terms))
    nutrient = bp(["0003333", "1904659", "0035435"])
    organic_ion = bp(["0015711", "0015695"])
    groups = {
        "Plasma transporters": plasma & tr,
        "Organelle transporters": organelle & tr,
        "Plasma transporters (consensus)": (both["plasma"] - both["organelle"]) & tr,
        "Organelle transporters (consensus)": (both["organelle"] - both["plasma"]) & tr,
        "Apical transporters": apical & tr,
        "Basolateral transporters": basolateral & tr,
        "Plasma SLCs": plasma & tr & slc,
        "Organelle SLCs": organelle & tr & slc,
        "Mitochondrial transporters": organelle & tr & both["mitochondrial"],
        "Plasma catalytic": plasma & cat,
        "Organelle catalytic": organelle & cat,
        "Transport activity": tr - both["catalytic"],
        "Catalytic activity": cat,
        "Reactome SLC transport": react["SLC transport"] - metabolic,
        "Reactome metabolism": metabolic - react["SLC transport"],
        "Reactome AA transport": react["Amino acid transport"] - react["Amino acid metabolism"],
        "Reactome AA metabolism": react["Amino acid metabolism"] - react["Amino acid transport"],
        "GO AA transport": (both["aa_transport"] & tr) - union["aa_metabolism"],
        "GO AA metabolic enzymes": (both["aa_metabolism"] & cat) - union["aa_transport"],
        "SLC genes": slc & tr,
        "Metabolic enzymes": metabolic & cat,
        "Nutrient transport": nutrient - organic_ion,
        "Organic ion transport": organic_ion - nutrient,
        "Membrane trafficking": react["Vesicle transport"] - metabolic,
        "Lipid metabolism": react["Lipid metabolism"],
        "Carbohydrate metabolism": react["Carbohydrate metabolism"],
        "Amino acid metabolism": react["Amino acid metabolism"],
        "Biological oxidations": react["Biological oxidations"],
    }
    pd.DataFrame([(name, gene) for name, members in groups.items() for gene in sorted(members)],
                 columns=["group", "gene"]).to_csv(out / "membership.csv", index=False)
    return groups


def add_metrics(table, rates, grid):
    table = describe(table, rates, grid)
    log = np.log2(rates + 2)
    table["mean_log_m"] = log[:2].mean((0, 2))
    table["mean_log_h"] = log[2:].mean((0, 2))
    table["detect_m"] = (rates[:2] >= 2).mean((0, 2))
    table["detect_h"] = (rates[2:] >= 2).mean((0, 2))
    return table


def profile_screen(data, results, out, groups=None, pt_cells=False):
    ps, _, x, genes = load_run(results, "hvm", counts=True)
    library = np.asarray(x.sum(1)).ravel()
    nonmt = np.array([not g.lower().startswith("mt-") for g in genes])
    nuclear_library = np.asarray(x[:, nonmt].sum(1)).ravel()
    qc = ad.read_h5ad(results / "coast_runs/hvm/02_qc/units_qc.h5ad", backed="r")
    pool = qc.var_names[~qc.var.exclude_from_harmony_hvg.to_numpy(bool)].to_numpy(str)
    qc_obs = qc.obs.copy()
    qc.file.close()
    from hvm_functional_position import centroid_audit

    checks = centroid_audit(qc_obs, data)
    (out / "centroid_audit.json").write_text(json.dumps(checks, indent=2) + "\n")
    tables = []
    # PT enrichment relative to other tubule units is a sensitivity covariate;
    # it is independent of the binned expression-profile shape.
    enrichment = pd.DataFrame(index=pd.Index(genes, name="gene"))
    for name, samples in [("m", CTRL), ("h", HUMAN)]:
        s = ps["sample"].isin(samples)
        pt = ps.segment_class.isin(PT)
        rate = rate_profile(x, np.where(s, pt.astype(int), -1), 2, library)[0]
        enrichment[f"pt_enrich_{name}"] = np.log2((rate[:, 1] + 2) / (rate[:, 0] + 2))
    full_ps = ps
    if pt_cells:
        from scipy import sparse
        from hvm_functional_position import pt_cell_counts

        # Restrict to the broad contrasts of interest, retaining the shared
        # library exposure used in the earlier same-tissue validation.
        selected = ["Plasma transporters", "Organelle transporters", "Apical transporters",
                    "Basolateral transporters", "Reactome SLC transport", "Reactome metabolism",
                    "GO AA transport", "GO AA metabolic enzymes", "SLC genes", "Metabolic enzymes",
                    "Reactome AA transport", "Reactome AA metabolism"]
        wanted = sorted(set.union(*(groups[g] for g in selected)))
        ps, raw, provenance = pt_cell_counts(argparse.Namespace(results_root=results, data_root=data), ps,
                                             qc_obs, genes, wanted)
        (out / "pt_cells_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
        x = sparse.csr_matrix(raw.to_numpy())
        genes = raw.columns.to_numpy(str)
        library = ps.lib.to_numpy()
        nonmt = np.ones(len(genes), bool)
    def run(frame, mask, lib, label, agreement):
        ret = make_scope(frame, x[:, mask], genes[mask], CTRL + HUMAN, "whole", 20, lib)
        if ret is None:
            return
        table, rates, grid, _ = ret
        stats = add_metrics(table, rates, grid)
        tables.append(stats.merge(enrichment, on="gene", how="left").assign(axis=label, agreement=agreement))
    run(ps, nonmt, library, "reference", 1.)
    if not pt_cells:
        run(ps, nonmt, nuclear_library, "nonmito", 1.)
    folder = results / "paper_figures/fig3/robustness/hvm/reruns"
    for seed in range(5):
        perm = np.random.default_rng([4, seed]).permutation(len(pool))
        cut = len(pool) // 2
        for half, offered in [("A", perm[:cut]), ("B", perm[cut:])]:
            path = folder / f"gene_half_s{seed}_{half}.parquet"
            info = json.loads(path.with_suffix(".json").read_text())
            assert (len(pool), len(offered)) == (info["n_pool"], info["n_offered"])
            values = pd.read_parquet(path).t.reindex(full_ps.index).where(full_ps.segment_class.isin(PT))
            axis = reference_quantile(values, full_ps["sample"].isin(CTRL))
            axis = pd.Series(axis, index=full_ps.index).reindex(ps.index).to_numpy()
            valid = np.isfinite(axis) & ps.t.notna()
            agreement = spearmanr(axis[valid], ps.t.to_numpy()[valid]).statistic
            if np.isfinite(agreement) and agreement >= .5:
                mask = nonmt & ~np.isin(genes, pool[offered])
                run(ps.assign(t=axis), mask, library, f"{seed}{half}", agreement)
    metrics = pd.concat(tables, ignore_index=True)
    metrics.to_csv(out / "axis_metrics.csv.gz", index=False)
    return genes, metrics


def adjust(y, group, covs):
    frame = pd.concat([y.rename("y"), group.rename("group"), covs], axis=1).dropna()
    count = frame.groupby("group").size()
    z = frame[covs.columns]
    z = z.loc[:, z.std().gt(1e-8)]
    if len(count) != 2 or count.min() < 8 or len(frame) < 2 * (len(z.columns) + 2):
        return (np.nan, np.nan, np.nan, np.nan, len(frame))
    z = (z - z.mean()) / z.std()
    design = sm.add_constant(pd.concat([frame[["group"]], z], axis=1))
    if np.linalg.matrix_rank(design) < design.shape[1]:
        return (np.nan, np.nan, np.nan, np.nan, len(frame))
    model = sm.OLS(frame.y, design).fit(cov_type="HC3")
    ci = model.conf_int().loc["group"]
    return model.params["group"], ci.iloc[0], ci.iloc[1], model.pvalues["group"], len(frame)


def matched_difference(y, group, covariates):
    frame = pd.concat([y.rename("y"), group.rename("group"), covariates], axis=1).dropna()
    if min(frame.group.eq(0).sum(), frame.group.eq(1).sum()) < 5:
        return np.nan, 0, np.nan
    z = frame[covariates.columns]
    z = (z-z.mean())/z.std().replace(0, 1)
    a, b = frame.group.eq(1), frame.group.eq(0)
    i, j = linear_sum_assignment(cdist(z.loc[a], z.loc[b]))
    delta = frame.loc[a, "y"].to_numpy()[i] - frame.loc[b, "y"].to_numpy()[j]
    dist = np.linalg.norm(z.loc[a].to_numpy()[i]-z.loc[b].to_numpy()[j], axis=1)
    return float(np.median(delta)), len(delta), float(np.median(dist))


def retention_analysis(metrics, groups, out):
    """Conservation includes failure to maintain a reproducible gradient.

    Condition on grading in either anchor species separately, keeping the
    comparison species detectable. The other species' amplitude is an outcome,
    so the adjustment uses the anchor's amplitude and both expression levels.
    """
    rows, gene_tables = [], []
    for anchor, suffix in [("mouse", "a"), ("human", "b")]:
        keep = metrics.detectable & metrics[f"structured_{suffix}"]
        eligible = metrics.loc[keep].copy()
        eligible["retention"] = (eligible.both_structured & eligible.r_log.ge(.6)).astype(float)
        eligible["anchor_log_range"] = np.log2(eligible[f"range_{suffix}"] + .01)
        eligible["anchor_rep_r"] = eligible[f"rep_r_{suffix}"]
        eligible["anchor_direction"] = eligible[f"end_{anchor}"] / eligible[f"range_{suffix}"].clip(lower=.01)
        cov = ["mean_log_m", "mean_log_h", "detect_m", "detect_h", "anchor_log_range", "anchor_rep_r",
               "anchor_direction"]
        extra = ["pt_enrich_m", "pt_enrich_h", "log_probe_m", "log_probe_h"]
        tables = {name: t.set_index("gene") for name, t in eligible.groupby("axis", sort=False)}
        held = eligible.loc[~eligible.axis.isin(["reference", "nonmito"])]
        median = held.groupby("gene")[cov + extra].median()
        median["n_eligible"] = held.groupby("gene").size()
        median["retention"] = held.groupby("gene").retention.mean()
        median = median.loc[median.n_eligible.ge(4)]
        median["stable"] = median.retention.ge(.8).astype(float)
        gene_tables.append(median.reset_index().assign(anchor=anchor))
        tables["withheld_gene_mean"] = median
        stable = median.copy()
        stable["retention"] = stable.stable
        tables["withheld_gene_stable"] = stable
        for axis, table in tables.items():
            for a, b in PAIR_NAMES:
                ma, mb = groups[a] - groups[b], groups[b] - groups[a]
                d = table.loc[table.index.isin(ma | mb)]
                group = pd.Series(d.index.isin(ma).astype(int), index=d.index)
                va, vb = d.loc[group.eq(1), "retention"], d.loc[group.eq(0), "retention"]
                coef = adjust(d.retention, group, d[cov])
                extended = adjust(d.retention, group, d[cov + extra])
                rows.append(dict(anchor=anchor, axis=axis, group_a=a, group_b=b, n_a=len(va), n_b=len(vb),
                                 fraction_a=va.mean(), fraction_b=vb.mean(), delta=va.mean()-vb.mean(),
                                 adjusted=coef[0], lo=coef[1], hi=coef[2], p_gene_level=coef[3],
                                 adjusted_pt_probe=extended[0], pt_probe_lo=extended[1], pt_probe_hi=extended[2]))
    pd.concat(gene_tables, ignore_index=True).to_csv(out / "withheld_retention_by_gene.csv", index=False)
    pd.DataFrame(rows).to_csv(out / "retention_contrasts.csv", index=False)


def retention_thresholds(metrics, groups, out):
    held = metrics.loc[~metrics.axis.isin(["reference", "nonmito"]) & metrics.detectable].copy()
    rows = []
    for label, rep, amp, shape in [("primary", .6, .5, .6), ("shape_07", .6, .5, .7),
                                  ("shape_08", .6, .5, .8), ("range_075", .6, .75, .6),
                                  ("range_10", .6, 1., .6), ("rep_07", .7, .5, .6)]:
        m = held.rep_r_a.ge(rep) & held.range_a.ge(amp)
        h = held.rep_r_b.ge(rep) & held.range_b.ge(amp)
        retained = m & h & held.r_log.ge(shape)
        for anchor, valid in [("mouse", m), ("human", h)]:
            group = held.loc[valid, ["gene"]].assign(preserved=retained.loc[valid].astype(float))
            tally = group.groupby("gene").preserved.agg(["size", "mean"])
            stable = tally.loc[tally["size"].ge(4), "mean"].ge(.8)
            for a, b in PAIR_NAMES:
                va = stable.loc[stable.index.isin(groups[a] - groups[b])]
                vb = stable.loc[stable.index.isin(groups[b] - groups[a])]
                rows.append(dict(threshold=label, anchor=anchor, group_a=a, group_b=b,
                                 n_a=len(va), n_b=len(vb), fraction_a=va.mean(), fraction_b=vb.mean()))
    pd.DataFrame(rows).to_csv(out / "retention_thresholds.csv", index=False)


def summarize(metrics, groups, results, out):
    probe = pd.read_csv(results / "pt_literature_deep/probe_counts.csv")
    probe = probe.drop_duplicates("mouse_symbol").set_index("mouse_symbol")
    probe["log_probe_m"] = np.log1p(probe.mouse_probes)
    probe["log_probe_h"] = np.log1p(probe.human_probes)
    metrics = metrics.join(probe[["log_probe_m", "log_probe_h"]], on="gene")
    retention_analysis(metrics, groups, out)
    retention_thresholds(metrics, groups, out)
    halves = metrics.loc[~metrics.axis.isin(["reference", "nonmito"])].copy()
    # Constituent genes have four or five held-out estimates in typical axes.
    # Count actual evaluable estimates separately by metric.
    halves["amp_eligible"] = halves.detectable & (halves.structured_a | halves.structured_b)
    halves["shape_eligible"] = halves.detectable & halves.both_structured
    numbers = ["mean_log_m", "mean_log_h", "detect_m", "detect_h", "pt_enrich_m", "pt_enrich_h",
               "log_probe_m", "log_probe_h", "range_a", "range_b", "smooth_range_a", "smooth_range_b",
               "log2_range_ratio", "log2_smooth_range_ratio", "rep_r_a", "rep_r_b", "r_log"]
    amp_half = halves.loc[halves.amp_eligible].groupby("gene")[numbers].median()
    shape_half = halves.loc[halves.shape_eligible].groupby("gene")[numbers].median()
    amp_half = amp_half.loc[halves.loc[halves.amp_eligible].groupby("gene").size().ge(4)]
    shape_half = shape_half.loc[halves.loc[halves.shape_eligible].groupby("gene").size().ge(4)]
    tables = {}
    for label, table in metrics.groupby("axis", sort=False):
        table = table.set_index("gene")
        tables[(label, "amplitude")] = table.loc[table.detectable & (table.structured_a | table.structured_b)]
        tables[(label, "shape")] = table.loc[table.detectable & table.both_structured]
    tables[("withheld_gene_median", "amplitude")] = amp_half
    tables[("withheld_gene_median", "shape")] = shape_half
    rows = []
    for (axis, endpoint), table in tables.items():
        table = table.copy()
        table["log_range_m"] = np.log2(table.range_a + .01)
        table["log_range_h"] = np.log2(table.range_b + .01)
        table["mean_log_range"] = (table.log_range_m + table.log_range_h) / 2
        if endpoint == "shape":
            value = "r_log"
            cov = ["mean_log_m", "mean_log_h", "log_range_m", "log_range_h", "rep_r_a", "rep_r_b"]
        else:
            value = "log2_smooth_range_ratio"
            cov = ["mean_log_m", "mean_log_h", "mean_log_range", "detect_m", "detect_h"]
        for a, b in PAIR_NAMES:
            ma, mb = groups[a] - groups[b], groups[b] - groups[a]
            d = table.loc[table.index.isin(ma | mb)]
            group = pd.Series(d.index.isin(ma).astype(int), index=d.index)
            va, vb = d.loc[group.eq(1), value], d.loc[group.eq(0), value]
            coef = adjust(d[value], group, d[cov])
            extended = adjust(d[value], group, d[cov + ["pt_enrich_m", "pt_enrich_h", "log_probe_m", "log_probe_h"]])
            match = matched_difference(d[value], group, d[cov])
            rows.append(dict(axis=axis, endpoint=endpoint, group_a=a, group_b=b, n_a=len(va), n_b=len(vb),
                             median_a=va.median(), median_b=vb.median(), delta=va.median()-vb.median(),
                             adjusted=coef[0], lo=coef[1], hi=coef[2], p_gene_level=coef[3], n_model=coef[4],
                             adjusted_pt_probe=extended[0], pt_probe_lo=extended[1], pt_probe_hi=extended[2],
                             matched_delta=match[0], n_matched=match[1], match_distance=match[2]))
    result = pd.DataFrame(rows)
    result.to_csv(out / "functional_contrasts.csv", index=False)
    # Primary absolute class counters expose how many of each class can be
    # assigned a profile and how many mouse-graded genes preserve human shape.
    primary = metrics.loc[metrics.axis.eq("reference")].set_index("gene")
    summary = []
    for name, genes in groups.items():
        t = primary.loc[primary.index.isin(genes) & primary.detectable]
        b = t.loc[t.both_structured]
        v = t.loc[t.structured_a | t.structured_b]
        summary.append(dict(group=name, annotated=len(genes), detected=len(t), structured_mouse=int(t.structured_a.sum()),
                            structured_human=int(t.structured_b.sum()), both_structured=len(b),
                            conserved=int(b.conserved.sum()), reversed=int(b.reversal.sum()),
                            median_shape_r=b.r_log.median(), median_smooth_ratio=2 ** v.log2_smooth_range_ratio.median()))
    pd.DataFrame(summary).to_csv(out / "group_summary.csv", index=False)
    print(result.loc[result.axis.isin(["reference", "withheld_gene_median"])].round(3).to_string(index=False), flush=True)


def main():
    data, results = roots()
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root", type=Path, default=data)
    p.add_argument("--results-root", type=Path, default=results)
    p.add_argument("--reuse", action="store_true")
    p.add_argument("--pt-cells", action="store_true", help="Repeat the principal contrasts with PT-assigned cell RNA")
    p.add_argument("--match-cell-universe", action="store_true", help="Restrict saved tubule profiles to cell-measured genes")
    p.add_argument("--coverage-only", action="store_true", help="Test shorter axial support and mouse S3 censoring")
    args = p.parse_args()
    out = args.results_root / "paper_figures/fig5/theme_audit"
    out.mkdir(parents=True, exist_ok=True)
    genes = np.load(args.results_root / "paper_figures/spatial_compare_exploration/stcompare/hvm_whole_profiles.npz")["genes"]
    genes = genes[~np.char.startswith(np.char.lower(genes), "mt-")]
    groups = annotation_groups(args.data_root, args.results_root, out, genes)
    if args.coverage_only:
        ps, _, x, genes = load_run(args.results_root, "hvm", counts=True)
        nonmt = ~np.char.startswith(np.char.lower(genes), "mt-")
        coverage_sensitivity(ps, x, genes, np.asarray(x.sum(1)).ravel(), nonmt, out)
        table = pd.read_csv(out / "coverage_sensitivity.csv")
        rows = []
        for scenario, t in table.groupby("scenario"):
            for anchor, suffix in [("mouse", "a"), ("human", "b")]:
                d = t.loc[t.detectable & t[f"structured_{suffix}"]].set_index("gene")
                retained = d.both_structured & d.r_log.ge(.6)
                for a, b in PAIR_NAMES:
                    va = retained.loc[retained.index.isin(groups[a] - groups[b])]
                    vb = retained.loc[retained.index.isin(groups[b] - groups[a])]
                    rows.append(dict(scenario=scenario, anchor=anchor, group_a=a, group_b=b,
                                     n_a=len(va), n_b=len(vb), fraction_a=va.mean(), fraction_b=vb.mean()))
        pd.DataFrame(rows).to_csv(out / "coverage_retention.csv", index=False)
        return
    if args.pt_cells:
        out = out / "pt_cells"
        out.mkdir(exist_ok=True)
    if args.reuse:
        metrics = pd.read_csv(out / "axis_metrics.csv.gz")
        genes = metrics.loc[metrics.axis.eq("reference"), "gene"].to_numpy(str)
    else:
        genes, metrics = profile_screen(args.data_root, args.results_root, out, groups, args.pt_cells)
    if args.match_cell_universe:
        if args.pt_cells:
            raise ValueError("Cell profiles already use the cell-measured universe")
        cell_genes = pd.read_csv(out / "pt_cells/axis_metrics.csv.gz", usecols=["gene"]).gene.unique()
        metrics = metrics.loc[metrics.gene.isin(cell_genes)]
        out = out / "matched_cell_universe"
        out.mkdir(exist_ok=True)
    summarize(metrics, groups, args.results_root, out)


if __name__ == "__main__":
    main()
