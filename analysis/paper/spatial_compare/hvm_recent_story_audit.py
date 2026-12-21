"""Recheck the post-F-111 human/mouse story using the saved COAST audits.

The unit for retention is a measured gene with at least four eligible
gene-withheld fits, not a section or a reconstruction. Intervals are
gene-level descriptive intervals. The PT-cell universe is function-selected.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import sys

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

from common import roots
from hvm_transport_compartments import adjust

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from analysis.paper.coast_fit import panels, protected_genes
from pseudospace.regulator_activity import collectri_network

BASE = ["mean_log_m", "mean_log_h", "detect_m", "detect_h",
        "anchor_log_range", "anchor_rep_r", "anchor_direction"]
FULL = BASE + ["pt_enrich_m", "pt_enrich_h", "log_probe_m", "log_probe_h"]


def contrast(table, a, b, label, covariates=FULL):
    a, b = a - b, b - a
    t = table.loc[table.index.isin(a | b)]
    group = pd.Series(t.index.isin(a).astype(int), index=t.index)
    va, vb = t.stable[group.eq(1)], t.stable[group.eq(0)]
    fit = adjust(t.stable, group, t[covariates])
    return dict(test=label, kept_a=int(va.sum()), n_a=len(va), kept_b=int(vb.sum()),
                n_b=len(vb), adjusted=fit[0], lo=fit[1], hi=fit[2], adjusted_n=fit[4])


def regulatory_scan(table, targets):
    rows = []
    total = len(table)
    positives = int(table.stable.sum())
    for tf, genes in targets.items():
        t = table.loc[table.index.isin(genes)]
        n, k = len(t), int(t.stable.sum())
        if n < 25:
            continue
        p = fisher_exact([[k, n-k], [positives-k, total-n-positives+k]],
                         alternative="greater").pvalue
        rows.append(dict(tf=tf, retained=k, eligible=n, rate=k/n, p=p))
    output = pd.DataFrame(rows)
    output["q"] = multipletests(output.p, method="fdr_bh")[1]
    return output.sort_values(["rate", "eligible"], ascending=False)


def run(data, results):
    paper = results / "paper_figures"
    theme = paper / "fig5/theme_audit"
    out = paper / "fig5/recent_story_audit"
    out.mkdir(parents=True, exist_ok=True)
    groups = pd.read_csv(theme / "membership.csv").groupby("group").gene.agg(set)
    slc, met = groups["Reactome SLC transport"], groups["Reactome metabolism"]
    aa_t, aa_m = groups["Reactome AA transport"], groups["Reactome AA metabolism"]
    aa_all = aa_t | aa_m | groups["GO AA transport"] | groups["GO AA metabolic enzymes"]
    orth = pd.read_csv(results / "package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv")
    h2m = dict(zip(orth.human_symbol, orth.mouse_symbol))
    net = collectri_network(pd.read_csv(data / "external/regulator_networks/collectri_human.tsv",
                                        sep="\t"), h2m)
    targets = net.groupby("source").target.agg(set).to_dict()
    hnf = targets["HNF1A"] | targets["HNF1B"]
    ppar = targets["PPARA"]
    markers = set(protected_genes(panels("hvm")))
    all_slc = groups["SLC genes"]
    gnomad = pd.read_csv(data / "external/gnomad_v4_1_constraint/gnomad.v4.1.constraint_metrics.tsv",
                         sep="\t", usecols=["gene", "mane_select", "lof.oe_ci.upper", "mis.oe"])
    constraint = gnomad.loc[gnomad.mane_select.eq(True)].copy()
    constraint["mouse"] = constraint.gene.map(h2m)
    constraint = constraint.dropna(subset=["mouse"]).drop_duplicates("mouse").set_index("mouse")
    constraint = constraint.rename(columns={"lof.oe_ci.upper": "loeuf", "mis.oe": "mis_oe"})
    aki = pd.read_csv(paper / "fig6/screen/genes.csv", usecols=[
        "gene", "bulk_Ctrl1A2", "bulk_Ctrl1A4", "bulk_IR2A2", "bulk_IR2A4"]).set_index("gene")
    aki["aki_lfc"] = aki[["bulk_IR2A2", "bulk_IR2A4"]].mean(axis=1) - aki[["bulk_Ctrl1A2", "bulk_Ctrl1A4"]].mean(axis=1)
    ext = np.load(theme / "external_profiles.npz", allow_pickle=True)
    census = np.log2(ext["census"] + 2)
    census_data = ad.read_h5ad(data / "external/census_pt_cells/mouse_pt_cells.h5ad", backed="r")
    donor_sex = census_data.obs[["donor_id", "sex"]].drop_duplicates().set_index("donor_id").sex
    census_data.file.close()
    sex = donor_sex.reindex(ext["census_donors"])
    assert sex.value_counts().to_dict() == {"female": 3, "male": 3}
    female = sex.eq("female").to_numpy()
    by_seg = census[female].mean(0) - census[~female].mean(0)
    sex_tested = set(ext["genes"][np.isfinite(by_seg).all(axis=1)])
    sex_biased = set(ext["genes"][np.abs(by_seg).max(axis=1) >= 1])
    contrasts, extra, axis_rows, disease_rows = [], [], [], []
    for assay, folder in [("tubule", theme), ("PT cell", theme / "pt_cells")]:
        table = pd.read_csv(folder / "withheld_retention_by_gene.csv").query("anchor == 'mouse'").set_index("gene")
        print(assay, "universe", len(table), int(table.stable.sum()))
        metrics = pd.read_csv(folder / "axis_metrics.csv.gz")
        monitored = ["Ppara", "Ppargc1a", "Hnf1a", "Hnf1b", "Hnf4a", "Tfcp2l1", "Pax8",
                     "Slc7a7", "Slc6a18", "Slc5a2", "Slc22a8", "Slc4a4"]
        axis_rows.append(metrics.loc[metrics.gene.isin(monitored), [
            "gene", "axis", "r_log", "range_a", "range_b", "half_shift", "half_shift_all_pairs"
        ]].assign(assay=assay))
        # Illustrative disease genes from the existing PanelApp review; the
        # exact F-114 disease-class membership was not recorded.
        disease_genes = ("Slc2a2 Slc4a4 Slc5a2 Slc22a12 Slc2a9 Slc3a1 Slc7a9 Slc6a19 "
                         "Slc36a2 Slc6a20 Slc34a1 Slc34a3 Abcg2 Xpr1 Gatm Fah Ehhadh Lrp2 Cubn Clcn5").split()
        disease_rows.append(table.reindex(disease_genes)[["stable", "n_eligible"]]
                            .reset_index().assign(assay=assay))
        tests = [
            (slc, met, "SLC vs metabolism"),
            (aa_t, aa_m, "AA transport vs metabolism"),
            (slc-aa_t, met-aa_m, "Reactome non-AA (original)"),
            (slc-aa_all, met-aa_all, "Non-AA (Reactome + GO union)"),
            (hnf, ppar, "HNF1A/B vs PPARA"),
            (hnf-all_slc, ppar-all_slc, "HNF1A/B vs PPARA, no SLC"),
            (hnf-all_slc-markers, ppar-all_slc-markers, "HNF1A/B vs PPARA, no SLC or markers"),
        ]
        for a, b, label in tests:
            contrasts.append(dict(assay=assay, **contrast(table, a, b, label)))
        pt_enriched = table.query("pt_enrich_m > 0 and pt_enrich_h > 0")
        contrasts.append(dict(assay=assay, **contrast(
            pt_enriched, hnf, ppar, "HNF1A/B vs PPARA, PT-enriched in both species")))
        for a, b, label in tests[:2]:
            contrasts.append(dict(assay=assay, **contrast(
                table.loc[table.index.isin(sex_tested-sex_biased)], a, b, label+"; sex filter")))
            contrasts.append(dict(assay=assay, **contrast(
                table.join(constraint[["loeuf", "mis_oe"]]), a, b, label+"; constraint", FULL+["loeuf", "mis_oe"])))
        c = table.join(constraint[["loeuf", "mis_oe"]]).dropna(subset=["loeuf", "mis_oe"])
        extra.append(dict(assay=assay, n_constraint=len(c), loeuf_r=c.stable.corr(c.loeuf),
                          mis_oe_r=c.stable.corr(c.mis_oe)))
        for tf in ["HNF1A", "HNF1B", "PPARA"]:
            sub = table.loc[table.index.isin(targets[tf])]
            print(assay, tf, int(sub.stable.sum()), len(sub))
        if assay == "tubule":
            scan = regulatory_scan(table, targets)
            scan.to_csv(out / "regulon_scan.csv", index=False)
            print(scan.head(8).to_string(index=False))
        joined = table.join(aki[["aki_lfc"]]).dropna(subset=["aki_lfc"])
        down, up = set(joined.index[joined.aki_lfc.le(-.5)]), set(joined.index[joined.aki_lfc.ge(.5)])
        stable = set(joined.index)-down-up
        contrasts.append(dict(assay=assay, **contrast(joined, down, stable, "AKI down vs stable")))
        contrasts.append(dict(assay=assay, **contrast(joined, up, stable, "AKI up vs stable")))
        for a, b, label in tests[:2]:
            contrasts.append(dict(assay=assay, **contrast(joined, a & down, b & down, label+"; AKI down")))
            for g, gname in [(a-b, "transport"), (b-a, "metabolism")]:
                contrasts.append(dict(assay=assay, **contrast(joined, g & down, g & stable, label+"; AKI down vs stable within "+gname)))
    pd.DataFrame(contrasts).to_csv(out / "contrasts.csv", index=False)
    pd.DataFrame(extra).to_csv(out / "constraint_summary.csv", index=False)
    print(pd.DataFrame(contrasts).round(3).to_string(index=False))
    print(pd.DataFrame(extra).round(3).to_string(index=False))
    pd.concat(axis_rows).to_csv(out / "selected_gene_axes.csv", index=False)
    pd.concat(disease_rows).to_csv(out / "disease_gene_examples.csv", index=False)

    p = np.load(paper / "spatial_compare_exploration/stcompare/hvm_whole_profiles.npz")
    print("samples", p["samples"])
    rates = np.log2(p["profiles"] + 2)
    pair_rows = []
    for g1, g2 in [("Slc6a19", "Slc7a8"), ("Slc6a19", "Slc7a7"), ("Slc6a18", "Slc7a8"),
                   ("Slc5a2", "Slc2a2"), ("Slc6a19", "Asl"), ("Slc7a7", "Asl"),
                   ("Slc5a2", "Pck1"), ("Slc5a2", "Pdk4")]:
        x, y = [rates[:, np.where(p["genes"] == g)[0][0], :] for g in (g1, g2)]
        r = [np.corrcoef(x[i], y[i])[0, 1] for i in range(4)]
        pair_rows.append(dict(gene_a=g1, gene_b=g2, mouse_r=np.corrcoef(x[:2].mean(0), y[:2].mean(0))[0, 1],
                              human_r=np.corrcoef(x[2:].mean(0), y[2:].mean(0))[0, 1],
                              **dict(zip(p["samples"], r))))
    pd.DataFrame(pair_rows).to_csv(out / "reference_pairs.csv", index=False)
    print(pd.DataFrame(pair_rows).round(3).to_string(index=False))

    tf_rows = []
    for g in ["Ppara", "Ppargc1a", "Pdk4", "Gatm", "Ass1", "Asl"]:
        i = np.where(ext["genes"] == g)[0][0]
        for source in ["chen", "census", "lake"]:
            slope = np.log2(ext[source][:, i, 2]+2) - np.log2(ext[source][:, i, 0]+2)
            tf_rows.extend(dict(gene=g, source=source, donor=donor, s3_s1=v)
                           for donor, v in zip(ext[source+"_donors"], slope))
    pd.DataFrame(tf_rows).to_csv(out / "external_end_contrasts.csv", index=False)


if __name__ == "__main__":
    data, results = roots()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=data)
    parser.add_argument("--results-root", type=Path, default=results)
    args = parser.parse_args()
    run(args.data_root, args.results_root)
