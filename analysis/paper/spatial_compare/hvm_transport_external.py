"""Independent S1/S2/S3 profiles for the HVM functional-class comparison.

External RNA summaries use cohort-specific library scales and accepted
orthologs, keeping each donor/animal separate. Three-segment correlations
corroborate the direction of broad spatial pattern differences.
"""
from __future__ import annotations

import argparse
from itertools import combinations, product
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from common import roots
from hvm_transport_compartments import PAIR_NAMES, adjust, matched_difference
from stcompare_axis import corr


def cell_profiles(a, matrix, symbols, targets, keep, labels):
    index = pd.Series(np.arange(len(symbols)), index=pd.Index(symbols, dtype=str))
    index = index[~index.index.duplicated(keep=False)]
    cols = index.reindex(targets).to_numpy()
    present = np.isfinite(cols)
    ids = cols[present].astype(int)
    donors, profiles = [], []
    for donor, d in a.obs.loc[keep].groupby("donor_id", observed=True):
        values = []
        for segment in ["PT-S1", "PT-S2", "PT-S3"]:
            rows = np.sort(a.obs_names.get_indexer(d.index[labels.loc[d.index].eq(segment)]))
            if len(rows) < 30:
                break
            counts = matrix[rows, :]
            total = float(counts.sum())
            rate = np.full(len(targets), np.nan)
            rate[present] = 1e6 * np.asarray(counts[:, ids].sum(0)).ravel() / total
            values.append(rate)
        if len(values) == 3:
            donors.append(str(donor))
            profiles.append(np.asarray(values).T)
    return np.asarray(donors), np.asarray(profiles)


def external_profiles(data, results, out, targets):
    orth = pd.read_csv(results / "package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv")
    orth = orth[["mouse_symbol", "human_symbol"]].drop_duplicates().set_index("mouse_symbol").reindex(targets)
    assert orth.human_symbol.notna().all() and orth.human_symbol.is_unique
    h = orth.human_symbol.to_numpy(str)
    tpm = pd.read_csv(data / "external/segment_microdissection/GSE150338_Mouse_TPM_Replicates.txt.gz",
                      sep="\t").groupby("Gene_symbol").sum().reindex(targets)
    chen = []
    chen_donors = sorted({c.split("_")[0] for c in tpm if "_PTS1_" in c})
    for donor in chen_donors:
        chen.append(np.stack([tpm.filter(regex=f"^{donor}_PTS{s}_").mean(1).to_numpy()
                              for s in [1, 2, 3]], axis=1))
    a = ad.read_h5ad(data / "external/census_pt_cells/mouse_pt_cells.h5ad")
    mask = a.obs.development_stage.eq("3-6 month-old mature stage")
    labels = "PT-S" + a.obs.cell_type.astype(str).str.extract(r"segment (\d)$")[0]
    census_donors, census = cell_profiles(a, a.X.tocsr(), a.var_names, targets, mask, labels)
    del a
    a = ad.read_h5ad(data / "external/kpmp_lake2023/lake2023_snRNA_v1.5.h5ad", backed="r")
    mask = a.obs.disease.eq("normal") & a.obs.region.eq("C")
    lake_donors, lake = cell_profiles(a, a.raw.X, a.raw.var.feature_name, h, mask, a.obs["subclass.l2"])
    a.file.close()
    np.savez_compressed(out / "external_profiles.npz", genes=np.asarray(targets, str),
                        chen=np.asarray(chen), chen_donors=np.asarray(chen_donors),
                        census=census, census_donors=census_donors, lake=lake, lake_donors=lake_donors)
    return dict(Chen=np.asarray(chen), Census=census, Lake=lake)


def within_corr(profiles):
    pairs = [corr(a, b) for a, b in combinations(profiles, 2)]
    return np.nanmedian(np.asarray(pairs), axis=0)


def shape_table(a, b, genes, ra=None, rb=None, min_detection=2, anchor=None):
    # All profiles are already log2(CPM or TPM + 2).
    amp_a, amp_b = np.ptp(a, axis=1), np.ptp(b, axis=1)
    detect = (a >= 2).sum(1) >= min_detection
    detect &= (b >= 2).sum(1) >= min_detection
    out = pd.DataFrame(dict(gene=genes, r=corr(a, b), range_a=amp_a, range_b=amp_b,
                            mean_log_a=a.mean(1), mean_log_b=b.mean(1), detectable=detect))
    out["log_amp_a"], out["log_amp_b"] = np.log2(amp_a + .01), np.log2(amp_b + .01)
    out["r_within_a"] = np.ones(len(genes)) if ra is None else ra
    out["r_within_b"] = np.ones(len(genes)) if rb is None else rb
    if anchor is not None:
        out["retention"] = (out.range_a.ge(.5) & out.range_b.ge(.5) & out.r.ge(.6)).astype(float)
        return out.loc[out.detectable & out[f"range_{anchor}"].ge(.5)].set_index("gene")
    return out.loc[out.detectable & out.range_a.ge(.5) & out.range_b.ge(.5)].set_index("gene")


def compare(table, groups, source, variant, donor_a="", donor_b=""):
    rows = []
    cov = ["mean_log_a", "mean_log_b", "log_amp_a", "log_amp_b", "r_within_a", "r_within_b"]
    for name_a, name_b in PAIR_NAMES:
        a, b = groups[name_a] - groups[name_b], groups[name_b] - groups[name_a]
        q = table.loc[table.index.isin(a | b)]
        group = pd.Series(q.index.isin(a).astype(int), index=q.index)
        va, vb = q.loc[group.eq(1), "r"], q.loc[group.eq(0), "r"]
        # Donor-pair rows summarize the direction across independent units.
        # Regression is evaluated only on averaged profiles.
        coeff = adjust(q.r, group, q[cov]) if variant.startswith("consensus") else [np.nan] * 5
        match = matched_difference(q.r, group, q[cov]) if variant.startswith("consensus") else [np.nan] * 3
        rows.append(dict(source=source, variant=variant, donor_a=donor_a, donor_b=donor_b,
                         group_a=name_a, group_b=name_b, n_a=len(va), n_b=len(vb),
                         median_a=va.median() if len(va) else np.nan, median_b=vb.median() if len(vb) else np.nan,
                         delta=va.median()-vb.median() if min(len(va), len(vb)) >= 5 else np.nan,
                         adjusted=coeff[0], lo=coeff[1], hi=coeff[2], matched_delta=match[0], n_matched=match[1]))
    return rows


def retention_compare(table, groups, source, variant, anchor, donor_a="", donor_b=""):
    rows = []
    cov = ["mean_log_a", "mean_log_b", f"log_amp_{anchor}", f"r_within_{anchor}"]
    for name_a, name_b in PAIR_NAMES:
        a, b = groups[name_a] - groups[name_b], groups[name_b] - groups[name_a]
        q = table.loc[table.index.isin(a | b)]
        group = pd.Series(q.index.isin(a).astype(int), index=q.index)
        va, vb = q.loc[group.eq(1), "retention"], q.loc[group.eq(0), "retention"]
        coef = adjust(q.retention, group, q[cov]) if variant.startswith("consensus") else [np.nan] * 5
        rows.append(dict(source=source, variant=variant, anchor=anchor, donor_a=donor_a, donor_b=donor_b,
                         group_a=name_a, group_b=name_b, n_a=len(va), n_b=len(vb),
                         fraction_a=va.mean(), fraction_b=vb.mean(),
                         delta=va.mean()-vb.mean() if min(len(va), len(vb)) >= 5 else np.nan,
                         adjusted=coef[0], lo=coef[1], hi=coef[2]))
    return rows


def main():
    data, results = roots()
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root", type=Path, default=data)
    p.add_argument("--results-root", type=Path, default=results)
    p.add_argument("--reuse", action="store_true")
    args = p.parse_args()
    out = args.results_root / "paper_figures/fig5/theme_audit"
    membership = pd.read_csv(out / "membership.csv")
    groups = {name: set(g.gene) for name, g in membership.groupby("group")}
    genes = np.array(sorted(set(membership.gene)))
    if not args.reuse:
        external_profiles(args.data_root, args.results_root, out, genes)
    cache = np.load(out / "external_profiles.npz")
    assert np.array_equal(cache["genes"], genes)
    prof = {s: np.log2(cache[s.lower()] + 2) for s in ["Chen", "Census", "Lake"]}
    donors = {s: cache[s.lower() + "_donors"] for s in prof}
    print({s: prof[s].shape for s in prof}, flush=True)
    rows, retention = [], []
    for source_a, source_b in [("Chen", "Lake"), ("Census", "Lake"), ("Chen", "Census")]:
        a, b = prof[source_a], prof[source_b]
        source = f"{source_a}-{source_b}"
        ra, rb = within_corr(a), within_corr(b)
        mean_a, mean_b = np.nanmedian(a, axis=0), np.nanmedian(b, axis=0)
        tab = shape_table(mean_a, mean_b, genes, ra, rb)
        rows.extend(compare(tab, groups, source, "consensus"))
        strict = shape_table(mean_a, mean_b, genes, ra, rb, min_detection=3)
        strict = strict.loc[strict.r_within_a.ge(.6) & strict.r_within_b.ge(.6)]
        rows.extend(compare(strict, groups, source, "consensus_reproducible"))
        for anchor, other in [("a", "b"), ("b", "a")]:
            tab = shape_table(mean_a, mean_b, genes, ra, rb, anchor=anchor)
            retention.extend(retention_compare(tab, groups, source, "consensus", anchor))
            strict = shape_table(mean_a, mean_b, genes, ra, rb, min_detection=3, anchor=anchor)
            strict = strict.loc[strict[f"r_within_{anchor}"].ge(.6)].copy()
            strict.loc[strict[f"r_within_{other}"].lt(.6) | strict[f"r_within_{other}"].isna(), "retention"] = 0.
            retention.extend(retention_compare(strict, groups, source, "consensus_reproducible", anchor))
        for i, j in product(range(len(a)), range(len(b))):
            tab = shape_table(a[i], b[j], genes)
            rows.extend(compare(tab, groups, source, "pair", donors[source_a][i], donors[source_b][j]))
            for anchor in ["a", "b"]:
                tab = shape_table(a[i], b[j], genes, anchor=anchor)
                retention.extend(retention_compare(tab, groups, source, "pair", anchor,
                                                    donors[source_a][i], donors[source_b][j]))
    comparison = pd.DataFrame(rows)
    comparison.to_csv(out / "external_functional_contrasts.csv", index=False)
    consensus = comparison.loc[comparison.variant.ne("pair")]
    pair = comparison.loc[comparison.variant.eq("pair")].groupby(["source", "group_a", "group_b"]).delta.agg(
        n="count", median="median", min="min", max="max",
        positive=lambda a: int((a > 0).sum()))
    pair.to_csv(out / "external_donor_pair_summary.csv")
    retention = pd.DataFrame(retention)
    retention.to_csv(out / "external_retention_contrasts.csv", index=False)
    retention.loc[retention.variant.eq("pair")].groupby(["source", "anchor", "group_a", "group_b"]).delta.agg(
        n="count", median="median", min="min", max="max", positive=lambda a: int((a > 0).sum())
    ).to_csv(out / "external_retention_donor_pair_summary.csv")
    print(consensus.round(3).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
