"""Alternative Figure 5e using the distribution of ordinary profile Pearson r.

Uses the same eligible, mouse-graded genes and withheld axes as the retention
panel. The only change to the response is retaining its continuous correlation.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Patch

from fig5_transport_metabolism_row import _resolve_results_root
from hvm_transport_compartments import adjust


COVARIATES = [
    "mean_log_m", "mean_log_h", "detect_m", "detect_h", "anchor_log_range",
    "anchor_rep_r", "anchor_direction", "pt_enrich_m", "pt_enrich_h",
    "log_probe_m", "log_probe_h",
]
COLORS = ("#235F83", "#A0A0A0")


def gene_correlations(folder):
    metrics = pd.read_csv(folder / "axis_metrics.csv.gz", usecols=[
        "gene", "axis", "r_log", "structured_a", "detectable", "end_mouse",
    ])
    eligible = metrics.loc[
        ~metrics.axis.isin(["reference", "nonmito"]) & metrics.structured_a & metrics.detectable
    ]
    # The retention table already requires at least four eligible fits.
    retained = pd.read_csv(folder / "withheld_retention_by_gene.csv").query("anchor == 'mouse'")
    summary = eligible.groupby("gene").agg(
        pearson_r=("r_log", "median"), eligible_count=("r_log", "size"),
        end_mouse=("end_mouse", "median"), min_end_mouse=("end_mouse", "min"),
        max_end_mouse=("end_mouse", "max"),
    )
    genes = retained.set_index("gene").join(summary)
    assert genes.eligible_count.eq(genes.n_eligible).all()
    return genes


def classes(theme):
    groups = pd.read_csv(theme / "membership.csv").groupby("group").gene.agg(set)
    slc, met = groups["Reactome SLC transport"], groups["Reactome metabolism"]
    aa_t, aa_m = groups["Reactome AA transport"], groups["Reactome AA metabolism"]
    return [
        ("Amino acid handling", aa_t, aa_m),
        ("All SLC vs. metabolism", slc, met),
        ("Non-amino-acid genes", slc-aa_t, met-aa_m),
        ("Amino acid (GO)", groups["GO AA transport"], groups["GO AA metabolic enzymes"]),
        ("Apical / basolateral", groups["Apical transporters"], groups["Basolateral transporters"]),
        ("Plasma / organelle", groups["Plasma transporters"], groups["Organelle transporters"]),
    ]


def correlations(tables, comparisons):
    rows = []
    for assay, genes in tables.items():
        for label, transport, metabolism in comparisons:
            a, b = transport-metabolism, metabolism-transport
            sub = genes.loc[genes.index.isin(a | b)]
            group = pd.Series(sub.index.isin(a).astype(int), index=sub.index)
            ra, rb = sub.pearson_r[group.eq(1)], sub.pearson_r[group.eq(0)]
            estimate, lo, hi, _, n = adjust(sub.pearson_r, group, sub[COVARIATES])
            rows.append({
                "assay": assay, "comparison": label,
                "n_a": len(ra), "n_b": len(rb),
                "median_a": ra.median(), "median_b": rb.median(),
                "mean_adjusted_difference": estimate, "lo": lo, "hi": hi,
                "n_adjusted": n,
            })
    return pd.DataFrame(rows)


def plot_panel(tables, comparisons, out_dir):
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 9, "pdf.fonttype": 42, "svg.fonttype": "none",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": .7,
    })
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), sharey=True)
    for (assay, genes), ax in zip(tables.items(), axes):
        for row, (_, transport, metabolism) in enumerate(comparisons):
            for i, group in enumerate([transport-metabolism, metabolism-transport]):
                values = genes.loc[genes.index.isin(group), "pearson_r"]
                pos = row + (-.17 if i == 0 else .17)
                color = COLORS[i]
                ax.boxplot(values, positions=[pos], widths=.26, orientation="horizontal",
                           patch_artist=True, manage_ticks=False,
                           boxprops={"facecolor": color, "edgecolor": color, "alpha": .62},
                           medianprops={"color": "#242424", "linewidth": 1.3},
                           whiskerprops={"color": color}, capprops={"color": color},
                           flierprops={"marker": ".", "markersize": 3, "markeredgecolor": color,
                                       "alpha": .6})
        ax.axvline(0, color="#9A9A9A", ls=":", lw=.75, zorder=0)
        ax.set_xlim(-1.06, 1.06)
        ax.set_xticks([-1, -.5, 0, .5, 1])
        ax.set_title(assay, fontsize=10, fontweight="bold", pad=8)
        ax.tick_params(axis="y", length=0)
    axes[0].set_yticks(range(len(comparisons)), [row[0] for row in comparisons])
    axes[0].set_ylim(len(comparisons)-.5, -.5)
    fig.legend(handles=[Patch(facecolor=COLORS[0], label="Transporters", alpha=.62),
                        Patch(facecolor=COLORS[1], label="Metabolic enzymes", alpha=.62)],
               loc="upper center", bbox_to_anchor=(.62, .99), ncol=2,
               frameon=False, fontsize=9)
    fig.text(.02, .94, "e", fontsize=13, fontweight="bold")
    fig.supxlabel("Mouse–human profile correlation (Pearson r)", x=.63, y=.045, fontsize=9)
    fig.subplots_adjust(left=.28, right=.98, top=.77, bottom=.18, wspace=.22)
    fig.savefig(out_dir / "fig5e_profile_correlation.png", dpi=400)
    fig.savefig(out_dir / "fig5e_profile_correlation.pdf")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-root", default=None)
    args = parser.parse_args()
    root = _resolve_results_root(args.results_root)
    theme = root / "paper_figures/fig5/theme_audit"
    out = root / "paper_figures/fig5/transport_metabolism_story"
    out.mkdir(parents=True, exist_ok=True)
    tables = {
        "Tubule cross-sections": gene_correlations(theme),
        "PT-assigned cells": gene_correlations(theme / "pt_cells"),
    }
    comparisons = classes(theme)
    summary = correlations(tables, comparisons)
    summary.to_csv(out / "fig5e_profile_correlation_summary.csv", index=False)
    print(summary.round(3).to_string(index=False))
    plot_panel(tables, comparisons[:3], out)


if __name__ == "__main__":
    main()
