"""Figure 5e alternative in the programme-profile style of Figure 5d.

Classify eligible genes by the sign of their mouse-only median end contrast
across withheld fits. Display the actual mean centered reference profiles by
class and direction, scaled to the mouse mean profile's range. The human
gradient size is the slope on the mouse mean as in the Draft 2 Fig. 5d Methods.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from fig5_transport_metabolism_row import (
    _resolve_results_root, assemble_figure, draw_gene_profiles, draw_position_tests,
)
from fig5_profile_correlation_panel import classes, gene_correlations


COLORS = ("#235F83", "#C62B21")
SEGMENTS = ("#E3EFF5", "#E6F1E6", "#F4F0E7")


def programme_profiles(profiles, genes, eligible, comparisons):
    log = np.log2(profiles + 2)
    log -= log.mean(axis=-1, keepdims=True)
    rows, curves = [], {}
    for label, transport, metabolism in comparisons[:2]:
        for role, members in [("Transport", transport-metabolism),
                              ("Metabolism", metabolism-transport)]:
            for direction, sign in [("Early", -1), ("Late", 1), ("Unsplit", 0)]:
                selected = eligible if sign == 0 else eligible.loc[eligible.end_mouse*sign > 0]
                mask = genes.isin(set(selected.index) & members)
                assert mask.sum() > 0
                profile = log[:, mask].mean(axis=1)
                mouse, human = profile[:2].mean(0), profile[2:].mean(0)
                amplitude = np.ptp(mouse)
                size = 100 * np.dot(mouse, human) / np.dot(mouse, mouse)
                key = label, role, direction
                if sign:
                    curves[key] = (profile - mouse.min()) / amplitude
                rows.append({
                    "pathway": label, "role": role, "direction": direction,
                    "n_genes": mask.sum(), "r": np.corrcoef(mouse, human)[0, 1],
                    "human_size_pct": size,
                    "mouse_range": amplitude, "human_range": np.ptp(human),
                    "human_section_r": np.corrcoef(*profile[2:])[0, 1],
                })
    return curves, pd.DataFrame(rows)


def draw_programmes(axes, curves, summary, grid, bounds, *, compact=False, amino_only=False):
    rows = [
        ("Amino acid handling", "Transport", "Amino acid transport"),
        ("Amino acid handling", "Metabolism", "Amino acid metabolism"),
        ("All SLC vs. metabolism", "Transport", "SLC-mediated transport"),
        ("All SLC vs. metabolism", "Metabolism", "Nutrient metabolism"),
    ]
    if amino_only:
        rows = rows[:2]
    labels = ["Early in mouse", "Late in mouse"] if compact else ["Early-enriched in mouse", "Late-enriched in mouse"]
    scale = .72 if compact else 1.0
    indexed = summary.set_index(["pathway", "role", "direction"])
    for i, (pathway, role, display) in enumerate(rows):
        for j, direction in enumerate(("Early", "Late")):
            ax = axes[i, j]
            key = pathway, role, direction
            profile, stat = curves[key], indexed.loc[key]
            for lo, hi, color in zip([.1, *bounds], [*bounds, .9], SEGMENTS):
                ax.axvspan(lo, hi, color=color, lw=0, zorder=0)
            for k, sample in enumerate(profile):
                ax.plot(grid, sample, color=COLORS[k//2], ls="-" if k%2 == 0 else "--", lw=1.2*scale)
            peak = int(profile[:2].mean(0).argmax())
            ax.plot(grid[peak], profile[:2].mean(0)[peak], "o", ms=3.5*scale,
                    mfc="white", mec="#333333", mew=.7*scale)
            ax.set(xlim=(.1, .9), ylim=(min(-.12, profile.min()-.05),
                                         max(1.12, profile.max()+.05)),
                   yticks=[0, 1], xticks=[.2, .5, .8])
            ax.tick_params(axis="both", labelsize=7*scale, length=2*scale, pad=2*scale)
            if i < len(rows)-1:
                ax.tick_params(labelbottom=False)
            if i == 0:
                ax.set_title(labels[j], fontweight="bold", fontsize=9.5*scale, pad=5 if compact else 8)
            if j == 0:
                if compact:
                    display = display.replace("Amino acid ", "Amino acid\n").replace("SLC-mediated", "SLC").replace("Nutrient metabolism", "Nutrient\nmetabolism")
                ax.text(-.16, .65, display, transform=ax.transAxes,
                        ha="right", va="center", fontsize=8.5*scale, fontweight="bold")
            ax.text(1.05, .65, f"{stat.human_size_pct:.0f}%   {stat.r:.2f}",
                    ha="left", va="center", transform=ax.transAxes, fontsize=8*scale)
            ax.text(1.05, .25, f"n={int(stat.n_genes)}" if compact else f"{int(stat.n_genes)} genes", color="#666666",
                    ha="left", va="center", transform=ax.transAxes, fontsize=7.3*scale)
            if i == 0:
                ax.text(1.05, 1.15, "Size     r", transform=ax.transAxes,
                        fontsize=7.3*scale, color="#555555")


def render(curves, summary, grid, bounds, out):
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 8, "pdf.fonttype": 42, "svg.fonttype": "none",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": .65,
    })
    fig, axes = plt.subplots(4, 2, figsize=(8.1, 4.8), sharex=True)
    draw_programmes(axes, curves, summary, grid, bounds)
    fig.text(.015, .97, "e", fontsize=13, fontweight="bold", va="top")
    fig.text(.055, .97, "Transport versus metabolism", fontsize=10, fontweight="bold", va="top")
    fig.legend(handles=[
        Line2D([], [], color=COLORS[0], lw=1.4, label="Mouse"),
        Line2D([], [], color=COLORS[1], lw=1.4, label="Human"),
    ], loc="upper right", bbox_to_anchor=(.99,.99), ncol=2, frameon=False)
    fig.supxlabel("PT position", x=.59, y=.035, fontsize=9)
    fig.text(.055, .89, "Scaled to mouse range", color="#555555", fontsize=8)
    fig.subplots_adjust(left=.26, right=.87, bottom=.13, top=.81, hspace=.49, wspace=.73)
    fig.savefig(out / "fig5e_pathway_profiles.png", dpi=400)
    fig.savefig(out / "fig5e_pathway_profiles.pdf")
    plt.close(fig)


def render_complete_row(curves, summary, grid, bounds, fig5, out):
    """Assemble a single lower block with e on the left and f–g on the right."""
    func_dir = fig5 / "functional_hypotheses"
    prof = pd.read_csv(func_dir / "reference_profiles.csv")
    prof["value"] = np.log2(prof.cpm + 2)
    prof["value"] -= prof.groupby(["sample", "gene"]).value.transform("mean")
    metrics = pd.read_csv(fig5 / "theme_audit/axis_metrics.csv.gz")
    withheld = metrics.loc[~metrics.axis.isin(["reference", "nonmito"])]
    reference = metrics.loc[metrics.axis.eq("reference")].set_index("gene")
    jt = pd.read_csv(func_dir / "joint_target_position_summary.csv").query("scope == 'full'")
    jc = pd.read_csv(func_dir / "joint_pt_cells_target_position_summary.csv").query("scope == 'full'")

    width, height = 183, 96
    fig = plt.figure(figsize=(width/25.4, height/25.4), facecolor="white")
    e_grid = fig.add_gridspec(4, 2, left=22/width, right=76/width,
                              bottom=8/height, top=83/height, hspace=.55, wspace=.84)
    e_axes = np.array([[fig.add_subplot(e_grid[i, j]) for j in range(2)] for i in range(4)])
    draw_programmes(e_axes, curves, summary, grid, bounds, compact=True)

    f_grid = fig.add_gridspec(2, 3, left=102/width, right=181/width,
                             bottom=50/height, top=80/height, wspace=.49, hspace=1.0)
    draw_gene_profiles(fig, f_grid, prof, reference, compact=True)
    fig.text(102/width, 86.1/height, "Arginine handling", fontsize=6.4, fontweight="bold", va="bottom")
    fig.text(102/width, 66.1/height, "Carbon / pyruvate handling", fontsize=6.4, fontweight="bold", va="bottom")
    fig.text(93.5/width, 65.5/height, "Centered log₂(CPM+2)", fontsize=5.5, rotation=90, ha="center", va="center")
    g_grid = fig.add_gridspec(1, 2, left=110/width, right=181/width,
                             bottom=15/height, top=34.5/height, wspace=.65)
    gains = draw_position_tests(fig, g_grid, withheld, jt, jc, compact=True)
    handles, labels = gains.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.765,.018),
               ncol=3, frameon=False, fontsize=5.0, handlelength=1.2, columnspacing=.9)

    for letter, title, x, y in [
        ("e", "Transport versus metabolism", .008, .97),
        ("f", "Nutrient-handling genes", .51, .97),
        ("g", "Continuous PT organization", .51, .445),
    ]:
        fig.text(x, y, letter, fontsize=9, fontweight="bold", va="top")
        fig.text(x+.025, y, title, fontsize=8.4, fontweight="bold", va="top")
    fig.text(.012, .895, "Scaled to\nmouse range", fontsize=5.8, color="#555555", va="top")
    fig.text(50/width, 2/height, "PT position", fontsize=6.5, ha="center", va="bottom")
    fig.legend(handles=[
        Line2D([], [], color=COLORS[0], lw=1.2, label="Mouse"),
        Line2D([], [], color=COLORS[1], lw=1.2, label="Human"),
    ], loc="upper right", bbox_to_anchor=(.99,.995), ncol=2,
        frameon=False, fontsize=6.5)
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"fig5_pathway_profiles_row.{ext}", dpi=400)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-root", default=None)
    parser.add_argument("--draft-figures", type=Path, help="Assemble full Fig. 5 with the pathway-profile panel")
    args = parser.parse_args()
    results = _resolve_results_root(args.results_root)
    fig5 = results / "paper_figures/fig5"
    theme = fig5 / "theme_audit"
    out = fig5 / "transport_metabolism_story"
    out.mkdir(parents=True, exist_ok=True)
    eligible = gene_correlations(theme)
    profiles = np.load(results / "paper_figures/spatial_compare_exploration/stcompare/hvm_whole_profiles.npz")
    assert profiles["samples"].tolist() == ["Ctrl1A2", "Ctrl1A4", "HUK1_COR1", "HUK1_MED1"]
    comparisons = classes(theme)
    curves, summary = programme_profiles(profiles["profiles"], pd.Index(profiles["genes"]),
                                        eligible, comparisons)
    strict = eligible.loc[eligible.min_end_mouse*eligible.max_end_mouse > 0]
    _, sensitivity = programme_profiles(profiles["profiles"], pd.Index(profiles["genes"]),
                                         strict, comparisons)
    summary.to_csv(out / "fig5e_pathway_profiles_summary.csv", index=False)
    sensitivity.to_csv(out / "fig5e_pathway_profiles_direction_sensitivity.csv", index=False)
    print(summary.round(3).to_string(index=False))
    print("Consistent mouse direction only\n", sensitivity.round(3).to_string(index=False))
    borders = pd.read_csv(fig5 / "screen/genes.csv", usecols=["b12", "b23"], nrows=1).iloc[0]
    render(curves, summary, profiles["grid"], borders.tolist(), out)
    if args.draft_figures is not None:
        render_complete_row(curves, summary, profiles["grid"], borders.tolist(), fig5, out)
        assemble_figure(args.draft_figures, out, row_stem="fig5_pathway_profiles_row",
                        full_stem="fig5_pathway_profiles_complete")


if __name__ == "__main__":
    main()
