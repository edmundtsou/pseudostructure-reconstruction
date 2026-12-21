"""Figure 5e alternative in the programme-profile style of Figure 5d.

Classify eligible genes by the sign of their mouse-only median end contrast
across withheld fits. Display the actual mean centered reference profiles by
class and direction, scaled to the mouse mean profile's range. The human
gradient size is the slope on the mouse mean as in the Draft 2 Fig. 5d Methods.
"""
from __future__ import annotations

import argparse

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from fig5_transport_metabolism_row import _resolve_results_root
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


def render(curves, summary, grid, bounds, out):
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 8, "pdf.fonttype": 42, "svg.fonttype": "none",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": .65,
    })
    fig, axes = plt.subplots(4, 2, figsize=(8.1, 4.8), sharex=True)
    rows = [
        ("Amino acid handling", "Transport", "Amino acid transport"),
        ("Amino acid handling", "Metabolism", "Amino acid metabolism"),
        ("All SLC vs. metabolism", "Transport", "SLC-mediated transport"),
        ("All SLC vs. metabolism", "Metabolism", "Nutrient metabolism"),
    ]
    labels = ["Early-enriched in mouse", "Late-enriched in mouse"]
    indexed = summary.set_index(["pathway", "role", "direction"])
    for i, (pathway, role, display) in enumerate(rows):
        for j, direction in enumerate(("Early", "Late")):
            ax = axes[i, j]
            key = pathway, role, direction
            profile, stat = curves[key], indexed.loc[key]
            for lo, hi, color in zip([.1, *bounds], [*bounds, .9], SEGMENTS):
                ax.axvspan(lo, hi, color=color, lw=0, zorder=0)
            for k, sample in enumerate(profile):
                ax.plot(grid, sample, color=COLORS[k//2], ls="-" if k%2 == 0 else "--", lw=1.2)
            peak = int(profile[:2].mean(0).argmax())
            ax.plot(grid[peak], profile[:2].mean(0)[peak], "o", ms=3.5,
                    mfc="white", mec="#333333", mew=.7)
            ax.set(xlim=(.1, .9), ylim=(min(-.12, profile.min()-.05),
                                         max(1.12, profile.max()+.05)),
                   yticks=[0, 1], xticks=[.2, .5, .8])
            ax.tick_params(axis="both", labelsize=7, length=2, pad=2)
            if i == 0:
                ax.set_title(labels[j], fontweight="bold", fontsize=9.5, pad=8)
            if j == 0:
                ax.text(-.16, .65, display, transform=ax.transAxes,
                        ha="right", va="center", fontsize=8.5, fontweight="bold")
            ax.text(1.05, .65, f"{stat.human_size_pct:.0f}%   {stat.r:.2f}",
                    ha="left", va="center", transform=ax.transAxes, fontsize=8)
            ax.text(1.05, .25, f"{int(stat.n_genes)} genes", color="#666666",
                    ha="left", va="center", transform=ax.transAxes, fontsize=7.3)
            if i == 0:
                ax.text(1.05, 1.15, "Size     r", transform=ax.transAxes,
                        fontsize=7.3, color="#555555")
    fig.text(.015, .97, "e", fontsize=13, fontweight="bold", va="top")
    fig.legend(handles=[
        Line2D([], [], color=COLORS[0], lw=1.4, label="Mouse"),
        Line2D([], [], color=COLORS[1], lw=1.4, label="Human"),
    ], loc="upper center", bbox_to_anchor=(.60,.99), ncol=2, frameon=False)
    fig.supxlabel("PT position", x=.59, y=.035, fontsize=9)
    fig.text(.18, .94, "Scaled to mouse range", color="#555555", fontsize=8)
    fig.subplots_adjust(left=.26, right=.87, bottom=.13, top=.81, hspace=.49, wspace=.73)
    fig.savefig(out / "fig5e_pathway_profiles.png", dpi=400)
    fig.savefig(out / "fig5e_pathway_profiles.pdf")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-root", default=None)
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


if __name__ == "__main__":
    main()
