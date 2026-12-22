#!/usr/bin/env python3
"""Figure 5e-g 'So What?' row (100% own COAST data, zero external atlases per D-017).

- e: Transport stands out at the top of cross-species PT shape conservation (F-124).
- f: Second layer 1 — Cellular re-pairing: transport modules stay locked to SGLT2/SGLT1
     while intracellular metabolic and peptidase modules flip completely across them.
- g: Second layer 2 — Fig. 4 -> Fig. 5 AKI vulnerability re-mapping: mapping all 177
     both-species PT-enriched, both-structured genes by Human PT direction (x) vs.
     Mouse AKI S3 loss (y), coloured by Mouse healthy zone (S1-early vs S3-late).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from fig5_glucose_story import class_bars, mm
from fig5_profile_correlation_panel import gene_correlations
from fig5_transport_metabolism_row import _resolve_results_root, assemble_figure

MOUSE, HUMAN = "#235B85", "#C0302B"
S1_COL, S3_COL = "#235B85", "#C0302B"


def render(results: Path, out: Path) -> None:
    theme = results / "paper_figures/fig5/theme_audit"
    prof_npz = results / "paper_figures/spatial_compare_exploration/stcompare/hvm_whole_profiles.npz"
    aki_csv = results / "paper_figures/fig6/screen/genes.csv"

    eligible = gene_correlations(theme)
    groups = pd.read_csv(theme / "membership.csv").groupby("group").gene.agg(set)
    ref = pd.read_csv(theme / "axis_metrics.csv.gz").query("axis == 'reference'").drop_duplicates("gene").set_index("gene")
    wh = pd.read_csv(theme / "axis_metrics.csv.gz").query("axis != 'reference'").groupby("gene")["r_log"].median()

    z = np.load(prof_npz, allow_pickle=True)
    logp = np.log2(z["profiles"].astype(float) + 2.0)
    genes = pd.Index([str(x) for x in z["genes"]])
    m_prof = 0.5 * (logp[0] + logp[1])
    h_prof = 0.5 * (logp[2] + logp[3])

    aki = pd.read_csv(aki_csv).set_index("gene")
    aki["aki_lfc"] = aki[["bulk_IR2A2", "bulk_IR2A4"]].mean(axis=1) - aki[["bulk_Ctrl1A2", "bulk_Ctrl1A4"]].mean(axis=1)

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 6,
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.6,
    })

    W, H = 183, 80
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")

    # =========================================================================
    # PANEL e: Shape conservation by class (F-124)
    # =========================================================================
    ax_e = mm(fig, 17, 13, 45, 67)
    class_bars(ax_e, eligible, groups, set(ref.index[ref.structured_b.astype(bool)]))
    for txt in ax_e.texts:
        txt.set_bbox({"fc": "white", "ec": "none", "pad": 0.4})
    ax_e.set_title("Transport stays conserved", fontsize=6.6, fontweight="bold", pad=7)

    # =========================================================================
    # PANEL f: Cellular re-pairing against SGLT2 / SGLT1 backbone
    # =========================================================================
    ax_f = mm(fig, 83, 13, 121, 67)
    modules = [
        ("Glucose uptake\n(SGLT2, GLUT2)", ["Slc5a2", "Slc2a2"], True),
        ("Early AA transport\n(B0AT1, y+LAT1, LAT2)", ["Slc6a19", "Slc7a7", "Slc7a8", "Slc3a2"], True),
        ("Organic anion uptake\n(OAT1, OAT3)", ["Slc22a6", "Slc22a8"], True),
        ("Late AA transport\n(B0AT3, rBAT, AGT1)", ["Slc6a18", "Slc3a1", "Slc7a13"], True),
        ("Gluconeogenic entry\n(PCK1, PCX, SLC25A10)", ["Pck1", "Pcx", "Slc25a10"], False),
        ("Polyol / alt-sugar\n(SORD, DCXR, MIOX)", ["Sord", "Dcxr", "Miox"], False),
        ("NAD+ gatekeeper\n(ACMSD)", ["Acmsd"], False),
        ("Peptidase / PGE2\n(MME, HPGD, UGT3A1)", ["Mme", "Hpgd", "Ugt3a1"], False),
    ]

    s5_m = m_prof[genes.get_loc("Slc5a2")]
    s5_h = h_prof[genes.get_loc("Slc5a2")]

    ax_f.axvspan(-1.12, 0.0, color="#FBF1E6", alpha=0.65, zorder=0)
    ax_f.axvspan(0.0, 1.12, color="#EBF3FA", alpha=0.65, zorder=0)
    ax_f.axvline(0.0, color="#888888", lw=0.7, ls="--", zorder=1)
    ax_f.axhline(3.5, color="#999999", lw=0.7, ls=":", zorder=1)

    for i, (lbl, glist, is_tr) in enumerate(modules):
        idxs = [genes.get_loc(g) for g in glist]
        vm = np.mean([(m_prof[j] - m_prof[j].mean()) / max(m_prof[j].std(), 1e-6) for j in idxs], axis=0)
        vh = np.mean([(h_prof[j] - h_prof[j].mean()) / max(h_prof[j].std(), 1e-6) for j in idxs], axis=0)
        rm = float(np.corrcoef(vm, s5_m)[0, 1])
        rh = float(np.corrcoef(vh, s5_h)[0, 1])

        if abs(rh - rm) > 0.25:
            ax_f.annotate(
                "",
                xy=(rh, i),
                xytext=(rm, i),
                arrowprops=dict(arrowstyle="-|>", color=HUMAN, lw=1.15, mutation_scale=7, shrinkA=3, shrinkB=3),
                zorder=2,
            )
        else:
            ax_f.plot([rm, rh], [i, i], color="#777777", lw=1.0, zorder=2)

        ax_f.scatter(rm, i, color=MOUSE, s=24, edgecolor="white", lw=0.45, zorder=3)
        ax_f.scatter(rh, i, color=HUMAN, s=24, edgecolor="white", lw=0.45, zorder=4)

    ax_f.set_yticks(range(len(modules)))
    ax_f.set_yticklabels([m[0] for m in modules], fontsize=5.1)
    ax_f.set_ylim(len(modules) - 0.45, -0.65)
    ax_f.set_xlim(-1.12, 1.12)
    ax_f.set_xticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    ax_f.tick_params(labelsize=5.3, length=2.0)
    ax_f.set_xlabel("Profile r with SGLT2", fontsize=5.9)
    ax_f.set_title("Intracellular pathways re-pair across\nthe locked transport backbone", fontsize=6.4, fontweight="bold", pad=11)

    ax_f.text(-0.56, -0.58, "with SGLT1\n(late PT)", ha="center", va="bottom", fontsize=4.9, color="#8A5218", fontweight="bold")
    ax_f.text(0.56, -0.58, "with SGLT2\n(early PT)", ha="center", va="bottom", fontsize=4.9, color="#1F4E79", fontweight="bold")

    ax_f.legend(
        handles=[
            Line2D([], [], marker="o", color=MOUSE, ls="", ms=4.2, label="Mouse"),
            Line2D([], [], marker="o", color=HUMAN, ls="", ms=4.2, label="Human"),
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, -0.25),
        ncol=2,
        frameon=False,
        fontsize=5.4,
        handletextpad=0.25,
        columnspacing=1.0,
    )

    # =========================================================================
    # PANEL g: Fig. 4 -> Fig. 5 AKI vulnerability re-mapping (177 PT-enriched genes)
    # =========================================================================
    ax_g = mm(fig, 134, 13, 180, 67)

    pt_both = ref[(ref["pt_enrich_m"] >= 0.5) & (ref["pt_enrich_h"] >= 0.5) & (ref["both_structured"] == True)].copy()
    pt_both["wh_r"] = pt_both.index.map(wh)
    pt_both = pt_both.join(aki[["aki_lfc"]], how="inner")

    # Classify by mouse healthy pole (S1-early: end_mouse < 0 vs S3-late: end_mouse > 0)
    is_m_s1 = pt_both["end_mouse"] < 0
    is_m_s3 = pt_both["end_mouse"] >= 0

    # Clip extreme x/y values softly for clean plotting while keeping exact data
    x_vals = pt_both["end_human"].clip(-4.2, 4.2)
    y_vals = pt_both["aki_lfc"].clip(-3.5, 2.2)

    # Subtle quadrant shading on the two translational mismatch quadrants
    # y ranges from -3.6 to 2.3 -> zero is at (0 - (-3.6)) / 5.9 = 0.61
    y0_frac = (0.0 - (-3.6)) / (2.3 - (-3.6))
    ax_g.axvspan(0.0, 4.4, ymin=y0_frac - 0.06, ymax=1.0, color="#FFF3E0", alpha=0.55, zorder=0)
    ax_g.axvspan(-4.4, 0.0, ymin=0.0, ymax=y0_frac, color="#F3E5F5", alpha=0.50, zorder=0)
    ax_g.axvline(0.0, color="#888888", lw=0.7, ls="--", zorder=1)
    ax_g.axhline(0.0, color="#888888", lw=0.7, ls="--", zorder=1)

    ax_g.scatter(x_vals[is_m_s1], y_vals[is_m_s1], color=S1_COL, s=13, alpha=0.55, edgecolor="none", zorder=2)
    ax_g.scatter(x_vals[is_m_s3], y_vals[is_m_s3], color=S3_COL, s=13, alpha=0.55, edgecolor="none", zorder=2)

    # Highlight key translational mismatch genes
    callouts = [
        # Top-right: Mouse S1 (spared in mouse AKI) -> Human S3!
        ("Pck1", "PCK1", (0.55, 0.45), S1_COL),
        ("Acmsd", "ACMSD", (0.15, 0.52), S1_COL),
        ("Atp6v1b2", "ATP6V1B2", (-0.30, 0.55), S1_COL),
        ("Mogat2", "MOGAT2", (0.25, 0.48), S1_COL),
        # Bottom-left: Mouse S3 (crushed in mouse AKI) -> Human S1!
        ("Ugt3a1", "UGT3A1", (0.35, 0.42), S3_COL),
        ("Slc17a3", "SLC17A3", (-0.35, -0.52), S3_COL),
        ("Slc16a9", "SLC16A9", (-0.95, -0.45), S3_COL),
        ("Cat", "CAT", (-0.55, 0.42), S3_COL),
        ("Dpp4", "DPP4", (-0.45, 0.45), S3_COL),
    ]
    for g, sym, (dx, dy), col in callouts:
        if g not in pt_both.index:
            continue
        xv = float(x_vals.loc[g])
        yv = float(y_vals.loc[g])
        ax_g.scatter(xv, yv, color=col, s=26, edgecolor="white", lw=0.5, zorder=4)
        ax_g.annotate(
            sym,
            xy=(xv, yv),
            xytext=(xv + dx, yv + dy),
            fontsize=4.6,
            fontstyle="italic",
            fontweight="bold",
            color=col,
            ha="center",
            va="center",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.45, alpha=0.7),
            zorder=5,
        )

    ax_g.set_xlim(-4.4, 4.4)
    ax_g.set_ylim(-3.6, 2.3)
    ax_g.set_xticks([-4, -2, 0, 2, 4])
    ax_g.set_yticks([-3, -2, -1, 0, 1, 2])
    ax_g.tick_params(labelsize=5.3, length=2.0)
    ax_g.set_xlabel(r"Human PT direction (S3 − S1, $\log_2$)", fontsize=5.8)
    ax_g.set_ylabel(r"Mouse AKI change (whole PT, $\log_2$)", fontsize=5.8)
    ax_g.set_title("Positional flips shift pathways into\nor out of the AKI-vulnerable zone", fontsize=6.3, fontweight="bold", pad=11)

    ax_g.text(4.2, 2.15, "Spared in mouse AKI\n→ late S3 in human", ha="right", va="top", fontsize=4.6, color="#8A5218", fontweight="bold")
    ax_g.text(-4.2, -3.45, "Crushed in mouse AKI\n→ early S1 in human", ha="left", va="bottom", fontsize=4.6, color="#6A1B9A", fontweight="bold")

    ax_g.legend(
        handles=[
            Line2D([], [], marker="o", color=S1_COL, ls="", ms=4.0, label="Mouse S1-early"),
            Line2D([], [], marker="o", color=S3_COL, ls="", ms=4.0, label="Mouse S3-late"),
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, -0.25),
        ncol=2,
        frameon=False,
        fontsize=5.3,
        handletextpad=0.25,
        columnspacing=0.9,
    )

    # Panel letters
    for x, y, ch in [(1.5, 78.5, "e"), (50.0, 78.5, "f"), (125.0, 78.5, "g")]:
        fig.text(x / W, y / H, ch, fontsize=9, fontweight="bold", va="top")

    for ext in ["png", "pdf"]:
        fig.savefig(out / f"fig5_sowhat_row.{ext}", dpi=400, facecolor="white")
    plt.close(fig)
    print(f"Saved {out / 'fig5_sowhat_row.png'}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-root", default=None)
    parser.add_argument("--draft-figures", type=Path, default=None, help="Assemble full Fig. 5 with Draft 2 a-d")
    args = parser.parse_args()
    results = _resolve_results_root(args.results_root)
    out = results / "paper_figures/fig5/transport_metabolism_story"
    out.mkdir(parents=True, exist_ok=True)
    render(results, out)
    if args.draft_figures is not None:
        assemble_figure(args.draft_figures, out, row_stem="fig5_sowhat_row", full_stem="fig5_sowhat_complete")
        print(f"Saved {out / 'fig5_sowhat_complete.png'}")


if __name__ == "__main__":
    main()
