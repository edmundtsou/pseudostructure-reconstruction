#!/usr/bin/env python3
"""Figure 5e-g: relative axial RNA deployment of HAAO and ACMSD.

Own COAST data (D-017), with prior-art and co-detection audit in L-038/F-157.
Panel e depicts the biochemical branch and observed RNA weighting; f shows
section-normalized profiles; g shows the RNA ratio and depth-matched detection
with its marginal baseline.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "analysis/paper"))
sys.path.insert(0, str(REPO / "analysis/paper/spatial_compare"))

from common import PT, load_run, rate_profile
from fig5_transport_metabolism_row import _resolve_results_root, assemble_figure

MOUSE, HUMAN = "#235B85", "#C0302B"
HAAO_COL, ACMSD_COL = "#1B7F79", "#C0302B"
SA = ["Ctrl1A2", "Ctrl1A4", "HUK1_COR1", "HUK1_MED1"]


def mm(fig, x0, y0, x1, y1):
    width, height = fig.get_size_inches() * 25.4
    return fig.add_axes([x0 / width, y0 / height, (x1 - x0) / width, (y1 - y0) / height])


def _compute_profiles(results: Path) -> tuple[np.ndarray, np.ndarray, pd.Index, pd.DataFrame]:
    ps, _, x, gg = load_run(results, "hvm", counts=True)
    gg = pd.Index(gg)
    lib = np.asarray(x.sum(1)).ravel()
    sid = ps["sample"].map({s: i for i, s in enumerate(SA)}).to_numpy()
    isp = ps.segment_class.isin(PT).to_numpy()
    T = ps.t.to_numpy(float)

    t_grid = 0.12 + 0.04 * np.arange(20)
    T_clean = np.nan_to_num(T, nan=-1.0)
    b = np.where((T_clean >= 0.1) & (T_clean <= 0.9), np.clip((T_clean - 0.1) / 0.04, 0, 19).astype(int), -1)
    P = np.stack([
        rate_profile(x[(m := np.flatnonzero((sid == s) & isp & (b >= 0)))], b[m], 20, lib[m])[0]
        for s in range(4)
    ])
    k = np.array([0.25, 0.5, 0.25])
    V = np.apply_along_axis(lambda z: np.convolve(np.pad(z, 1, "edge"), k, "valid"), -1, P)

    # Compare conditional detection against the marginal baseline at matched expected depth.
    rng = np.random.default_rng(42)
    D = 3000
    i_ac, i_ha = gg.get_loc("Acmsd"), gg.get_loc("Haao")
    detection = []
    for s in range(4):
        m3 = np.flatnonzero((sid == s) & isp & (lib >= D))
        f = D / lib[m3]
        ac_raw = np.asarray(x[m3, i_ac].todense()).ravel().astype(int)
        ha_raw = np.asarray(x[m3, i_ha].todense()).ravel().astype(int)
        vals = []
        for _ in range(100):
            ac_detected = rng.binomial(ac_raw, f) > 0
            ha_high = rng.binomial(ha_raw, f) >= 2
            if ha_high.any():
                vals.append((ac_detected.mean(), ha_high.mean(), ac_detected[ha_high].mean()))
        marginal, high, conditional = np.mean(vals, axis=0)
        detection.append({
            "sample": SA[s], "n_tubules": len(m3), "acmsd_marginal": marginal,
            "haao_high": high, "acmsd_given_haao_high": conditional,
        })

    return t_grid, V, gg, pd.DataFrame(detection)


def _draw_schematic(ax: plt.Axes) -> None:
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")
    ax.set_title("De novo NAD⁺ branch point", fontsize=6.4, fontweight="bold", pad=2)

    def box(x, y, w, h, label, fill, border):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.4",
                                    fc=fill, ec=border, lw=0.7))
        ax.text(x + w / 2, y + h / 2, label, ha="center", va="center", fontsize=5.3)

    def arrow(x1, y1, x2, y2, color="#555555"):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                     color=color, lw=0.8, mutation_scale=6.0))

    ax.text(50, 96, "Tryptophan → … → 3-HAA", ha="center", va="center", fontsize=5.5)
    arrow(50, 93, 50, 85, HAAO_COL)
    ax.text(55, 89, "HAAO", va="center", fontsize=5.5, color=HAAO_COL, fontweight="bold")
    box(36, 76, 28, 9, "ACMS", "#FFF8E7", "#AA7421")

    arrow(40, 76, 22, 64)
    arrow(60, 76, 78, 64, ACMSD_COL)
    ax.text(22, 73, "Spontaneous", ha="center", va="center", fontsize=5.0)
    ax.text(79, 73, "ACMSD", ha="center", va="center", fontsize=5.5, color=ACMSD_COL, fontweight="bold")
    box(3, 55, 38, 9, "Quinolinate", "#E8F8F5", "#31776E")
    box(59, 55, 38, 9, "AMS", "#FDEDEC", ACMSD_COL)
    arrow(22, 55, 22, 43, "#31776E")
    ax.text(25, 49, "QPRT, via NaMN", va="center", fontsize=5.1, color="#31776E")
    arrow(78, 55, 78, 43, ACMSD_COL)
    box(3, 34, 38, 9, "NAD⁺", "#E8F8F5", "#31776E")
    box(59, 34, 38, 9, "Other catabolites", "#FDEDEC", ACMSD_COL)

    ax.plot([3, 97], [30, 30], color="#DDDDDD", lw=0.6)
    ax.text(50, 26, "Observed RNA weighting", ha="center", va="center", fontsize=5.5, fontweight="bold")
    ax.text(2, 18, "Mouse", va="center", fontsize=5.5, color=MOUSE, fontweight="bold")
    ax.text(34, 18, "ACMSD early", va="center", ha="center", color=ACMSD_COL, fontsize=5.2)
    arrow(46, 18, 61, 18)
    ax.text(79, 18, "HAAO late", va="center", ha="center", color=HAAO_COL, fontsize=5.2)
    ax.text(2, 7, "Human", va="center", fontsize=5.5, color=HUMAN, fontweight="bold")
    ax.text(78, 7, "HAAO + ACMSD late", va="center", ha="center", fontsize=5.2)
    arrow(46, 7, 58, 7)


def render(results: Path, out: Path, *, audit_layout: bool = False) -> None:
    t_grid, V, gg, detection = _compute_profiles(results)
    detection.to_csv(out / "detection.csv", index=False)

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Liberation Sans"],
        "font.size": 6,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.6,
    })

    W, H = 183, 86
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")

    # =========================================================================
    # PANEL e: Biochemical-spatial schematic
    # =========================================================================
    ax_e = mm(fig, 5, 9, 57, 75)
    _draw_schematic(ax_e)

    # =========================================================================
    # PANEL f: 2x2 Continuous COAST profiles (SLC6A19, HAAO, QPRT, ACMSD)
    # =========================================================================
    metrics = pd.read_csv(results / "paper_figures/fig5/theme_audit/axis_metrics.csv.gz",
                          usecols=["gene", "axis", "r_log"])
    withheld_r = metrics.loc[~metrics.axis.isin(["reference", "nonmito"])].groupby("gene").r_log.median()
    panel_genes = [
        ("Slc6a19", "SLC6A19 (Trp uptake)", (68, 46, 95, 70), False),
        ("Haao", "HAAO", (103, 46, 130, 70), False),
        ("Qprt", "QPRT", (68, 14, 95, 38), True),
        ("Acmsd", "ACMSD", (103, 14, 130, 38), True),
    ]
    profile_axes = []
    fig.text(99 / W, 79.5 / H, "Continuous profiles along COAST", ha="center", va="bottom",
             fontsize=6.4, fontweight="bold", color="#111111")

    for gene, title, coords, is_bottom in panel_genes:
        ax = mm(fig, *coords)
        profile_axes.append(ax)
        stat_txt = f"Withheld r = {withheld_r.loc[gene]:+.2f}" if gene != "Qprt" else "Pan-PT RNA"
        gi = gg.get_loc(gene)
        for s in range(4):
            prof = V[s, gi]
            norm = prof / max(prof.max(), 1e-6)
            col = MOUSE if s < 2 else HUMAN
            ls = "-" if s in (0, 2) else "--"
            ax.plot(t_grid, norm, color=col, ls=ls, lw=1.15, alpha=0.92)
        ax.set_xlim(0.10, 0.90)
        ax.set_ylim(-0.04, 1.12)
        ax.set_xticks([0.1, 0.5, 0.9])
        ax.set_xticklabels(["0.1", "0.5", "0.9"] if is_bottom else [])
        ax.set_yticks([0.0, 0.5, 1.0])
        ax.set_yticklabels(["0", "0.5", "1"] if coords[0] == 68 else [])
        ax.tick_params(labelsize=5.0, length=2.0)
        t_col = ACMSD_COL if gene == "Acmsd" else "#111111"
        ax.set_title(title, fontsize=5.4, fontweight="bold", color=t_col, pad=2.5)
        tx = 0.04 if gene == "Acmsd" else 0.97
        tha = "left" if gene == "Acmsd" else "right"
        ax.text(tx, 0.06 if gene != "Slc6a19" else 0.93, stat_txt,
                transform=ax.transAxes, ha=tha,
                va="bottom" if gene != "Slc6a19" else "top",
                fontsize=5.0, fontweight="bold" if gene == "Acmsd" else "normal",
                color=ACMSD_COL if gene == "Acmsd" else "#444444",
                bbox=dict(fc="white", ec="none", alpha=0.75, pad=0.4))
        if coords[0] == 68:
            ax.set_ylabel("Fraction of peak", fontsize=5.1, labelpad=1.5)
        if is_bottom:
            ax.set_xlabel("PT pseudospace", fontsize=5.1, labelpad=1.5)

    # Legend for Panel f
    fig.legend(
        handles=[
            Line2D([], [], color=MOUSE, ls="-", lw=1.2, label="Mouse 1"),
            Line2D([], [], color=MOUSE, ls="--", lw=1.2, label="Mouse 2"),
            Line2D([], [], color=HUMAN, ls="-", lw=1.2, label="Human 1"),
            Line2D([], [], color=HUMAN, ls="--", lw=1.2, label="Human 2"),
        ],
        loc="lower center",
        bbox_to_anchor=(99 / W, 0.005),
        ncol=4,
        frameon=False,
        fontsize=5.0,
        handlelength=1.4,
        columnspacing=0.9,
    )

    # =========================================================================
    # PANEL g (Top): Continuous RNA ratio normalized to the first five bins.
    # =========================================================================
    ax_g1 = mm(fig, 142, 46, 180, 70)
    i_ac, i_ha = gg.get_loc("Acmsd"), gg.get_loc("Haao")
    ratios = []
    for s in range(4):
        rat = (V[s, i_ac] + 1.0) / (V[s, i_ha] + 1.0)
        rel = rat / rat[:5].mean()
        ratios.append(rel)
        col = MOUSE if s < 2 else HUMAN
        ls = "-" if s in (0, 2) else "--"
        ax_g1.plot(t_grid, rel, color=col, ls=ls, lw=1.25)
    ax_g1.axhline(1.0, color="#999999", lw=0.6, ls=":")
    ax_g1.set_xlim(0.10, 0.90)
    ax_g1.set_ylim(-0.05, max(1.55, np.max(ratios) * 1.1))
    ax_g1.set_xticks([0.1, 0.5, 0.9])
    ax_g1.set_yticks([0.0, 0.5, 1.0, 1.5])
    ax_g1.tick_params(labelsize=5.0, length=2.0)
    ax_g1.set_ylabel("ACMSD/HAAO RNA ratio\n(relative to early mean)", fontsize=5.1, labelpad=1.5)
    ax_g1.set_title("Relative transcript abundance", fontsize=5.6, fontweight="bold", pad=3.5)
    source_rows = []
    for s, rel in enumerate(ratios):
        for j, t in enumerate(t_grid):
            row = {"sample": SA[s], "position": t, "relative_acmsd_haao_ratio": rel[j]}
            for gene, *_ in panel_genes:
                row[f"{gene}_cpm"] = V[s, gg.get_loc(gene), j]
            source_rows.append(row)
    pd.DataFrame(source_rows).to_csv(out / "profiles.csv", index=False)

    # Marginal and conditional detection calculated from the same thinning draws.
    ax_g2 = mm(fig, 142, 14, 180, 38)
    vals = detection.acmsd_given_haao_high.to_numpy() * 100
    baseline = detection.acmsd_marginal.to_numpy() * 100
    cols = [MOUSE, MOUSE, HUMAN, HUMAN]
    x_pos = np.array([0, 0.85, 2.0, 2.85])
    ax_g2.bar(x_pos, vals, width=0.68, color=cols, edgecolor="none", alpha=0.80)
    ax_g2.scatter(x_pos, baseline, s=12, facecolors="white", edgecolors="#222222", linewidths=0.7, zorder=4)
    ax_g2.set_xticks(x_pos)
    ax_g2.set_xticklabels(["M1", "M2", "H1", "H2"], fontsize=5.0)
    ax_g2.set_ylim(0, 105)
    ax_g2.set_yticks([0, 50, 100])
    ax_g2.tick_params(labelsize=5.0, length=2.0)
    ax_g2.set_ylabel("ACMSD detected (%)", fontsize=5.1, labelpad=1.5)
    ax_g2.set_title("Depth-matched detection", fontsize=5.6, fontweight="bold", pad=3)
    ax_g2.text(0.02, 0.97, "Bars: HAAO ≥2 counts\nDots: all PT", transform=ax_g2.transAxes,
               fontsize=5.0, va="top", color="#333333")

    # Panel letters
    for x_mm, y_mm, ch in [(1.5, 84.5, "e"), (60.0, 84.5, "f"), (133.5, 84.5, "g")]:
        fig.text(x_mm / W, y_mm / H, ch, fontsize=9, fontweight="bold", va="top")

    if audit_layout:
        from audit_panel_alignment import require_matplotlib_panel_alignment
        ids = {ax: f"f{i+1}" for i, ax in enumerate(profile_axes)}
        ids.update({ax_g1: "g1", ax_g2: "g2"})
        require_matplotlib_panel_alignment(
            fig, axes=list(ids), panel_ids=ids,
            row_groups=[["f1", "f2"], ["f3", "f4"]],
            column_groups=[["f1", "f3"], ["f2", "f4"], ["g1", "g2"]],
            json_out=out / "fig5_nad_row.alignment.json", strict=True,
        )

    fig.savefig(out / "fig5_nad_row.png", dpi=400, facecolor="white")
    fig.savefig(out / "fig5_nad_row.pdf", facecolor="white")
    fig.savefig(out / "fig5_nad_row.svg", facecolor="white")
    fig.savefig(out / "fig5_nad_row.tiff", dpi=600, facecolor="white")
    plt.close(fig)
    print(f"Saved {out / 'fig5_nad_row.png'}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-root", default=None)
    parser.add_argument("--draft-figures", type=Path, default=None, help="Assemble full Fig. 5 with Draft 2 a-d")
    parser.add_argument("--audit-layout", action="store_true", help="Run Nature figure alignment audit")
    args = parser.parse_args()
    results = _resolve_results_root(args.results_root)
    out = results / "paper_figures/fig5/nad_acmsd_story"
    out.mkdir(parents=True, exist_ok=True)
    render(results, out, audit_layout=args.audit_layout)
    if args.draft_figures is not None:
        assemble_figure(args.draft_figures, out, row_stem="fig5_nad_row", full_stem="fig5_nad_complete")
        print(f"Saved {out / 'fig5_nad_complete.png'}")


if __name__ == "__main__":
    main()
