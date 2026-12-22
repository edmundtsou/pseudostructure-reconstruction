#!/usr/bin/env python3
"""Figure 5e-g: relative axial RNA deployment of HAAO and ACMSD.

Own COAST data (D-017), with prior-art audit in L-038. Panel e depicts the
biochemical branch; f shows pathway context and g shows HAAO and ACMSD
expression along the PT. All curves use the same fraction-of-peak scale.
The expanded candidate also displays ALDH8A1 and ASPDH.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch
from scipy.interpolate import CubicSpline

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "analysis/paper"))
sys.path.insert(0, str(REPO / "analysis/paper/spatial_compare"))

from common import PT, load_run, rate_profile
from fig5_transport_metabolism_row import _resolve_results_root, assemble_figure

MOUSE, HUMAN = "#235B85", "#C0302B"
HAAO_COL, ACMSD_COL = "#1B7F79", "#C0302B"
ACMSD_MAP = LinearSegmentedColormap.from_list("acmsd_rna", ["#F9F2EF", ACMSD_COL])
SA = ["Ctrl1A2", "Ctrl1A4", "HUK1_COR1", "HUK1_MED1"]


def mm(fig, x0, y0, x1, y1):
    width, height = fig.get_size_inches() * 25.4
    return fig.add_axes([x0 / width, y0 / height, (x1 - x0) / width, (y1 - y0) / height])


def _compute_profiles(results: Path) -> tuple[np.ndarray, np.ndarray, pd.Index]:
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

    return t_grid, V, gg


def _draw_schematic(ax: plt.Axes, *, expanded: bool = False) -> None:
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
    ax.text(19, 75, "Spontaneous", ha="center", va="center", fontsize=5.0)
    ax.text(79, 73, "ACMSD", ha="center", va="center", fontsize=5.5, color=ACMSD_COL, fontweight="bold")
    box(3, 55, 38, 9, "Quinolinate", "#E8F8F5", "#31776E")
    box(59, 55, 38, 9, "AMS", "#FDEDEC", ACMSD_COL)
    arrow(22, 55, 22, 43, "#31776E")
    ax.text(25, 49, "QPRT, via NaMN", va="center", fontsize=5.1, color="#31776E")
    arrow(78, 55, 78, 43, ACMSD_COL)
    box(3, 34, 38, 9, "NAD⁺", "#E8F8F5", "#31776E")
    if expanded:
        ax.text(81, 49, "ALDH8A1", va="center", fontsize=5.1, color=ACMSD_COL)
        box(59, 34, 38, 9, "2-AM", "#FDEDEC", ACMSD_COL)
        arrow(78, 34, 78, 22, ACMSD_COL)
        ax.text(81, 28, "ASPDH*", va="center", fontsize=5.3, color=ACMSD_COL, fontweight="bold")
        box(59, 13, 38, 9, "Reduced product", "#FDEDEC", ACMSD_COL)
        ax.text(3, 5, "*Human enzyme assignment in a 2026 preprint", fontsize=5.0, va="center")
        return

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


def _draw_nephron_maps(ax: plt.Axes, grid: np.ndarray, profiles: np.ndarray) -> None:
    """Map mean section-normalized ACMSD RNA onto a schematic PT path."""
    ax.set(xlim=(0, 120), ylim=(0, 60), aspect="equal")
    ax.axis("off")
    ax.set_title("ACMSD along the proximal tubule", fontsize=6.4, fontweight="bold", pad=2)

    # The same schematic geometry is used for both species. Pseudospace is
    # interpolated along the drawn PT arc, independently of physical length.
    pt = np.array([(20, 47), (15, 50), (9, 47), (9, 41), (16, 39),
                   (18, 34), (13, 31), (8, 32), (7, 27), (13, 24),
                   (17, 20), (15, 15), (15, 10)])
    loop = np.array([(15, 10), (15, 5), (19, 3), (24, 6), (25, 18),
                     (27, 36), (32, 45), (36, 49), (39, 45), (41, 49), (46, 47)])

    def curve(points, n):
        u = np.r_[0, np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]
        dense = CubicSpline(u, points)(np.linspace(0, u[-1], 600))
        length = np.r_[0, np.cumsum(np.linalg.norm(np.diff(dense, axis=0), axis=1))]
        q = np.linspace(0, length[-1], n)
        return np.column_stack([np.interp(q, length, c) for c in dense.T])

    normalized = profiles / np.maximum(profiles.max(axis=1, keepdims=True), 1e-6)
    center = curve(pt, 150)
    rest = curve(loop, 150)
    for idx, (name, color) in enumerate((("Mouse", MOUSE), ("Human", HUMAN))):
        dx = 4 + 60 * idx
        ax.text(dx + 25, 57, name, ha="center", va="center", fontsize=5.5,
                color=color, fontweight="bold")
        ax.plot(rest[:, 0] + dx, rest[:, 1] + 2, color="#B7B7B7", lw=2.1,
                solid_capstyle="round", zorder=1)
        ax.plot([46 + dx] * 2, [4, 54], color="#B7B7B7", lw=3.1,
                solid_capstyle="round", zorder=1)
        ax.add_patch(Circle((24 + dx, 49), 4.8, facecolor="#F0EBE8",
                            edgecolor="#99918E", lw=0.6, zorder=3))
        for angle in np.linspace(0, 2 * np.pi, 5, endpoint=False):
            xy = (24 + dx + 2 * np.cos(angle), 49 + 2 * np.sin(angle))
            ax.add_patch(Circle(xy, 1.6, facecolor="#D1B5AE", edgecolor="#99918E",
                                lw=0.35, zorder=4))
        path = center + [dx, 2]
        ax.plot(*path.T, color="#9B8C87", lw=4.0, solid_capstyle="round", zorder=2)
        segments = np.stack((path[:-1], path[1:]), axis=1)
        p = normalized[2 * idx:2 * idx + 2].mean(axis=0)
        values = np.interp(np.linspace(0.1, 0.9, len(segments)), grid, p)
        lines = LineCollection(segments, cmap=ACMSD_MAP, norm=plt.Normalize(0, 1),
                               linewidths=3.0, capstyle="round", zorder=2.5)
        lines.set_array(values)
        ax.add_collection(lines)


def render(results: Path, out: Path, *, audit_layout: bool = False, expanded: bool = False,
           nephron: bool = False) -> None:
    t_grid, V, gg = _compute_profiles(results)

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
    ax_e = mm(fig, 5, 1.5 if nephron else 9, 54 if expanded else 57, 48.5 if nephron else 75)
    _draw_schematic(ax_e, expanded=expanded)
    if nephron:
        ax_map = mm(fig, 4, 57, 55, 81)
        _draw_nephron_maps(ax_map, t_grid, V[:, gg.get_loc("Acmsd")])
        scale = mm(fig, 32, 54.2, 46, 55.8)
        scale.imshow(np.linspace(0, 1, 128)[None], cmap=ACMSD_MAP, aspect="auto",
                     extent=(0, 1, 0, 1), vmin=0, vmax=1)
        scale.set_axis_off()
        fig.text(28.5 / W, 55 / H, "Fraction of peak", ha="right", va="center", fontsize=5.0)
        for x, label in ((30.8, "0"), (47.2, "1")):
            fig.text(x / W, 55 / H, label, ha="center", va="center", fontsize=5.0)

    # =========================================================================
    # PANELS f and g: Standard normalized gene-expression profiles
    # =========================================================================
    metrics = pd.read_csv(results / "paper_figures/fig5/theme_audit/axis_metrics.csv.gz",
                          usecols=["gene", "axis", "r_log"])
    withheld_r = metrics.loc[~metrics.axis.isin(["reference", "nonmito"])].groupby("gene").r_log.median()
    if expanded:
        panel_genes = [
            ("Slc6a19", "SLC6A19 (Trp uptake)", (64, 49, 96, 70), False),
            ("Qprt", "QPRT", (105, 49, 137, 70), False),
            ("Aldh8a1", "ALDH8A1", (146, 49, 178, 70), False),
            ("Haao", "HAAO", (64, 14, 96, 35), True),
            ("Acmsd", "ACMSD", (105, 14, 137, 35), True),
            ("Aspdh", "ASPDH", (146, 14, 178, 35), True),
        ]
        letters = [(1.5, 84.5, "e"), (56.5, 84.5, "f"), (56.5, 44.5, "g")]
        headings = [(121, 79.5, "Pathway context"), (121, 44.0, "Branch-point and downstream profiles")]
    else:
        panel_genes = [
            ("Slc6a19", "SLC6A19 (Trp uptake)", (68, 46, 114, 70), False),
            ("Qprt", "QPRT", (68, 14, 114, 38), True),
            ("Haao", "HAAO", (132, 46, 178, 70), False),
            ("Acmsd", "ACMSD", (132, 14, 178, 38), True),
        ]
        letters = [(1.5, 84.5, "e"), (60.0, 84.5, "f"), (119.0, 84.5, "g")]
        headings = [(91, 79.5, "Pathway context"), (155, 79.5, "HAAO and ACMSD profiles")]
    profile_axes = []
    for x_mm, y_mm, title in headings:
        fig.text(x_mm / W, y_mm / H, title, ha="center", va="bottom", fontsize=6.4, fontweight="bold")

    for gene, title, coords, is_bottom in panel_genes:
        ax = mm(fig, *coords)
        profile_axes.append(ax)
        stat_txt = f"Withheld r = {withheld_r.loc[gene]:+.2f}" if gene not in {"Qprt", "Aldh8a1"} else "Broad PT RNA"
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
        ax.set_yticklabels(["0", "0.5", "1"] if not expanded or coords[0] == 64 else [])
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
        if not expanded or coords[0] == 64:
            ax.set_ylabel("Fraction of peak", fontsize=5.3, labelpad=1.5)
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
        bbox_to_anchor=(123 / W, 0.005),
        ncol=4,
        frameon=False,
        fontsize=5.0,
        handlelength=1.4,
        columnspacing=0.9,
    )

    source_rows = []
    for s, sample in enumerate(SA):
        for j, t in enumerate(t_grid):
            row = {"sample": sample, "position": t}
            for gene, *_ in panel_genes:
                profile = V[s, gg.get_loc(gene)]
                row[f"{gene}_cpm"] = profile[j]
                row[f"{gene}_fraction_peak"] = profile[j] / max(profile.max(), 1e-6)
            source_rows.append(row)
    pd.DataFrame(source_rows).to_csv(out / "profiles.csv", index=False)

    # Panel letters
    for x_mm, y_mm, ch in letters:
        fig.text(x_mm / W, y_mm / H, ch, fontsize=9, fontweight="bold", va="top")

    if audit_layout:
        from audit_panel_alignment import require_matplotlib_panel_alignment
        rows = [["f1", "f2", "f3"], ["g1", "g2", "g3"]] if expanded else [["f1", "g1"], ["f2", "g2"]]
        columns = [list(pair) for pair in zip(*rows)]
        ids = dict(zip(profile_axes, ["f1", "f2", "f3", "g1", "g2", "g3"] if expanded else ["f1", "f2", "g1", "g2"]))
        require_matplotlib_panel_alignment(
            fig, axes=list(ids), panel_ids=ids,
            row_groups=rows, column_groups=columns,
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
    parser.add_argument("--expanded", action="store_true", help="Include the downstream catabolic branch candidate")
    parser.add_argument("--nephron", action="store_true", help="Add paired ACMSD nephron maps to the expanded candidate")
    args = parser.parse_args()
    if args.nephron and not args.expanded:
        parser.error("--nephron requires --expanded")
    results = _resolve_results_root(args.results_root)
    variant = "nad_acmsd_nephron" if args.nephron else "nad_acmsd_expansion" if args.expanded else "nad_acmsd_story"
    out = results / "paper_figures/fig5" / variant
    out.mkdir(parents=True, exist_ok=True)
    render(results, out, audit_layout=args.audit_layout, expanded=args.expanded, nephron=args.nephron)
    if args.draft_figures is not None:
        assemble_figure(args.draft_figures, out, row_stem="fig5_nad_row", full_stem="fig5_nad_complete")
        print(f"Saved {out / 'fig5_nad_complete.png'}")


if __name__ == "__main__":
    main()
