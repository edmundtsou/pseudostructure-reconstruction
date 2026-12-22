#!/usr/bin/env python3
"""Figure 5e-g: Spatial re-compartmentalization of de novo NAD+ biosynthesis (ACMSD vs HAAO).

100% own COAST data, zero external atlases (D-017). Audited in F-155:
- e: Pathway & PT spatial schematic (Trp -> HAAO -> ACMS -> [ACMSD brake vs QPRT -> NAD+]),
     contrasting mouse (brake separated in S1/S2 -> brake-free S3) vs human (brake co-localized with HAAO).
- f: Continuous COAST 20-bin profiles (all 4 sections) for SLC6A19, HAAO, QPRT, and ACMSD.
- g: Top: Continuous ACMSD / HAAO ratio along COAST (normalized to S1, showing 18-38x drop in mouse vs
     flat lockstep tracking 0.76-0.91x in human).
     Bottom: Axis-free depth-matched co-expression P(ACMSD > 0 | HAAO >= 2) (19-21% mouse vs 77-79% human).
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
from fig5_glucose_story import mm
from fig5_transport_metabolism_row import _resolve_results_root, assemble_figure

MOUSE, HUMAN = "#235B85", "#C0302B"
HAAO_COL, ACMSD_COL, QPRT_COL, TRP_COL = "#1B7F79", "#C0302B", "#6C757D", "#235B85"
SA = ["Ctrl1A2", "Ctrl1A4", "HUK1_COR1", "HUK1_MED1"]


def _compute_profiles(results: Path) -> tuple[np.ndarray, np.ndarray, pd.Index, dict[str, float]]:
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

    # Axis-free depth-matched co-expression P(ACMSD > 0 | HAAO >= 2) at D=3000 counts/tubule
    rng = np.random.default_rng(42)
    D = 3000
    i_ac, i_ha = gg.get_loc("Acmsd"), gg.get_loc("Haao")
    coexp = {}
    for s in range(4):
        m3 = np.flatnonzero((sid == s) & isp & (lib >= D))
        f = D / lib[m3]
        ac_raw = np.asarray(x[m3, i_ac].todense()).ravel().astype(int)
        ha_raw = np.asarray(x[m3, i_ha].todense()).ravel().astype(int)
        vals = []
        for _ in range(40):
            ac_t = rng.binomial(ac_raw, f)
            ha_t = rng.binomial(ha_raw, f)
            if (ha_t >= 2).any():
                vals.append((ac_t[ha_t >= 2] > 0).mean())
        coexp[SA[s]] = float(np.mean(vals))

    return t_grid, V, gg, coexp


def _draw_schematic(ax: plt.Axes) -> None:
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")
    ax.set_title(r"De novo $\mathrm{NAD^+}$ fork re-compartmentalizes", fontsize=6.4, fontweight="bold", pad=6)

    # Top half: Biochemical fork schematic
    def box(x, y, w, h, text, fc, ec, tc="#111111", fs=5.2, bold=True):
        p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.6,rounding_size=2.0",
                           fc=fc, ec=ec, lw=0.75)
        ax.add_patch(p)
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
                fontsize=fs, fontweight="bold" if bold else "normal", color=tc)

    def arr(x1, y1, x2, y2, col="#444444", lw=0.8):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>,head_length=3,head_width=2",
                                     color=col, lw=lw, mutation_scale=1.0))

    # Row 1: Trp -> Kyn/3-HAA -> ACMS
    box(1, 74, 15, 13, "Trp", "#EAF2F8", TRP_COL, TRP_COL, fs=5.3)
    arr(17, 80.5, 29, 80.5, TRP_COL)
    ax.text(23, 88.5, "SLC6A19\nSLC7A8", ha="center", va="bottom", fontsize=4.3, color=TRP_COL, fontweight="bold")

    box(30, 74, 16, 13, "3-HAA", "#F4F6F7", "#888888", "#333333", fs=5.0)
    arr(47, 80.5, 59, 80.5, HAAO_COL)
    ax.text(53, 88.5, "HAAO\n(S3 both)", ha="center", va="bottom", fontsize=4.3, color=HAAO_COL, fontweight="bold")

    box(60, 74, 16, 13, "ACMS", "#FFF8E7", "#C68B00", "#7D5600", fs=5.3)

    # Fork right: upper = QPRT -> NAD+, lower = ACMSD -> Picolinate
    arr(77, 83.5, 85, 89.5, "#1E8449", lw=0.9)
    box(85.5, 85.5, 13.5, 10.5, r"$\mathrm{NAD^+}$", "#E8F8F5", "#1E8449", "#145A32", fs=5.2)
    ax.text(80.5, 92.5, "QPRT", ha="center", va="bottom", fontsize=4.3, color="#1E8449", fontweight="bold")

    arr(77, 77.5, 85, 69.5, ACMSD_COL, lw=0.9)
    box(85.5, 62.5, 13.5, 10.5, "Brake\n(divert)", "#FDEDEC", ACMSD_COL, ACMSD_COL, fs=4.5)
    ax.text(78.5, 66.5, "ACMSD", ha="right", va="top", fontsize=4.6, color=ACMSD_COL, fontweight="bold")

    # Divider line
    ax.plot([2, 98], [55.5, 55.5], color="#E0E0E0", lw=0.6)

    # Bottom half: Mouse vs Human spatial layout along PT (S1 -> S2 -> S3)
    ax.text(2, 49.5, "Mouse PT: brake separated from HAAO", fontsize=5.1, fontweight="bold", color=MOUSE, va="center")
    # Mouse tubule bar
    ax.add_patch(FancyBboxPatch((2, 34), 96, 11, boxstyle="round,pad=0.3,rounding_size=2.0",
                                fc="#F7F9FB", ec="#B0BEC5", lw=0.6))
    # Mouse zones: ACMSD in S1-S2, HAAO in S3 (brake-free)
    ax.add_patch(FancyBboxPatch((3, 35.2), 54, 8.6, boxstyle="round,pad=0.2,rounding_size=1.5",
                                fc="#F5B7B1", ec=ACMSD_COL, lw=0.6, alpha=0.85))
    ax.text(30, 39.5, "ACMSD high (S1–S2)", ha="center", va="center", fontsize=4.6, color="#78281F", fontweight="bold")
    ax.add_patch(FancyBboxPatch((62, 35.2), 35, 8.6, boxstyle="round,pad=0.2,rounding_size=1.5",
                                fc="#A3E4D7", ec=HAAO_COL, lw=0.6, alpha=0.90))
    ax.text(79.5, 39.5, "HAAO peak\n(brake OFF)", ha="center", va="center", fontsize=4.5, color="#0E6251", fontweight="bold")

    # Human tubule bar
    ax.text(2, 26.0, "Human PT: brake flips onto HAAO", fontsize=5.1, fontweight="bold", color=HUMAN, va="center")
    ax.add_patch(FancyBboxPatch((2, 10.5), 96, 11, boxstyle="round,pad=0.3,rounding_size=2.0",
                                fc="#F7F9FB", ec="#B0BEC5", lw=0.6))
    ax.add_patch(FancyBboxPatch((3, 11.7), 46, 8.6, boxstyle="round,pad=0.2,rounding_size=1.5",
                                fc="#EBF5FB", ec=TRP_COL, lw=0.5, alpha=0.75))
    ax.text(26, 16.0, "SLC6A19 early", ha="center", va="center", fontsize=4.5, color=TRP_COL, fontweight="bold")
    ax.add_patch(FancyBboxPatch((52, 11.7), 45, 8.6, boxstyle="round,pad=0.2,rounding_size=1.5",
                                fc="#FADBD8", ec=ACMSD_COL, lw=0.8, hatch="///", alpha=0.90))
    ax.text(74.5, 16.0, "HAAO + ACMSD\nco-localized", ha="center", va="center", fontsize=4.5,
            color="#641E16", fontweight="bold", bbox=dict(fc="white", ec="none", alpha=0.8, pad=0.6))

    # Axis labels S1 -> S2 -> S3
    arr(18, 3.8, 43, 3.8, "#888888", lw=0.6)
    arr(57, 3.8, 82, 3.8, "#888888", lw=0.6)
    ax.text(12, 3.0, "S1", ha="center", fontsize=5.0, color="#555555", fontweight="bold")
    ax.text(50, 3.0, "S2", ha="center", fontsize=5.0, color="#555555", fontweight="bold")
    ax.text(88, 3.0, "S3", ha="center", fontsize=5.0, color="#555555", fontweight="bold")


def render(results: Path, out: Path) -> None:
    t_grid, V, gg, coexp = _compute_profiles(results)

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 6,
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.6,
    })

    W, H = 183, 82
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")

    # =========================================================================
    # PANEL e: Biochemical-spatial schematic
    # =========================================================================
    ax_e = mm(fig, 5, 9, 57, 72)
    _draw_schematic(ax_e)

    # =========================================================================
    # PANEL f: 2x2 Continuous COAST profiles (SLC6A19, HAAO, QPRT, ACMSD)
    # =========================================================================
    panel_genes = [
        ("Slc6a19", "SLC6A19 (Trp uptake)", r"$r_{\mathrm{wh}} = +0.88$", (68, 44, 95, 68), False),
        ("Haao", "HAAO (ACMS synth.)", r"$r_{\mathrm{wh}} = +0.60$", (103, 44, 130, 68), False),
        ("Qprt", r"QPRT ($\mathrm{NAD^+}$ branch)", "Pan-PT both", (68, 13, 95, 37), True),
        ("Acmsd", r"ACMSD ($\mathrm{NAD^+}$ brake)", r"$r_{\mathrm{wh}} = -0.75$", (103, 13, 130, 37), True),
    ]
    fig.text(99 / W, 75.5 / H, "Continuous profiles along COAST", ha="center", va="bottom",
             fontsize=6.4, fontweight="bold", color="#111111")

    for gene, title, stat_txt, coords, is_bottom in panel_genes:
        ax = mm(fig, *coords)
        gi = gg.get_loc(gene)
        for s in range(4):
            prof = V[s, gi]
            norm = prof / max(prof.max(), 1e-6)
            col = MOUSE if s < 2 else HUMAN
            ls = "-" if s in (0, 2) else "--"
            ax.plot(t_grid, norm, color=col, ls=ls, lw=1.15, alpha=0.92)
        for b in (0.35, 0.68):
            ax.axvline(b, color="#CCCCCC", lw=0.5, ls=":", zorder=0)
        ax.set_xlim(0.10, 0.90)
        ax.set_ylim(-0.04, 1.12)
        ax.set_xticks([0.15, 0.50, 0.85])
        ax.set_xticklabels(["S1", "S2", "S3"] if is_bottom else [])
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
                fontsize=4.8, fontweight="bold" if gene == "Acmsd" else "normal",
                color=ACMSD_COL if gene == "Acmsd" else "#444444",
                bbox=dict(fc="white", ec="none", alpha=0.75, pad=0.4))
        if coords[0] == 68:
            ax.set_ylabel("Fraction of peak", fontsize=5.1, labelpad=1.5)
        if is_bottom:
            ax.set_xlabel("PT pseudostructure", fontsize=5.1, labelpad=1.5)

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
    # PANEL g (Top): Continuous ACMSD / HAAO ratio along COAST (normalized to S1)
    # =========================================================================
    ax_g1 = mm(fig, 142, 44, 180, 68)
    i_ac, i_ha = gg.get_loc("Acmsd"), gg.get_loc("Haao")
    for s in range(4):
        rat = (V[s, i_ac] + 1.0) / (V[s, i_ha] + 1.0)
        rel = rat / rat[:5].mean()
        col = MOUSE if s < 2 else HUMAN
        ls = "-" if s in (0, 2) else "--"
        ax_g1.plot(t_grid, rel, color=col, ls=ls, lw=1.25)
    ax_g1.axhline(1.0, color="#999999", lw=0.6, ls=":")
    for b in (0.35, 0.68):
        ax_g1.axvline(b, color="#CCCCCC", lw=0.5, ls=":", zorder=0)
    ax_g1.set_xlim(0.10, 0.90)
    ax_g1.set_ylim(-0.05, 1.55)
    ax_g1.set_xticks([0.15, 0.50, 0.85])
    ax_g1.set_xticklabels(["S1", "S2", "S3"])
    ax_g1.set_yticks([0.0, 0.5, 1.0, 1.5])
    ax_g1.tick_params(labelsize=5.0, length=2.0)
    ax_g1.set_ylabel("ACMSD / HAAO\n(rel. to S1)", fontsize=5.1, labelpad=1.5)
    ax_g1.set_title("Brake-to-enzyme ratio\nvanishes only in mouse S3", fontsize=5.6, fontweight="bold", pad=3.5)
    ax_g1.text(0.89, 0.25, "18–38× drop\nin mouse S3", ha="right", va="bottom",
               fontsize=4.7, color=MOUSE, fontweight="bold",
               bbox=dict(fc="white", ec="none", alpha=0.8, pad=0.4))
    ax_g1.text(0.88, 1.18, "Human: 0.76–0.91×", ha="right", va="bottom",
               fontsize=4.7, color=HUMAN, fontweight="bold")

    # =========================================================================
    # PANEL g (Bottom): Axis-free depth-matched co-expression in HAAO-high tubules
    # =========================================================================
    ax_g2 = mm(fig, 142, 13, 180, 33)
    vals = [coexp[s] * 100 for s in SA]
    cols = [MOUSE, MOUSE, HUMAN, HUMAN]
    x_pos = np.array([0, 0.85, 2.0, 2.85])
    bars = ax_g2.bar(x_pos, vals, width=0.68, color=cols, edgecolor="none", alpha=0.92)
    for xp, v in zip(x_pos, vals):
        ax_g2.text(xp, v + 3.0, f"{v:.0f}%", ha="center", va="bottom", fontsize=5.0, fontweight="bold", color="#222222")
    ax_g2.set_xticks(x_pos)
    ax_g2.set_xticklabels(["M1", "M2", "H1", "H2"], fontsize=5.0)
    ax_g2.set_ylim(0, 102)
    ax_g2.set_yticks([0, 50, 100])
    ax_g2.tick_params(labelsize=5.0, length=2.0)
    ax_g2.set_ylabel("% HAAO-high\ntubules w/ ACMSD", fontsize=4.9, labelpad=1.5)
    ax_g2.set_title("Axis-free tubule co-expression\n(3,000 counts/tubule)", fontsize=5.3, fontweight="bold", pad=3.0)
    ax_g2.text(0.03, 0.88, "PT cells: Acmsd r = −0.82", transform=ax_g2.transAxes,
               fontsize=4.5, color="#444444", va="top")

    # Panel letters
    for x_mm, y_mm, ch in [(1.5, 80.5, "e"), (60.0, 80.5, "f"), (133.5, 80.5, "g")]:
        fig.text(x_mm / W, y_mm / H, ch, fontsize=9, fontweight="bold", va="top")

    for ext in ["png", "pdf"]:
        fig.savefig(out / f"fig5_nad_row.{ext}", dpi=400, facecolor="white")
    plt.close(fig)
    print(f"Saved {out / 'fig5_nad_row.png'}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-root", default=None)
    parser.add_argument("--draft-figures", type=Path, default=None, help="Assemble full Fig. 5 with Draft 2 a-d")
    args = parser.parse_args()
    results = _resolve_results_root(args.results_root)
    out = results / "paper_figures/fig5/nad_acmsd_story"
    out.mkdir(parents=True, exist_ok=True)
    render(results, out)
    if args.draft_figures is not None:
        assemble_figure(args.draft_figures, out, row_stem="fig5_nad_row", full_stem="fig5_nad_complete")
        print(f"Saved {out / 'fig5_nad_complete.png'}")


if __name__ == "__main__":
    main()
