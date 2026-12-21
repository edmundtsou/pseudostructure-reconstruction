#!/usr/bin/env python3
"""Render Extended Data / review figure for F-136:
Mouse PT co-locates glucose uptake (SGLT2/GLUT2) with gluconeogenic entry
(PCX -> SLC25A10 -> PCK1) and polyol/alternative-sugar enzymes (SORD/DCXR/MIOX);
human cortical PT keeps the transporter block together early while detaching
gluconeogenic entry and alternative-sugar catabolism to the late PT.

Includes:
- Panel a: Genome-wide human correlation with SLC5A2 among 171 PT-enriched genes
  co-localized with SLC5A2 in mouse (r_mouse > 0.5, min PT enrichment > 0.5).
- Panel b: Continuous 20-bin COAST PT profiles for glucose transport vs.
  gluconeogenic entry and polyol catabolism.
- Panel c: Independent external donor-level S3 - S1 log2 contrasts across
  Chen (3 mice), Census (6 mice), and Lake (10 human cortical donors).
  (External data panel -> Extended Data per D-010.)
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D


REPO_ROOT = Path(__file__).resolve().parents[2]


def _resolve_results_root(cli_root: str | None) -> Path:
    if cli_root:
        return Path(cli_root).expanduser().resolve()
    env_root = os.environ.get("PSEUDOSPACE_RESULTS_ROOT")
    if env_root:
        return Path(env_root).expanduser().resolve()
    return (REPO_ROOT / "results").resolve()


def _corr_1d(a: np.ndarray, b: np.ndarray) -> float:
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 5:
        return np.nan
    am = a[m] - a[m].mean()
    bm = b[m] - b[m].mean()
    den = np.sqrt((am**2).sum() * (bm**2).sum())
    return float((am * bm).sum() / den) if den > 0 else np.nan


def build_figure(results_root: Path, out_dir: Path) -> None:
    prof_path = results_root / "paper_figures" / "spatial_compare_exploration" / "stcompare" / "hvm_whole_profiles.npz"
    theme_dir = results_root / "paper_figures" / "fig5" / "theme_audit"
    out_dir.mkdir(parents=True, exist_ok=True)

    d = np.load(prof_path, allow_pickle=True)
    genes = np.array([str(g) for g in d["genes"]])
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    grid = d["grid"].astype(float)
    # profiles are CPM (4 x n_genes x 20)
    logp = np.log2(d["profiles"].astype(float) + 2.0)
    m_mean = 0.5 * (logp[0] + logp[1])
    h_mean = 0.5 * (logp[2] + logp[3])

    ax_metrics = pd.read_csv(theme_dir / "axis_metrics.csv.gz")
    ref = ax_metrics[ax_metrics["axis"] == "reference"].drop_duplicates("gene").set_index("gene")
    mem = pd.read_csv(theme_dir / "membership.csv")
    slc_set = set(mem.loc[mem["group"] == "Reactome SLC transport", "gene"])
    met_set = set(mem.loc[mem["group"] == "Reactome metabolism", "gene"])

    # Compute correlation with Slc5a2 for all genes in ref
    s5_idx = gene_to_idx["Slc5a2"]
    s5_m = m_mean[s5_idx]
    s5_h = h_mean[s5_idx]

    rows = []
    for g, r in ref.iterrows():
        if g == "Slc5a2" or g not in gene_to_idx:
            continue
        if min(float(r["pt_enrich_m"]), float(r["pt_enrich_h"])) <= 0.5:
            continue
        idx = gene_to_idx[g]
        rm = _corr_1d(m_mean[idx], s5_m)
        rh = _corr_1d(h_mean[idx], s5_h)
        if np.isfinite(rm) and rm > 0.5 and np.isfinite(rh):
            cls = "SLC" if g in slc_set else ("Metabolism" if g in met_set else "Other")
            rows.append(dict(gene=g, cls=cls, r_m=rm, r_h=rh))
    s5_df = pd.DataFrame(rows)

    # Load external profiles (Chen 3M, Census 6M, Lake 10H)
    ep = np.load(theme_dir / "external_profiles.npz", allow_pickle=True)
    ep_idx = {str(g): i for i, g in enumerate(ep["genes"])}

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "axes.linewidth": 0.75,
            "xtick.major.width": 0.75,
            "ytick.major.width": 0.75,
        }
    )

    c_mouse = "#2166AC"
    c_human = "#C62828"
    c_slc = "#333333"
    c_met = "#9E9E9E"
    c_oth = "#C8C8C8"

    fig = plt.figure(figsize=(15.4, 5.6), dpi=250, facecolor="white")
    outer = fig.add_gridspec(
        1,
        3,
        width_ratios=[0.95, 1.58, 1.05],
        left=0.055,
        right=0.985,
        top=0.83,
        bottom=0.14,
        wspace=0.28,
    )

    # =========================================================================
    # PANEL a: Co-localization with SLC5A2 (SGLT2) in human (n=171 mouse-early PT genes)
    # =========================================================================
    ax_a = fig.add_subplot(outer[0, 0])
    order = ["SLC", "Metabolism", "Other"]
    labels_a = [
        f"SLC\ntransport\n(n={int((s5_df['cls']=='SLC').sum())})",
        f"Metabolism\n(n={int((s5_df['cls']=='Metabolism').sum())})",
        f"Other\nPT genes\n(n={int((s5_df['cls']=='Other').sum())})",
    ]
    colors_a = [c_slc, c_met, c_oth]

    rng = np.random.default_rng(7)
    ax_a.axhline(0, color="#888888", lw=0.8, ls="--", zorder=1)
    for i, (cls, col) in enumerate(zip(order, colors_a)):
        vals = s5_df.loc[s5_df["cls"] == cls, "r_h"].to_numpy()
        med = float(np.median(vals))
        q25, q75 = float(np.quantile(vals, 0.25)), float(np.quantile(vals, 0.75))
        jitter = rng.uniform(-0.18, 0.18, size=len(vals))
        ax_a.scatter(i + jitter, vals, color=col, s=16, alpha=0.55, edgecolor="none", zorder=2)
        ax_a.plot([i, i], [q25, q75], color="#111111", lw=1.8, zorder=3)
        ax_a.scatter(i, med, color=col, edgecolor="#111111", lw=1.1, s=55, zorder=4)
        ax_a.text(i, 1.06, f"{med:+.2f}", ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#111111")

    # Highlight key example genes with clean annotations
    callouts = [
        ("Slc2a2", "SLC2A2", 0, (0.23, 0.77), "#2166AC"),
        ("Pck1", "PCK1", 1, (0.24, -0.89), c_human),
        ("Dcxr", "DCXR", 1, (-0.23, -0.96), c_human),
        ("Acmsd", "ACMSD", 1, (0.24, -0.76), c_human),
        ("Slc25a10", "SLC25A10", 1, (0.24, -0.60), c_human),
        ("Sord", "SORD", 1, (0.24, -0.45), c_human),
        ("Pcx", "PCX", 2, (0.22, -0.90), c_human),
    ]
    for g, sym, x_col, (dx, y_txt), col in callouts:
        row = s5_df[s5_df["gene"] == g]
        if len(row) == 0:
            continue
        yv = float(row["r_h"].iloc[0])
        ax_a.scatter(x_col, yv, color=col, s=34, edgecolor="white", lw=0.6, zorder=5)
        ha = "left" if dx > 0 else "right"
        ax_a.annotate(
            sym,
            xy=(x_col, yv),
            xytext=(x_col + dx, y_txt),
            fontsize=6.8,
            fontstyle="italic",
            fontweight="bold",
            color=col,
            ha=ha,
            va="center",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.6, alpha=0.7),
        )

    ax_a.set_xticks(range(3))
    ax_a.set_xticklabels(labels_a, fontsize=7.8)
    ax_a.set_xlim(-0.55, 2.72)
    ax_a.set_ylim(-1.08, 1.18)
    ax_a.set_yticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    ax_a.set_ylabel("Human profile r with SLC5A2 (SGLT2)", fontsize=8.5)
    ax_a.set_title("Genes co-localized with SGLT2 in mouse\n(median r in human)", fontsize=8.8, fontweight="bold", pad=8)
    ax_a.spines[["top", "right"]].set_visible(False)
    ax_a.tick_params(labelsize=7.8, length=2.5)
    ax_a.grid(axis="y", color="#EEEEEE", lw=0.6, zorder=0)

    # =========================================================================
    # PANEL b: Continuous COAST profiles (2x3 grid: Transport vs Gluconeogenesis/Polyol)
    # =========================================================================
    gs_b = outer[0, 1].subgridspec(2, 3, wspace=0.30, hspace=0.58)
    panels_b = [
        ("Slc5a2", "SLC5A2 (SGLT2)", "Apical glucose uptake", True),
        ("Slc2a2", "SLC2A2 (GLUT2)", "Basolateral exit (+0.93 → +0.77)", True),
        ("Pcx", "PCX", "Pyruvate → OAA (+0.80 → −0.90)", False),
        ("Slc25a10", "SLC25A10", "Malate export (+0.79 → −0.67)", False),
        ("Pck1", "PCK1 (PEPCK)", "OAA → PEP (+0.57 → −0.89)", False),
        ("Sord", "SORD", "Polyol → fructose (+0.89 → −0.51)", False),
    ]

    for idx_p, (g, sym, subtitle, is_trans) in enumerate(panels_b):
        r_i, c_i = divmod(idx_p, 3)
        ax = fig.add_subplot(gs_b[r_i, c_i])
        # Soft S1/S2/S3 background shading matching Fig. 5
        ax.axvspan(0.10, 0.34, color="#EBF3FA", alpha=0.75, zorder=0)
        ax.axvspan(0.34, 0.68, color="#EDF6EE", alpha=0.75, zorder=0)
        ax.axvspan(0.68, 0.90, color="#FBF1E6", alpha=0.75, zorder=0)

        gi = gene_to_idx[g]
        # Center each section separately around its own mean
        m1 = logp[0, gi] - np.mean(logp[0, gi])
        m2 = logp[1, gi] - np.mean(logp[1, gi])
        h1 = logp[2, gi] - np.mean(logp[2, gi])
        h2 = logp[3, gi] - np.mean(logp[3, gi])

        ax.plot(grid, m1, color=c_mouse, alpha=0.35, lw=0.8)
        ax.plot(grid, m2, color=c_mouse, alpha=0.35, lw=0.8)
        ax.plot(grid, 0.5 * (m1 + m2), color=c_mouse, lw=1.8, zorder=3)

        ax.plot(grid, h1, color=c_human, alpha=0.35, lw=0.8)
        ax.plot(grid, h2, color=c_human, alpha=0.35, lw=0.8)
        ax.plot(grid, 0.5 * (h1 + h2), color=c_human, lw=1.8, zorder=4)

        ax.axhline(0, color="#BBBBBB", lw=0.6, zorder=1)
        ax.set_xlim(0.10, 0.90)
        ax.set_xticks([0.2, 0.5, 0.8])
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=7.3, length=2.2)
        title_col = "#1B4F72" if is_trans else "#8E1B1B"
        ax.set_title(sym, fontstyle="italic", fontweight="bold", fontsize=8.4, color=title_col, pad=11)
        ax.text(0.5, 1.02, subtitle, transform=ax.transAxes, ha="center", va="bottom", fontsize=6.5, color="#444444")
        if r_i == 0 and c_i == 0:
            ax.text(0.22, 0.94, "S1", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6.6, color="#3A6EA5", fontweight="bold")
            ax.text(0.51, 0.94, "S2", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6.6, color="#3B7A57", fontweight="bold")
            ax.text(0.79, 0.94, "S3", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6.6, color="#A86523", fontweight="bold")
        if c_i == 0:
            ax.set_ylabel("Centered\nlog₂(CPM+2)", fontsize=7.6)
        if r_i == 1:
            ax.set_xlabel("COAST PT position", fontsize=7.6)

    # =========================================================================
    # PANEL c: Independent external donor-level replication (Chen 3M, Census 6M, Lake 10H)
    # =========================================================================
    ax_c = fig.add_subplot(outer[0, 2])
    ext_genes = [
        ("Slc5a2", "SLC5A2"),
        ("Slc2a2", "SLC2A2"),
        ("Pcx", "PCX"),
        ("Slc25a10", "SLC25A10"),
        ("Pck1", "PCK1"),
        ("Pklr", "PKLR"),
        ("Sord", "SORD"),
        ("Dcxr", "DCXR"),
        ("Acmsd", "ACMSD"),
    ]

    ax_c.axvline(0, color="#666666", lw=0.85, ls="--", zorder=1)
    ax_c.axhline(1.5, color="#CCCCCC", lw=0.8, ls=":", zorder=1)

    for i, (g, sym) in enumerate(ext_genes):
        idx = ep_idx[g]
        l_ch = np.log2(ep["chen"][:, idx, 2] + 2.0) - np.log2(ep["chen"][:, idx, 0] + 2.0)
        l_ce = np.log2(ep["census"][:, idx, 2] + 2.0) - np.log2(ep["census"][:, idx, 0] + 2.0)
        l_lk = np.log2(ep["lake"][:, idx, 2] + 2.0) - np.log2(ep["lake"][:, idx, 0] + 2.0)

        # Clip extreme negative Slc5a2 Chen (-10.4) cleanly to axis display or show full range
        ax_c.scatter(l_ch, np.full_like(l_ch, i - 0.16), color="#1B4F72", marker="^", s=20, alpha=0.8, zorder=3)
        ax_c.scatter(l_ce, np.full_like(l_ce, i - 0.16), color="#6BAED6", marker="o", s=16, alpha=0.8, zorder=3)
        ax_c.scatter(l_lk, np.full_like(l_lk, i + 0.16), color=c_human, marker="o", s=18, alpha=0.65, zorder=4)
        ax_c.scatter(float(np.nanmedian(l_lk)), i + 0.16, color=c_human, edgecolor="#111111", lw=0.9, s=42, zorder=5)

        n_pos = int(np.sum(l_lk > 0))
        ax_c.text(3.35, i, f"{n_pos}/10", va="center", ha="left", fontsize=7.2, color=c_human if n_pos >= 7 else "#1B4F72", fontweight="bold")

    ax_c.text(3.35, -0.78, "Lake >0", va="bottom", ha="left", fontsize=7.0, color="#444444", fontweight="bold")
    ax_c.set_yticks(range(len(ext_genes)))
    ax_c.set_yticklabels([lbl for _, lbl in ext_genes], fontsize=7.8, fontstyle="italic")
    ax_c.set_ylim(len(ext_genes) - 0.45, -0.55)
    ax_c.set_xlim(-11.2, 4.6)
    ax_c.set_xticks([-10, -5, 0, 2])
    ax_c.set_xlabel("External S3 − S1 expression (log₂)", fontsize=8.2)
    ax_c.set_title("External donor replication\n(Extended Data)", fontsize=8.8, fontweight="bold", pad=8)
    ax_c.spines[["top", "right"]].set_visible(False)
    ax_c.tick_params(labelsize=7.6, length=2.5)
    ax_c.grid(axis="x", color="#EEEEEE", lw=0.6, zorder=0)

    # Panel letters & top legends
    fig.text(0.012, 0.93, "a", fontsize=13, fontweight="bold")
    fig.text(0.315, 0.93, "b", fontsize=13, fontweight="bold")
    fig.text(0.715, 0.93, "c", fontsize=13, fontweight="bold")

    fig.legend(
        [
            Line2D([], [], color=c_mouse, lw=2.0),
            Line2D([], [], color=c_human, lw=2.0),
        ],
        ["Mouse COAST (2 kidneys)", "Human COAST (2 cortical sections, 1 donor)"],
        loc="upper center",
        bbox_to_anchor=(0.51, 0.975),
        ncol=2,
        frameon=False,
        fontsize=8.4,
    )
    fig.legend(
        [
            Line2D([], [], marker="^", color="#1B4F72", ls="", ms=5.5),
            Line2D([], [], marker="o", color="#6BAED6", ls="", ms=5.5),
            Line2D([], [], marker="o", color=c_human, ls="", ms=5.5),
        ],
        ["Chen mouse (n=3)", "Census mouse (n=6)", "Lake human (n=10)"],
        loc="upper center",
        bbox_to_anchor=(0.86, 0.975),
        ncol=3,
        frameon=False,
        fontsize=7.3,
        handletextpad=0.25,
        columnspacing=0.8,
    )

    for ext in ("png", "pdf"):
        out_path = out_dir / f"fig5_sglt2_gluconeogenesis_separation.{ext}"
        fig.savefig(out_path, dpi=300 if ext == "png" else None, facecolor="white")
    plt.close(fig)
    print(f"Saved F-136 figure to {out_dir}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-root", default=None)
    parser.add_argument("--out-dir", default=None)
    args = parser.parse_args()
    results_root = _resolve_results_root(args.results_root)
    out_dir = Path(args.out_dir).expanduser().resolve() if args.out_dir else (results_root / "paper_figures" / "fig5" / "transport_metabolism_story")
    build_figure(results_root, out_dir)


if __name__ == "__main__":
    main()
