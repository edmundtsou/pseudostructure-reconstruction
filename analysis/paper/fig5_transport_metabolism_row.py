#!/usr/bin/env python3
"""Render prototype Figure 5e-g replacement row: transport vs metabolism story.

Adheres to manuscript constraints:
- D-010: Main Figure 5 panels carry no external datasets (Chen/Census/Lake go to Extended Data).
- D-013: Single 3-panel replacement row (e-g) designed to pair with Draft 2 panels a-d.
- D-003/D-005: Shared measured nuclear orthologs; descriptive 1-human-donor cortex wording.
"""

from __future__ import annotations

import argparse
import io
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D


REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent / "spatial_compare"))
from hvm_transport_compartments import adjust


def _resolve_results_root(cli_root: str | None) -> Path:
    if cli_root:
        return Path(cli_root).expanduser().resolve()
    env_root = os.environ.get("PSEUDOSPACE_RESULTS_ROOT")
    if env_root:
        return Path(env_root).expanduser().resolve()
    return (REPO_ROOT / "results").resolve()


def _compute_non_aa_row(theme_dir: Path, assay: str) -> dict[str, float]:
    folder = theme_dir if assay == "Tubule RNA" else theme_dir / "pt_cells"
    ret = pd.read_csv(folder / "withheld_retention_by_gene.csv")
    mem = pd.read_csv(theme_dir / "membership.csv")
    slc = set(mem.loc[mem["group"] == "Reactome SLC transport", "gene"])
    met = set(mem.loc[mem["group"] == "Reactome metabolism", "gene"])
    aa_t = set(mem.loc[mem["group"] == "Reactome AA transport", "gene"])
    aa_m = set(mem.loc[mem["group"] == "Reactome AA metabolism", "gene"])
    non_aa_slc = slc - aa_t - met
    non_aa_met = met - aa_m - slc

    sub = ret[
        (ret["anchor"] == "mouse")
        & (ret["n_eligible"] >= 4)
        & (ret["gene"].isin(non_aa_slc | non_aa_met))
    ].copy()
    sub["is_slc"] = sub["gene"].isin(non_aa_slc).astype(float)
    covs = [
        "mean_log_m",
        "mean_log_h",
        "detect_m",
        "detect_h",
        "anchor_log_range",
        "anchor_rep_r",
        "anchor_direction",
        "pt_enrich_m",
        "pt_enrich_h",
        "log_probe_m",
        "log_probe_h",
    ]
    estimate, lo, hi, _, _ = adjust(sub["stable"], sub["is_slc"], sub[covs])
    s1 = sub[sub["is_slc"] == 1.0]
    s2 = sub[sub["is_slc"] == 0.0]
    return {
        "fraction_a": float(s1["stable"].mean()),
        "fraction_b": float(s2["stable"].mean()),
        "n_a": int(len(s1)),
        "n_b": int(len(s2)),
        "adjusted": float(estimate),
        "lo": float(lo),
        "hi": float(hi),
    }


def build_figure(results_root: Path, out_dir: Path) -> None:
    theme_dir = results_root / "paper_figures" / "fig5" / "theme_audit"
    func_dir = results_root / "paper_figures" / "fig5" / "functional_hypotheses"
    out_dir.mkdir(parents=True, exist_ok=True)

    # Load theme retention contrasts
    ret_tub = pd.read_csv(theme_dir / "retention_contrasts.csv")
    ret_cell = pd.read_csv(theme_dir / "pt_cells" / "retention_contrasts.csv")
    ret_tub = ret_tub[(ret_tub["anchor"] == "mouse") & (ret_tub["axis"] == "withheld_gene_stable")]
    ret_cell = ret_cell[(ret_cell["anchor"] == "mouse") & (ret_cell["axis"] == "withheld_gene_stable")]

    non_aa_tub = _compute_non_aa_row(theme_dir, "Tubule RNA")
    non_aa_cell = _compute_non_aa_row(theme_dir, "PT-assigned cells")

    # Load reference continuous profiles for Panel f
    prof = pd.read_csv(func_dir / "reference_profiles.csv")
    prof["value"] = np.log2(prof["cpm"] + 2.0)
    prof["value"] -= prof.groupby(["sample", "gene"])["value"].transform("mean")

    # Load withheld half-shifts for Panel g (top)
    ax_metrics = pd.read_csv(theme_dir / "axis_metrics.csv.gz")
    wh_metrics = ax_metrics[~ax_metrics["axis"].isin(["reference", "nonmito"])]
    ref_metrics = ax_metrics[ax_metrics["axis"] == "reference"].set_index("gene")

    # Load joint-withheld held-out prediction gains for Panel g (bottom)
    jt = pd.read_csv(func_dir / "joint_target_position_summary.csv")
    jc = pd.read_csv(func_dir / "joint_pt_cells_target_position_summary.csv")
    jt_full = jt[jt["scope"] == "full"]
    jc_full = jc[jc["scope"] == "full"]

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "axes.linewidth": 0.7,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
            "xtick.major.width": 0.7,
            "ytick.major.width": 0.7,
        }
    )

    # Nature full-width row proportions (~183 mm wide x ~78 mm tall => ~14.4 x 6.1 in at 2x preview scale)
    fig = plt.figure(figsize=(15.8, 6.2), dpi=300, facecolor="white")
    outer = fig.add_gridspec(
        1,
        3,
        width_ratios=[1.18, 1.48, 1.02],
        left=0.140,
        right=0.985,
        top=0.80,
        bottom=0.14,
        wspace=0.32,
    )

    # =========================================================================
    # PANEL e: Functional class conservation (Tubules, PT cells, Adjusted Δpp)
    # =========================================================================
    gs_e = outer[0].subgridspec(1, 2, width_ratios=[1.05, 1.0], wspace=0.12)
    ax_e1 = fig.add_subplot(gs_e[0, 0])
    ax_e2 = fig.add_subplot(gs_e[0, 1], sharey=ax_e1)

    rows_e = [
        ("Reactome AA transport", "Reactome AA metabolism", "AA transport vs.\nAA metabolism (Reactome)", False),
        ("GO AA transport", "GO AA metabolic enzymes", "AA transport vs.\nAA enzymes (GO)", False),
        ("Reactome SLC transport", "Reactome metabolism", "SLC transport vs.\nmetabolism (Reactome)", False),
        ("NON_AA", "NON_AA", "Non-AA SLC vs.\nnon-AA metabolism", False),
        ("Apical transporters", "Basolateral transporters", "Apical vs.\nbasolateral (control)", True),
        ("Plasma transporters", "Organelle transporters", "Plasma vs.\norganelle (control)", True),
    ]

    c_first = "#1F5AA6"
    c_second = "#9E9E9E"
    c_tub = "#1F5AA6"
    c_cell = "#7B3F8D"

    for i, (ga, gb, _, is_ctrl) in enumerate(rows_e):
        if ga == "NON_AA":
            rt = non_aa_tub
            rc = non_aa_cell
            t_a, t_b = rt["fraction_a"] * 100, rt["fraction_b"] * 100
            t_adj, t_lo, t_hi = rt["adjusted"] * 100, rt["lo"] * 100, rt["hi"] * 100
            c_adj, c_lo, c_hi = rc["adjusted"] * 100, rc["lo"] * 100, rc["hi"] * 100
        else:
            r_t = ret_tub[(ret_tub["group_a"] == ga) & (ret_tub["group_b"] == gb)].iloc[0]
            r_c = ret_cell[(ret_cell["group_a"] == ga) & (ret_cell["group_b"] == gb)].iloc[0]
            t_a, t_b = float(r_t["fraction_a"]) * 100, float(r_t["fraction_b"]) * 100
            t_adj = float(r_t["adjusted_pt_probe"]) * 100
            t_lo = float(r_t["pt_probe_lo"]) * 100
            t_hi = float(r_t["pt_probe_hi"]) * 100
            c_adj = float(r_c["adjusted_pt_probe"]) * 100
            c_lo = float(r_c["pt_probe_lo"]) * 100
            c_hi = float(r_c["pt_probe_hi"]) * 100

        alpha = 0.65 if is_ctrl else 1.0
        ax_e1.plot([t_b, t_a], [i, i], color="#BDBDBD", lw=1.3, zorder=1, alpha=alpha)
        ax_e1.scatter(t_b, i, color=c_second, s=34, zorder=2, edgecolor="white", lw=0.5, alpha=alpha)
        ax_e1.scatter(t_a, i, color=c_first, s=38, zorder=3, edgecolor="white", lw=0.5, alpha=alpha)
        ax_e1.text(t_a + 3.0, i, f"{t_a:.0f}%", va="center", ha="left", fontsize=7.5, color=c_first, fontweight="bold" if not is_ctrl else "normal", alpha=alpha)
        ax_e1.text(max(t_b - 2.0, 1.0), i + 0.30, f"{t_b:.0f}%", va="top", ha="center", fontsize=6.8, color="#666666", alpha=alpha)

        # Adjusted covariate difference (Tubules vs PT cells)
        ax_e2.errorbar(
            t_adj,
            i - 0.14,
            xerr=[[t_adj - t_lo], [t_hi - t_adj]],
            fmt="o",
            ms=4.3,
            color=c_tub,
            ecolor=c_tub,
            lw=1.1,
            capsize=2.0,
            alpha=alpha,
            zorder=3,
        )
        ax_e2.errorbar(
            c_adj,
            i + 0.14,
            xerr=[[c_adj - c_lo], [c_hi - c_adj]],
            fmt="s",
            ms=3.9,
            color=c_cell,
            ecolor=c_cell,
            lw=1.1,
            capsize=2.0,
            alpha=alpha,
            zorder=3,
        )

    for ax in (ax_e1, ax_e2):
        ax.axhline(3.5, color="#CCCCCC", lw=0.8, ls=":")
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=7.8, length=2.5)
    ax_e2.grid(axis="x", color="#EEEEEE", lw=0.6, zorder=0)

    ax_e1.set_yticks(range(len(rows_e)))
    ax_e1.set_yticklabels([r[2] for r in rows_e], fontsize=7.8)
    ax_e1.set_ylim(5.55, -0.55)
    ax_e1.set_xlim(-2, 92)
    ax_e1.set_xticks([0, 25, 50, 75])
    ax_e1.set_xlabel("Stable conserved (%)\n(tubule RNA)", fontsize=8.0)
    ax_e1.set_title("Unadjusted retention", fontsize=8.6, fontweight="bold", pad=6)

    ax_e2.axvline(0, color="#666666", lw=0.8, ls="--", zorder=1)
    ax_e2.tick_params(labelleft=False)
    ax_e2.set_xlim(-45, 98)
    ax_e2.set_xticks([-25, 0, 25, 50, 75])
    ax_e2.set_xlabel("Adjusted Δ (pp)\n(HC3 95% CI)", fontsize=8.0)
    ax_e2.set_title("Covariate-adjusted", fontsize=8.6, fontweight="bold", pad=6)

    ax_e1.legend(
        [
            Line2D([], [], marker="o", color=c_first, ls="", ms=5),
            Line2D([], [], marker="o", color=c_second, ls="", ms=5),
        ],
        ["Transport / 1st", "Metabolism / 2nd"],
        loc="upper center",
        bbox_to_anchor=(0.5, 1.17),
        ncol=2,
        fontsize=6.8,
        frameon=False,
        handletextpad=0.3,
        columnspacing=0.8,
    )
    ax_e2.legend(
        [
            Line2D([], [], marker="o", color=c_tub, ls="-", lw=1.0, ms=4),
            Line2D([], [], marker="s", color=c_cell, ls="-", lw=1.0, ms=3.8),
        ],
        ["Tubules", "PT cells"],
        loc="upper center",
        bbox_to_anchor=(0.5, 1.17),
        ncol=2,
        fontsize=6.8,
        frameon=False,
        handletextpad=0.3,
        columnspacing=0.8,
    )

    # =========================================================================
    # PANEL f: Continuous COAST profiles in two coupled nutrient circuits
    # =========================================================================
    gs_f = outer[1].subgridspec(2, 3, wspace=0.34, hspace=0.62)
    draw_gene_profiles(fig, gs_f, prof, ref_metrics)
    gs_g = outer[2].subgridspec(2, 1, height_ratios=[0.95, 1.15], hspace=0.58)
    draw_position_tests(fig, gs_g, wh_metrics, jt_full, jc_full)
    c_mouse, c_human = MOUSE_COLOR, HUMAN_COLOR

    # Panel letters & top legend for mouse/human curves
    fig.text(0.010, 0.935, "e", fontsize=13.5, fontweight="bold")
    fig.text(0.415, 0.935, "f", fontsize=13.5, fontweight="bold")
    fig.text(0.755, 0.935, "g", fontsize=13.5, fontweight="bold")

    fig.legend(
        [
            Line2D([], [], color=c_mouse, lw=2.0),
            Line2D([], [], color=c_human, lw=2.0),
        ],
        ["Mouse (2 healthy kidneys)", "Human (2 cortical sections, 1 donor)"],
        loc="upper center",
        bbox_to_anchor=(0.59, 0.985),
        ncol=2,
        frameon=False,
        fontsize=8.6,
    )

    for ext in ("png", "pdf"):
        out_path = out_dir / f"fig5_transport_metabolism_row.{ext}"
        fig.savefig(out_path, dpi=300 if ext == "png" else None, facecolor="white")
    plt.close(fig)
    print(f"Saved prototype Fig. 5e-g row to {out_dir}")


MOUSE_COLOR = "#235F83"
HUMAN_COLOR = "#C62B21"


def draw_gene_profiles(fig, gs_f, prof, ref_metrics, *, compact=False):
    # Use the same blue/red species encoding as manuscript panels a–d.
    c_mouse, c_human = MOUSE_COLOR, HUMAN_COLOR
    scale = .76 if compact else 1.0

    circuits = [
        (
            "Arginine handling (transport shifted, synthesis flattened)",
            [
                ("Slc7a7", "SLC7A7", True),
                ("Ass1", "ASS1", False),
                ("Asl", "ASL", False),
            ],
        ),
        (
            "Carbon / pyruvate handling (enzymes inverted or gained)",
            [
                ("Pdk4", "PDK4", False),
                ("Pck1", "PCK1", False),
                ("Mpc1", "MPC1", False),
            ],
        ),
    ]

    for r, (row_title, items) in enumerate(circuits):
        for j, (gene, sym, show_half) in enumerate(items):
            ax = fig.add_subplot(gs_f[r, j])
            sub = prof[prof["gene"] == gene]
            for col, prefix in [(c_mouse, "Ctrl"), (c_human, "HUK")]:
                s = sub[sub["sample"].str.startswith(prefix)]
                wide = s.pivot(index="position", columns="sample", values="value")
                ax.plot(wide.index, wide.to_numpy(), color=col, alpha=0.35, lw=0.8*scale)
                ax.plot(wide.index, wide.mean(axis=1), color=col, lw=1.7*scale)
            if show_half and gene in ref_metrics.index:
                hm = float(np.nanmean([ref_metrics.loc[gene, "half_Ctrl1A2"], ref_metrics.loc[gene, "half_Ctrl1A4"]]))
                hh = float(np.nanmean([ref_metrics.loc[gene, "half_HUK1_COR1"], ref_metrics.loc[gene, "half_HUK1_MED1"]]))
                ax.axvline(hm, color=c_mouse, ls="--", lw=0.9, alpha=0.85)
                ax.axvline(hh, color=c_human, ls="--", lw=0.9, alpha=0.85)
                ax.annotate(
                    "",
                    xy=(hh, 1.8),
                    xytext=(hm, 1.8),
                    arrowprops=dict(arrowstyle="->", color="#333333", lw=0.9),
                )
            ax.axhline(0, color="#CCCCCC", lw=0.6, zorder=0)
            ax.set_xlim(0.10, 0.90)
            ax.set_xticks([0.2, 0.5, 0.8])
            ax.spines[["top", "right"]].set_visible(False)
            ax.tick_params(labelsize=7.2*scale, length=2.2*scale)
            ax.set_title(sym, fontstyle="italic", fontweight="bold", fontsize=8.8*scale, pad=7 if compact else 11)
            if j == 0 and not compact:
                ax.set_ylabel("Centered\nlog₂(CPM+2)", fontsize=7.4)
                ax.text(0.0, 1.33, row_title, transform=ax.transAxes, ha="left", va="bottom", fontsize=8.2, fontweight="bold", color="#111111")
            if r == 1:
                ax.set_xlabel("PT position" if compact else "COAST PT position", fontsize=7.4*scale)
            elif compact:
                ax.tick_params(labelbottom=False)


def draw_position_tests(fig, gs_g, wh_metrics, jt_full, jc_full, *, compact=False):
    ax_g1 = fig.add_subplot(gs_g[0, 0])
    ax_g2 = fig.add_subplot(gs_g[0, 1] if compact else gs_g[1, 0])
    c_mouse, c_human = MOUSE_COLOR, HUMAN_COLOR
    scale = .76 if compact else 1.0
    shift_labels = []

    # Top (g1): Gene-selective distal shifts vs anchored transporters (withheld axes)
    shift_genes = [
        ("Slc7a7", "SLC7A7 (y+LAT1)", True),
        ("Slc6a18", "SLC6A18 (B0AT3)", True),
        ("Slc5a2", "SLC5A2 (SGLT2)", True),
        ("Slc22a8", "SLC22A8 (OAT3)", False),
        ("Slc4a4", "SLC4A4 (NBCe1)", False),
    ]
    for idx, (g, lbl, is_shifted) in enumerate(shift_genes):
        withheld = wh_metrics[wh_metrics["gene"] == g]
        sub = withheld[withheld["half_shift"].notna()]
        vals = sub["half_shift"].to_numpy()
        med = float(np.median(vals))
        lo, hi = float(np.min(vals)), float(np.max(vals))
        col = c_human if is_shifted else c_mouse
        shift_labels.append(f"{lbl.split()[0]} ({len(sub)}/{len(withheld)})" if compact else lbl)
        ax_g1.plot([lo, hi], [idx, idx], color=col, lw=1.6, alpha=0.55, zorder=2)
        ax_g1.scatter(vals, np.full_like(vals, idx), color=col, s=14*scale**2, alpha=0.55, zorder=2)
        ax_g1.scatter(med, idx, color=col, s=44*scale**2, edgecolor="white", lw=0.6, zorder=3)
        if not compact:
            ax_g1.text(hi + 0.015, idx, f"{med:+.2f} ({len(sub)}/{len(withheld)})", va="center", ha="left", fontsize=7.4, color=col, fontweight="bold")

    ax_g1.axvline(0, color="#666666", lw=0.8, ls="--", zorder=1)
    ax_g1.set_yticks(range(len(shift_genes)))
    ax_g1.set_yticklabels(shift_labels, fontsize=7.5*scale)
    ax_g1.set_ylim(len(shift_genes) - 0.5, -0.5)
    ax_g1.set_xlim(-0.05, 0.43 if compact else 0.54)
    ax_g1.set_xticks([0.0, 0.1, 0.2, 0.3, 0.4])
    ax_g1.set_xlabel("Human − mouse half-position" if compact else "Human − mouse half-position (Δp)", fontsize=7.8*scale)
    ax_g1.set_title("Transporter shifts" if compact else "Selective transporter shifts (withheld axes)", fontsize=8.4*scale, fontweight="bold", pad=6)
    ax_g1.spines[["top", "right"]].set_visible(False)
    ax_g1.tick_params(labelsize=7.5*scale, length=2.3*scale)

    # Bottom (g2): Held-out prediction gain (%) beyond discrete S1/S2/S3 labels (5 joint-withheld fits)
    gain_items = [
        ("Pdk4", "PDK4"),
        ("Slc22a8", "SLC22A8"),
        ("Slc7a7", "SLC7A7"),
        ("Pck1", "PCK1"),
        ("Ass1", "ASS1"),
    ]
    y_pos = np.arange(len(gain_items))
    bar_h = 0.26

    def _mean_gain(df: pd.DataFrame, target: str, samples: list[str]) -> float:
        sub = df[(df["target"] == target) & (df["sample"].isin(samples))]
        return float(sub["median_gain"].mean())

    h_tub = [_mean_gain(jt_full, g, ["HUK1_COR1", "HUK1_MED1"]) for g, _ in gain_items]
    h_cell = [_mean_gain(jc_full, g, ["HUK1_COR1", "HUK1_MED1"]) for g, _ in gain_items]
    m_tub = [_mean_gain(jt_full, g, ["Ctrl1A2", "Ctrl1A4"]) for g, _ in gain_items]

    ax_g2.barh(y_pos - bar_h, h_tub, height=bar_h, color=c_human, label="Human tubules")
    ax_g2.barh(y_pos, h_cell, height=bar_h, color="#E99A8F", label="Human PT cells")
    ax_g2.barh(y_pos + bar_h, m_tub, height=bar_h, color=c_mouse, alpha=0.85, label="Mouse tubules")

    ax_g2.axvline(0, color="#666666", lw=0.7)
    ax_g2.set_yticks(y_pos)
    ax_g2.set_yticklabels([lbl for _, lbl in gain_items], fontsize=7.6*scale, fontstyle="italic")
    ax_g2.set_ylim(len(gain_items) - 0.5, -0.5)
    ax_g2.set_xlim(-0.8, 13.0)
    ax_g2.set_xlabel("Prediction gain (%)" if compact else "Held-out prediction gain beyond S1/S2/S3 (%)", fontsize=7.8*scale)
    ax_g2.set_title("Gain beyond S1/S2/S3" if compact else "Continuous COAST gain over discrete labels", fontsize=8.4*scale, fontweight="bold", pad=6)
    ax_g2.spines[["top", "right"]].set_visible(False)
    ax_g2.tick_params(labelsize=7.5*scale, length=2.3*scale)
    if compact:
        ax_g2.set_xticks([0, 4, 8, 12])
    else:
        ax_g2.legend(loc="lower right", fontsize=6.6, frameon=True, facecolor="white", edgecolor="none")
    return ax_g2


def assemble_figure(draft_figures: Path, out_dir: Path, *, row_stem="fig5_transport_metabolism_row", full_stem="fig5_transport_metabolism_complete") -> None:
    """Preserve Draft 2 panels a–d and key, then append the vector replacement row."""
    import pymupdf
    from PIL import Image
    from fig5_draft2_assembly import source_image

    rgb, _ = source_image(draft_figures)
    source_crops = [rgb[:2161], rgb[3043:3108]]
    width = 183 * 72 / 25.4
    gap = 2 * 72 / 25.4
    heights = [width * crop.shape[0] / crop.shape[1] for crop in source_crops]
    with pymupdf.open(out_dir / f"{row_stem}.pdf") as row:
        row_height = width * row[0].rect.height / row[0].rect.width
        with pymupdf.open() as full:
            page = full.new_page(width=width, height=sum(heights) + gap + row_height)
            top = 0.
            for crop, height in zip(source_crops, heights):
                buffer = io.BytesIO()
                Image.fromarray(crop).save(buffer, format="PNG")
                page.insert_image(pymupdf.Rect(0, top, width, top + height), stream=buffer.getvalue())
                top += height
            top += gap
            page.show_pdf_page(pymupdf.Rect(0, top, width, top + row_height), row, 0)
            full.save(out_dir / f"{full_stem}.pdf", garbage=4, deflate=True)
            page.get_pixmap(dpi=400, alpha=False).save(out_dir / f"{full_stem}.png")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-root", default=None, help="Path to results root (defaults to PSEUDOSPACE_RESULTS_ROOT or repo results/)")
    parser.add_argument("--out-dir", default=None, help="Output directory for prototype figure")
    parser.add_argument("--draft-figures", type=Path, help="Source manuscript PDF for optional full a–g assembly")
    args = parser.parse_args()
    results_root = _resolve_results_root(args.results_root)
    out_dir = Path(args.out_dir).expanduser().resolve() if args.out_dir else (results_root / "paper_figures" / "fig5" / "transport_metabolism_story")
    build_figure(results_root, out_dir)
    if args.draft_figures is not None:
        assemble_figure(args.draft_figures, out_dir)


if __name__ == "__main__":
    main()
