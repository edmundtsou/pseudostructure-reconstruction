#!/usr/bin/env python3
"""Figure 5e-h: Transport conservation + log2 switching-order rearrangement (own data only).

Strictly obeys D-010 and D-017 (no external atlases):
- e: Median gene-withheld mouse-human profile r per Reactome class (F-124), with
     all-gene (0.14) and graded-in-both (0.45) baselines.
- f: Smoothed log2(CPM+2) heatmaps (scaled 0-1 per gene) for strictly both-species
     PT-enriched genes changing >=2-fold in the same direction in all 4 sections
     (22 falling, 17 rising), ordered by mouse log2 half-change position (dots).
- g: Switching-order rank slopegraphs (Mouse -> Human): 10/231 falling pairs and
     29/136 rising pairs swap order by >0.05 on log2 (vs 0, 0 in mixed-species splits).
- h: Cleanest PT-enriched, log2 & PT-cell-confirmed pair swaps:
     SGLT2 (SLC5A2) vs GLUT2 (SLC2A2) (falling) and B0AT3 (SLC6A18) vs OAT2 (SLC22A7) (rising).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from fig5_glucose_story import class_bars, mm
from fig5_profile_correlation_panel import gene_correlations
from fig5_transport_metabolism_row import _resolve_results_root, assemble_figure

MOUSE, HUMAN = "#235B85", "#C0302B"
DELAY, EARLY = "#C0302B", "#1F7A5C"


def _half_pos(v: np.ndarray, t: np.ndarray, fall: bool) -> float:
    vv = v if fall else v[::-1]
    a, b = float(vv[:5].mean()), float(vv[-5:].mean())
    if abs(a - b) < 1e-9:
        return np.nan
    u = (vv - b) / (a - b)
    idx = np.flatnonzero(u < 0.5)
    if not len(idx):
        return np.nan
    i = int(idx[0])
    if i == 0:
        return float(t[0] if fall else t[-1])
    f = (i - 1) + (u[i - 1] - 0.5) / (u[i - 1] - u[i])
    x = float(np.interp(f, np.arange(len(t)), t))
    return x if fall else float(t[0] + t[-1] - x)


def _count_swaps(X: np.ndarray, A: tuple[int, int], B: tuple[int, int], margin: float = 0.05) -> tuple[int, int]:
    D = X[:, :, None] - X[:, None, :]
    iu = np.triu_indices(X.shape[1], 1)
    D = D[:, iu[0], iu[1]]
    a, b = D[list(A)], D[list(B)]
    valid = np.all(np.isfinite(a), axis=0) & np.all(np.isfinite(b), axis=0)
    sw = (((a > margin).all(0) & (b < -margin).all(0)) | ((a < -margin).all(0) & (b > margin).all(0))) & valid
    return int(sw.sum()), int(valid.sum())


def render(results: Path, out: Path) -> None:
    theme = results / "paper_figures/fig5/theme_audit"
    fig5 = results / "paper_figures/fig5"
    prof_npz = results / "paper_figures/spatial_compare_exploration/stcompare/hvm_whole_profiles.npz"

    eligible = gene_correlations(theme)
    groups = pd.read_csv(theme / "membership.csv").groupby("group").gene.agg(set)
    ref = pd.read_csv(theme / "axis_metrics.csv.gz").query("axis == 'reference'").drop_duplicates("gene").set_index("gene")
    borders = pd.read_csv(fig5 / "screen/genes.csv", usecols=["b12", "b23"], nrows=1).iloc[0].tolist()

    z = np.load(prof_npz, allow_pickle=True)
    P = z["profiles"].astype(float)
    t = z["grid"].astype(float)
    genes = pd.Index([str(x) for x in z["genes"]])

    k = np.array([0.25, 0.5, 0.25])
    S_lin = np.apply_along_axis(lambda v: np.convolve(np.pad(v, 1, "edge"), k, "valid"), 2, P)
    S_log = np.apply_along_axis(lambda v: np.convolve(np.pad(v, 1, "edge"), k, "valid"), 2, np.log2(P + 2.0))
    E, L = t < 0.33, t >= 0.69
    lfc = np.log2((S_lin[..., L].mean(-1) + 5.0) / (S_lin[..., E].mean(-1) + 5.0))
    pt_both = ((ref["pt_enrich_m"].reindex(genes) > 0) & (ref["pt_enrich_h"].reindex(genes) > 0)).to_numpy()

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 6,
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.6,
    })

    W, H = 183, 102
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")

    # =========================================================================
    # PANEL e: Transport-at-the-top class bars (F-124)
    # =========================================================================
    ax_e = mm(fig, 18, 22, 43, 86)
    class_bars(ax_e, eligible, groups, set(ref.index[ref.structured_b.astype(bool)]))
    for txt in ax_e.texts:
        txt.set_bbox({"fc": "white", "ec": "none", "pad": 0.4})
    ax_e.set_title("Shape conservation\nby class", fontsize=6.5, fontweight="bold", pad=8)

    # =========================================================================
    # PANELS f, g, h: Two rows (top = Falling n=22, bottom = Rising n=17)
    # =========================================================================
    row_specs = [
        dict(
            name="Falling (n = 22)",
            fall=True,
            y0=54, y1=89,
            pair=(("Slc5a2", "SGLT2"), ("Slc2a2", "GLUT2")),
            slope_lbl="Switch-off rank",
            highlight=["Slc5a2", "Slc7a7", "Slc34a3", "Cotl1", "Slc2a2", "C2", "Igsf11"],
        ),
        dict(
            name="Rising (n = 17)",
            fall=False,
            y0=9, y1=44,
            pair=(("Slc6a18", "B0AT3"), ("Slc22a7", "OAT2")),
            slope_lbl="Switch-on rank",
            highlight=["Slc5a8", "Slc6a18", "Slc7a13", "Ace", "Mogat1", "Slc6a6", "Slc22a7", "Agt", "Slc23a1"],
        ),
    ]

    summary_rows = []
    for r_idx, spec in enumerate(row_specs):
        fall = spec["fall"]
        ok = ((-lfc if fall else lfc) > 1.0).all(0) & (P.mean(2).min(0) > 20.0) & pt_both
        ids = np.flatnonzero(ok)
        X = np.array([[_half_pos(S_log[s, j], t, fall) for j in ids] for s in range(4)])
        order = np.argsort(X[:2].mean(0))
        ids, X = ids[order], X[:, order]
        m_pos, h_pos = X[:2].mean(0), X[2:].mean(0)

        sw_mh, n_pairs = _count_swaps(X, (0, 1), (2, 3), 0.05)
        sw_m1, _ = _count_swaps(X, (0, 2), (1, 3), 0.05)
        sw_m2, _ = _count_swaps(X, (0, 3), (1, 2), 0.05)
        r_mm = float(spearmanr(X[0], X[1]).statistic)
        r_hh = float(spearmanr(X[2], X[3]).statistic)
        r_mh = float(np.mean([spearmanr(X[a], X[b]).statistic for a in (0, 1) for b in (2, 3)]))
        summary_rows.append(dict(
            group=spec["name"], n=len(ids), swaps=sw_mh, pairs=n_pairs,
            mix1=sw_m1, mix2=sw_m2, rho_mm=round(r_mm, 3), rho_hh=round(r_hh, 3), rho_mh=round(r_mh, 3)
        ))

        y0, y1 = spec["y0"], spec["y1"]

        # --- Panel f: Mouse & Human log2 heatmaps ---
        for c_idx, (sp, sl, q, cmap, col, x0, x1) in enumerate([
            ("Mouse", (0, 1), m_pos, "Blues", MOUSE, 58, 79),
            ("Human", (2, 3), h_pos, "Reds", HUMAN, 82, 103),
        ]):
            ax = mm(fig, x0, y0, x1, y1)
            Z = S_log[list(sl)][:, ids].mean(0)
            Z = (Z - Z.min(1, keepdims=True)) / np.maximum(np.ptp(Z, axis=1)[:, None], 1e-9)
            ax.imshow(Z, aspect="auto", cmap=cmap, extent=(t[0], t[-1], len(ids) - 0.5, -0.5), interpolation="nearest")
            ax.plot(q, np.arange(len(ids)), "o", ms=2.2, mfc="#111111", mec="white", mew=0.35)
            ax.set_xticks([0.2, 0.5, 0.8])
            if c_idx == 0:
                ax.set_yticks(np.arange(len(ids)))
                ax.set_yticklabels([genes[j].upper() for j in ids], fontsize=4.3, style="italic")
                ax.tick_params(axis="y", length=0, pad=1.5)
            else:
                ax.set_yticks([])
            ax.tick_params(axis="x", labelsize=5.2, length=1.8, pad=1.5)
            if r_idx == 1:
                ax.set_xlabel("PT position", fontsize=5.8, labelpad=2)

        # Row title above heatmaps
        fig.text(80.5 / W, (y1 + 1.8) / H,
                 f"{spec['name']}  ·  {sw_mh}/{n_pairs} swaps (mixed: {sw_m1},{sw_m2})",
                 ha="center", va="bottom", fontsize=5.5, fontweight="bold", color="#222222")

        # --- Panel g: Rank slopegraph ---
        ax_g = mm(fig, 114, y0, 139, y1)
        rm = pd.Series(m_pos).rank().to_numpy()
        rh = pd.Series(h_pos).rank().to_numpy()
        sh = rh - rm
        hl_set = set(spec["highlight"])

        for i, j in enumerate(ids):
            gn = genes[j]
            is_hl = gn in hl_set
            col = (DELAY if sh[i] > 0 else EARLY) if is_hl else "#D0D0D0"
            ax_g.plot([0, 1], [rm[i], rh[i]], color=col, lw=1.15 if is_hl else 0.55, zorder=3 if is_hl else 1)
            if is_hl:
                ax_g.text(-0.06, rm[i], gn.upper(), va="center", ha="right", fontsize=4.5, style="italic", color=col, fontweight="bold")
                ax_g.text(1.06, rh[i], gn.upper(), va="center", ha="left", fontsize=4.5, style="italic", color=col, fontweight="bold")

        ax_g.set_xlim(-0.52, 1.52)
        ax_g.set_ylim(len(ids) + 0.8, 0.2)
        ax_g.set_xticks([0, 1])
        ax_g.set_xticklabels(["Mouse", "Human"], fontsize=5.6)
        ax_g.set_yticks([])
        ax_g.tick_params(axis="both", length=0, pad=2)
        ax_g.spines[["bottom", "left"]].set_visible(False)
        ax_g.text(0.5, 1.04, f"ρ M–M {r_mm:.2f} · H–H {r_hh:.2f} · M–H {r_mh:.2f}",
                  transform=ax_g.transAxes, ha="center", va="bottom", fontsize=4.9, color="#444444")

        # --- Panel h: Clean pair swap curves (Mouse on top, Human on bottom) ---
        y_mid = 0.5 * (y0 + y1)
        sub_coords = [(y_mid + 1.5, y1, "Mouse", (0, 1), MOUSE), (y0, y_mid - 1.5, "Human", (2, 3), HUMAN)]
        (g1, l1), (g2, l2) = spec["pair"]
        for s_i, (sy0, sy1, sp, sl, sp_col) in enumerate(sub_coords):
            ax_h = mm(fig, 152, sy0, 180, sy1)
            ax_h.axvspan(t[0], borders[0], color="#EBF3FA", alpha=0.65, zorder=0)
            ax_h.axvspan(borders[0], borders[1], color="#EDF6EE", alpha=0.65, zorder=0)
            ax_h.axvspan(borders[1], t[-1], color="#FBF1E6", alpha=0.65, zorder=0)
            for (gq, lab), col_line in zip([(g1, l1), (g2, l2)], ["#1B1B1B", sp_col]):
                j = genes.get_loc(gq)
                curves_s = []
                for s in sl:
                    v = S_log[s, j]
                    v = (v - v.min()) / max(np.ptp(v), 1e-9)
                    curves_s.append(v)
                    ax_h.plot(t, v, color=col_line, lw=0.5, alpha=0.4)
                ax_h.plot(t, np.mean(curves_s, axis=0), color=col_line, lw=1.4, label=lab, zorder=3)
                hp = float(X[list(sl), list(ids).index(j)].mean())
                ax_h.axvline(hp, color=col_line, ls="--", lw=0.75, alpha=0.85, zorder=2)
            ax_h.set_xlim(t[0], t[-1])
            ax_h.set_ylim(-0.08, 1.08)
            ax_h.set_yticks([0, 1])
            ax_h.set_xticks([0.2, 0.5, 0.8])
            ax_h.tick_params(labelsize=5.0, length=1.6, pad=1.5)
            ax_h.set_ylabel(sp, fontsize=5.3, color=sp_col, labelpad=1.5)
            if s_i == 0:
                ax_h.set_xticklabels([])
                ax_h.legend(frameon=False, fontsize=4.9, loc="upper right" if fall else "upper left",
                            handlelength=1.1, labelspacing=0.15, borderpad=0.1)
            elif r_idx == 0:
                ax_h.set_xticklabels([])
            else:
                ax_h.set_xlabel("PT position", fontsize=5.8, labelpad=2)

    # Panel letters & clean column headers
    for x, y, ch in [(1.5, 99.5, "e"), (46.5, 99.5, "f"), (107.0, 99.5, "g"), (144.0, 99.5, "h")]:
        fig.text(x / W, y / H, ch, fontsize=9, fontweight="bold", va="top")

    fig.text(68.5 / W, 99.0 / H, "Mouse", ha="center", va="top", fontsize=6.6, fontweight="bold", color=MOUSE)
    fig.text(92.5 / W, 99.0 / H, "Human", ha="center", va="top", fontsize=6.6, fontweight="bold", color=HUMAN)
    fig.text(126.5 / W, 99.0 / H, "Switching-order swaps", ha="center", va="top", fontsize=6.3, fontweight="bold")
    fig.text(166.0 / W, 99.0 / H, r"Example pair swaps ($\log_2$)", ha="center", va="top", fontsize=6.3, fontweight="bold")

    pd.DataFrame(summary_rows).to_csv(out / "fig5_order_log2_summary.csv", index=False)
    for ext in ["png", "pdf"]:
        fig.savefig(out / f"fig5_order_log2_row.{ext}", dpi=400, facecolor="white")
    plt.close(fig)
    print(f"Saved {out / 'fig5_order_log2_row.png'}")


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
        assemble_figure(args.draft_figures, out, row_stem="fig5_order_log2_row", full_stem="fig5_order_log2_complete")
        print(f"Saved {out / 'fig5_order_log2_complete.png'}")


if __name__ == "__main__":
    main()
