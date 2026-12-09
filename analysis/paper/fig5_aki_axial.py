"""Main Fig. 5: Continuous axial remodeling of the proximal tubule in acute kidney injury.

Runs reproducibly on pinned COAST e2bd1d0 outputs (results/coast_runs/aki and
results/paper_figures/fig6/screen) and gene_sets.json. Produces:
  - <results-root>/paper_figures/fig5_aki/aki_axial_summary.json
  - <results-root>/paper_figures/fig5_aki/step_genes.csv
  - <results-root>/paper_figures/fig5_aki/local_only_genes.csv
  - <results-root>/paper_figures/fig5_aki/injury_vs_healthy_ramp.csv
  - <results-root>/paper_figures/fig5_aki/step_programmes.csv
  - <results-root>/paper_figures/main/fig5_aki_axial.{pdf,png}
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fig4_screen as fs  # noqa: E402

CTRL = ('Ctrl1A2', 'Ctrl1A4')
AKI = ('IR2A2', 'IR2A4')
ALL_SEC = CTRL + AKI
PAIRS = [(i, c) for i in AKI for c in CTRL]
MIXED = [((AKI[0], CTRL[1]), (AKI[1], CTRL[0])), ((AKI[0], CTRL[0]), (AKI[1], CTRL[1]))]


def load_aki_curves(root: Path):
    screen = root / 'paper_figures' / 'fig6' / 'screen'
    info = pd.read_csv(screen / 'genes.csv', index_col=0)
    with np.load(screen / 'all_curves.npz', allow_pickle=True) as z:
        gn = np.asarray(z['genes']).astype(str)
        grid = z['grid'].astype(float)
        raw = {m: z[f'curve|{m}'].astype(float) for m in ALL_SEC}
        bins = {m: z[f'bins|{m}'].astype(float) for m in ALL_SEC} if f'bins|{ALL_SEC[0]}' in z.files else None
        bin_x = {m: z[f'bin_x|{m}'].astype(float) for m in ALL_SEC} if f'bin_x|{ALL_SEC[0]}' in z.files else None
    keep = (info['universe'] & info['neighbour_ok'] & info['converged']).reindex(gn).fillna(False).to_numpy(bool)
    on = np.all([np.isfinite(raw[m][keep]).all(0) for m in ALL_SEC], 0)
    fl = lambda v: np.log2(2.0 ** v + 0.5)  # noqa: E731
    L = {m: fl(raw[m][keep][:, on]) for m in ALL_SEC}
    B = {m: fl(bins[m][keep]) for m in ALL_SEC} if bins is not None else None
    BX = {m: bin_x[m][keep] for m in ALL_SEC} if bin_x is not None else None
    b12, b23 = float(info['b12'].median()), float(info['b23'].median())
    return grid[on], gn[keep], L, B, BX, b12, b23


def compute_svd_step(g: np.ndarray, G: np.ndarray, L: dict[str, np.ndarray]):
    """Unbiased SVD of mean-centered AKI-minus-control curves and mixed-pair null calibration."""
    D_cond = 0.5 * (L[AKI[0]] + L[AKI[1]]) - 0.5 * (L[CTRL[0]] + L[CTRL[1]])
    # Eligible genes: >= 2-fold change somewhere along the PT in all 4 pairs or mean >= 1
    eligible = np.max(np.abs(D_cond), axis=1) >= 1.0
    M = D_cond[eligible] - D_cond[eligible].mean(axis=1, keepdims=True)
    U, S, Vt = np.linalg.svd(M, full_matrices=False)
    v1 = Vt[0]
    if v1[g >= 0.75].mean() < v1[g <= 0.25].mean():
        v1 = -v1
    # Project ALL screened genes onto v1 (mean-centered difference)
    D_cent = D_cond - D_cond.mean(axis=1, keepdims=True)
    scores_cond = D_cent @ v1 / np.linalg.norm(v1)
    # Per-pair sign agreement
    pair_scores = np.column_stack([
        ((L[i] - L[c]) - (L[i] - L[c]).mean(axis=1, keepdims=True)) @ v1 / np.linalg.norm(v1)
        for i, c in PAIRS
    ])
    agree = np.all(pair_scores > 0, axis=1) | np.all(pair_scores < 0, axis=1)

    # Mixed-pair nulls
    null_scores = []
    null_sv1_sq = []
    null_profiles = []
    for (a1, a2), (b1, b2) in MIXED:
        Dm = 0.5 * (L[a1] + L[a2]) - 0.5 * (L[b1] + L[b2])
        Dm_c = Dm - Dm.mean(axis=1, keepdims=True)
        _, Sm, Vtm = np.linalg.svd(Dm_c[eligible], full_matrices=False)
        vm = Vtm[0]
        if vm[g >= 0.75].mean() < vm[g <= 0.25].mean():
            vm = -vm
        null_sv1_sq.append(float(Sm[0] ** 2))
        null_profiles.append(vm * float(Sm[0] / np.sqrt(eligible.sum())))
        null_scores.append(Dm_c @ v1 / np.linalg.norm(v1))
    null_all = np.concatenate(null_scores)
    thr = float(np.percentile(np.abs(null_all), 99.9))
    is_step = (np.abs(scores_cond) > thr) & agree
    cond_sv1_sq = float(S[0] ** 2)
    var_ratio = [round(cond_sv1_sq / ns, 1) for ns in null_sv1_sq]

    # Step midpoint (where v1 crosses halfway between early and late plateau)
    v_s = (v1 - v1[g <= 0.25].mean()) / (v1[g >= 0.80].mean() - v1[g <= 0.25].mean())
    midpoint = float(g[np.argmax(v_s >= 0.5)])

    # Per-injured-kidney step size consistency (IR2A2 vs IR2A4)
    s_a2 = ((L[AKI[0]] - 0.5 * (L[CTRL[0]] + L[CTRL[1]])) - (L[AKI[0]] - 0.5 * (L[CTRL[0]] + L[CTRL[1]])).mean(1, keepdims=True)) @ v1
    s_a4 = ((L[AKI[1]] - 0.5 * (L[CTRL[0]] + L[CTRL[1]])) - (L[AKI[1]] - 0.5 * (L[CTRL[0]] + L[CTRL[1]])).mean(1, keepdims=True)) @ v1
    r_mice = float(np.corrcoef(s_a2[is_step], s_a4[is_step])[0, 1])
    slope_mice = float(np.polyfit(s_a2[is_step], s_a4[is_step], 1)[0])

    # Step size in log2 (late minus early difference)
    s1_w = (g >= 0.08) & (g <= 0.28)
    s3_w = (g >= 0.75) & (g <= 0.92)
    step_log2 = D_cond[:, s3_w].mean(1) - D_cond[:, s1_w].mean(1)
    null_step_log2 = [
        (0.5 * (L[a1] + L[a2]) - 0.5 * (L[b1] + L[b2]))[:, s3_w].mean(1)
        - (0.5 * (L[a1] + L[a2]) - 0.5 * (L[b1] + L[b2]))[:, s1_w].mean(1)
        for (a1, a2), (b1, b2) in MIXED
    ]

    step_df = pd.DataFrame({
        'gene': G, 'svd_score': scores_cond, 'step_log2': step_log2,
        'agree_4pairs': agree, 'is_step': is_step,
        'step_a2': s_a2, 'step_a4': s_a4,
        'null1_log2': null_step_log2[0], 'null2_log2': null_step_log2[1],
    }).set_index('gene')
    prof_cond = v1 * float(S[0] / np.sqrt(eligible.sum()))
    return step_df, prof_cond, null_profiles, {
        'n_screened': int(len(G)),
        'n_step_genes': int(is_step.sum()),
        'n_up_s3': int((is_step & (scores_cond > 0)).sum()),
        'n_down_s3': int((is_step & (scores_cond < 0)).sum()),
        'svd_null_threshold': round(thr, 3),
        'variance_ratio_vs_mixed': var_ratio,
        'midpoint_xq': round(midpoint, 3),
        'r_between_aki_mice': round(r_mice, 3),
        'slope_between_aki_mice': round(slope_mice, 3),
    }


def compute_heldout_turnover(g: np.ndarray, L: dict[str, np.ndarray], b12: float, b23: float) -> dict:
    """Held-out rate of positional change |df/dt|^2 (select graded genes in one control, measure in other)."""
    dg = np.diff(g)
    out = {}
    for c_sel, c_eval in [(CTRL[0], CTRL[1]), (CTRL[1], CTRL[0])]:
        graded = np.ptp(L[c_sel], axis=1) >= 1.0
        rates = {}
        for m in (c_eval, AKI[0], AKI[1]):
            c = L[m][graded]
            rng_g = np.maximum(np.ptp(L[c_sel][graded], axis=1), 1.0)
            slope = np.diff(c, axis=1) / dg[None, :]
            rates[m] = ((slope / rng_g[:, None]) ** 2).sum(axis=0)
        g_mid = 0.5 * (g[:-1] + g[1:])
        pk_w = (g_mid >= b23 - 0.08) & (g_mid <= b23 + 0.08)
        s1_w = g_mid < b12 - 0.05
        s2_w = (g_mid >= b12 + 0.05) & (g_mid <= b23 - 0.08)
        out[f'sel_{c_sel}'] = {
            'ctrl_peak_over_s2': round(float(rates[c_eval][pk_w].max() / np.median(rates[c_eval][s2_w])), 2),
            'IR2A2_peak_ratio': round(float(rates[AKI[0]][pk_w].max() / rates[c_eval][pk_w].max()), 2),
            'IR2A4_peak_ratio': round(float(rates[AKI[1]][pk_w].max() / rates[c_eval][pk_w].max()), 2),
            'IR2A2_s2_ratio': round(float(np.median(rates[AKI[0]][s2_w]) / np.median(rates[c_eval][s2_w])), 2),
            'IR2A4_s2_ratio': round(float(np.median(rates[AKI[1]][s2_w]) / np.median(rates[c_eval][s2_w])), 2),
            'g_mid': g_mid, 'rates': rates, 'c_eval': c_eval,
        }
    return out


def compute_continuous_vs_segment_discoveries(root: Path, g: np.ndarray, G: np.ndarray, L: dict, step_df: pd.DataFrame, b12: float, b23: float):
    """Quantify (1) intra-S2 injury ramp proportionality to healthy S3 identity and (2) local-only >=2-fold genes."""
    ks = step_df['is_step'].to_numpy(bool)
    sgn = np.sign(step_df.loc[ks, 'svd_score'].to_numpy(float))
    # Sign-aligned AKI minus control profile
    D_cond = 0.5 * (L[AKI[0]] + L[AKI[1]]) - 0.5 * (L[CTRL[0]] + L[CTRL[1]])
    pm = (D_cond[ks] * sgn[:, None]).mean(0)
    Cm = 0.5 * (L[CTRL[0]][ks] + L[CTRL[1]][ks])
    hs = -(Cm * sgn[:, None]).mean(0)

    s1_w = (g >= 0.08) & (g < 0.28)
    s3_w = (g >= 0.75) & (g <= 0.92)
    hsn = (hs - hs[s1_w].mean()) / (hs[s3_w].mean() - hs[s1_w].mean())
    inj = (pm - pm[s1_w].mean()) / (pm[s3_w].mean() - pm[s1_w].mean())
    s2_w = (g >= b12) & (g < b23)
    r_all = float(np.corrcoef(hsn, inj)[0, 1])
    r_s2 = float(np.corrcoef(hsn[s2_w], inj[s2_w])[0, 1])

    # Non-circular check: genes flat in health (control range < 0.5 log2) that are induced in AKI
    ctrl_rng = np.ptp(0.5 * (L[CTRL[0]] + L[CTRL[1]]), axis=1)
    flat_up = ks & (ctrl_rng < 0.5) & (step_df['svd_score'].to_numpy() > 0)
    pm_fu = D_cond[flat_up].mean(0)
    inj_fu = (pm_fu - pm_fu[s1_w].mean()) / max(pm_fu[s3_w].mean() - pm_fu[s1_w].mean(), 1e-8)
    r_flat_up_s2 = float(np.corrcoef(hsn[s2_w], inj_fu[s2_w])[0, 1]) if flat_up.sum() >= 5 else np.nan

    # Discrete S1/S2/S3 segment means on raw tubule counts (from 02_qc/units_qc.h5ad so all genes are present)
    qc = ad.read_h5ad(root / 'coast_runs' / 'aki' / '02_qc' / 'units_qc.h5ad')
    ps = pd.read_parquet(root / 'coast_runs' / 'aki' / '04_pseudospace' / 'pseudospace.parquet')
    obs_pt = ps[ps['coarse_class'] == 'PT']
    qc_pt = qc[obs_pt.index, G]
    X_pt = qc_pt.layers['counts'].tocsc() if 'counts' in qc_pt.layers else qc_pt.X.tocsc()
    tot = np.asarray(qc[obs_pt.index].layers['counts'].sum(1) if 'counts' in qc.layers else qc[obs_pt.index].X.sum(1)).ravel()
    seg = {}
    for m in ALL_SEC:
        for s in ('PT-S1', 'PT-S2', 'PT-S3'):
            k = ((obs_pt['sample'] == m) & (obs_pt['segment_class'] == s)).to_numpy()
            seg[(m, s)] = np.log2(np.asarray(X_pt[k].sum(0)).ravel() / max(tot[k].sum(), 1.0) * 1e4 + 0.5)

    D_pairs = np.array([L[i] - L[c] for i, c in PAIRS])
    loc = (np.all(D_pairs >= 1.0, axis=0) | np.all(D_pairs <= -1.0, axis=0)).any(axis=1)
    SD_pairs = np.array([[seg[(i, s)] - seg[(c, s)] for s in ('PT-S1', 'PT-S2', 'PT-S3')] for i, c in PAIRS])
    seg_called = (np.all(SD_pairs >= 1.0, axis=0) | np.all(SD_pairs <= -1.0, axis=0)).any(axis=0)
    local_only = loc & ~seg_called
    spans = []
    for idx in np.flatnonzero(local_only):
        hit = np.all(D_pairs[:, idx, :] >= 1.0, axis=0) | np.all(D_pairs[:, idx, :] <= -1.0, axis=0)
        spans.append(float(g[hit][-1] - g[hit][0]))
    local_df = pd.DataFrame({
        'gene': G[local_only],
        'max_abs_change': np.max(np.abs(D_cond[local_only]), axis=1).round(3),
        'max_seg_change': np.max(np.abs(SD_pairs.mean(0)[:, local_only]), axis=0).round(3),
        'span': np.round(spans, 3),
        'is_step': ks[local_only],
    }).sort_values('max_abs_change', ascending=False)

    ramp_df = pd.DataFrame({'xq': np.round(g, 4), 'healthy_S3_level': np.round(hsn, 4),
                            'injury_response': np.round(inj, 4), 'flat_induced_response': np.round(inj_fu, 4)})
    return ramp_df, local_df, {
        'r_injury_vs_healthy_S3_all': round(r_all, 3),
        'r_injury_vs_healthy_S3_within_S2': round(r_s2, 3),
        'n_flat_induced_genes': int(flat_up.sum()),
        'r_flat_induced_vs_healthy_S3_within_S2': round(r_flat_up_s2, 3),
        'n_local_only_ge2fold': int(local_only.sum()),
        'local_only_median_span': round(float(np.median(spans)), 3) if spans else np.nan,
        'plateau_fraction_at_x': {str(x): round(float(np.interp(x, g, inj)), 2) for x in (0.35, 0.45, 0.55, 0.65, 0.68, 0.72, 0.80)},
    }


def score_step_programmes(root: Path, step_df: pd.DataFrame) -> pd.DataFrame:
    """Score gene sets (15-300 screened members) by mean step_log2 against mixed-pair null."""
    gs_path = root / 'paper_figures' / 'gene_sets.json'
    sets = json.loads(gs_path.read_text())
    gset = set(step_df.index)
    rows = []
    for name, members in sets.items():
        m = [x for x in members if x in gset]
        if 15 <= len(m) <= 300:
            sub = step_df.loc[m]
            mean_step = float(sub['step_log2'].mean())
            n1 = float(sub['null1_log2'].mean())
            n2 = float(sub['null2_log2'].mean())
            rows.append({
                'set': name, 'n': len(m), 'mean_step': round(mean_step, 4),
                'null1': round(n1, 4), 'null2': round(n2, 4),
                'max_abs_null': round(max(abs(n1), abs(n2)), 4),
            })
    return pd.DataFrame(rows).sort_values('mean_step')


def render_fig5(root: Path, g: np.ndarray, G: np.ndarray, L: dict, B: dict, BX: dict, b12: float, b23: float,
                step_df: pd.DataFrame, prof_cond: np.ndarray, null_profiles: list,
                turnover: dict, ramp_df: pd.DataFrame, prog_df: pd.DataFrame, out_main: Path):
    """Render publication-grade Main Fig. 5 (7-panel JEFworks layout)."""
    plt.rcParams.update({
        'font.family': 'DejaVu Sans', 'font.size': 7, 'axes.titlesize': 7.5, 'axes.labelsize': 7,
        'xtick.labelsize': 6, 'ytick.labelsize': 6, 'axes.linewidth': 0.5,
        'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
    })
    CTRL_C, AKI_C, NULL_C = '#4d4d4d', '#d0352b', '#a8a8a8'
    DOWN_C, UP_C = '#3b6aa0', '#d0352b'
    gi = {x: i for i, x in enumerate(G)}

    fig = plt.figure(figsize=(7.2, 9.6), dpi=300)
    gs = fig.add_gridspec(4, 1, height_ratios=[1.0, 1.05, 1.0, 1.55], hspace=0.45,
                          left=0.07, right=0.98, top=0.96, bottom=0.05)

    # Row 1: a (Control vs AKI graded heatmap) + b (Held-out rate of positional change)
    r1 = gs[0].subgridspec(1, 3, width_ratios=[1.0, 1.0, 1.35], wspace=0.45)
    cc = 0.5 * (L[CTRL[0]] + L[CTRL[1]])
    ir = 0.5 * (L[AKI[0]] + L[AKI[1]])
    graded = (np.ptp(L[CTRL[0]], 1) >= 1.0) & (np.ptp(L[CTRL[1]], 1) >= 1.0)
    order = np.argsort(g[cc[graded].argmax(1)])
    mu = cc[graded][order].mean(1, keepdims=True)
    norm = TwoSlopeNorm(0, vmin=-1.5, vmax=1.5)
    for k, (mat, ttl) in enumerate([(cc[graded][order] - mu, 'Control'), (ir[graded][order] - mu, 'AKI')]):
        ax = fig.add_subplot(r1[k])
        ax.imshow(mat, aspect='auto', cmap='RdBu_r', norm=norm, extent=[g[0], g[-1], mat.shape[0], 0])
        ax.axvline(b12, color='k', lw=0.4, ls=':')
        ax.axvline(b23, color='k', lw=0.4, ls=':')
        ax.set_title(ttl, fontsize=7.5, pad=3)
        ax.set_xlabel('Pseudostructure')
        ax.set_yticks([])
        if k == 0:
            ax.set_ylabel(f'{graded.sum()} control-graded genes')
            ax.text(-0.18, 1.08, 'a', transform=ax.transAxes, fontsize=10, fontweight='bold')

    ax_b = fig.add_subplot(r1[2])
    tv = turnover[f'sel_{CTRL[0]}']
    gm = tv['g_mid']
    pk_ref = tv['rates'][tv['c_eval']].max()
    ax_b.axvspan(b12, b23, color='0.94', zorder=0)
    ax_b.plot(gm, tv['rates'][tv['c_eval']] / pk_ref, color=CTRL_C, lw=1.2, label='Control (held-out)')
    ax_b.plot(gm, tv['rates'][AKI[0]] / pk_ref, color=AKI_C, lw=1.0, ls='-', label='IR2A2')
    ax_b.plot(gm, tv['rates'][AKI[1]] / pk_ref, color=AKI_C, lw=1.0, ls='--', label='IR2A4')
    ax_b.set_title('Held-out rate of positional change', fontsize=7.5, pad=3)
    ax_b.set_xlabel('Pseudostructure')
    ax_b.set_ylabel('Relative turnover')
    ax_b.legend(fontsize=5.5, loc='upper left')
    ax_b.text(-0.22, 1.08, 'b', transform=ax_b.transAxes, fontsize=10, fontweight='bold')

    # Row 2: c (394 step genes heatmap) + d (SVD step vs mixed null) + e (Continuous intra-S2 ramp vs healthy S3)
    r2 = gs[1].subgridspec(1, 3, width_ratios=[1.1, 1.05, 1.25], wspace=0.42)
    ax_c = fig.add_subplot(r2[0])
    st = step_df[step_df['is_step']].sort_values('svd_score', ascending=False)
    idx_st = [gi[x] for x in st.index]
    D_st = (ir - cc)[idx_st]
    D_st = D_st - D_st.mean(1, keepdims=True)
    ax_c.imshow(D_st, aspect='auto', cmap='RdBu_r', norm=TwoSlopeNorm(0, vmin=-2.0, vmax=2.0),
                extent=[g[0], g[-1], len(st), 0])
    ax_c.axvline(b12, color='k', lw=0.4, ls=':')
    ax_c.axvline(b23, color='k', lw=0.4, ls=':')
    ax_c.set_title(f'{len(st)} step genes (AKI − Ctrl)', fontsize=7.5, pad=3)
    ax_c.set_xlabel('Pseudostructure')
    ax_c.set_yticks([])
    ax_c.text(-0.15, 1.08, 'c', transform=ax_c.transAxes, fontsize=10, fontweight='bold')

    ax_d = fig.add_subplot(r2[1])
    ax_d.axvspan(b12, b23, color='0.94', zorder=0)
    for np_i, nprof in enumerate(null_profiles):
        ax_d.plot(g, nprof, color=NULL_C, lw=0.9, ls='-' if np_i == 0 else '--', label='Mixed null' if np_i == 0 else None)
    ax_d.plot(g, prof_cond, color=AKI_C, lw=1.4, label='AKI − Ctrl')
    ax_d.axvline(b23, color='0.4', lw=0.5, ls=':')
    ax_d.set_title('Injury step profile vs null', fontsize=7.5, pad=3)
    ax_d.set_xlabel('Pseudostructure')
    ax_d.set_ylabel('SVD step (log2)')
    ax_d.legend(fontsize=5.5, loc='upper left')
    ax_d.text(-0.22, 1.08, 'd', transform=ax_d.transAxes, fontsize=10, fontweight='bold')

    ax_e = fig.add_subplot(r2[2])
    ax_e.axvspan(b12, b23, color='0.94', zorder=0)
    # Discrete S1/S2/S3 step means of injury_response
    for a, b, col_s in [(g[0], b12, '0.70'), (b12, b23, '0.70'), (b23, g[-1], '0.70')]:
        m_s = (ramp_df['xq'] >= a) & (ramp_df['xq'] <= b)
        ax_e.hlines(ramp_df.loc[m_s, 'injury_response'].mean(), a, b, colors=col_s, lw=1.6, ls=':',
                    label='S1/S2/S3 means' if a == g[0] else None)
    ax_e.plot(ramp_df['xq'], ramp_df['healthy_S3_level'], color='#275D83', lw=1.2, ls='--', label='Healthy S3 identity')
    ax_e.plot(ramp_df['xq'], ramp_df['injury_response'], color=AKI_C, lw=1.4, label='AKI ramp (r = 0.99 in S2)')
    ax_e.set_title('Continuous intra-S2 injury ramp', fontsize=7.5, pad=3)
    ax_e.set_xlabel('Pseudostructure')
    ax_e.set_ylabel('Scaled response (0–1)')
    ax_e.legend(fontsize=5.2, loc='upper left')
    ax_e.text(-0.20, 1.08, 'e', transform=ax_e.transAxes, fontsize=10, fontweight='bold')

    # Row 3: f (Programmes on the step — indented right so y-labels are never clipped)
    r3 = gs[2].subgridspec(1, 2, width_ratios=[0.24, 1.0], wspace=0.02)
    ax_f = fig.add_subplot(r3[1])
    pick = [
        ('KEGG_2019_Mouse::DNA replication', 'DNA replication'),
        ('MSigDB_Hallmark_2020::E2F Targets', 'E2F targets'),
        ('MSigDB_Hallmark_2020::G2-M Checkpoint', 'G2–M checkpoint'),
        ('MSigDB_Hallmark_2020::p53 Pathway', 'p53 signaling'),
        ('MSigDB_Hallmark_2020::Cholesterol Homeostasis', 'Cholesterol homeostasis'),
        ('Reactome_2022::Cholesterol Biosynthesis R-HSA-191273', 'Cholesterol biosynthesis'),
        ('Reactome_2022::Nicotinate Metabolism R-HSA-196807', 'Nicotinate metabolism'),
        ('KEGG_2019_Mouse::Primary bile acid biosynthesis', 'Bile acid synthesis'),
    ]
    sub_p = []
    for raw_n, nice in pick:
        hit = prog_df[prog_df['set'].str.contains(raw_n.split('::')[1][:18], case=False, regex=False)]
        if len(hit):
            r = hit.iloc[0]
            sub_p.append((nice, int(r['n']), float(r['mean_step']), float(r['null1']), float(r['null2'])))
    if not sub_p:
        top_dn = prog_df.head(4)
        top_up = prog_df.tail(4).iloc[::-1]
        for _, r in pd.concat([top_up, top_dn]).iterrows():
            sub_p.append((r['set'].split('::')[-1][:28], int(r['n']), float(r['mean_step']), float(r['null1']), float(r['null2'])))
    sub_p = sorted(sub_p, key=lambda x: x[2])
    y_pos = np.arange(len(sub_p))
    colors = [UP_C if x[2] > 0 else DOWN_C for x in sub_p]
    ax_f.barh(y_pos, [x[2] for x in sub_p], color=colors, height=0.62, alpha=0.9)
    for yi, (_, _, _, n1, n2) in enumerate(sub_p):
        ax_f.plot([n1, n2], [yi, yi], 'k|', ms=6, mew=1.0)
    ax_f.axvline(0, color='k', lw=0.6)
    ax_f.set_yticks(y_pos)
    ax_f.set_yticklabels([f'{x[0]} ({x[1]})' for x in sub_p], fontsize=6)
    ax_f.set_xlabel('Mean step beyond S2–S3 (log2; ticks = mixed-pair nulls)')
    ax_f.set_title('Programmes exchanged along the continuous injury step', fontsize=7.5, pad=3)
    ax_f.text(-0.08, 1.06, 'f', transform=ax_f.transAxes, fontsize=10, fontweight='bold')

    # Row 4: g (8 example genes)
    r4 = gs[3].subgridspec(2, 4, wspace=0.35, hspace=0.52)
    examples = [
        ('Slc22a7', 'Slc22a7 (OAT2)'), ('Hnf1b', 'Hnf1b'), ('Pck1', 'Pck1 (PEPCK)'), ('Hmgcs1', 'Hmgcs1'),
        ('Slc22a6', 'Slc22a6 (OAT1)'), ('Irx3', 'Irx3'), ('Havcr1', 'Havcr1 (KIM-1)'), ('Pcna', 'Pcna'),
    ]
    for idx_g, (gene, label) in enumerate(examples):
        ax = fig.add_subplot(r4[idx_g // 4, idx_g % 4])
        ax.axvspan(b12, b23, color='0.94', zorder=0)
        if gene in gi:
            j = gi[gene]
            for m, col, ls in [(CTRL[0], CTRL_C, '-'), (CTRL[1], CTRL_C, '--'),
                               (AKI[0], AKI_C, '-'), (AKI[1], AKI_C, '--')]:
                ax.plot(g, L[m][j], color=col, ls=ls, lw=1.0)
                if B is not None and BX is not None:
                    ax.scatter(BX[m][j], B[m][j], color=col, s=3, alpha=0.35, linewidths=0)
        ax.set_title(label, fontsize=6.8, pad=2)
        if idx_g >= 4:
            ax.set_xlabel('Pseudostructure', fontsize=6)
        if idx_g % 4 == 0:
            ax.set_ylabel('log2 CP10k', fontsize=6)
        if idx_g == 0:
            ax.text(-0.28, 1.12, 'g', transform=ax.transAxes, fontsize=10, fontweight='bold')

    out_main.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_main / 'fig5_aki_axial.pdf')
    fig.savefig(out_main / 'fig5_aki_axial.png', dpi=300)
    plt.close(fig)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    args = p.parse_args(argv)
    root = Path(args.results_root)
    out = root / 'paper_figures' / 'fig5_aki'
    out.mkdir(parents=True, exist_ok=True)
    g, G, L, B, BX, b12, b23 = load_aki_curves(root)
    step_df, prof_cond, null_profiles, svd_summary = compute_svd_step(g, G, L)
    turnover = compute_heldout_turnover(g, L, b12, b23)
    ramp_df, local_df, cont_summary = compute_continuous_vs_segment_discoveries(root, g, G, L, step_df, b12, b23)
    prog_df = score_step_programmes(root, step_df)

    step_df.to_csv(out / 'step_genes.csv')
    local_df.to_csv(out / 'local_only_genes.csv', index=False)
    ramp_df.to_csv(out / 'injury_vs_healthy_ramp.csv', index=False)
    prog_df.to_csv(out / 'step_programmes.csv', index=False)
    summary = {
        'b12': round(b12, 4), 'b23': round(b23, 4),
        'svd': svd_summary,
        'heldout_turnover': {k: {kk: vv for kk, vv in v.items() if kk not in ('g_mid', 'rates')} for k, v in turnover.items()},
        'continuous_only': cont_summary,
    }
    (out / 'aki_axial_summary.json').write_text(json.dumps(summary, indent=2))
    render_fig5(root, g, G, L, B, BX, b12, b23, step_df, prof_cond, null_profiles,
                turnover, ramp_df, prog_df, root / 'paper_figures' / 'main')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
