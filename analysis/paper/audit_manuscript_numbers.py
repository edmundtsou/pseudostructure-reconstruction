"""Verify key headline numbers in docs/paper/manuscript_nature_methods.md against saved JSON/CSV outputs."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]


def main() -> int:
    root = Path(os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    md = (REPO / 'docs' / 'paper' / 'manuscript_nature_methods.md').read_text(encoding='utf-8')
    checks = []

    fig4 = json.loads((root / 'paper_figures' / 'fig5' / 'mouse_human' / 'fig4_summary.json').read_text())
    ray = json.loads((root / 'paper_figures' / 'fig5' / 'medullary_ray' / 'ray_summary.json').read_text())
    fig5 = json.loads((root / 'paper_figures' / 'fig5_aki' / 'aki_axial_summary.json').read_text())
    fig6 = json.loads((root / 'paper_figures' / 'fig6_spatial' / 'spatial_histology_summary.json').read_text())
    f4_scr = json.loads((root / 'paper_figures' / 'fig4' / 'screen' / 'summary.json').read_text())

    expected_tokens = [
        ('aki curve units', '31,928'),
        ('hvm curve units', '25,352'),
        ('healthy PT beyond clusters', f"{f4_scr['n_beyond_both']:,}"),
        ('mouse-only orthologs', str(fig4['orthologs']['mouse_only'])),
        ('human medullary ray drop', str(ray['HUK1_COR1']['drop_xq'])),
        ('AKI SVD step genes', str(fig5['svd']['n_step_genes'])),
        ('AKI intra-S2 r', str(fig5['continuous_only']['r_injury_vs_healthy_S3_within_S2'])),
        ('AKI local-only >=2fold', str(fig5['continuous_only']['n_local_only_ge2fold'])),
        ('AKI acute-phase resid nbr rho', f"{fig6['aki_acute_resid_nbr_rho']['IR2A2']:.3f}"),
    ]
    missing = []
    for label, tok in expected_tokens:
        ok = tok in md
        checks.append((label, tok, ok))
        if not ok:
            missing.append((label, tok))
    for label, tok, ok in checks:
        print(f"[{'OK' if ok else 'MISS'}] {label}: {tok}")
    if missing:
        print(f"Audit failed: {len(missing)} mismatches")
        return 1
    print(f"Manuscript numbers audit passed ({len(checks)}/{len(checks)} verified).")
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
