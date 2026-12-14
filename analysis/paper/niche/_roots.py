"""Shared roots for the niche scripts: --data-root/--results-root, else PSEUDOSPACE_* env vars, else <repo>/data, <repo>/results."""
import argparse
import os
from pathlib import Path

REPO = next(p for p in Path(__file__).resolve().parents if (p / 'pseudospace').is_dir())
_p = argparse.ArgumentParser(add_help=False)
_p.add_argument('--data-root', default=os.environ.get('PSEUDOSPACE_DATA_ROOT', str(REPO / 'data')))
_p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
_a, _ = _p.parse_known_args()
R = str(REPO) + '/'
RES = _a.results_root.rstrip('/') + '/'
D = _a.data_root.rstrip('/') + '/bin2cell/mouse_bundle/02_qc_integration_annotation_composition/checkpoints/'
RR = RES + 'paper_figures/fig3/robustness/aki/reruns/'
OUT = RES + 'paper_figures/supplementary/niche/'
os.makedirs(OUT, exist_ok=True)
