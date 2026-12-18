"""Mouse-human figure, transition row: the human PT changes in two bursts near the two mouse positions, but few of the
genes that change in mouse change in human. Figure: fig5_transitions_figure.py.

  rates        squared log2 change per step along the PT over all screened orthologs, cross-validated over tubules
               (pseudospace.transition_rate): read depth and gene choice cannot shape the curve
  similarity   de-noised cosine between the change at a mouse burst and the change at a human burst (1 = the same genes
               by proportional amounts; two sections of one species give 1 by construction). The change of a burst
               runs from [p - 0.15, p - 0.05) to [p + 0.05, p + 0.15), p the species' local rate maximum
  repeated     how much of each mouse burst the human repeats at each of its own: slopes of the human change on the two
               mouse changes fitted together, from products across sections (1 = the human repeats all of it)
  genes        per-gene change at each burst; a call needs |log2| >= 0.5 with the same sign in both sections of the
               species, (a) on the published axis, (b) on the gene-half axes that did not use the gene (Fig. 3
               reruns, five splits) and (c) between before and after units matched for library and mitochondrial share
  variants     the same numbers on axes fitted to each species alone, held-out axes, depth and mitochondrial halves,
               shifted windows, without the strongest genes, and from S1/S2/S3 labels instead of position

Two mouse kidneys and two sections of one human donor: intervals resample tubules, not animals. Run
fig5_transition_fits.py first.

  python analysis/paper/fig5_transitions.py
Writes <results-root>/paper_figures/fig5/transitions/{rates,similarity,genes}.csv and summary.json.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO), str(Path(__file__).resolve().parent)]
import fig4_screen as fs  # noqa: E402
from pseudospace.transition_rate import (change_vector, crossvalidated_rate, denoised_similarity,  # noqa: E402
                                         pooled_profile)

MOUSE, HUMAN = ('Ctrl1A2', 'Ctrl1A4'), ('HUK1_COR1', 'HUK1_MED1')
SECTIONS, SPECIES = MOUSE + HUMAN, {'mouse': MOUSE, 'human': HUMAN}
CENTERS = np.round(np.arange(0.15, 0.901, 0.025), 3)
WIDTH, NEAR, FAR = 0.1, 0.05, 0.15
SEARCH = {'first': (0.2, 0.5), 'second': (0.55, 0.85)}
TROUGH = (0.45, 0.55)
N_BOOT, N_PERM, N_MATCH, N_SPLITS = 500, 200, 20, 5
MIN_CHANGE = 0.5
GENE_HALF_ARM = 4   # fig3_robustness.ARM_ID['gene_half']


def load(root: Path):
    import anndata as ad

    ps = pd.read_parquet(root / 'coast_runs/hvm/04_pseudospace/pseudospace.parquet')
    ps = ps[ps['coarse_class'] == 'PT']
    a = ad.read_h5ad(root / 'coast_runs/hvm/02_qc/units_qc.h5ad')[ps.index]
    counts = a.layers['counts'].tocsr()
    mt = a.var['mt'].to_numpy(bool)
    total = np.asarray(counts.sum(1)).ravel()
    library = np.asarray(counts[:, ~mt].sum(1)).ravel()
    info = pd.read_csv(root / 'paper_figures/fig5/screen/genes.csv', index_col=0)
    genes = info.index[info['screened'].astype(bool)]
    units = pd.DataFrame({'sample': ps['sample'].astype(str), 'label': ps['segment_class'].astype(str),
                          'raw': ps['pseudospace'].astype(float), 'library': library.astype(float),
                          'mito': 1 - library / total}, index=ps.index)
    units['x'] = fs.quantile_axis(units['raw'].to_numpy(), units['sample'].isin(MOUSE).to_numpy())
    pool = a.var_names[~a.var['exclude_from_harmony_hvg'].to_numpy(bool)].to_numpy(str)
    return units, counts[:, a.var_names.get_indexer(genes)].toarray().astype(np.float32), np.asarray(genes, str), pool


def withheld_axes(root: Path, units, genes, pool):
    """Yields (quantile axis, indices of the genes that axis never used) for the ten gene-half reruns of Fig. 3."""
    mouse = units['sample'].isin(MOUSE).to_numpy()
    for split in range(N_SPLITS):
        perm = np.random.default_rng([GENE_HALF_ARM, split]).permutation(len(pool))   # as fig3_robustness.perturb
        cut = len(pool) // 2
        for half, offered in (('A', perm[:cut]), ('B', perm[cut:])):
            t = pd.read_parquet(root / f'paper_figures/fig3/robustness/hvm/reruns/gene_half_s{split}_{half}.parquet')
            t = t['t'].reindex(units.index).to_numpy(float)
            ok = np.isfinite(t)
            x = np.full(len(units), np.nan)
            x[ok] = fs.quantile_axis(t[ok], mouse[ok])
            yield x, np.flatnonzero(~np.isin(genes, pool[offered]))


def rates(x, units, counts, keep=None) -> pd.DataFrame:
    keep = np.isfinite(x) if keep is None else keep & np.isfinite(x)
    out = {}
    for s in SECTIONS:
        k = keep & (units['sample'] == s).to_numpy()
        out[s] = crossvalidated_rate(counts[k], units['library'].to_numpy()[k], x[k], CENTERS, WIDTH)
    return pd.DataFrame(out, index=pd.Index(CENTERS, name='position'))


def peaks(rate: pd.DataFrame) -> dict:
    """Highest local maximum of each species' mean rate inside each search range (a range edge does not count)."""
    out = {}
    for name, secs in SPECIES.items():
        m = rate[list(secs)].mean(axis=1)
        top = m[(m > m.shift(1)) & (m >= m.shift(-1))]
        out[name] = {b: float(top[(top.index >= lo) & (top.index <= hi)].idxmax()) for b, (lo, hi) in SEARCH.items()}
    return out


def windows(p: float, shift: float = 0.0):
    return (p + shift - FAR, p + shift - NEAR), (p + shift + NEAR, p + shift + FAR)


def changes(x, units, counts, peak, rng=None, shift: float = 0.0) -> dict:
    out = {}
    for sp, secs in SPECIES.items():
        for s in secs:
            k = (units['sample'] == s).to_numpy() & np.isfinite(x)
            for b in SEARCH:
                out[s, b] = change_vector(counts[k], units['library'].to_numpy()[k], x[k],
                                          *windows(peak[sp][b], shift), rng=rng)
    return out


def similarity(d: dict, genes=slice(None)) -> dict:
    pair = lambda secs, b: [d[s, b][genes] for s in secs]  # noqa: E731
    return {f'mouse {a} ~ human {b}': denoised_similarity(pair(MOUSE, a), pair(HUMAN, b)) for a in SEARCH for b in SEARCH}


def repeated(d: dict) -> dict:
    """Slopes of each human change on the first and second mouse change (normal equations from cross-section products)."""
    cross = lambda a, b: (d[MOUSE[0], a] @ d[MOUSE[1], b] + d[MOUSE[1], a] @ d[MOUSE[0], b]) / 2  # noqa: E731
    gram = np.array([[cross(a, b) for b in SEARCH] for a in SEARCH])
    out = {}
    for b in SEARCH:
        h = (d[HUMAN[0], b] + d[HUMAN[1], b]) / 2
        slope = np.linalg.solve(gram, [(d[MOUSE[0], a] + d[MOUSE[1], a]) @ h / 2 for a in SEARCH])
        out.update({f'mouse {a} at human {b}': float(v) for a, v in zip(SEARCH, slope)})
    return out


def label_changes(units, counts) -> dict:
    """The bursts read as S2 - S1 and S3 - S2 of the segment labels."""
    out, lab = {}, units['label'].map({'PT-S1': 1.0, 'PT-S2': 2.0, 'PT-S3': 3.0}).to_numpy()
    for s in SECTIONS:
        k = (units['sample'] == s).to_numpy()
        for b, (lo, hi) in {'first': (1, 2), 'second': (2, 3)}.items():
            out[s, b] = change_vector(counts[k], units['library'].to_numpy()[k], lab[k], (lo, lo + 1), (hi, hi + 1))
    return out


def matched_changes(x, units, counts, peak, rng) -> dict:
    """Before and after units drawn to one joint distribution of library and mitochondrial share (3 x 3 strata)."""
    out, lib = {}, units['library'].to_numpy()
    for sp, secs in SPECIES.items():
        for s in secs:
            for b in SEARCH:
                w = windows(peak[sp][b])
                ix = [np.flatnonzero((units['sample'] == s).to_numpy() & (x >= lo) & (x < hi)) for lo, hi in w]
                both = np.concatenate(ix)
                cell = np.zeros(len(units), int)
                for col in ('library', 'mito'):
                    v = units[col].to_numpy()
                    cell = cell * 3 + np.digitize(v, np.quantile(v[both], [1 / 3, 2 / 3]))
                total = 0
                for _ in range(N_MATCH):
                    take = ([], [])
                    for c in range(9):
                        own = [i[cell[i] == c] for i in ix]
                        n = min(map(len, own))
                        for t, o in zip(take, own):
                            t.append(rng.choice(o, n, replace=False))
                    before, after = (np.concatenate(t) for t in take)
                    total = total + pooled_profile(counts, lib, after) - pooled_profile(counts, lib, before)
                out[s, b] = total / N_MATCH
    return out


def calls(d: dict) -> dict:
    """+1 / -1 where both sections of a species change by at least MIN_CHANGE with one sign, else 0."""
    out = {}
    for sp, secs in SPECIES.items():
        for b in SEARCH:
            u, v = (d[s, b] for s in secs)
            out[sp, b] = np.where((np.minimum(abs(u), abs(v)) >= MIN_CHANGE) & (np.sign(u) == np.sign(v)), np.sign(u), 0)
    return out


def permuted_calls(x, units, counts, peak, rng) -> dict:
    """Mean number of calls when before/after membership is shuffled within each section."""
    n = {}
    for _ in range(N_PERM):
        d = {}
        for sp, secs in SPECIES.items():
            for s in secs:
                for b in SEARCH:
                    w = windows(peak[sp][b])
                    ix = [np.flatnonzero((units['sample'] == s).to_numpy() & (x >= lo) & (x < hi)) for lo, hi in w]
                    p = rng.permutation(np.concatenate(ix))
                    lib = units['library'].to_numpy()
                    d[s, b] = pooled_profile(counts, lib, p[len(ix[0]):]) - pooled_profile(counts, lib, p[:len(ix[0])])
        for k, v in calls(d).items():
            n[k] = n.get(k, 0) + np.count_nonzero(v) / N_PERM
    return {f'{sp} {b}': round(v, 2) for (sp, b), v in n.items()}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    root = Path(p.parse_args().results_root)
    out = root / 'paper_figures/fig5/transitions'
    units, counts, genes, pool = load(root)
    x, rng = units['x'].to_numpy(), np.random.default_rng(0)
    R, rows = {'shared axis': rates(x, units, counts)}, []
    record = lambda name, d, g=slice(None): rows.append({'variant': name, **similarity(d, g)})  # noqa: E731

    peak = peaks(R['shared axis'])
    d = changes(x, units, counts, peak)
    record('shared axis', d)
    draws = [changes(x, units, counts, peak, rng) for _ in range(N_BOOT)]
    boot, boot_repeated = pd.DataFrame(map(similarity, draws)), pd.DataFrame(map(repeated, draws))
    interval = lambda b, k: b[k].quantile([0.025, 0.975]).round(3).tolist()  # noqa: E731
    for shift in (-0.03, 0.03):
        record(f'windows shifted {shift:+.2f}', changes(x, units, counts, peak, shift=shift))
    size = np.max([np.abs(np.mean([d[s, b] for s in secs], 0)) for secs in SPECIES.values() for b in SEARCH], 0)
    for n in (25, 100):
        record(f'without the {n} most changing genes', d, np.argsort(-size)[n:])
    matched = matched_changes(x, units, counts, peak, rng)
    record('library and mitochondrial share matched', matched)
    by_label = label_changes(units, counts)
    record('segment labels (S2 - S1, S3 - S2)', by_label)
    for col in ('library', 'mito'):
        med = units.groupby('sample')[col].transform('median').to_numpy()
        R[f'low {col}'] = rates(x, units, counts, units[col].to_numpy() < med)
        R[f'high {col}'] = rates(x, units, counts, units[col].to_numpy() >= med)

    held, seen, held_rate = {k: np.zeros(len(genes)) for k in d}, np.zeros(len(genes)), []
    for xh, g in withheld_axes(root, units, genes, pool):
        r = rates(xh, units, counts[:, g])
        held_rate.append(r / r.sum())
        dh = changes(xh, units, counts[:, g], peak)
        seen[g] += 1
        for k in held:
            held[k][g] += dh[k]
    assert (seen >= N_SPLITS).all()
    held = {k: v / seen for k, v in held.items()}
    R['axes without the gene (mean of 10)'] = sum(held_rate) / len(held_rate)
    record('axes without the gene (mean of five splits)', held)

    xs, agreement = np.full(len(units), np.nan), {}
    for sp, secs in SPECIES.items():
        t = pd.read_parquet(out / f'fits/{sp}_only.parquet')['pseudospace'].reindex(units.index).to_numpy(float)
        ok = np.isfinite(t) & units['sample'].isin(secs).to_numpy()
        # the order is the species-only fit's; its k-th unit takes the k-th position of the species on the shared axis
        xs[ok] = np.sort(x[ok])[np.argsort(np.argsort(t[ok], kind='stable'))]
        agreement[sp] = {'units': int(ok.sum()), 'rho': float(pd.Series(t[ok]).corr(pd.Series(x[ok]), method='spearman'))}
    R['species-only axes'] = rates(xs, units, counts)
    peak_own = peaks(R['species-only axes'])
    own = changes(xs, units, counts, peak_own)
    record('species-only axes', own)
    for sp, secs in SPECIES.items():   # is each burst of the species-only fit the burst of the shared fit?
        agreement[sp].update({b: {o: denoised_similarity([own[s, b] for s in secs], [d[s, o] for s in secs]) for o in SEARCH}
                              for b in SEARCH})

    fold = {}
    for k, r in R.items():   # per section: highest local maximum over the mean of the stretch between the bursts
        top, base = r.where((r > r.shift(1)) & (r >= r.shift(-1))), r.loc[TROUGH[0]:TROUGH[1]].mean()
        fold[k] = {b: (top.loc[lo:hi].max() / base).round(1).to_dict() for b, (lo, hi) in SEARCH.items()}
    pd.concat(R, names=['variant']).to_csv(out / 'rates.csv')
    pd.DataFrame(rows).to_csv(out / 'similarity.csv', index=False)

    C = {'shared': calls(d), 'withheld': calls(held), 'matched': calls(matched)}
    G = pd.DataFrame(index=pd.Index(genes, name='gene'))
    for (s, b), v in d.items():
        G[f'{s} {b}'] = v
    for sp, secs in SPECIES.items():
        for b in SEARCH:
            G[f'{sp} {b}'] = np.mean([d[s, b] for s in secs], 0)
            G[f'{sp} {b} withheld'] = np.mean([held[s, b] for s in secs], 0)
            G[f'{sp} {b} matched'] = np.mean([matched[s, b] for s in secs], 0)
            c = [C[k][sp, b] for k in C]
            G[f'{sp} {b} call'] = np.where((c[0] == c[1]) & (c[0] == c[2]), c[0], 0).astype(int)
    G.to_csv(out / 'genes.csv')
    overlap = {}
    for b in SEARCH:
        m, h = G[f'mouse {b} call'], G[f'human {b} call']
        quiet = lambda sp: pd.concat([G[f'{s} {b}'].abs() for s in SPECIES[sp]], axis=1).max(axis=1) < MIN_CHANGE / 2  # noqa: E731,B023
        overlap[b] = {'mouse': int((m != 0).sum()), 'human': int((h != 0).sum()), 'both, same sign': int(((m == h) & (m != 0)).sum()),
                      'both, opposite sign': int((m * h == -1).sum()),
                      'mouse, human below 0.25 in both sections': int(((m != 0) & quiet('human')).sum()),
                      'human, mouse below 0.25 in both kidneys': int(((h != 0) & quiet('mouse')).sum())}
    summary = {
        'n_genes': len(genes), 'peaks_shared_axis': peak, 'peaks_species_only': peak_own, 'species_only_fit': agreement,
        'peak_over_trough': fold,
        'similarity': {k: {'value': round(rows[0][k], 3), 'ci95': interval(boot, k)} for k in boot},
        'share_of_mouse_change_repeated': {k: {'value': round(v, 3), 'ci95': interval(boot_repeated, k)} for k, v in repeated(d).items()},
        'share_repeated_on_axes_without_the_gene': {k: round(v, 3) for k, v in repeated(held).items()},
        'share_repeated_library_and_mito_matched': {k: round(v, 3) for k, v in repeated(matched).items()},
        'label_change_vs_position_change': {sp: {b: denoised_similarity([by_label[s, b] for s in secs], [d[s, b] for s in secs])
                                                 for b in SEARCH} for sp, secs in SPECIES.items()},
        'calls': overlap, 'calls_shared_axis_only': {f'{sp} {b}': int(np.count_nonzero(v)) for (sp, b), v in C['shared'].items()},
        'calls_after_shuffling_before_and_after': permuted_calls(x, units, counts, peak, rng)}
    (out / 'summary.json').write_text(json.dumps(summary, indent=1) + '\n')
    print(json.dumps(summary, indent=1))
    print(pd.DataFrame(rows).round(2).to_string())


if __name__ == '__main__':
    main()
