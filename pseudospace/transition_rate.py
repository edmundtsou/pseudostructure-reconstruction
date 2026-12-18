"""How fast the transcriptome changes along a tubule coordinate, and which change two groups share.

A difference between two pooled profiles contains sampling noise, so its squared length is positive even where nothing
changes, and more so for shallow sections. Both statistics here multiply differences measured in separate tubules
instead: independent noise averages to zero, so a flat stretch scores about 0 whatever the depth.
"""
from __future__ import annotations

import numpy as np

__all__ = ['pooled_profile', 'change_vector', 'crossvalidated_rate', 'denoised_similarity']


def pooled_profile(counts, library, units, pseudo: float = 0.5) -> np.ndarray:
    """log2(counts per 10,000 + pseudo) of the pooled units."""
    return np.log2(np.asarray(counts[units].sum(0)).ravel() / library[units].sum() * 1e4 + pseudo)


def _inside(position, window):
    return np.flatnonzero((position >= window[0]) & (position < window[1]))


def change_vector(counts, library, position, before, after, rng=None) -> np.ndarray:
    """Per-gene log2 change from window `before` to window `after`; rng resamples the units of each window."""
    profiles = []
    for window in (before, after):
        units = _inside(position, window)
        profiles.append(pooled_profile(counts, library, units if rng is None else rng.choice(units, len(units))))
    return profiles[1] - profiles[0]


def crossvalidated_rate(counts, library, position, centers, width: float, n_splits: int = 20, min_units: int = 10,
                        seed: int = 0) -> np.ndarray:
    """Squared log2 change, summed over genes, from [c - width, c) to [c, c + width) at each center c.

    Each window is split in two random halves and the two half-estimates of the change are multiplied, so the
    expectation is the squared change itself, without the noise term. NaN where a half has fewer than `min_units`.
    """
    rng = np.random.default_rng(seed)
    windows = [(_inside(position, (c - width, c)), _inside(position, (c, c + width))) for c in centers]
    rate = np.full(len(centers), np.nan)
    for k, pair in enumerate(windows):
        if min(len(w) for w in pair) < 2 * min_units:
            continue
        total = 0.0
        for _ in range(n_splits):
            halves = []
            for units in pair:
                p = rng.permutation(units)
                halves.append([pooled_profile(counts, library, h) for h in np.array_split(p, 2)])
            total += float(((halves[1][0] - halves[0][0]) * (halves[1][1] - halves[0][1])).sum())
        rate[k] = total / n_splits
    return rate


def denoised_similarity(a, b) -> float:
    """Cosine between the changes of two groups, each measured in two sections (pairs of change vectors).

    Only products of different sections enter, so independent noise in the sections does not lower the value (the usual
    correction for attenuation); 1 means the groups change the same genes by proportional amounts.
    """
    (a1, a2), (b1, b2) = a, b
    reliability = (a1 @ a2) * (b1 @ b2)
    if (a1 @ a2) <= 0 or (b1 @ b2) <= 0:
        return float('nan')
    return float(np.mean([u @ v for u in (a1, a2) for v in (b1, b2)]) / np.sqrt(reliability))
