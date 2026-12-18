import numpy as np

from pseudospace.transition_rate import change_vector, crossvalidated_rate, denoised_similarity


def _section(effect1, effect2, depth, seed, n=3000, base=2.0):
    """Units along [0, 1] whose genes step by effect1 (log2) at 0.35 and by effect2 at 0.70."""
    rng = np.random.default_rng(seed)
    x = rng.random(n)
    step = lambda at: 1 / (1 + np.exp(-(x - at) / 0.02))  # noqa: E731
    log2 = base + np.outer(step(0.35), effect1) + np.outer(step(0.70), effect2)
    share = 2 ** log2
    share /= share.sum(1, keepdims=True)
    library = rng.poisson(depth, n)
    return rng.poisson(share * library[:, None]).astype(float), library.astype(float), x


CENTERS = np.arange(0.15, 0.86, 0.05)


def test_rate_finds_both_transitions_and_is_zero_where_nothing_changes():
    rng = np.random.default_rng(0)
    e1, e2 = rng.normal(0, 0.6, 300) * (rng.random(300) < 0.2), rng.normal(0, 0.6, 300) * (rng.random(300) < 0.2)
    rate = crossvalidated_rate(*_section(e1, e2, 4000, 1), CENTERS, 0.1)
    near = lambda c: rate[np.argmin(abs(CENTERS - c))]  # noqa: E731
    assert near(0.35) > 10 * abs(near(0.55)) and near(0.70) > 10 * abs(near(0.55))
    # shallow and flat: the plain squared change is all noise, the cross-validated one scatters around zero
    flat = _section(0 * e1, 0 * e2, 300, 2)
    naive = [np.sum(change_vector(*flat, (c - 0.1, c), (c, c + 0.1)) ** 2) for c in CENTERS]
    assert abs(crossvalidated_rate(*flat, CENTERS, 0.1).mean()) < 0.1 * np.mean(naive)


def test_similarity_recovers_shared_change_at_unequal_depth():
    rng = np.random.default_rng(3)
    e1, e2 = rng.normal(0, 0.5, 400), rng.normal(0, 0.5, 400)
    first, second = ((0.15, 0.3), (0.4, 0.55)), ((0.45, 0.6), (0.8, 0.95))
    deep = [_section(e1, e2, 6000, s) for s in (4, 5)]
    moved = [_section(0.5 * e2, 0.5 * e1, 800, s) for s in (6, 7)]   # weaker, shallower, transitions exchanged
    change = lambda secs, w: [change_vector(*s, *w) for s in secs]  # noqa: E731
    assert denoised_similarity(change(deep, first), change(moved, second)) > 0.9
    assert abs(denoised_similarity(change(deep, first), change(moved, first))) < 0.2
