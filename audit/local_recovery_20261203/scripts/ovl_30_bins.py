"""Thirty-bin overlap of two empirical distributions on common bin edges."""

import numpy as np


def overlap_30(first, second, edges=None):
    first = np.asarray(first, dtype=float)
    second = np.asarray(second, dtype=float)
    first = first[np.isfinite(first)]
    second = second[np.isfinite(second)]
    if not len(first) or not len(second):
        return float('nan')
    if edges is None:
        low = min(first.min(), second.min())
        high = max(first.max(), second.max())
        if low == high:
            low -= 0.5
            high += 0.5
        edges = np.linspace(low, high, 31)
    edges = np.asarray(edges, dtype=float)
    if len(edges) != 31 or not np.all(np.diff(edges) > 0):
        raise ValueError('Expected 31 increasing edges for 30 shared bins')
    counts_first = np.histogram(first, bins=edges)[0]
    counts_second = np.histogram(second, bins=edges)[0]
    if counts_first.sum() != len(first) or counts_second.sum() != len(second):
        raise ValueError('Bin range excludes finite observations')
    probabilities_first = counts_first / counts_first.sum()
    probabilities_second = counts_second / counts_second.sum()
    return float(np.minimum(probabilities_first, probabilities_second).sum())


if __name__ == '__main__':
    assert overlap_30([1, 2, 3], [1, 2, 3]) == 1.0
    assert overlap_30([0, 0], [10, 10]) == 0.0
    assert overlap_30([1, 1], [1, 1]) == 1.0
    assert np.isnan(overlap_30([], [1]))
    print('Synthetic overlap checks passed')
