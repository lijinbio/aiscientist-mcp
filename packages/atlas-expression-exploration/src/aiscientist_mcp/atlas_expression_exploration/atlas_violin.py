"""Evaluate a full-cell, binned Gaussian violin on Scanpy's 100-point display grid."""

import numpy as np


def violin_widths(hist, ceiling, observed_min, observed_max):
    """Return expression coordinates and relative half-width for one group.

    hist[0] counts exact zeros. Remaining bins have equal width over (0, ceiling].
    Equal observations draw one horizontal line; empty groups have no vertices.
    """
    hist = np.asarray(hist, dtype=np.float64)
    n = hist.sum()
    if n == 0:
        return np.array([]), np.array([])
    if observed_min == observed_max:
        return np.array([float(observed_min)]), np.array([1.0])

    bins = len(hist) - 1
    points = np.r_[0.0, (np.arange(bins) + 0.5) * ceiling / bins]
    keep = hist > 0
    freq = hist[keep]
    points = np.clip(points[keep], observed_min, observed_max)
    grid = np.linspace(observed_min, observed_max, 100, dtype=np.float64)
    mean = np.average(points, weights=freq)
    variance = np.dot(freq, (points - mean) ** 2) / (n - 1)
    if variance == 0:
        # All observations occupy a single positive bin. Only their range is known.
        return grid, np.ones_like(grid)

    bandwidth = np.sqrt(variance) * n**-0.2
    log_weights = -0.5 * ((grid[:, None] - points) / bandwidth) ** 2 + np.log(freq)
    # A common offset also handles very narrow kernels evaluated between grid points.
    density = np.exp(log_weights - np.max(log_weights)).sum(axis=1)
    return grid, density / density.max()
