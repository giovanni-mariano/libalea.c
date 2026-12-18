# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Eight-strip source profiles and reconstruction for the tokamak fan camera."""

from itertools import combinations

import numpy as np


_STRIPS = 8


def _centers(edges):
    edges = np.asarray(edges, dtype=float)
    if (edges.ndim != 1 or edges.size < 2 or not np.all(np.isfinite(edges))
            or np.any(np.diff(edges) <= 0)):
        raise ValueError("grid edges must be finite and strictly increasing")
    return 0.5 * (edges[:-1] + edges[1:])


def _radial_fractions(grid):
    radii = _centers(grid["r_edges"])
    volumes = np.asarray(grid["volumes"], dtype=float)
    if (volumes.shape != (_STRIPS, radii.size) or not np.all(np.isfinite(volumes))
            or np.any(volumes < 0)):
        raise ValueError("volumes must be a finite nonnegative [8, R] array")
    weights = volumes * np.exp(-0.5 * ((radii - 30.0) / 5.0)**2)
    strip_weights = weights.sum(axis=1, keepdims=True)
    if np.any(strip_weights == 0):
        raise ValueError("each vertical strip must have active plasma volume")
    return weights / strip_weights


def basis(grid):
    """Return [8, active bins] emission fractions, bottom strip first.

    Within each strip the radial Gaussian is evaluated at the bin centers
    in cm and weighted by the clipped toroidal volumes in cm³. Each row
    sums to one. Columns follow the row-major order of positive volumes.
    """
    fractions = _radial_fractions(grid)
    strips, radial_bins = np.nonzero(np.asarray(grid["volumes"]) > 0)
    result = np.zeros((_STRIPS, strips.size))
    result[strips, np.arange(strips.size)] = fractions[strips, radial_bins]
    return result


def profile(grid, scenario, total=1e10):
    """Return total emission in each [Z, R] bin in neutrons/s.

    Sample vertical strip strengths at the strip centers in cm and
    normalize to ``total``. The centered and shifted Gaussians have a
    2.75 cm width and centers at 0 and +3 cm. The split profile sums two
    1.8 cm Gaussians at ±4.5 cm. Each strip uses the radial fractions in
    :func:`basis` and inactive bins have zero emission.
    """
    scenarios = {"centered": ((0.0,), 2.75), "shifted": ((3.0,), 2.75),
                 "split": ((-4.5, 4.5), 1.8)}
    if scenario not in scenarios:
        raise ValueError("scenario must be one of 'centered', 'shifted', 'split'")
    total = float(total)
    if not np.isfinite(total) or total < 0:
        raise ValueError("total must be finite and nonnegative")
    heights = _centers(grid["z_edges"])
    if heights.size != _STRIPS:
        raise ValueError("z_edges must define eight vertical strips")

    peaks, width = scenarios[scenario]
    offsets = (heights[:, None] - peaks) / width
    strengths = np.exp(-0.5 * offsets**2).sum(axis=1)
    strip_rates = total * (strengths / strengths.sum())
    return strip_rates[:, None] * _radial_fractions(grid)


def fit(response, counts, exposure, *, smooth=0.03):
    """Fit eight nonnegative strip rates in neutrons/s.

    ``response`` is [measurements, 8] in counts per emitted neutron,
    ``counts`` is the observed count vector, and ``exposure`` is in s.
    Drop zero-response rows, whose residuals are constant. Let W be the
    diagonal matrix with entries 1/sqrt(max(counts, 1)), s the spectral
    norm of W @ response, and c the largest entry of W @ counts.

    Minimize ||B @ x - b||² + smooth² ||D @ x||² over x >= 0, with
    B = W @ response / s, b = W @ counts / c, and D the second-difference
    operator on the eight strips in vertical order. Return x * c / (s *
    exposure). With this scaling ``smooth`` is dimensionless and zero
    gives the unregularized weighted fit. Zero informative counts or an
    all-zero response give zero strip rates.

    Enumerate the free strips and solve each restricted augmented least
    squares problem by SVD. Among feasible candidates, use the one with
    the smallest residual norm.
    """
    response = np.asarray(response, dtype=float)
    counts = np.asarray(counts, dtype=float)
    if response.ndim != 2 or response.shape[1] != _STRIPS:
        raise ValueError("response must have shape [measurements, 8]")
    if counts.shape != (response.shape[0],):
        raise ValueError("counts must be a vector with one entry per measurement")
    if not np.all(np.isfinite(response)):
        raise ValueError("response must be finite")
    if not np.all(np.isfinite(counts)) or np.any(counts < 0):
        raise ValueError("counts must be finite and nonnegative")
    exposure, smooth = float(exposure), float(smooth)
    if not np.isfinite(exposure) or exposure <= 0:
        raise ValueError("exposure must be finite and positive")
    if not np.isfinite(smooth) or smooth < 0:
        raise ValueError("smooth must be finite and nonnegative")

    best = np.zeros(_STRIPS)
    observed = np.any(response != 0, axis=1)
    counts = counts[observed]
    if not np.any(counts):
        return best

    weights = 1.0 / np.sqrt(np.maximum(counts, 1.0))
    operator = weights[:, None] * response[observed]
    data = weights * counts
    operator_scale = np.linalg.norm(operator, ord=2)
    data_scale = data.max()
    operator /= operator_scale
    data /= data_scale
    if smooth > 0:
        second_difference = np.diff(np.eye(_STRIPS), n=2, axis=0)
        operator = np.vstack((operator, smooth * second_difference))
        data = np.pad(data, (0, _STRIPS - 2))

    best_error = data @ data
    for size in range(_STRIPS, 0, -1):
        for free in combinations(range(_STRIPS), size):
            columns = operator[:, free]
            rates = np.linalg.lstsq(columns, data, rcond=None)[0]
            if np.any(rates < 0):
                continue
            if size == _STRIPS:
                return rates * (data_scale / operator_scale / exposure)
            residual = columns @ rates - data
            error = residual @ residual
            if error < best_error:
                best_error = error
                best.fill(0)
                best[list(free)] = rates

    return best * (data_scale / operator_scale / exposure)
