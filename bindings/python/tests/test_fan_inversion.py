# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Synthetic checks of the fan camera inversion's ordering, units and fit."""

import importlib
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture(scope="module")
def inversion():
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(Path(__file__).resolve().parents[3] / "examples/python"))
        yield importlib.import_module("fan_inversion")


@pytest.fixture
def grid():
    edges = np.linspace(-10.0, 10.0, 9)
    centers = (edges[:-1] + edges[1:]) / 2
    radius = 30.0 + centers
    # Unequal positive volumes and a different set of active bins in some rows.
    volumes = radius * np.maximum(0.0, 110.0 - centers[:, None]**2 - centers**2)
    return dict(r_edges=edges + 30.0, z_edges=edges, volumes=volumes)


def test_basis_uses_clipped_volume_and_row_major_bins(inversion, grid):
    volumes = grid["volumes"]
    bins = np.argwhere(volumes > 0)
    fractions = inversion.basis(grid)
    assert fractions.shape == (8, len(bins))
    np.testing.assert_allclose(fractions.sum(axis=1), 1.0, rtol=1e-14)

    for iz, row in enumerate(fractions):
        source = bins[:, 0] == iz
        ir = bins[source, 1]
        radii = (grid["r_edges"][ir] + grid["r_edges"][ir + 1]) / 2
        expected = volumes[iz, ir] * np.exp(-0.5 * ((radii - 30.0) / 5.0)**2)
        np.testing.assert_allclose(row[source], expected / expected.sum(), rtol=1e-14)
        np.testing.assert_array_equal(row[~source], 0.0)


@pytest.mark.parametrize("scenario", ["centered", "shifted", "split"])
def test_profile_preserves_total_and_uses_basis(inversion, grid, scenario):
    total = 3.2e9
    emission = inversion.profile(grid, scenario, total=total)
    active = grid["volumes"] > 0
    assert emission.shape == active.shape
    assert emission.sum() == pytest.approx(total, rel=1e-14)
    assert np.all(emission >= 0)
    np.testing.assert_array_equal(emission[~active], 0.0)
    np.testing.assert_allclose(emission[active], emission.sum(axis=1) @ inversion.basis(grid),
                               rtol=1e-14, atol=0)
    np.testing.assert_array_equal(inversion.profile(grid, scenario, total=0), 0.0)
    assert inversion.profile(grid, scenario).sum() == pytest.approx(1e10, rel=1e-14)


def test_profile_moves_up_and_has_distinct_split_peaks(inversion, grid):
    heights = (grid["z_edges"][:-1] + grid["z_edges"][1:]) / 2
    centered, shifted, split = [inversion.profile(grid, name, total=1.0).sum(axis=1)
                               for name in ("centered", "shifted", "split")]
    np.testing.assert_allclose(centered, centered[::-1], atol=1e-14)
    assert (shifted - centered) @ heights == pytest.approx(3.0, abs=0.1)
    np.testing.assert_allclose(split, split[::-1], atol=1e-14)
    assert split[2] > max(split[1], 3.0 * split[3])
    assert split[5] > max(split[6], 3.0 * split[4])


def test_unregularized_fit_recovers_exact_strip_rates(inversion):
    rng = np.random.default_rng(42)
    response = rng.uniform(0, 5e-8, size=(22, 8))
    expected = 1e9 * np.array([0, 0.25, 1.75, 4.0, 2.0, 0.6, 0, 0.3])
    exposure = 2.5
    counts = exposure * (response @ expected)
    actual = inversion.fit(response, counts, exposure, smooth=0.0)
    assert actual.shape == (8,)
    assert np.all(actual >= 0)
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-5)


def test_nonnegative_fit_resolves_boundary_with_count_weights(inversion):
    response = np.zeros((4, 8))
    response[:3, :2] = 1e-7 * np.array([[1, 1], [1, 2], [1, 2]])
    counts = np.array([10.0, 1.0, 0.0, 1e25])
    exposure = 2.0
    # Only the first strip is free at the optimum. The zero-count row has
    # weight one and the zero-response row adds only a constant to the loss.
    expected = np.zeros(8)
    expected[0] = (2.0 / 2.1) / (exposure * 1e-7)
    actual = inversion.fit(response, counts, exposure, smooth=0.0)
    np.testing.assert_allclose(actual, expected, rtol=1e-13, atol=0)


def test_regularized_fit_matches_weighted_quadratic_and_scales(inversion):
    counts = np.array([40., 65., 40., 65., 40., 65., 40., 65.])
    response = 5e-9 * np.eye(8)
    exposure = 5.0
    smooth = 0.17
    d2 = np.diff(np.eye(8), n=2, axis=0)
    hessian = np.diag(1 / counts) + (smooth**2 / counts.min()) * (d2.T @ d2)
    expected = np.linalg.solve(hessian, np.ones(8)) / (exposure * 5e-9)
    baseline = inversion.fit(response, counts, exposure, smooth=0.0)
    actual = inversion.fit(response, counts, exposure, smooth=smooth)
    np.testing.assert_allclose(actual, expected, rtol=1e-13)
    assert np.linalg.norm(d2 @ actual) < np.linalg.norm(d2 @ baseline)
    np.testing.assert_allclose(
        inversion.fit(response * 1e-4, counts, exposure * 1e4, smooth=smooth),
        actual, rtol=1e-13)
    np.testing.assert_allclose(
        inversion.fit(response, counts * 10, exposure * 10, smooth=smooth),
        actual, rtol=1e-13)


def test_fit_zero_counts_and_unobservable_rows(inversion):
    response = np.vstack((np.eye(8), np.zeros(8)))
    counts = np.zeros(9)
    np.testing.assert_array_equal(inversion.fit(response, counts, 3.0), 0.0)
    counts[-1] = 100.0
    np.testing.assert_array_equal(inversion.fit(response, counts, 3.0), 0.0)
    np.testing.assert_array_equal(inversion.fit(np.zeros_like(response), counts, 3.0), 0.0)
