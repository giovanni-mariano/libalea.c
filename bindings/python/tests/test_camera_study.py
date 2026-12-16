# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
#
# SPDX-License-Identifier: MPL-2.0

import json
import runpy
from pathlib import Path

import numpy as np
import pytest

import pyalea


_study_path = Path(__file__).resolve().parents[3] / "examples/python/camera_study.py"
_backend = runpy.run_path(str(_study_path))
CameraStudy = _backend["CameraStudy"]
plasma_green = _backend["plasma_green"]
plasma_measures = _backend["plasma_measures"]
poloidal_kernel = _backend["poloidal_kernel"]


@pytest.fixture(scope="module")
def study():
    return CameraStudy()


def test_camera_study_mixed_profile_matches_native(study):
    upper, emission, delta = .37, 2.5, 1e-6
    config = study.config
    source = np.zeros((75, 3))
    volume = 3 * np.pi**2
    source[:2, 0] = np.array([1 - upper, upper]) * emission / volume
    planes = [
        {"center": [5, 0, 0], "normal": [1, 0, 0]},
        {"center": [5, 0, .45], "normal": [1, 0, 0], "radius": .29},
        {"center": [5, 0, -.45], "normal": [1, 0, 0], "radius": .29},
    ]
    results = [
        pyalea.detector_response(study.system, dict(
            config, mode="combined", source=source, contribution=True, planes=planes,
            options=dict(config["options"], seed=seed),
        ))
        for seed in (9401, 9402)
    ]
    expected_rates = np.stack([r["rates"] for r in results])
    expected_contribution = np.mean([r["contribution"] for r in results], axis=0)
    crossings = np.stack([r["crossings"] for r in results])
    expected_net = (crossings[..., 0] - crossings[..., 1]).mean(axis=0)

    actual = study.evaluate(upper=upper, emission=emission, delta=delta)
    assert set(actual) == {"rates", "standard_error", "contribution", "net", "slope", "predicted"}
    np.testing.assert_allclose(actual["rates"], expected_rates.mean(axis=0), rtol=1e-10)
    np.testing.assert_allclose(actual["standard_error"],
                               np.abs(expected_rates[1] - expected_rates[0]) / 2, rtol=1e-10)
    np.testing.assert_allclose(actual["contribution"], expected_contribution, rtol=1e-10, atol=1e-18)
    np.testing.assert_allclose(actual["net"], expected_net, rtol=1e-10, atol=1e-18)
    np.testing.assert_allclose(actual["net"][:, 0].sum(axis=-1), actual["rates"], rtol=1e-10)
    for sample, result in enumerate(results):
        np.testing.assert_array_equal(study.matrix["direct"], result["direct"])
        np.testing.assert_array_equal(study.matrix["scattered"][sample], result["scattered"])

    baseline_total = config["materials"][1]["neutron_total"].copy()
    perturbed = study.forward(upper=upper, emission=emission, delta=delta)
    np.testing.assert_allclose(actual["slope"], (perturbed - actual["rates"]) / delta, rtol=5e-6)
    np.testing.assert_array_equal(actual["predicted"], actual["rates"] + delta * actual["slope"])
    assert config["materials"][1]["neutron_total"] == baseline_total


def test_camera_study_profile_and_emission_scaling_without_transport(study, monkeypatch):
    def reject_solve(*args, **kwargs):
        pytest.fail("evaluate called detector_response")

    monkeypatch.setattr(pyalea, "detector_response", reject_solve)
    lower = study.evaluate(upper=0.)
    upper = study.evaluate(upper=1.)
    for region, response in enumerate((lower, upper)):
        per_seed = study.matrix["direct"][:, region, 0] + study.matrix["scattered"][:, :, region, 0]
        np.testing.assert_allclose(response["rates"], per_seed.mean(axis=0), rtol=1e-14)

    fraction, delta = .25, .02
    mixed = study.evaluate(upper=fraction, delta=delta)
    scaled = study.evaluate(upper=fraction, emission=7., delta=delta)
    for key in ("rates", "contribution", "net", "slope"):
        expected = (1 - fraction) * lower[key] + fraction * upper[key]
        np.testing.assert_allclose(mixed[key], expected, rtol=1e-12, atol=1e-18)
    for key in mixed:
        np.testing.assert_allclose(scaled[key], 7 * mixed[key], rtol=1e-12, atol=1e-18)


def test_camera_study_matrix_round_trip(study, tmp_path):
    path = tmp_path / "camera.grn"
    pyalea.green_matrix_write(path, study.matrix)
    loaded = pyalea.green_matrix_read(path)
    assert loaded["first_seed"] == 9401
    metadata = json.loads(loaded["metadata"])
    assert metadata["model"] == "tokamak_camera_v1"
    assert metadata["detectors"] == ["upper n", "upper gamma", "lower n", "lower gamma"]
    assert metadata["groups"] == ["fast", "slow", "photon"]
    assert loaded["direct"].shape == (4, 75, 3)
    assert loaded["scattered"].shape == (2, 4, 75, 3)
    for key in ("volumes", "direct", "scattered"):
        np.testing.assert_array_equal(loaded[key], study.matrix[key])


def test_camera_study_single_sample():
    study = CameraStudy(samples=1)
    result = study.evaluate()
    assert study.matrix["scattered"].shape[0] == 1
    assert np.isnan(result["standard_error"]).all()
    np.testing.assert_allclose(result["rates"], study.forward(), rtol=1e-10)


@pytest.mark.parametrize(("key", "value"), [
    ("upper", -.1), ("upper", 1.1), ("upper", np.nan),
    ("emission", 0), ("emission", -1), ("emission", np.inf), ("emission", np.nan),
    ("delta", -1), ("delta", np.inf), ("delta", np.nan),
])
def test_camera_study_rejects_invalid_profile(study, key, value):
    for method in (study.evaluate, study.forward):
        with pytest.raises(ValueError, match=key):
            method(**{key: value})


@pytest.mark.parametrize("samples", [0, -1])
def test_camera_study_requires_positive_sample_count(samples):
    with pytest.raises(ValueError, match="samples"):
        CameraStudy(samples=samples)
    with pytest.raises(ValueError, match="samples"):
        plasma_green(samples=samples)


@pytest.fixture(scope="module")
def plasma_map():
    return plasma_green()


def test_plasma_green_grid_and_volumes(plasma_map):
    r_edges, z_edges = plasma_map["r_edges"], plasma_map["z_edges"]
    volumes = plasma_map["volumes"]
    np.testing.assert_allclose(r_edges, np.linspace(2, 4, 11))
    np.testing.assert_allclose(z_edges, np.linspace(-1, 1, 11))
    assert volumes.shape == (10, 10)
    assert np.count_nonzero(volumes) == 88
    half_volume = 3 * np.pi**2
    np.testing.assert_allclose([volumes[:5].sum(), volumes[5:].sum()],
                               half_volume, rtol=2e-15)
    np.testing.assert_allclose(volumes, volumes[::-1], atol=2e-14)

    full_bin = np.pi * (r_edges[6]**2 - r_edges[5]**2) * (z_edges[6] - z_edges[5])
    assert volumes[5, 5] == pytest.approx(full_bin, rel=1e-14)
    assert volumes[0, 0] == volumes[0, 1] == volumes[1, 0] == 0
    for key in ("direct", "scattered"):
        coefficients = plasma_map[key]
        assert coefficients.shape == (4, 10, 10, 3)
        assert np.isfinite(coefficients).all()
        assert np.any(coefficients > 0)
        assert not coefficients[:, volumes == 0, :].any()


@pytest.mark.parametrize("n", [10, 20, 40])
def test_plasma_measures_preserve_area_and_volume(n):
    areas, volumes = plasma_measures(n)
    assert areas.shape == volumes.shape == (n, n)
    assert (areas >= 0).all() and (volumes >= 0).all()
    np.testing.assert_array_equal(areas > 0, volumes > 0)
    np.testing.assert_allclose(areas.sum(), np.pi, rtol=2e-15)
    np.testing.assert_allclose(volumes.sum(), 6 * np.pi**2, rtol=2e-15)
    refinement = n // 10
    for grid, coarse in zip((areas, volumes), plasma_measures(10)):
        coarsened = grid.reshape(10, refinement, 10, refinement).sum(axis=(1, 3))
        np.testing.assert_allclose(coarsened, coarse, rtol=1e-12, atol=1e-14)


def test_poloidal_kernel_uses_clipped_edge_volume_per_area():
    # Integrate vertically in the clipped outer bin with R-3 in [.4, .6].
    offset = np.array([.4, .6])
    top = np.sqrt(1 - offset**2)
    area = np.diff((offset * top + np.arcsin(offset)) / 2 - .8 * offset).item()
    moment = np.diff(-top**3 / 3 - .4 * offset**2).item()
    areas, volumes = plasma_measures()
    kernel = poloidal_kernel(np.ones((10, 10), dtype=int))
    for iz, ir, sign in ((9, 7, 1), (0, 2, -1)):
        volume = 2 * np.pi * (3 * area + sign * moment)
        assert areas[iz, ir] == pytest.approx(area, rel=1e-12)
        assert volumes[iz, ir] == pytest.approx(volume, rel=1e-12)
        assert kernel[iz, ir] == pytest.approx(volume / area, rel=1e-12)
    assert kernel[5, 5] == pytest.approx(2 * np.pi * 3.1)
    with pytest.raises(ValueError, match="shape"):
        poloidal_kernel(np.ones((10, 1)))


def test_poloidal_kernel_preserves_nonuniform_camera_folds(plasma_map):
    areas, volumes = plasma_map["areas"], plasma_map["volumes"]
    expected_areas, expected_volumes = plasma_measures()
    np.testing.assert_array_equal(areas, expected_areas)
    np.testing.assert_array_equal(volumes, expected_volumes)

    r_mid = (plasma_map["r_edges"][1:] + plasma_map["r_edges"][:-1]) / 2
    z_mid = (plasma_map["z_edges"][1:] + plasma_map["z_edges"][:-1]) / 2
    group = np.arange(1, 4)[:, None, None]
    density = group * (1 + z_mid[:, None] / (group + 1)) * (r_mid / 3)**group
    for field in ("direct", "scattered"):
        values = np.moveaxis(plasma_map[field], -1, 1)
        with np.errstate(divide="raise", invalid="raise"):
            kernel = poloidal_kernel(np.where(areas > 0, values, np.inf))
        assert not kernel[..., areas == 0].any()
        area_fold = (kernel * density * areas).sum(axis=(-2, -1))
        volume_fold = (values * density * volumes).sum(axis=(-2, -1))
        np.testing.assert_allclose(area_fold, volume_fold, rtol=2e-15)


def test_plasma_green_collapses_to_d034_on_matched_rays(study, plasma_map):
    _, refined_config, _ = _backend["_plasma_camera"]()
    options = refined_config["options"]
    assert options["ray_count"] > study.config["options"]["ray_count"]
    coarse = [
        pyalea.detector_response(study.system, dict(
            study.config, mode="adjoint", options=dict(options, seed=options["seed"] + sample)))
        for sample in range(2)
    ]
    volumes = plasma_map["volumes"]
    for key in ("direct", "scattered"):
        coefficients = plasma_map[key]
        halves = np.stack([
            (coefficients[:, slab] * volumes[slab, :, None]).sum(axis=(1, 2)) / volumes[slab].sum()
            for slab in (slice(0, 5), slice(5, 10))
        ], axis=1)
        expected = np.mean([result[key][:, :2, :] for result in coarse], axis=0)
        np.testing.assert_allclose(halves, expected, rtol=1e-10, atol=1e-18)


def test_plasma_green_custom_quadrature_folds_to_forward(plasma_map):
    settings = dict(ray_count=36864, cosine_bins=10, direction_azimuths=16)
    samples = 3
    custom = plasma_green(samples=samples, **settings)
    assert not np.array_equal(custom["direct"], plasma_map["direct"])

    system, config, _ = _backend["_plasma_camera"](**settings)
    volumes = custom["volumes"]
    active = volumes > 0
    r_mid = (custom["r_edges"][1:] + custom["r_edges"][:-1]) / 2
    z_mid = (custom["z_edges"][1:] + custom["z_edges"][:-1]) / 2
    density = (1 + .4*z_mid[:, None]) * (r_mid[None, :] / 3)
    density = density[:, :, None] * np.array([.7, .2, .1])
    source = np.zeros((len(config["detectors"][0]["volumes"]), 3))
    source[:np.count_nonzero(active)] = density[active]
    options = config["options"]
    forward = [
        pyalea.detector_response(system, dict(
            config, mode="forward", source=source,
            options=dict(options, seed=options["seed"] + sample)))["rates"]
        for sample in range(samples)
    ]
    folded = ((custom["direct"] + custom["scattered"]) * density * volumes[:, :, None])
    np.testing.assert_allclose(folded.sum(axis=(1, 2, 3)), np.mean(forward, axis=0), rtol=1e-10)
