# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import importlib
from pathlib import Path

import numpy as np
import pyalea
import pytest


@pytest.fixture(scope="module")
def fan_camera():
    examples = Path(__file__).resolve().parents[3] / "examples/python"
    with pytest.MonkeyPatch.context() as monkeypatch:
        monkeypatch.syspath_prepend(str(examples))
        return importlib.import_module("fan_camera")


@pytest.fixture(scope="module")
def camera(fan_camera):
    return fan_camera.build()


def test_geometry_and_materials(camera):
    system, config, grid = camera

    def material(x, y, z):
        coverage = system.find_all_cells_coverage(x, y, z)
        assert coverage["kind"] == "unique"
        hit, = coverage["owners"]
        assert hit["material_id"] == config["cell_material"][hit["cell_index"]] + 1
        return hit["material_id"]

    assert material(30., 0., .02) == 0  # Plasma
    assert material(19., 0., .02) == 1  # Inboard blanket survives the port.
    assert material(17.5, 0., .02) == 1  # Inboard vessel
    assert material(41., 0., .02) == 0  # Outboard port
    assert material(42.5, 0., .02) == 0
    assert material(41., 3., .02) == 1  # Adjacent outboard steel
    assert material(42.5, 3., .02) == 1

    tungsten_cells = set()
    for x in (44.2, 50., 55.8):
        targets = grid["targets"]
        slopes = -targets / 60.
        heights = targets + (x - 30.) * slopes
        for z, slope in zip(heights, slopes):
            assert material(x, 0., z) == 0
            assert material(x, .31, z) == 0
            assert material(x, .35, z) == 2
            assert material(x, 0., z - .31*np.hypot(1., slope)) == 0
            assert material(x, 0., z - .35*np.hypot(1., slope)) == 2
        for z in (heights[1:] + heights[:-1]) / 2:
            assert material(x, 0., z) == 2  # Tungsten between each adjacent pair
        tungsten_cells.add(system.find_cell(x, 1., 0.)[0])
    assert len(tungsten_cells) == 3

    assert (config["neutron_groups"], config["photon_groups"]) == (5, 6)
    assert config["options"]["solver"] == "auto"
    np.testing.assert_allclose([m["neutron_total"][0] for m in config["materials"]],
                               [.21976410011894745, .3394471974173013])
    assert all(m["prompt_production"][0] > 0 for m in config["materials"])

    assert len(config["detectors"]) == 22
    np.testing.assert_allclose(grid["targets"], np.linspace(-9., 9., 11))
    for target, neutron, gamma in zip(grid["targets"], config["detectors"][:11],
                                      config["detectors"][11:]):
        np.testing.assert_allclose(neutron["center"], [57., 0., .55*target])
        ray = np.array([30., 0., target]) - neutron["center"]
        np.testing.assert_allclose(neutron["normal"], ray / np.linalg.norm(ray))
        for key in neutron.keys() - {"response"}:
            np.testing.assert_equal(neutron[key], gamma[key])
        assert neutron["response"] == [1]*5 + [0]*6
        assert gamma["response"] == [0]*5 + [1]*6


def test_grid_and_source(fan_camera, camera):
    _, config, grid = camera
    volumes, areas = grid["volumes"], grid["areas"]
    active = volumes > 0
    np.testing.assert_allclose(grid["r_edges"], np.linspace(20., 40., 9))
    np.testing.assert_allclose(grid["z_edges"], np.linspace(-10., 10., 9))
    assert volumes.shape == areas.shape == (8, 8)
    np.testing.assert_array_equal(active, areas > 0)
    assert np.count_nonzero(active) == 60
    np.testing.assert_allclose(areas.sum(), np.pi * 10**2)
    np.testing.assert_allclose(volumes.sum(), 2*np.pi**2 * 30 * 10**2)
    for mesh, row in zip(config["meshes"][:8], active):
        bins = np.flatnonzero(row)
        assert mesh["kind"] == "cylinder_z"
        np.testing.assert_equal(mesh["cuts"], grid["r_edges"][bins[1:]])

    assert config["mode"] == "combined"
    assert "source" not in config
    response_volumes = config["detectors"][0]["volumes"]
    np.testing.assert_array_equal(response_volumes[:60], volumes[active])
    np.testing.assert_array_equal(response_volumes[60:], 0.)
    emission = np.where(active, np.arange(64).reshape(8, 8) * 1e4, 0.)
    source = fan_camera.density(config, grid, emission)
    assert source.shape == (len(response_volumes), 11)
    np.testing.assert_allclose(source[:60, 0] * response_volumes[:60], emission[active])
    np.testing.assert_array_equal(source[60:, 0], 0.)
    np.testing.assert_array_equal(source[:, 1:], 0.)
    with pytest.raises(ValueError, match="zero outside the plasma"):
        fan_camera.density(config, grid, np.ones((8, 8)))


def test_adjustable_bore(fan_camera):
    system, config, _ = fan_camera.build(half_width=.24, seed=9402, ray_count=4096)
    assert system.find_cell_at(50., .23, .02)[1] == 0
    assert system.find_cell_at(50., .25, .02)[1] == 2
    assert config["options"]["seed"] == 9402
    assert config["options"]["ray_count"] == 4096


def test_selected_rows_forward_adjoint(fan_camera):
    system, config, grid = fan_camera.build(ray_count=4096)
    selected = (0, 5, 10, 11, 16, 21)
    config["detectors"] = [config["detectors"][i] for i in selected]
    volumes = config["detectors"][0]["volumes"]
    emission = grid["volumes"] * np.linspace(.7, 1.3, 8)[:, None]
    source = fan_camera.density(config, grid, emission)
    result = pyalea.detector_response(system, dict(config, source=source))

    assert all(report["converged"] for row in result["reports"] for report in row.values())
    assert result["direct"].shape == result["scattered"].shape == (6, len(volumes), 11)
    assert np.isfinite(result["direct"]).all()
    assert np.isfinite(result["scattered"]).all()
    emitted = source * volumes[:, None]
    direct = (result["direct"] * emitted).sum(axis=(1, 2))
    folded = direct + (result["scattered"] * emitted).sum(axis=(1, 2))
    assert np.all(direct[:3] > 0.)
    np.testing.assert_array_equal(direct[3:], 0.)
    assert np.all(result["rates"] > 0.)
    np.testing.assert_allclose(folded, result["rates"], rtol=1e-10, atol=1e-12)
