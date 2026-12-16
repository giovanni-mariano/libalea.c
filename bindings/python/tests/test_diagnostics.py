# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import runpy
from pathlib import Path

import numpy as np
import pytest

import pyalea


@pytest.fixture(scope="module")
def camera_backend():
    path = Path(__file__).resolve().parents[3] / "examples/python/camera_study.py"
    return runpy.run_path(str(path))


def _vacuum():
    system = pyalea.System()
    _, _, inside = system.sphere_surface(1, 0, 0, 0, 2.25)
    system.add_cell(17, inside)
    detector = dict(center=[1, 0, 0], normal=[-1, 0, 0], radius=0.1, mu_min=0.9,
                    radial_bins=1, disk_azimuths=1, cosine_bins=1, direction_azimuths=1,
                    max_distance=2.2, response=[1, 0],
                    volumes=np.full(2, 16*np.pi/3))
    return system, dict(
        neutron_groups=1, photon_groups=1, materials=[], cell_material=[-1],
        meshes=[dict(kind="x", cuts=[0])],
        options=dict(radius=2, seed=7201, ray_count=2048, max_iterations=100, tolerance=1e-12),
        detectors=[detector, dict(detector, center=[-1, 0, 0], normal=[1, 0, 0])],
        source=np.array([[1., 0.], [1., 0.]]),
    )


def _assert_reports(result, forward=True, adjoint=True):
    for report in result["reports"]:
        for key, selected in (("forward", forward), ("adjoint", adjoint)):
            if selected:
                assert report[key]["converged"] is True
                assert report[key]["iterations"] > 0
                assert np.isfinite(report[key]["residual"])
            else:
                assert report[key] is None


def test_vacuum_analytic_tallies_and_mode_parity():
    system, config = _vacuum()
    result = pyalea.detector_response(
        system=system, config=dict(config, contribution=True, current=True,
                                   sides=[[-1, 1], [1, -1]]))
    mu, length = 0.95, 2.2
    weight = 0.5*np.pi*0.1**2*0.1*mu
    near, far = 1/mu, length - 1/mu
    _assert_reports(result)
    np.testing.assert_allclose(result["rates"], [weight*length]*2, rtol=1e-14)
    np.testing.assert_array_equal(result["scattered"], np.zeros((2, 2, 2)))
    np.testing.assert_allclose(result["direct"][:, :, 0] * config["detectors"][0]["volumes"],
                               weight*np.array([[far, near], [near, far]]), rtol=1e-14)
    np.testing.assert_allclose(result["current"][:, :, 0, 0],
                               mu*np.array([[1], [-1]])*result["contribution"][:, :, 0],
                               rtol=1e-14)
    expected = weight*far*np.array([[[1, 0], [0, 1]], [[0, 1], [1, 0]]])
    np.testing.assert_allclose(result["crossings"][:, :, 0], expected, rtol=1e-14)
    np.testing.assert_array_equal(result["crossings"][:, :, 1], np.zeros((2, 2, 2)))
    for name in ("rates", "direct", "scattered", "contribution", "current", "crossings"):
        assert result[name].dtype == np.float64 and result[name].flags.owndata
    assert result["current"].shape == (2, 2, 2, 3)
    assert result["crossings"].shape == (2, 2, 2, 2)

    detectors = [{key: value for key, value in d.items() if key != "volumes"}
                 for d in config["detectors"]]
    forward = pyalea.detector_response(system, dict(config, mode="forward", detectors=detectors))
    _assert_reports(forward, adjoint=False)
    assert set(forward) == {"rates", "reports", "multiplication"}
    np.testing.assert_array_equal(forward["rates"], result["rates"])

    adjoint = pyalea.detector_response(system, dict(config, mode="adjoint", source=None))
    _assert_reports(adjoint, forward=False)
    assert set(adjoint) == {"direct", "scattered", "reports"}
    for name in ("direct", "scattered"):
        np.testing.assert_array_equal(adjoint[name], result[name])


def _coupled():
    system, config = _vacuum()
    material = dict(
        neutron_total=[.9, .65], photon_total=[.7],
        neutron_transfer=[[[.25, .25], [0, .28]], [[.06, -.02], [0, .025]]],
        photon_transfer=[[[.15]], [[-.02]]],
        prompt_production=[.4, .09], prompt_transfer=[[[.3], [.08]], [[.05], [-.015]]],
        neutron_excess=[.05, .04], photon_excess=[.1],
    )
    config.update(
        neutron_groups=2, order=1, materials=[material], cell_material=[0],
        source=[[1, 0, 0], [0, 0, 0]], focus=dict(center=[.25, .1, 0], radius=.65, fraction=.55),
        detectors=[dict(config["detectors"][0], response=[0, 0, 1])],
    )
    return system, config


def test_focused_p1_prompt_planes_and_green_fold():
    system, config = _coupled()
    planes = [dict(center=[0, 0, 0], normal=[1, 0, 0]),
              dict(center=[0, 0, 0], normal=[-1, 0, 0]),
              dict(center=[0, 2, 0], normal=[1, 0, 0], radius=.1)]
    result = pyalea.detector_response(system, dict(config, planes=planes, contribution=True))
    interface = pyalea.detector_response(system, dict(config, sides=[[-1, 1]]))
    _assert_reports(result)
    assert result["rates"][0] > 0 and result["multiplication"] > 0
    assert result["scattered"][0, 0, 0] > 0
    np.testing.assert_allclose(result["crossings"][:, :1], interface["crossings"], rtol=1e-10, atol=1e-16)
    np.testing.assert_array_equal(result["crossings"][0, 0, :, ::-1], result["crossings"][0, 1])
    net = result["crossings"][0, 0, :, 0] - result["crossings"][0, 0, :, 1]
    assert net.sum() == pytest.approx(result["rates"][0], rel=1e-10)
    rate = ((result["direct"] + result["scattered"])*config["source"] *
            config["detectors"][0]["volumes"][:, None]).sum()
    assert rate == pytest.approx(result["rates"][0], rel=1e-10)


@pytest.mark.parametrize("changes, error", [
    (dict(neutron_groups=0), ValueError), (dict(photon_groups=2.5), TypeError),
    (dict(neutron_groups=2**64), OverflowError), (dict(order=33), ValueError),
    (dict(cell_material=[]), ValueError), (dict(cell_material=[0]), ValueError),
    (dict(cell_material=[-2]), ValueError), (dict(cell_material=[-1.0]), TypeError),
    (dict(meshes=[]), ValueError), (dict(meshes=[dict(kind="xy", cuts=[0])]), ValueError),
    (dict(meshes=[dict(kind="x", cuts=[1, 0])]), ValueError),
    (dict(source=[1, 0, 1, 0]), ValueError), (dict(source=[[1, 0], [np.nan, 0]]), ValueError),
    (dict(mode="other"), ValueError), (dict(mode="forward\0adjoint"), ValueError),
    (dict(mode="forward", contribution=True), ValueError),
    (dict(mode="adjoint", current=True), ValueError), (dict(current=1), TypeError),
    (dict(sides=[[0.5, 1]]), ValueError), (dict(sides=[[255, 1]]), ValueError),
    (dict(sides=[[-1, -1]]), ValueError), (dict(planes=[]), ValueError),
    (dict(planes=[dict(center=[0, 0, 0], normal=[0, 0, 0])]), ValueError),
    (dict(planes=[dict(center=[0, 0, 0], normal=[1, 0, 0], radius=-1)]), ValueError),
    (dict(planes=[], current=True), ValueError), (dict(planes=[], sides=[]), ValueError),
    (dict(focus=dict(center=[9, 0, 0], radius=1, fraction=.5)), ValueError),
    (dict(detectors=[]), ValueError),
])
def test_malformed_configuration(changes, error):
    system, config = _vacuum()
    with pytest.raises(error):
        pyalea.detector_response(system, dict(config, **changes))


def test_missing_bad_shapes_and_nonconvergence():
    system, config = _coupled()
    with pytest.raises(KeyError, match="source"):
        pyalea.detector_response(system, {k: v for k, v in config.items() if k != "source"})
    with pytest.raises(KeyError, match="volumes"):
        pyalea.detector_response(system, dict(config, mode="adjoint", detectors=[
            {k: v for k, v in config["detectors"][0].items() if k != "volumes"}]))
    with pytest.raises(ValueError, match="prompt_transfer"):
        pyalea.detector_response(system, dict(config, materials=[
            dict(config["materials"][0], prompt_transfer=[[.3], [.08]])]))
    with pytest.raises(ValueError, match="together"):
        pyalea.detector_response(system, dict(config, materials=[
            {k: v for k, v in config["materials"][0].items() if k != "prompt_transfer"}]))
    with pytest.raises(RuntimeError, match="forward solve did not converge"):
        pyalea.detector_response(system, dict(config, options=dict(config["options"], max_iterations=1)))
    with pytest.raises(RuntimeError, match="adjoint solve.*did not converge"):
        pyalea.detector_response(system, dict(config, mode="adjoint",
                                              options=dict(config["options"], max_iterations=1)))


def test_solve_inputs_survive_python_coercion_side_effects():
    system, config = _vacuum()
    first = config["detectors"][0]
    first["response"] = np.array([1., 0.])
    expected = pyalea.detector_response(system, config)

    class Radius:
        def __float__(self):
            first["response"].fill(0)
            system.reset()
            return 0.1

    config["detectors"][1]["radius"] = Radius()
    actual = pyalea.detector_response(system, config)
    assert system.cell_count == 0
    np.testing.assert_array_equal(actual["rates"], expected["rates"])
    np.testing.assert_array_equal(actual["direct"], expected["direct"])


def test_direct_green_matches_d036_adjoint(camera_backend):
    system, config, _ = camera_backend["_plasma_camera"]()
    expected = pyalea.detector_response(system, dict(config, mode="adjoint"))["direct"]
    direct_config = {key: value for key, value in config.items() if key not in ("options", "focus")}
    direct = pyalea.direct_green(system=system, config=direct_config)
    assert direct.dtype == np.float64 and direct.flags.owndata
    assert direct.flags.c_contiguous
    np.testing.assert_array_equal(direct, expected)


@pytest.mark.parametrize("bins", [20, 40])
def test_refined_plasma_grid_preserves_clipped_volumes(camera_backend, bins):
    volume_grid = camera_backend["_plasma_volume_grid"]
    _, _, coarse = volume_grid()
    r_edges, z_edges, volumes = volume_grid(bins)
    assert r_edges.shape == z_edges.shape == (bins + 1,)
    assert volumes.shape == (bins, bins)
    half_torus = 3 * np.pi**2
    np.testing.assert_allclose([volumes[:bins//2].sum(), volumes[bins//2:].sum()],
                               half_torus, rtol=2e-15)
    refinement = bins // 10
    coarsened = volumes.reshape(10, refinement, 10, refinement).sum(axis=(1, 3))
    np.testing.assert_allclose(coarsened, coarse, rtol=1e-12, atol=1e-14)


def test_direct_green_traces_fine_plasma_without_chord_coverage(camera_backend):
    system, config, (_, _, volumes) = camera_backend["_plasma_camera"](n=40, ray_count=1)
    result = pyalea.direct_green(system, config)
    region_volumes = config["detectors"][0]["volumes"]
    assert result.shape == (4, len(region_volumes), 3)
    assert np.count_nonzero(region_volumes) == np.count_nonzero(volumes)
    assert np.isfinite(result).all()
    assert np.any(result > 0)
    assert not result[:, region_volumes == 0, :].any()


@pytest.mark.parametrize("changes, error", [
    (dict(volumes=[1]), ValueError),
    (dict(volumes=[1, -1]), ValueError),
    (dict(response=[1, -1]), ValueError),
    (dict(normal=[0, 0, 0]), ValueError),
    (dict(max_distance=0), ValueError),
    (dict(cosine_bins=0), ValueError),
    (dict(cosine_bins=2**63, direction_azimuths=4), OverflowError),
])
def test_direct_green_rejects_invalid_detector(changes, error):
    system, config = _vacuum()
    config["detectors"] = [dict(config["detectors"][0], **changes)]
    with pytest.raises(error):
        pyalea.direct_green(system, config)


def test_direct_green_requires_volumes_and_valid_geometry():
    system, config = _vacuum()
    volumes = config["detectors"][0].pop("volumes")
    with pytest.raises(KeyError, match="volumes"):
        pyalea.direct_green(system, config)
    config["detectors"][0]["volumes"] = volumes
    system.surface_set_boundary(1, "reflective")
    with pytest.raises(RuntimeError, match="direct_green failed"):
        pyalea.direct_green(system, config)
