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


def _mixed_orders():
    system, config = _coupled()
    material = config["materials"][0]
    config["materials"] = [dict(
        material,
        neutron_transfer=material["neutron_transfer"] + [
            [[.015, .01], [0, -.01]], [[.005, -.002], [0, .003]],
        ],
        prompt_transfer=material["prompt_transfer"] + [[[.012], [-.003]]],
    )]
    config["angular_orders"] = dict(neutron=3, photon=1, prompt=2)
    del config["order"]
    config["options"] = dict(config["options"], tolerance=1e-13, max_iterations=200)
    config["source"] = [[1., .2, .3], [.2, .1, .4]]
    config["detectors"].append(dict(config["detectors"][0], response=[1, .5, 0]))
    return system, config


def _padded_orders(config):
    padded = {key: value for key, value in config.items() if key != "angular_orders"}
    padded["order"] = order = max(config["angular_orders"].values())
    material = config["materials"][0]
    padded["materials"] = [dict(material)]
    for species in ("neutron", "photon", "prompt"):
        key = f"{species}_transfer"
        planes = np.asarray(material[key])
        padded["materials"][0][key] = np.pad(planes, ((0, order+1-len(planes)), (0, 0), (0, 0)))
    return padded


@pytest.mark.parametrize("mode", ["forward", "adjoint", "combined"])
def test_mixed_orders_match_padded_classic(mode):
    system, config = _mixed_orders()
    config["mode"] = mode
    if mode == "combined":
        config.update(contribution=True, planes=[dict(center=[0, 0, 0], normal=[1, 0, 0])])
    expected = pyalea.detector_response(system, _padded_orders(config))
    assert "solver" not in expected and "moments_per_region" not in expected
    for solver, resolved, moments in [
        (None, "classic", 48), ("classic", "classic", 48),
        ("compact", "compact", 41), ("auto", "compact", 41),
    ]:
        run = dict(config)
        if solver is not None:
            run.update(order=3, options=dict(config["options"], solver=solver))
        result = pyalea.detector_response(system, run)
        assert result["solver"] == resolved
        assert result["moments_per_region"] == moments
        assert set(result) == set(expected) | {"solver", "moments_per_region"}
        _assert_reports(result, forward=mode != "adjoint", adjoint=mode != "forward")
        for key in expected.keys() - {"reports"}:
            np.testing.assert_allclose(result[key], expected[key], rtol=1e-10, atol=1e-12)
        if mode == "combined":
            assert np.any(result["crossings"] > 0) and np.any(result["contribution"] > 0)
            volumes = np.asarray([d["volumes"] for d in config["detectors"]])
            folded = np.sum((result["direct"] + result["scattered"]) * config["source"] *
                            volumes[:, :, None], axis=(1, 2))
            np.testing.assert_allclose(folded, result["rates"], rtol=1e-10, atol=1e-12)


def test_compact_current_and_interface_crossings_match_classic():
    system, config = _mixed_orders()
    config.update(current=True, sides=[[-1, 1]])
    expected = pyalea.detector_response(system, config)
    result = pyalea.detector_response(system, dict(config, options=dict(config["options"], solver="compact")))
    _assert_reports(result)
    for key in ("current", "crossings"):
        assert np.any(result[key])
        np.testing.assert_allclose(result[key], expected[key], rtol=1e-10, atol=1e-12)


def test_explicit_solver_with_legacy_order_and_auto_without_savings():
    system, config = _coupled()
    expected = pyalea.detector_response(system, config)
    for solver in ("classic", "compact", "auto"):
        result = pyalea.detector_response(system, dict(config, options=dict(config["options"], solver=solver)))
        assert result["solver"] == ("classic" if solver == "auto" else solver)
        assert result["moments_per_region"] == 12
        _assert_reports(result)
        for key in ("rates", "direct", "scattered", "multiplication"):
            np.testing.assert_allclose(result[key], expected[key], rtol=1e-10, atol=1e-12)


def test_direct_green_mixed_orders_with_optional_options():
    system, config = _mixed_orders()
    config.pop("options")
    expected = pyalea.direct_green(system, _padded_orders(config))
    np.testing.assert_array_equal(pyalea.direct_green(system, config), expected)
    for options in (None, "compact", []):
        result = pyalea.direct_green(system, dict(config, options=options))
        np.testing.assert_array_equal(result, expected)
    for solver in ("classic", "compact", "auto"):
        result = pyalea.direct_green(system, dict(config, options=dict(solver=solver)))
        np.testing.assert_array_equal(result, expected)
        assert result.flags.owndata


@pytest.mark.parametrize("solve", [pyalea.detector_response, pyalea.direct_green])
def test_invalid_angular_configuration(solve):
    system, config = _mixed_orders()
    orders = config["angular_orders"]
    for changes, error, match in [
        (dict(angular_orders=None), TypeError, "angular_orders"),
        (dict(angular_orders=dict(neutron=3, photon=1)), KeyError, "prompt"),
        (dict(angular_orders=dict(orders, photon=True)), TypeError, "photon"),
        (dict(angular_orders=dict(orders, neutron=33)), ValueError, "neutron"),
        (dict(angular_orders=dict(orders, prompt=-1)), OverflowError, "negative"),
        (dict(order=2), ValueError, "maximum of angular_orders"),
        (dict(options=dict(config["options"], solver=None)), TypeError, "solver"),
        (dict(options=dict(config["options"], solver="compact\0")), ValueError, "solver"),
    ]:
        with pytest.raises(error, match=match):
            solve(system, dict(config, **changes))
    for key in ("neutron_transfer", "photon_transfer", "prompt_transfer"):
        material = config["materials"][0]
        wrong_planes = material[key][:-1] if key == "neutron_transfer" else material[key] + material[key][:1]
        with pytest.raises(ValueError, match=key):
            solve(system, dict(config, materials=[dict(material, **{key: wrong_planes})]))


def test_angular_configuration_survives_python_coercion_side_effects():
    system, config = _mixed_orders()
    config["options"]["solver"] = "compact"
    expected = pyalea.detector_response(system, config)

    class NeutronOrder:
        def __index__(self):
            config["angular_orders"].clear()
            config["options"].clear()
            system.reset()
            return 3

    config["angular_orders"]["neutron"] = NeutronOrder()
    result = pyalea.detector_response(system, config)
    assert system.cell_count == 0
    assert result["solver"] == expected["solver"]
    assert result["moments_per_region"] == expected["moments_per_region"]
    np.testing.assert_array_equal(result["rates"], expected["rates"])


@pytest.mark.parametrize("changes, error", [
    (dict(neutron_groups=0), ValueError), (dict(photon_groups=2.5), TypeError),
    (dict(neutron_groups=2**64), OverflowError), (dict(order=33), ValueError),
    (dict(options=None), TypeError),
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
