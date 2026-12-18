# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
#
# SPDX-License-Identifier: MPL-2.0

import numpy as np
import pytest

import pyalea


GEOMETRY = """Void transport smoke
c
1 0 -1 imp:n=1 imp:p=1
99 0 1 imp:n=0 imp:p=0

1 s 0 0 0 2
"""


@pytest.mark.parametrize("particle", ["neutron", "photon"])
def test_fixed_source_and_tallies(tmp_path, particle):
    xsdir_path = tmp_path / "xsdir"
    xsdir_path.write_text(
        "directory\n1001.80c 1.0 dummy.ace 0 1 1 1 0 0 2.5301e-8\n"
    )
    system = pyalea.load_mcnp_string(GEOMETRY)
    xsdir = pyalea.XsDir(str(xsdir_path))
    config = {
        "histories": 4,
        "seed": 7,
        "boundary_distance_tolerance": 0.0,
        "source": {
            "particle": particle,
            "energy": 2.0,
            "space": {"type": "point", "position": [0, 0, 0]},
            "angle": {"type": "monodirectional", "direction": [1, 0, 0]},
        },
        "tallies": [
            {"score": "track_length", "particle": particle},
            {"score": "track_length", "domain": "mesh", "particle": particle,
             "lower": [-2, -2, -2], "upper": [2, 2, 2],
             "dimensions": [2, 1, 1], "energy_edges": [0, 3]},
        ],
    }
    result = pyalea.transport_run(system, xsdir, config)
    assert result["histories"] == 4
    assert result["leaked"] == 4
    assert isinstance(result["track_length"], np.ndarray)
    assert result["track_length"].dtype == np.float64
    assert isinstance(result["track_length_squared"], np.ndarray)
    assert result["tallies"][0]["bin_ids"].dtype == np.dtype(np.intc)
    assert result["tallies"][0]["bin_ids"].tolist() == [1, 99]
    for tally in result["tallies"]:
        for key in ("sum", "sum_squared", "mean", "standard_error"):
            assert isinstance(tally[key], np.ndarray)
            assert tally[key].dtype == np.float64
            assert tally[key].flags.owndata
    assert result["tallies"][1]["bin_ids"] is None
    assert result["tallies"][1]["energy_edges"].tolist() == [0, 3]
    assert result["tallies"][0]["mean"][0] == pytest.approx(2.0)
    assert result["tallies"][0]["standard_error"][0] == 0
    np.testing.assert_allclose(result["tallies"][1]["mean"], [0.0, 2.0])
    replay = pyalea.transport_run(system, xsdir, config)
    for first, second in zip(result["tallies"], replay["tallies"]):
        np.testing.assert_array_equal(first["sum"], second["sum"])
        np.testing.assert_array_equal(first["mean"], second["mean"])


PLANE_CURRENT = {
    "score": "surface_current", "domain": "surface", "shape": "plane",
    "center": [1, 0, 0], "normal": [-2, 0, 0],
}
NEXT_EVENT_DISK = {
    **PLANE_CURRENT, "shape": "disk", "radius": 0.5,
    "estimator": "next_event", "history": "collided",
}
SPHERE_BIAS = {"center": [5.5, 0, 0], "radius": 2.17, "fraction": 0.8}


@pytest.fixture
def surface_transport(tmp_path):
    xsdir_path = tmp_path / "xsdir"
    xsdir_path.write_text(
        "directory\n1001.80c 1.0 dummy.ace 0 1 1 1 0 0 2.5301e-8\n"
    )
    xsdir = pyalea.XsDir(str(xsdir_path))

    def run(tallies, *, geometry=GEOMETRY, reflective=(), **options):
        system = pyalea.load_mcnp_string(geometry)
        for surface_id in reflective:
            system.surface_set_boundary(surface_id, "reflective")
        return pyalea.transport_run(system, xsdir, {
            "histories": 4,
            "boundary_distance_tolerance": 0.0,
            "source": {"particle": "photon", "energy": 2.0,
                       "space": {"type": "point", "position": [0, 0, 0]},
                       "angle": {"type": "monodirectional", "direction": [1, 0, 0]}},
            "tallies": tallies,
            **options,
        })

    return run


@pytest.mark.parametrize("species,other", [("neutron", "photon"), ("photon", "neutron")])
def test_surface_current_energy_mu_response_and_species(surface_transport, species, other):
    energy_edges = np.array([0.0, 2.0, 3.0])
    mu_edges = np.array([0.0, 0.5, 1.0])
    response = np.array([0.25, 3.0])
    source = {"particle": species, "energy": 2.0, "weight": 2.0,
              "space": {"type": "point", "position": [0, 0, 0]},
              "angle": {"type": "monodirectional", "direction": [3, 4, 0]}}
    tally = {**PLANE_CURRENT, "particle": species, "history": "uncollided",
             "mu_min": 0.5, "energy_edges": energy_edges,
             "mu_edges": mu_edges, "response": response}
    weighted, wrong_species, outgoing, start, upper_energy, mu_excluded = surface_transport([
        tally,
        {**tally, "particle": other},
        {**tally, "normal": [2, 0, 0]},
        {**tally, "center": [0, 0, 0]},
        {**tally, "energy_edges": [0, 1, 2]},
        {**tally, "mu_min": 0.75},
    ], source=source)["tallies"]
    assert weighted["score"] == "surface_current"
    assert weighted["domain"] == "surface"
    assert weighted["shape"] == "plane"
    assert weighted["history"] == "uncollided"
    assert weighted["particle"] == species
    assert weighted["mu_min"] == 0.5
    assert weighted["mu_bin_count"] == 2
    assert weighted["energy_group_count"] == 2
    assert weighted["spatial_bin_count"] == 2
    assert weighted["bin_count"] == 4
    assert weighted["bin_ids"] is None
    assert weighted["center"] == (1, 0, 0)
    assert weighted["normal"] == (-1, 0, 0)
    for key, original, expected in [
        ("energy_edges", energy_edges, [0, 2, 3]),
        ("mu_edges", mu_edges, [0, 0.5, 1]),
        ("response", response, [0.25, 3]),
    ]:
        original[:] = -1
        assert weighted[key].flags.owndata
        np.testing.assert_array_equal(weighted[key], expected)
    np.testing.assert_array_equal(weighted["sum"], [0, 0, 0, 24])
    np.testing.assert_array_equal(weighted["sum_squared"], [0, 0, 0, 144])
    np.testing.assert_array_equal(weighted["mean"], [0, 0, 0, 6])
    np.testing.assert_array_equal(weighted["standard_error"], np.zeros(4))
    for missed in (wrong_species, outgoing, start, upper_energy, mu_excluded):
        np.testing.assert_array_equal(missed["mean"], np.zeros(4))


def test_surface_current_patch_edges_and_single_history(surface_transport):
    disk = {**PLANE_CURRENT, "shape": "disk", "center": [1, 0.5, 0], "radius": 0.5}
    rectangle = {**PLANE_CURRENT, "shape": "rectangle", "center": [1, 0.5, 0.25],
                 "axis_u": [3, 2, 0], "half_width": 0.5, "half_height": 0.25}
    tallies = surface_transport([
        disk,
        {**disk, "radius": 0.49},
        rectangle,
        {**rectangle, "half_height": 0.24},
        {**PLANE_CURRENT, "mu_min": 1, "mu_edges": [0, 0.5, 1]},
        {**PLANE_CURRENT, "mu_edges": [0, 0.5, 0.9]},
        {"score": "track_length"},
    ], histories=1)["tallies"]
    np.testing.assert_array_equal(
        [t["mean"][0] for t in tallies[:4]], [1, 0, 1, 0]
    )
    assert tallies[0]["radius"] == 0.5
    assert tallies[0]["history"] == "all"
    assert tallies[0]["mu_edges"] is None
    assert tallies[0]["response"] is None
    assert tallies[0]["mu_bin_count"] == 0
    assert tallies[0]["spatial_bin_count"] == 1
    assert tallies[2]["axis_u"] == (0, 1, 0)
    assert tallies[2]["half_width"] == 0.5
    assert tallies[2]["half_height"] == 0.25
    np.testing.assert_array_equal(tallies[4]["mean"], [0, 1])
    np.testing.assert_array_equal(tallies[5]["mean"], [0, 0])
    assert all(np.isnan(t["standard_error"]).all() for t in tallies[:6])
    np.testing.assert_array_equal(tallies[6]["standard_error"], [0, 0])


def test_surface_current_disk_solid_angle_and_uncertainty(surface_transport):
    source = pyalea.Source({
        "particle": "photon", "energy": 2, "weight": 2,
        "space": {"type": "point", "position": [0, 0, 0]},
        "angle": {"type": "isotropic"},
    })
    histories = 4096
    seed = 41
    distance = 1.0
    radius = 0.75
    cutoff = distance / np.hypot(distance, radius)
    directions = pyalea.sample_source(source, histories, seed)["direction"]
    events = 2.0 * (directions[:, 0] >= cutoff)
    tally, = surface_transport(
        [{**PLANE_CURRENT, "shape": "disk", "radius": radius}],
        histories=histories, seed=seed, source=source,
    )["tallies"]
    assert tally["sum"][0] == events.sum()
    assert tally["sum_squared"][0] == np.square(events).sum()
    assert tally["mean"][0] == events.mean()
    assert tally["standard_error"][0] == pytest.approx(events.std(ddof=1) / np.sqrt(histories))
    probability = (1 - cutoff) / 2
    error = 2 * np.sqrt(probability * (1 - probability) / histories)
    assert tally["mean"][0] == pytest.approx(2 * probability, abs=5 * error)


@pytest.mark.parametrize("particle", ["neutron", "photon"])
def test_next_event_disk_excludes_uncollided_flights(surface_transport, particle):
    source = {
        "particle": particle, "energy": 2.0,
        "space": {"type": "point", "position": [0, 0, 0]},
        "angle": {"type": "monodirectional", "direction": [1, 0, 0]},
    }
    disk = {**PLANE_CURRENT, "shape": "disk", "radius": 0.5, "particle": particle}
    result = surface_transport([
        disk,
        {**disk, "estimator": "crossing"},
        {**NEXT_EVENT_DISK, "particle": particle},
    ], source=source)
    assert result["collisions"] == result["photon_collisions"] == 0
    default, crossing, next_event = result["tallies"]
    assert default["estimator"] == crossing["estimator"] == "crossing"
    assert next_event["estimator"] == "next_event"
    assert next_event["particle"] == particle
    assert next_event["shape"] == "disk"
    assert next_event["history"] == "collided"
    np.testing.assert_array_equal(default["mean"], [1.0])
    np.testing.assert_array_equal(crossing["mean"], default["mean"])
    for key in ("sum", "sum_squared", "mean", "standard_error"):
        np.testing.assert_array_equal(next_event[key], [0.0])


@pytest.mark.parametrize("tally", [
    {**PLANE_CURRENT, "estimator": "next_event", "history": "collided"},
    {**NEXT_EVENT_DISK, "history": "uncollided"},
    {**NEXT_EVENT_DISK, "history": "all"},
    {**PLANE_CURRENT, "shape": "disk", "radius": 0.5, "estimator": "next_event"},
])
def test_next_event_requires_collided_disk(surface_transport, tally):
    with pytest.raises(ValueError, match="requires disk shape and collided history"):
        surface_transport([tally])


@pytest.mark.parametrize("estimator,exception,message", [
    ("analogue", ValueError, "unknown estimator"),
    ("next_event\0extra", ValueError, "unknown estimator"),
    (None, TypeError, "estimator must be a string"),
])
def test_surface_current_invalid_estimator(surface_transport, estimator, exception, message):
    with pytest.raises(exception, match=message):
        surface_transport([{**NEXT_EVENT_DISK, "estimator": estimator}])


def test_sphere_bias_disk_tally_reduces_variance(surface_transport):
    analogue = {
        "particle": "photon", "energy": 2.0, "weight": 2.0,
        "space": {"type": "point", "position": [0, 0, 0]},
        "angle": {"type": "isotropic"},
    }
    biased = {**analogue, "angle": {"type": "isotropic", "sphere_bias": SPHERE_BIAS}}
    histories, seed = 8192, 41
    radius = 0.375
    disk = {**PLANE_CURRENT, "shape": "disk", "radius": radius, "history": "uncollided"}
    cutoff = 1 / np.hypot(1, radius)
    disk_fraction = (1 - cutoff) / 2
    sphere_cutoff = np.sqrt(1 - (SPHERE_BIAS["radius"] / SPHERE_BIAS["center"][0])**2)
    assert cutoff > sphere_cutoff
    sphere_fraction = (1 - sphere_cutoff) / 2
    fraction = SPHERE_BIAS["fraction"]
    biased_density_ratio = 1 - fraction + fraction / sphere_fraction

    errors = []
    for source, density_ratio in [(analogue, 1), (biased, biased_density_ratio)]:
        samples = pyalea.sample_source(source, histories, seed)
        events = samples["weight"] * (samples["direction"][:, 0] >= cutoff)
        tally, = surface_transport([disk], histories=histories, seed=seed, source=source)["tallies"]
        assert tally["sum"][0] == pytest.approx(events.sum())
        assert tally["sum_squared"][0] == pytest.approx(np.square(events).sum())
        error = tally["standard_error"][0]
        assert error == pytest.approx(events.std(ddof=1) / np.sqrt(histories))

        weight = analogue["weight"]
        exact_mean = weight * disk_fraction
        exact_error = weight * np.sqrt(disk_fraction * (1 / density_ratio - disk_fraction)
                                       / histories)
        assert tally["mean"][0] == pytest.approx(exact_mean, abs=5 * exact_error)
        errors.append(error)
    assert errors[1] < errors[0] / 4


def test_surface_current_boundary_and_reflection(surface_transport):
    geometry = """Void with internal interface and mirror
1 0 -1 -3
2 0 1 -2 -3
3 0 2 -3
99 0 3 imp:n=0 imp:p=0

1 px 0.5
2 px 1
3 so 2
"""
    boundary = {"score": "surface_current", "domain": "surface", "shape": "boundary",
                "surface_id": 1, "history": "uncollided", "mu_min": 1}
    plane = {**PLANE_CURRENT, "center": [0.5, 0, 0]}
    result = surface_transport([
        boundary,
        {**boundary, "surface_id": 2},
        {**boundary, "surface_id": 3},
        {**boundary, "history": "collided"},
        {**boundary, "time_min": 1e-11, "time_max": 2e-11, "material_id": -1},
        {**boundary, "material_id": 1},
        plane,
        {**plane, "normal": [2, 0, 0]},
    ], geometry=geometry, reflective=[2])
    assert result["leaked"] == 4
    assert result["reflections"] == 4
    assert result["collisions"] == 0
    tallies = result["tallies"]
    assert tallies[0]["surface_id"] == 1
    assert tallies[0]["shape"] == "boundary"
    np.testing.assert_array_equal([t["mean"][0] for t in tallies], [2, 1, 1, 0, 1, 0, 1, 1])
    assert tallies[0]["sum"][0] == 8
    assert tallies[0]["sum_squared"][0] == 16
    assert tallies[0]["standard_error"][0] == 0


@pytest.mark.parametrize("updates,removed,message", [
    ({}, "domain", "surface_current score requires surface domain"),
    ({}, "score", "surface_current score requires surface domain"),
    ({}, "shape", "requires shape"),
    ({"shape": "sphere"}, None, "unknown shape"),
    ({"history": "direct"}, None, "unknown history"),
    ({}, "center", "missing center"),
    ({}, "normal", "missing normal"),
    ({"normal": [0, 0]}, None, "normal must have three elements"),
    ({"normal": [0, 0, 0]}, None, "invalid surface tally"),
    ({"center": [np.nan, 0, 0]}, None, "invalid surface tally"),
    ({"shape": "disk"}, None, "missing radius"),
    ({"shape": "disk", "radius": 0}, None, "invalid surface tally"),
    ({"shape": "rectangle"}, None, "missing axis_u"),
    ({"shape": "rectangle", "axis_u": [1, 0, 0],
      "half_width": 1, "half_height": 2}, None, "invalid surface tally"),
    ({"shape": "rectangle", "axis_u": [0, 1, 0],
      "half_width": 1}, None, "missing half_height"),
    ({"radius": 1}, None, "radius is incompatible"),
    ({"surface_id": 1}, None, "surface_id is incompatible"),
    ({"dimensions": [1, 1, 1]}, None, "dimensions is incompatible"),
    ({"reaction_mt": 0}, None, "reaction_mt is incompatible"),
    ({"nuclide_zaid": 1001}, None, "nuclide_zaid is incompatible"),
    ({"mu_bin_count": 2}, None, "mu_bin_count is incompatible"),
    ({"energy_group_count": 1}, None, "energy_group_count is incompatible"),
    ({"mu_min": -0.1}, None, "invalid surface tally"),
    ({"mu_min": np.nan}, None, "invalid surface tally"),
    ({"mu_edges": [0]}, None, "mu_edges needs"),
    ({"mu_edges": [0, 0.5, 0.5]}, None, "invalid surface tally"),
    ({"mu_edges": [0, 1.1]}, None, "invalid surface tally"),
    ({"energy_edges": [0, 3, 1]}, None, "invalid surface tally"),
    ({"response": [1]}, None, "response requires one entry per energy group"),
    ({"energy_edges": [0, 1, 3], "response": [1]}, None, "response requires"),
    ({"energy_edges": [0, 3], "response": [1, 2]}, None, "response requires"),
    ({"energy_edges": [0, 3], "response": [-1]}, None, "invalid surface tally"),
    ({"energy_edges": [0, 3], "response": [np.inf]}, None, "invalid surface tally"),
])
def test_surface_current_validation(surface_transport, updates, removed, message):
    tally = {**PLANE_CURRENT, **updates}
    if removed:
        del tally[removed]
    with pytest.raises(ValueError, match=message):
        surface_transport([tally])


@pytest.mark.parametrize("extra, message", [
    ({}, "missing surface_id"),
    ({"surface_id": -1}, "surface_id must be a positive int"),
    ({"surface_id": 1, "normal": [-1, 0, 0]}, "normal is incompatible"),
])
def test_surface_current_boundary_validation(surface_transport, extra, message):
    with pytest.raises(ValueError, match=message):
        surface_transport([
            {"score": "surface_current", "domain": "surface", "shape": "boundary", **extra}
        ])


@pytest.mark.parametrize("key,value", [
    ("mu_min", 0.5), ("estimator", "next_event"), ("estimator", "crossing"),
])
def test_non_surface_tally_rejects_surface_options(surface_transport, key, value):
    with pytest.raises(ValueError, match=f"{key} is incompatible"):
        surface_transport([{"score": "track_length", key: value}])


def test_transport_recovery_is_opt_in(tmp_path):
    xsdir_path = tmp_path / "xsdir"
    xsdir_path.write_text("directory\n1001.80c 1.0 dummy.ace 0 1 1 1 0 0 2.5301e-8\n")
    xsdir = pyalea.XsDir(str(xsdir_path))
    system = pyalea.load_mcnp_string(
        "Thin gap in a filled sphere\n1 0 -3 fill=7\n2 0 3 imp:n=0\n"
        "11 0 -1 u=7\n12 0 2 u=7\n\n1 px 1\n2 px 1.00000000005\n3 so 3\n"
    )
    config = {"source": {"particle": "neutron", "energy": 2.0,
                         "space": {"type": "point", "position": [0, 0, 0]},
                         "angle": {"type": "monodirectional", "direction": [1, 0, 0]}}}
    with pytest.raises(RuntimeError, match="transport failed"):
        pyalea.transport_run(system, xsdir, config)
    config["navigation_validation"] = "transport"
    result = pyalea.transport_run(system, xsdir, config)
    assert result["leaked"] == 1
    assert result["recovery"] == {"gaps": 1, "overlaps": 0,
                                  "distance_cm": pytest.approx(5e-11, abs=1e-16),
                                  "last_enter_surface_id": 1, "last_exit_surface_id": 2}


def test_box_source_and_invalid_tally(tmp_path):
    xsdir_path = tmp_path / "xsdir"
    xsdir_path.write_text(
        "directory\n1001.80c 1.0 dummy.ace 0 1 1 1 0 0 2.5301e-8\n"
    )
    system = pyalea.load_mcnp_string(GEOMETRY)
    xsdir = pyalea.XsDir(str(xsdir_path))
    config = {
        "histories": 8,
        "source": {"particle": "neutron", "energy": 14.1,
                   "space": {"type": "box", "lower": [0, 0, 0],
                             "upper": [0, 0, 0]},
                   "angle": {"type": "isotropic"}},
        "tallies": [{"score": "track_length", "domain": "cell"}],
    }
    assert pyalea.transport_run(system, xsdir, config)["leaked"] == 8
    config["tallies"] = [{"score": "invalid"}]
    with pytest.raises(ValueError, match="unknown score"):
        pyalea.transport_run(system, xsdir, config)


def test_prepared_source_preview_and_reuse_without_nuclear_data(tmp_path):
    spec = {
        "particle": "photon",
        "space": {"type": "point", "position": [0, 0, 0]},
        "angle": {"type": "isotropic"},
        "energy": {"type": "mono", "value": 2.0},
        "time": {"type": "constant", "value": 0.25},
    }
    source = pyalea.Source(spec)
    preview = pyalea.sample_source(source, histories=5, seed=77, history_offset=4)
    assert preview["position"].shape == (5, 3)
    assert preview["direction"].shape == (5, 3)
    assert preview["position"].dtype == np.float64
    np.testing.assert_array_equal(preview["history_id"], [4, 5, 6, 7, 8])
    np.testing.assert_allclose(np.linalg.norm(preview["direction"], axis=1), 1)
    np.testing.assert_array_equal(preview["energy"], [2] * 5)
    np.testing.assert_array_equal(preview["particle"], [1] * 5)
    np.testing.assert_array_equal(preview["time"], [0.25] * 5)
    replay = pyalea.sample_source(source, 1, 77, 6)
    np.testing.assert_array_equal(replay["direction"][0], preview["direction"][2])
    with pytest.raises(ValueError, match="inside space and angle"):
        pyalea.Source({**spec, "kind": "fixed"})

    xsdir_path = tmp_path / "xsdir"
    xsdir_path.write_text(
        "directory\n1001.80c 1.0 dummy.ace 0 1 1 1 0 0 2.5301e-8\n"
    )
    system = pyalea.load_mcnp_string(GEOMETRY)
    result = pyalea.transport_run(system, pyalea.XsDir(str(xsdir_path)), {
        "histories": 5, "seed": 77, "history_offset": 4, "source": source,
        "tallies": [{"score": "track_length", "particle": "photon"}],
    })
    assert result["leaked"] == 5
    assert result["tallies"][0]["mean"][0] == pytest.approx(2)


@pytest.mark.parametrize("space", [
    {"type": "line", "start": [0, 0, 0], "end": [2, 0, 0]},
    {"type": "sphere", "center": [0, 0, 0],
     "inner_radius": 0.5, "outer_radius": 1},
    {"type": "cylinder", "base": [0, 0, 0], "axis": [0, 0, 2],
     "inner_radius": 0.5, "outer_radius": 1},
])
def test_analytic_spatial_source_preview(space):
    source = pyalea.Source({
        "space": space, "angle": {"type": "isotropic"}, "energy": 14.1,
    })
    samples = pyalea.sample_source(source, 100, 13)
    points = samples["position"]
    assert points.shape == (100, 3)
    if space["type"] == "line":
        assert np.all((points[:, 0] >= 0) & (points[:, 0] <= 2))
        assert np.all(points[:, 1:] == 0)
    elif space["type"] == "sphere":
        radius = np.linalg.norm(points, axis=1)
        assert np.all((radius >= 0.5) & (radius <= 1))
    else:
        radius = np.linalg.norm(points[:, :2], axis=1)
        assert np.all((radius >= 0.5) & (radius <= 1))
        assert np.all((points[:, 2] >= 0) & (points[:, 2] <= 2))


def test_torus_source_preview_samples_uniform_volume():
    major, minor = 3.0, 1.0
    source = pyalea.Source({
        "space": {"type": "torus", "major_radius": major, "minor_radius": minor},
        "angle": {"type": "isotropic"}, "energy": 14.1,
    })
    samples = pyalea.sample_source(source, 20000, 73)
    x, y, z = samples["position"].T
    radial = np.hypot(x, y)
    assert np.all(np.hypot(radial - major, z) <= minor + 1e-12)
    assert radial.mean() == pytest.approx(major + minor**2 / (4 * major), abs=0.015)
    assert np.mean(z**2) == pytest.approx(minor**2 / 4, abs=0.01)
    np.testing.assert_allclose(np.mean([x, y], axis=1), 0, atol=0.05)
    replay = pyalea.sample_source(source, 4, 73, 123)
    for field in ("position", "direction"):
        np.testing.assert_array_equal(replay[field], samples[field][123:127])


@pytest.mark.parametrize("major, minor", [
    (3, 0), (3, -1), (1, 1), (1, 2), (0, 1),
    (np.inf, 1), (np.nan, 1), (3, np.inf), (3, np.nan),
])
def test_torus_source_rejects_invalid_radii(major, minor):
    with pytest.raises(ValueError, match="invalid source"):
        pyalea.Source({
            "space": {"type": "torus", "major_radius": major, "minor_radius": minor},
            "angle": {"type": "isotropic"}, "energy": 14.1,
        })


@pytest.mark.parametrize("key", ["major_radius", "minor_radius"])
def test_torus_source_requires_both_radii(key):
    space = {"type": "torus", "major_radius": 3.0, "minor_radius": 1.0}
    del space[key]
    with pytest.raises(ValueError, match=key):
        pyalea.Source({"space": space, "angle": {"type": "isotropic"}, "energy": 14.1})


def test_discrete_energy_lines_preview():
    source = pyalea.Source({
        "space": {"type": "point", "position": [0, 0, 0]},
        "angle": {"type": "isotropic"},
        "energy": {"type": "lines", "values": [2.45, 14.1],
                   "weights": [1, 3]},
    })
    samples = pyalea.sample_source(source, 1000, 37)
    assert set(np.unique(samples["energy"])) == {2.45, 14.1}
    assert 0.7 < np.mean(samples["energy"] == 14.1) < 0.8
    replay = pyalea.sample_source(source, 1, 37, 17)
    assert replay["energy"][0] == samples["energy"][17]


@pytest.mark.parametrize("angle, expected", [
    ({"type": "cone", "direction": [0, 0, 1],
      "half_angle": np.pi / 3}, 0.75),
    ({"type": "cosine", "direction": [0, 0, 1]}, 2 / 3),
    ({"type": "tabulated_mu", "direction": [0, 0, 1],
      "mu": [0, 1], "pdf": [0, 2], "interpolation": "linear"}, 2 / 3),
])
def test_angular_distributions(angle, expected):
    source = pyalea.Source({
        "space": {"type": "point", "position": [1, 0, 0]},
        "angle": angle, "energy": 14.1,
    })
    samples = pyalea.sample_source(source, 10000, 19)
    assert np.mean(samples["direction"][:, 2]) == pytest.approx(expected, abs=0.02)


def test_sphere_bias_is_conditional_on_emission_position():
    spec = {
        "space": {"type": "line", "start": [1, -4, 0.5], "end": [7, 4, 0.5]},
        "angle": {"type": "isotropic", "sphere_bias": SPHERE_BIAS},
        "energy": 14.1, "weight": 2.5,
    }
    source = pyalea.Source(spec)
    samples = pyalea.sample_source(source, 20000, 19, 40)
    direction = samples["direction"]
    np.testing.assert_allclose(np.linalg.norm(direction, axis=1), 1, atol=1e-14, rtol=0)
    to_center = SPHERE_BIAS["center"] - samples["position"]
    distance = np.linalg.norm(to_center, axis=1)
    radius = SPHERE_BIAS["radius"]
    outside = distance > radius
    assert np.any(outside) and np.any(~outside)
    np.testing.assert_array_equal(samples["weight"][~outside], spec["weight"])

    cutoff = np.sqrt(1 - (radius / distance[outside])**2)
    cosine = np.sum(direction[outside] * to_center[outside], axis=1) / distance[outside]
    in_cone = cosine >= cutoff
    assert np.any(in_cone) and np.any(~in_cone)
    cone_fraction = (1 - cutoff) / 2
    fraction = SPHERE_BIAS["fraction"]
    np.testing.assert_allclose(
        samples["weight"][outside],
        spec["weight"] / (1 - fraction + fraction * in_cone / cone_fraction),
        rtol=1e-12,
    )
    hit_probability = fraction + (1 - fraction) * cone_fraction
    hit_stddev = np.sqrt(np.sum(hit_probability * (1 - hit_probability)))
    assert in_cone.sum() == pytest.approx(hit_probability.sum(), abs=5 * hit_stddev)
    cone_cosine = (cosine[in_cone] - cutoff[in_cone]) / (1 - cutoff[in_cone])
    assert cone_cosine.mean() == pytest.approx(0.5, abs=5 / np.sqrt(12 * in_cone.sum()))

    replay = pyalea.sample_source(spec, 7, 19, 163)
    for field in samples:
        np.testing.assert_array_equal(replay[field], samples[field][123:130])


@pytest.mark.parametrize("position", [[5.5, 0, 0], [5.5, 2.17, 0]])
def test_sphere_bias_falls_back_to_isotropic_at_or_inside_target(position):
    samples = pyalea.sample_source({
        "space": {"type": "point", "position": position},
        "angle": {"type": "isotropic", "sphere_bias": SPHERE_BIAS},
        "energy": 14.1, "weight": 2.5,
    }, 4096, 19)
    np.testing.assert_array_equal(samples["weight"], 2.5)
    direction = samples["direction"]
    np.testing.assert_allclose(direction.mean(axis=0), 0, atol=0.05)
    np.testing.assert_allclose(np.square(direction).mean(axis=0), 1 / 3, atol=0.025)


def test_sphere_bias_zero_fraction_replays_unbiased_source():
    analogue = {
        "space": {"type": "box", "lower": [-1, -1, -1], "upper": [1, 1, 1]},
        "angle": {"type": "isotropic"},
        "energy": {"type": "lines", "values": [2.45, 14.1], "weights": [1, 3]},
        "weight": 2.5,
    }
    biased = {**analogue, "angle": {
        "type": "isotropic", "sphere_bias": {**SPHERE_BIAS, "fraction": 0.0},
    }}
    reference = pyalea.sample_source(analogue, 100, 19, 40)
    replay = pyalea.sample_source(pyalea.Source(biased), 100, 19, 40)
    for field in reference:
        np.testing.assert_array_equal(replay[field], reference[field])


@pytest.mark.parametrize("bias, exception", [
    (None, TypeError),
    ([], TypeError),
    *[({name: value for name, value in SPHERE_BIAS.items() if name != missing}, ValueError)
      for missing in SPHERE_BIAS],
    ({**SPHERE_BIAS, "center": [0, 0]}, ValueError),
    ({**SPHERE_BIAS, "center": [0, 0, 0, 0]}, ValueError),
    ({**SPHERE_BIAS, "center": {0: 0, 1: 0, 2: 0}}, TypeError),
    ({**SPHERE_BIAS, "center": b"abc"}, TypeError),
    ({**SPHERE_BIAS, "center": ["0", 0, 0]}, TypeError),
    ({**SPHERE_BIAS, "center": [np.inf, 0, 0]}, ValueError),
    ({**SPHERE_BIAS, "center": [0, np.nan, 0]}, ValueError),
    *[({**SPHERE_BIAS, "radius": value}, ValueError) for value in (0, -1, np.inf, np.nan)],
    *[({**SPHERE_BIAS, "fraction": value}, ValueError)
      for value in (-0.1, 1, 1.1, np.inf, np.nan)],
    ({**SPHERE_BIAS, "radius": "2.17"}, TypeError),
    ({**SPHERE_BIAS, "fraction": "0.8"}, TypeError),
])
def test_sphere_bias_rejects_malformed_input(bias, exception):
    with pytest.raises(exception):
        pyalea.Source({
            "space": {"type": "point", "position": [0, 0, 0]},
            "angle": {"type": "isotropic", "sphere_bias": bias},
            "energy": 14.1,
        })


def test_sphere_bias_rejects_nonisotropic_angle_and_top_level_field():
    spec = {"space": {"type": "point", "position": [0, 0, 0]}, "energy": 14.1}
    with pytest.raises(ValueError, match="requires an isotropic angle"):
        pyalea.Source({**spec, "angle": {
            "type": "monodirectional", "direction": [1, 0, 0], "sphere_bias": SPHERE_BIAS,
        }})
    with pytest.raises(ValueError, match="inside space and angle"):
        pyalea.Source({**spec, "angle": {"type": "isotropic"}, "sphere_bias": SPHERE_BIAS})


def test_radial_direction_uses_sampled_position():
    source = pyalea.Source({
        "space": {"type": "line", "start": [1, 0, 0], "end": [2, 0, 0]},
        "angle": {"type": "radial", "origin": [0, 0, 0], "inward": True},
        "energy": 14.1,
    })
    samples = pyalea.sample_source(source, 16, 19)
    np.testing.assert_allclose(samples["direction"], [[-1, 0, 0]] * 16)


def test_tokamak_rz_emissivity_preview(tmp_path):
    r_edges = np.array([0.0, 1.0, 2.0])
    emissivity = np.array([[1.0, 0.0], [1.0, 1.0]])
    source = pyalea.Source({
        "space": {"type": "tokamak_rz", "r_edges": r_edges,
                  "z_edges": [0, 1, 2], "emissivity": emissivity,
                  "phi_min": 0, "phi_max": np.pi / 2},
        "angle": {"type": "isotropic"}, "energy": 14.1,
    })
    assert source.integrated_emissivity == pytest.approx(1.75 * np.pi)
    r_edges[1] = 100
    emissivity[:] = 0
    samples = pyalea.sample_source(source, 20000, 73)
    points = samples["position"]
    r2 = points[:, 0]**2 + points[:, 1]**2
    assert np.all(points[:, 0] >= -1e-14)
    assert np.all(points[:, 1] >= -1e-14)
    assert not np.any((r2 < 1) & (points[:, 2] >= 1))
    assert np.mean(r2 >= 1) == pytest.approx(6 / 7, abs=0.02)
    np.testing.assert_array_equal(
        pyalea.sample_source(source, 1, 73, 123)["position"][0],
        points[123],
    )
    xsdir_path = tmp_path / "xsdir"
    xsdir_path.write_text(
        "directory\n1001.80c 1.0 dummy.ace 0 1 1 1 0 0 2.5301e-8\n"
    )
    inside = pyalea.Source({
        "space": {"type": "tokamak_rz", "r_edges": [0, 0.5, 1],
                  "z_edges": [0, 1], "emissivity": [[1], [1]]},
        "angle": {"type": "isotropic"}, "energy": 14.1,
    })
    result = pyalea.transport_run(
        pyalea.load_mcnp_string(GEOMETRY), pyalea.XsDir(str(xsdir_path)),
        {"histories": 8, "source": inside,
         "tallies": [{"score": "track_length"}]},
    )
    assert result["leaked"] == 8
    with pytest.raises(ValueError, match="one value per Z bin"):
        pyalea.Source({
            "space": {"type": "tokamak_rz", "r_edges": [0, 1],
                      "z_edges": [0, 1, 2], "emissivity": [[1]]},
            "angle": {"type": "isotropic"}, "energy": 14.1,
        })


def test_tabulated_energy_preview():
    source = pyalea.Source({
        "space": {"type": "point", "position": [0, 0, 0]},
        "angle": {"type": "isotropic"},
        "energy": {"type": "tabulated", "values": [1, 3],
                   "pdf": [1, 1], "interpolation": "linear"},
    })
    energy = pyalea.sample_source(source, 10000, 42)["energy"]
    assert np.all((energy >= 1) & (energy <= 3))
    assert np.mean(energy) == pytest.approx(2, abs=0.03)


def test_weighted_source_mixture_preview():
    source = pyalea.Source({
        "type": "mixture",
        "components": [
            {"strength": 1, "source": {
                "particle": "neutron", "space": {"type": "point", "position": [0, 0, 0]},
                "angle": {"type": "isotropic"}, "energy": 2,
            }},
            {"strength": 3, "source": {
                "particle": "photon", "space": {"type": "point", "position": [1, 0, 0]},
                "angle": {"type": "isotropic"}, "energy": 3,
            }},
        ],
    })
    samples = pyalea.sample_source(source, 10000, 17)
    photons = samples["particle"] == 1
    assert np.mean(photons) == pytest.approx(.75, abs=.02)
    assert np.all(samples["position"][photons, 0] == 1)
    assert np.all(samples["weight"] == 1)


def test_cartesian_source_mesh_density_and_strength(tmp_path):
    x_edges = np.array([0.0, 1.0, 3.0])
    values = np.array([[[1.0, 0.0]], [[1.0, 1.0]]])
    space = {"type": "cartesian_mesh", "x_edges": x_edges,
             "y_edges": [0, 1], "z_edges": [0, 1, 2],
             "values": values, "value_mode": "density"}
    source = pyalea.Source({"space": space, "angle": {"type": "isotropic"},
                           "energy": 14.1})
    assert source.integrated_emissivity == pytest.approx(5)
    x_edges[1] = 100
    values[:] = 0
    points = pyalea.sample_source(source, 20000, 63)["position"]
    assert not np.any((points[:, 0] < 1) & (points[:, 2] >= 1))
    assert np.mean(points[:, 0] >= 1) == pytest.approx(.8, abs=.02)
    strength = pyalea.Source({
        "space": {**space, "x_edges": [0, 1, 3],
                  "values": [[[1, 0]], [[1, 1]]], "value_mode": "strength"},
        "angle": {"type": "isotropic"}, "energy": 14.1,
    })
    assert strength.integrated_emissivity == pytest.approx(3)
    assert np.mean(pyalea.sample_source(strength, 10000, 64)["position"][:, 0] >= 1) == pytest.approx(2 / 3, abs=.02)
    with pytest.raises(ValueError, match="one value per Z bin"):
        pyalea.Source({
            "space": {**space, "x_edges": [0, 1, 3],
                      "values": [[[1]], [[1, 1]]]},
            "angle": {"type": "isotropic"}, "energy": 14.1,
        })
    xsdir_path = tmp_path / "xsdir"
    xsdir_path.write_text(
        "directory\n1001.80c 1.0 dummy.ace 0 1 1 1 0 0 2.5301e-8\n"
    )
    inside = pyalea.Source({
        "space": {"type": "cartesian_mesh", "x_edges": [0, 1],
                  "y_edges": [0, 1], "z_edges": [0, 1],
                  "values": [[[1]]], "value_mode": "density"},
        "angle": {"type": "isotropic"}, "energy": 14.1,
    })
    result = pyalea.transport_run(
        pyalea.load_mcnp_string(GEOMETRY), pyalea.XsDir(str(xsdir_path)),
        {"histories": 8, "source": inside,
         "tallies": [{"score": "track_length"}]},
    )
    assert result["leaked"] == 8
