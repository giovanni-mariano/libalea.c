# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import csv
import json
import math
import runpy
import sys
from contextlib import contextmanager
from itertools import product
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import pyalea


EXAMPLES = Path(__file__).resolve().parents[3] / "examples/python"
EXAMPLE = EXAMPLES / "camera_continuous.py"
SPECTRAL_EDGES = {"neutron": [.1, 10., 14., 14.2], "photon": [.1, .5, 2., 20.]}


@pytest.fixture(scope="module")
def camera():
    return runpy.run_path(str(EXAMPLE))


def test_d038_geometry_and_composition(camera):
    metadata = json.loads(camera["MATERIAL_FILE"].read_bytes())["metadata"]
    deck = camera["camera_deck"](metadata)
    continuous = pyalea.load_mcnp_string(deck)
    reference, reference_config = runpy.run_path(str(EXAMPLES / "03_random_ray_camera.py"))["camera"]()
    for x in (3., 4.49, 4.6, 4.9, 5.01, 5.8, 6.49, 6.51, 6.7):
        for y in (-1.21, -.9, -.41, -.291, -.289, 0, .289, .291, .41, .9, 1.21):
            for z in (-1.51, -1.49, -.741, -.72, -.45, 0, .45, .72, .741, 1.49, 1.51):
                point = x, y, z
                assert continuous.material_at(*point) == reference.material_at(*point), point
    assert continuous.find_cell_at(7.99, 0, 0) == (3, 0)
    assert continuous.find_cell_at(8.01, 0, 0) == (99, 0)
    exterior = continuous.get_cell_by_index(continuous.cell_find(99))
    assert exterior["importance"]["neutron"] == exterior["importance"]["photon"] == 0

    cards = deck.strip().split("\n\n")[2].splitlines()[1:]
    tokens = " ".join(cards).split()
    start = 0
    for cell_id, material in enumerate(metadata["materials"], start=1):
        composition = material["composition"]
        cell = continuous.get_cell_by_index(continuous.cell_find(cell_id))
        density = cell["density"]
        expected = [entry["number_density_atoms_per_barn_cm"] for entry in composition]
        assert density == math.fsum(expected)
        assert cell["is_mass_density"] is False
        assert tokens[start] == f"m{cell_id}"
        start += 1
        for entry, number_density in zip(composition, expected):
            ace_id, fraction = tokens[start:start + 2]
            assert ace_id == entry["neutron_ace_id"]
            assert float(fraction) == number_density / density
            start += 2
    assert start == len(tokens)

    tallies = camera["camera_tallies"]()
    for index, tally in enumerate(tallies):
        species = index % 4 == 3
        detector = reference_config["detectors"][2 * (index // 4) + species]
        for key in ("center", "normal", "radius", "mu_min"):
            assert tally[key] == detector[key]


@pytest.mark.parametrize(("particle", "energy", "mu", "y", "z", "accepted"), [
    ("neutron", 14.1, 1., 0, .45, (0, 1)),
    ("neutron", .1, .965, 0, -.45, (4, 5)),
    ("neutron", .099, 1., 0, .45, ()),
    ("neutron", 14.2, 1., 0, .45, ()),
    ("neutron", 14.1, .964, 0, .45, ()),
    ("neutron", 14.1, -1., 0, .45, ()),
    ("neutron", 14.1, 1., .13, .45, (0, 1)),
    ("neutron", 14.1, 1., .131, .45, ()),
    ("photon", 19.9, 1., 0, .45, (3,)),
    ("photon", .1, 1., 0, -.45, (7,)),
    ("photon", 20., 1., 0, -.45, ()),
])
@pytest.mark.parametrize("next_event", [False, True])
def test_camera_surface_scoring(camera, tmp_path, particle, energy, mu, y, z, accepted, next_event):
    path = tmp_path / "xsdir"
    path.write_text("directory\n1001.80c 1.0 dummy.ace 0 1 1 1 0 0 2.5301e-8\n")
    xsdir = pyalea.XsDir(str(path))
    system = pyalea.load_mcnp_string("Void camera\n1 0 -1\n99 0 1 imp:n=0 imp:p=0\n\n1 so 8\n")
    direction = [mu, math.sqrt(1 - mu**2), 0.]
    target = [6.7, y, z]
    source = dict(particle=particle, energy=energy,
                  space=dict(type="point", position=[p - .1 * d for p, d in zip(target, direction)]),
                  angle=dict(type="monodirectional", direction=direction))
    tallies = camera["camera_tallies"](next_event)
    result = pyalea.transport_run(system, xsdir, dict(
        source=source, coupled=True, histories=3, tallies=tallies))
    assert result["histories"] == result["leaked"] == 3
    assert result["collisions"] == result["photon_collisions"] == 0
    expected = [3 if index in accepted else 0 for index in range(len(tallies))]
    assert [tally["sum"][0] for tally in result["tallies"]] == expected
    assert [tally["sum_squared"][0] for tally in result["tallies"]] == expected
    if next_event:
        assert [tally["estimator"] for tally in result["tallies"]] == (
            ["crossing"] * 8 + ["next_event"] * 4)


@pytest.mark.parametrize("particle", ["neutron", "photon"])
@pytest.mark.parametrize(("view", "height"), [(0, .45), (1, -.45)])
def test_spectral_energy_edges_in_void(camera, tmp_path, particle, view, height):
    path = tmp_path / "xsdir"
    path.write_text("directory\n1001.80c 1.0 dummy.ace 0 1 1 1 0 0 2.5301e-8\n")
    xsdir = pyalea.XsDir(str(path))
    system = pyalea.load_mcnp_string("Void camera\n1 0 -1\n99 0 1 imp:n=0 imp:p=0\n\n1 so 8\n")
    config = dict(histories=3, coupled=True, tallies=camera["camera_tallies"](spectral=True))
    source = dict(particle=particle, space=dict(type="point", position=[6.6, 0, height]),
                  angle=dict(type="monodirectional", direction=[1., 0., 0.]))
    accepted = [4 * view, 4 * view + 1] if particle == "neutron" else [4 * view + 3]
    for i, edge in enumerate(SPECTRAL_EDGES[particle]):
        for energy, bin_index in ((math.nextafter(edge, 0.), i - 1), (edge, i)):
            result = pyalea.transport_run(system, xsdir, dict(config, source=dict(source, energy=energy)))
            assert result["collisions"] == result["photon_collisions"] == 0
            expected = np.zeros((12, 3))
            if 0 <= bin_index < 3:
                expected[accepted, bin_index] = 3
            for key in ("sum", "sum_squared"):
                np.testing.assert_array_equal([tally[key] for tally in result["tallies"]], expected)


def test_spectral_replays_broadband_transport(camera, tmp_path):
    # Use the photoatomic table from tests/integration/test_next_event.c.
    # Its neutron table lacks the neutron-emission capability required by Python.
    photon = (
        "1000.31p 1.0 0.0 01/01/26\nsynthetic photon slab\n" + "0 0.0 0 0.0 0 0.0 0 0.0\n" * 4
        + "167 1 2 6 0 0 0 0\n0 0 0 0 0 0 0 0\n"
        "1 11 32 142 166 0 0 0\n0 0 0 0 0 0 0 0\n0 0 0 0 0 0 0 0\n0 0 0 0 0 0 0 0\n"
    )
    xss = [math.log(.001), math.log(20.), *([0.] * 8), *range(21), *range(55), *range(55),
           .02, .02, .12, .12, .12, .12, .2, 1, 2, 3, 4, 5,
           0, .3, 1, 2, 3, 4, 0, .015, .09, .10, .11, .115, .5, .5]
    photon += "".join(" ".join(map(str, xss[i:i + 4])) + "\n" for i in range(0, len(xss), 4))
    (tmp_path / "photon.ace").write_text(photon)
    path = tmp_path / "xsdir"
    path.write_text("directory\n1000.31p 1.0 photon.ace 0 1 1 167 0 0 0\n")
    xsdir = pyalea.XsDir(path.as_posix())
    system = pyalea.load_mcnp_string(
        "Test slab\n1 1 .35 -1 imp:n=1 imp:p=1\n2 0 1 -2 imp:n=1 imp:p=1\n"
        "99 0 2 imp:n=0 imp:p=0\n\n1 rpp 5.5 6.6 -1 1 -1 1\n2 so 8\n\nm1 1001 1\n")
    source = dict(particle="photon", energy=2.1, space=dict(type="point", position=[6.2, 0, .45]),
                  angle=dict(type="monodirectional", direction=[1., 0., 0.]))

    def run(offset, count, spectral):
        return pyalea.transport_run(system, xsdir, dict(
            seed=77351, history_offset=offset, histories=count, source=source,
            tallies=camera["camera_tallies"](next_event=True, spectral=spectral)))

    broadband = run(401, 2048, False)
    spectral = run(401, 2048, True)
    np.testing.assert_equal({k: v for k, v in spectral.items() if k != "tallies"},
                            {k: v for k, v in broadband.items() if k != "tallies"})
    assert spectral["photon_collisions"] > 0
    for wide, bands in zip(broadband["tallies"], spectral["tallies"], strict=True):
        assert math.fsum(bands["sum"]) == pytest.approx(wide["sum"][0], rel=2e-14, abs=0.)
    assert np.count_nonzero(spectral["tallies"][3]["sum"]) >= 2
    assert spectral["tallies"][9]["sum"].sum() > 0
    first, second = run(401, 777, True), run(1178, 1271, True)
    for whole, a, b in zip(spectral["tallies"], first["tallies"], second["tallies"], strict=True):
        for key in ("sum", "sum_squared"):
            np.testing.assert_allclose(whole[key], a[key] + b[key], rtol=2e-14, atol=0.)


def test_pool_history_moments(camera):
    scores = np.zeros((5, 8))
    scores[:, 1] = [0, 1, 1, 0, 0]
    scores[:, 2] = [0, 1, 2, 0, 4]
    scores[:, 0] = scores[:, 1] + scores[:, 2]
    scores[2, 7] = .5
    split = camera["history_chunks"]
    assert split(5, 2) == [(0, 3), (3, 2)]
    assert split(2, 4) == [(0, 1), (1, 1)]
    pool = camera["pool_rates"]
    for jobs in (1, 2, 5):
        chunks = []
        for offset, count in split(5, jobs):
            batch = scores[offset:offset + count]
            chunks.append(dict(history_offset=offset, histories=count,
                               sums=batch.sum(axis=0), sums_squared=(batch**2).sum(axis=0)))
        rates = pool(chunks, 5)
        for row, values in zip(rates, scores.T):
            assert row["counts_per_s"] == pytest.approx(1e6 * values.mean())
            if values.any():
                assert row["standard_error_per_s"] == pytest.approx(
                    1e6 * values.std(ddof=1) / math.sqrt(5))
            else:
                assert row["standard_error_per_s"] is None

    assert pool([chunks[1] | {"history_offset": 0}], 1)[0]["standard_error_per_s"] is None
    with pytest.raises(RuntimeError, match="completed 4 of 5"):
        pool(chunks[:-1], 5)
    with pytest.raises(RuntimeError, match="missing or overlapping"):
        pool([chunks[0], *chunks], 5)


def test_pool_next_event_comparison(camera):
    scores = np.zeros((5, 12))
    scores[:, 2] = [0, 1, 2, 0, 4]
    scores[:, 3] = [0, 0, 0, 0, 2]
    scores[:, 6] = [1, 0, 0, 0, 0]
    scores[:, 8] = [1, 1, 2, 1, 2]
    scores[:, 9] = .5
    scores[:, 11] = [0, 0, .5, 0, 0]
    chunks = []
    for offset, count in camera["history_chunks"](5, 2):
        batch = scores[offset:offset + count]
        chunks.append(dict(history_offset=offset, histories=count,
                           sums=batch.sum(axis=0), sums_squared=(batch**2).sum(axis=0)))
    rates = camera["pool_rates"](chunks, 5, next_event=True)
    comparison = camera["compare_next_event"](rates[:8], rates[8:], 5)
    for row, analogue, next_event in zip(comparison, scores[:, [2, 3, 6, 7]].T, scores[:, 8:].T):
        assert row["histories"] == 5
        for estimator, values in (("analogue", analogue), ("next_event", next_event)):
            assert row[f"{estimator}_sum"] == pytest.approx(values.sum())
            assert row[f"{estimator}_sum_squared"] == pytest.approx((values**2).sum())
            assert row[f"{estimator}_counts_per_s"] == pytest.approx(1e6 * values.mean())
            error = row[f"{estimator}_standard_error_per_s"]
            if values.any():
                assert error == pytest.approx(1e6 * values.std(ddof=1) / math.sqrt(5))
            else:
                assert error is None
    assert comparison[0]["variance_gain"] == pytest.approx(scores[:, 2].var() / scores[:, 8].var())
    assert [row["variance_gain"] for row in comparison[1:]] == [None] * 3

    single = dict(history_offset=0, histories=1, sums=scores[0], sums_squared=scores[0]**2)
    rates = camera["pool_rates"]([single], 1, next_event=True)
    row = camera["compare_next_event"](rates[:8], rates[8:], 1)[0]
    assert row["next_event_counts_per_s"] == 1e6
    assert row["next_event_standard_error_per_s"] is row["variance_gain"] is None
    with pytest.raises(RuntimeError, match="unexpected surface tally layout at history offset 3"):
        camera["pool_rates"]([chunks[0], chunks[1] | {"sums_squared": [0.] * 8}], 5,
                             next_event=True)


@pytest.mark.parametrize(("bias_args", "expected_bias"), [
    ([], None),
    (["--bias-fraction", "0", "--bias-target", "apertures"], None),
    (["--bias-fraction", ".8"], ([5.5, 0., 0.], math.sqrt(4.69))),
    (["--bias-fraction", ".8", "--bias-target", "apertures"], ([6.7, 0., 0.], .58)),
])
@pytest.mark.parametrize("next_event", [False, True])
def test_cli_and_chunk_completion(camera, tmp_path, monkeypatch, bias_args, expected_bias, next_event):
    calls = []
    xsdir = object()
    expected_source = dict(
        particle="neutron", energy=14.1, angle=dict(type="isotropic"),
        space=dict(type="torus", major_radius=3., minor_radius=1.))
    if expected_bias:
        center, radius = expected_bias
        expected_source["angle"]["sphere_bias"] = dict(
            center=center, radius=math.nextafter(radius, math.inf), fraction=.8)
    score = .25 if expected_bias else 1.
    analogue = camera["camera_tallies"]()
    expected_tallies = analogue.copy()
    weights = [1, 1, 4, 8, 0, 0, 9, 0]
    if next_event:
        expected_tallies.extend(dict(analogue[index], history="collided", estimator="next_event")
                                for index in (2, 3, 6, 7))
        weights.extend([2, 2, 0, 2])

    @contextmanager
    def camera_xsdir(root, metadata):
        assert root == tmp_path
        assert metadata["materials"][0]["composition"][0]["neutron_ace_id"] == "26056.00c"
        calls.append("open")
        try:
            yield xsdir
        finally:
            calls.append("close")

    def transport(system, data, config):
        assert calls[-1] == "open"
        assert data is xsdir
        assert system.material_at(4.6, 0, 0) == 1
        assert config["coupled"] is True
        assert config["source"] == expected_source
        assert config["seed"] == 12
        assert config["tallies"] == expected_tallies
        count = config["histories"]
        calls.append(config["history_offset"])
        return dict(histories=count, tallies=[
            dict(histories=count, bin_count=1, sum=[score * weight],
                 sum_squared=[(score * weight)**2], estimator=tally.get("estimator", "crossing"))
            for weight, tally in zip(weights, expected_tallies)
        ])

    monkeypatch.setitem(sys.modules, "camera_ace", SimpleNamespace(camera_xsdir=camera_xsdir))
    monkeypatch.setattr(pyalea, "transport_run", transport)
    output = tmp_path / "output"
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), str(tmp_path), str(output),
                                     "--histories", "4", "--seed", "12", "--jobs", "1",
                                     *bias_args, *(["--next-event"] if next_event else [])])
    camera["main"]()
    assert calls == ["open", 0, "close"]
    report = json.loads((output / "report.json").read_text())
    provenance = report["provenance"]
    assert provenance["source"] == dict(expected_source, emission_per_s=1e6)
    assert provenance["tallies"] == expected_tallies
    assert report["histories_requested"] == report["histories_completed"] == 4
    assert report["rates"][0]["sum"] == score
    assert report["rates"][0]["sum_squared"] == score**2
    assert report["rates"][0]["counts_per_s"] == 250_000 * score
    assert report["rates"][0]["standard_error_per_s"] == 250_000 * score
    assert report["rates"][7]["standard_error_per_s"] is None
    with (output / "rates.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 8
    assert float(rows[0]["standard_error_per_s"]) == 250_000 * score
    assert rows[7]["standard_error_per_s"] == ""

    comparison_file = output / "next_event.csv"
    if next_event:
        assert provenance["next_event"] is True
        assert provenance["time_unit"] == "s"
        assert "within-history covariance" in report["next_event_uncertainty"]
        comparison = report["next_event"]
        assert [(row["view"], row["species"], row["analogue_history"], row["next_event_history"])
                for row in comparison] == [
            ("upper", "neutron", "collided", "collided"), ("upper", "photon", "all", "collided"),
            ("lower", "neutron", "collided", "collided"), ("lower", "photon", "all", "collided"),
        ]
        assert [row["variance_gain"] for row in comparison] == [4., 16., None, None]
        with comparison_file.open(newline="") as stream:
            assert list(csv.DictReader(stream)) == [
                {key: "" if value is None else str(value) for key, value in row.items()}
                for row in comparison
            ]
    else:
        assert "next_event" not in report
        assert "next_event" not in provenance
        assert not comparison_file.exists()

    def incomplete(system, data, config):
        result = transport(system, data, config)
        result["tallies"][0]["histories"] -= 1
        return result

    monkeypatch.setattr(pyalea, "transport_run", incomplete)
    with pytest.raises(RuntimeError, match="histories 6..9"):
        camera["run_chunk"](tmp_path, provenance["material_metadata"], provenance["mcnp_deck"],
                            12, (6, 4), source=expected_source, next_event=next_event)
    assert calls[-3:] == ["open", 6, "close"]

    if next_event:
        def wrong_estimator(system, data, config):
            result = transport(system, data, config)
            result["tallies"][-1]["estimator"] = "crossing"
            return result

        monkeypatch.setattr(pyalea, "transport_run", wrong_estimator)
        with pytest.raises(RuntimeError, match="unexpected surface tally estimator"):
            camera["run_chunk"](tmp_path, provenance["material_metadata"], provenance["mcnp_deck"],
                                12, (6, 4), source=expected_source, next_event=True)


def test_spectral_cli_and_pooled_moments(camera, tmp_path, monkeypatch):
    broadband = camera["camera_tallies"](next_event=True)
    expected_tallies = [dict(tally, energy_edges=SPECTRAL_EDGES[tally["particle"]],
                             response=[1.] * 3) for tally in broadband]
    scores = np.zeros((5, 12, 3))
    scores[0, :, :] = np.arange(36).reshape(12, 3) / 4
    scores[3, :, 1:] = 1.
    xsdir = object()

    @contextmanager
    def camera_xsdir(root, metadata):
        assert root == tmp_path
        yield xsdir

    def transport(system, data, config):
        assert data is xsdir
        assert config["source"] == camera["SOURCE"]
        assert config["coupled"] is True
        assert config["seed"] == 12
        assert config["tallies"] == expected_tallies
        offset, count = config["history_offset"], config["histories"]
        batch = scores[offset:offset + count]
        return dict(histories=count, tallies=[
            dict(histories=count, bin_count=3, sum=values.sum(axis=0),
                 sum_squared=(values**2).sum(axis=0), estimator=tally.get("estimator", "crossing"))
            for tally, values in zip(expected_tallies, batch.transpose(1, 0, 2), strict=True)
        ])

    monkeypatch.setitem(sys.modules, "camera_ace", SimpleNamespace(camera_xsdir=camera_xsdir))
    monkeypatch.setattr(pyalea, "transport_run", transport)
    output = tmp_path / "output"
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), str(tmp_path), str(output),
                                     "--histories", "5", "--seed", "12", "--spectral"])
    camera["main"]()
    assert {path.name for path in output.iterdir()} == {"report.json", "spectrum.csv"}
    report = json.loads((output / "report.json").read_text())
    assert not {"rates", "next_event", "next_event_uncertainty"}.intersection(report)
    provenance = report["provenance"]
    assert provenance["next_event"] is provenance["spectral"] is True
    assert provenance["tallies"] == expected_tallies
    assert provenance["source"]["emission_per_s"] == 1e6
    assert report["histories_requested"] == report["histories_completed"] == 5
    spectrum = report["spectrum"]
    assert len(spectrum) == 36
    for i, (tally, values) in enumerate(zip(expected_tallies, scores.transpose(1, 0, 2), strict=True)):
        view = "upper" if tally["center"][2] > 0 else "lower"
        edges = tally["energy_edges"]
        for j, samples in enumerate(values.T):
            row = spectrum[3 * i + j]
            assert row == dict(
                view=view, species=tally["particle"], history=tally["history"],
                estimator=tally.get("estimator", "crossing"), energy_min_mev=edges[j],
                energy_max_mev=edges[j + 1], sum=samples.sum(), sum_squared=(samples**2).sum(),
                counts_per_s=pytest.approx(1e6 * samples.mean()),
                standard_error_per_s=(pytest.approx(1e6 * samples.std(ddof=1) / math.sqrt(5))
                                      if samples.any() else None))

    with (output / "spectrum.csv").open(newline="") as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == ["view", "species", "history", "estimator", "energy_min_mev",
                                     "energy_max_mev", "sum", "sum_squared", "counts_per_s",
                                     "standard_error_per_s"]
        assert list(reader) == [{key: "" if value is None else str(value) for key, value in row.items()}
                                for row in spectrum]

    chunks = [camera["run_chunk"](tmp_path, provenance["material_metadata"], provenance["mcnp_deck"],
                                 12, chunk, spectral=True)
              for chunk in camera["history_chunks"](5, 2)]
    assert camera["pool_rates"](chunks, 5, spectral=True) == spectrum


@pytest.mark.parametrize(("args", "message", "code"), [
    (["--bias-fraction", "nan"], "bias fraction must be in", 1),
    (["--bias-fraction", "1"], "bias fraction must be in", 1),
    (["--bias-target", "other"], "invalid choice", 2),
])
def test_cli_rejects_invalid_bias(camera, tmp_path, monkeypatch, capsys, args, message, code):
    output = tmp_path / "output"
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), str(tmp_path), str(output), *args])
    with pytest.raises(SystemExit) as exc:
        camera["main"]()
    assert exc.value.code == code
    assert message in capsys.readouterr().err
    assert not output.exists()


@pytest.mark.parametrize(("options", "message"), [
    (dict(bias_fraction=-.01), "bias fraction"),
    (dict(bias_fraction=math.inf), "bias fraction"),
    (dict(bias_target="other"), "bias target"),
])
def test_solve_rejects_invalid_bias(camera, tmp_path, options, message):
    with pytest.raises(ValueError, match=message):
        camera["solve"](tmp_path, histories=1, seed=12, jobs=1, **options)


@pytest.mark.parametrize("target", ["assembly", "apertures"])
def test_camera_bias_weights_and_replay(camera, target):
    fraction = .8
    spec = camera["camera_source"](fraction, target)
    sphere = spec["angle"]["sphere_bias"]
    center, radius = sphere["center"], sphere["radius"]
    if target == "assembly":
        for corner in product((4.5, 5., 6.5), (-1.2, 1.2), (-1.5, 1.5)):
            assert math.dist(center, corner) < radius
    for tally in camera["camera_tallies"]():
        x, y, z = tally["center"]
        disk_edge = [x, y, z + math.copysign(tally["radius"], z)]
        assert math.dist(center, disk_edge) <= radius

    weight = 2.5
    source = pyalea.Source(dict(spec, weight=weight))
    count, seed, offset = 32_000, 73, 101
    samples = pyalea.sample_source(source, count, seed, offset)
    replay = pyalea.sample_source(source, 41, seed, offset + 27)
    for field in samples:
        np.testing.assert_array_equal(replay[field], samples[field][27:68])

    analogue = dict(camera["SOURCE"], weight=weight)
    zero = dict(spec, weight=weight, angle=dict(
        type="isotropic", sphere_bias=dict(sphere, fraction=0.)))
    plain = pyalea.sample_source(analogue, 100, seed, offset)
    zero_samples = pyalea.sample_source(zero, 100, seed, offset)
    for field in plain:
        np.testing.assert_array_equal(zero_samples[field], plain[field])
    np.testing.assert_array_equal(samples["position"][:100], plain["position"])

    toward_target = np.asarray(center) - samples["position"]
    distance = np.linalg.norm(toward_target, axis=1)
    outside = distance > radius
    if target == "assembly":
        assert np.any(~outside)
    np.testing.assert_array_equal(samples["weight"][~outside], weight)
    direction = samples["direction"][outside]
    np.testing.assert_allclose(np.linalg.norm(direction, axis=1), 1., atol=1e-14)
    d = distance[outside]
    mu = np.sum(direction * toward_target[outside], axis=1) / d
    sin_squared = (radius / d)**2
    mu_min = np.sqrt(1. - sin_squared)
    cone_fraction = sin_squared / (2. * (1. + mu_min))
    hit = mu >= mu_min
    assert hit.any() and (~hit).any()
    np.testing.assert_allclose(samples["weight"][outside],
                               weight / (1. - fraction + fraction * hit / cone_fraction),
                               rtol=2e-12, atol=0)

    # Check the hit probability conditional on the source distance, and the
    # uniform solid-angle law within each origin's cone.
    hit_probability = fraction + (1. - fraction) * cone_fraction
    near = d < np.median(d)
    for group in (near, ~near):
        expected = hit_probability[group]
        assert abs(hit[group].sum() - expected.sum()) < 6 * np.sqrt(
            np.sum(expected * (1. - expected)))
        selected = group & hit
        scaled_mu = (1. - mu[selected]) / (2. * cone_fraction[selected])
        assert scaled_mu.mean() == pytest.approx(.5, abs=.015)


@pytest.mark.parametrize("position", [[0., 0., 0.], [1., 0., 0.]])
def test_camera_bias_inside_or_on_sphere(camera, position):
    spec = dict(camera["SOURCE"], space=dict(type="point", position=position),
                angle=dict(type="isotropic", sphere_bias=dict(
                    center=[0., 0., 0.], radius=1., fraction=.8)))
    samples = pyalea.sample_source(spec, 4096, seed=73)
    np.testing.assert_array_equal(samples["weight"], 1.)
    np.testing.assert_allclose(samples["direction"].mean(axis=0), 0., atol=.04)


@pytest.mark.parametrize("angle", [
    dict(type="isotropic", sphere_bias=[]),
    dict(type="isotropic", sphere_bias=dict(center=[5.5, 0.], radius=2., fraction=.8)),
    dict(type="isotropic", sphere_bias=dict(center=[5.5, 0., math.nan], radius=2., fraction=.8)),
    dict(type="isotropic", sphere_bias=dict(center=[5.5, 0., 0.], radius=0., fraction=.8)),
    dict(type="isotropic", sphere_bias=dict(center=[5.5, 0., 0.], radius=math.inf, fraction=.8)),
    dict(type="isotropic", sphere_bias=dict(center=[5.5, 0., 0.], radius=2.)),
    dict(type="isotropic", sphere_bias=dict(center=[5.5, 0., 0.], radius=2., fraction=1.)),
    dict(type="monodirectional", direction=[1., 0., 0.],
         sphere_bias=dict(center=[5.5, 0., 0.], radius=2., fraction=.8)),
])
def test_camera_bias_rejects_invalid_angle(camera, angle):
    with pytest.raises((TypeError, ValueError)):
        pyalea.Source(dict(camera["SOURCE"], angle=angle))
