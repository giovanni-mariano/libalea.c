# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import csv
import json
import math
import runpy
import sys
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import pyalea


EXAMPLES = Path(__file__).resolve().parents[3] / "examples/python"
EXAMPLE = EXAMPLES / "camera_continuous.py"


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
def test_camera_surface_scoring(camera, tmp_path, particle, energy, mu, y, z, accepted):
    path = tmp_path / "xsdir"
    path.write_text("directory\n1001.80c 1.0 dummy.ace 0 1 1 1 0 0 2.5301e-8\n")
    xsdir = pyalea.XsDir(str(path))
    system = pyalea.load_mcnp_string("Void camera\n1 0 -1\n99 0 1 imp:n=0 imp:p=0\n\n1 so 8\n")
    direction = [mu, math.sqrt(1 - mu**2), 0.]
    target = [6.7, y, z]
    source = dict(particle=particle, energy=energy,
                  space=dict(type="point", position=[p - .1 * d for p, d in zip(target, direction)]),
                  angle=dict(type="monodirectional", direction=direction))
    result = pyalea.transport_run(system, xsdir, dict(
        source=source, coupled=True, histories=3, tallies=camera["camera_tallies"]()))
    assert result["histories"] == result["leaked"] == 3
    assert result["collisions"] == result["photon_collisions"] == 0
    expected = [3 if index in accepted else 0 for index in range(8)]
    assert [tally["sum"][0] for tally in result["tallies"]] == expected
    assert [tally["sum_squared"][0] for tally in result["tallies"]] == expected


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


def test_cli_and_chunk_completion(camera, tmp_path, monkeypatch):
    calls = []
    xsdir = object()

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
        assert config["source"] == dict(
            particle="neutron", energy=14.1, angle=dict(type="isotropic"),
            space=dict(type="torus", major_radius=3., minor_radius=1.))
        assert config["seed"] == 12
        count = config["histories"]
        calls.append(config["history_offset"])
        return dict(histories=count, tallies=[
            dict(histories=count, bin_count=1, sum=[1 if index < 2 else 0],
                 sum_squared=[1 if index < 2 else 0])
            for index in range(8)
        ])

    monkeypatch.setitem(sys.modules, "camera_ace", SimpleNamespace(camera_xsdir=camera_xsdir))
    monkeypatch.setattr(pyalea, "transport_run", transport)
    output = tmp_path / "output"
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), str(tmp_path), str(output),
                                     "--histories", "4", "--seed", "12", "--jobs", "1"])
    camera["main"]()
    assert calls == ["open", 0, "close"]
    report = json.loads((output / "report.json").read_text())
    assert report["histories_requested"] == report["histories_completed"] == 4
    assert report["rates"][0]["counts_per_s"] == 250_000
    assert report["rates"][0]["standard_error_per_s"] == 250_000
    assert report["rates"][7]["standard_error_per_s"] is None
    with (output / "rates.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 8
    assert rows[0]["standard_error_per_s"] == "250000.0"
    assert rows[7]["standard_error_per_s"] == ""

    def incomplete(system, data, config):
        result = transport(system, data, config)
        result["tallies"][0]["histories"] -= 1
        return result

    monkeypatch.setattr(pyalea, "transport_run", incomplete)
    provenance = report["provenance"]
    with pytest.raises(RuntimeError, match="histories 6..9"):
        camera["run_chunk"](tmp_path, provenance["material_metadata"], provenance["mcnp_deck"],
                            12, (6, 4))
    assert calls[-3:] == ["open", 6, "close"]
