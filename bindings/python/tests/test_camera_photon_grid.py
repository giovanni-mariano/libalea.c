# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import csv
import hashlib
import json
import runpy
import subprocess
import sys
from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest

import pyalea


EXAMPLE = Path(__file__).resolve().parents[3] / "examples/python/camera_photon_grid.py"
HIGH_PHOTON_EDGES = [20, 15, 10, 8.75, 7.5, 6.25, 5, 4, 3, 2.5, 2, 1.5, 1, .75]


@pytest.fixture(scope="module")
def study():
    return runpy.run_path(str(EXAMPLE))


@pytest.fixture
def master(study):
    n, p = 24, 30
    nn = .08*np.eye(n) + .025*np.eye(n, k=1)
    pp = .05*np.eye(p) + .04*np.eye(p, k=1)
    pp[-16:, -16:] += np.arange(1, 257).reshape(16, 16) * .00001
    anisotropy = -.15 * pp
    anisotropy[-16:-8] *= -1
    prompt = np.tile(np.linspace(.0005, .003, p), (n, 1))

    def material(scale):
        return dict(
            neutron_total=[.65*scale]*n, neutron_excess=[.01*scale]*n,
            neutron_transfer=(scale*np.stack((nn, .1*nn))).tolist(),
            photon_total=(scale*np.linspace(.3, .9, p)).tolist(),
            photon_excess=(scale*np.linspace(.02, .04, p)).tolist(),
            photon_transfer=(scale*np.stack((pp, anisotropy))).tolist(),
            prompt_production=[.06*scale]*n,
            prompt_transfer=(scale*np.stack((prompt, -.12*prompt))).tolist(),
        )

    return dict(order=1, neutron_edges_mev=list(study["NEUTRON_EDGES"]),
                photon_edges_mev=HIGH_PHOTON_EDGES + [i/40 for i in range(20, 3, -1)],
                materials=[material(1), material(1.25)],
                metadata=dict(spectra=dict(neutron="flat in energy", photon="flat in energy"),
                              samples_per_energy=4, source_neutron_samples=1024,
                              seeds=dict(neutron_production=4101, prompt_photon=4102, photoatomic=4103)))


@pytest.mark.parametrize(("grid", "subdivisions"), [("2", 2), ("4", 4), ("8", 8),
                                                    ("16", 16), ("adaptive8", 8)])
def test_coarsen_moments_and_preserve_master(study, master, grid, subdivisions):
    study["validate_master"](master)
    original = deepcopy(master)
    data = study["coarsen_photons"](master, grid)
    edges = data["photon_edges_mev"]
    assert len(edges) == 15 + subdivisions
    assert edges[:14] == HIGH_PHOTON_EDGES
    assert edges[14] == .5 and .3 in edges and edges[-1] == .1
    if grid != "adaptive8":
        assert edges[14:] == [i/40 for i in range(20, 3, -(16//subdivisions))]
    assert data["neutron_edges_mev"] == master["neutron_edges_mev"]
    assert data["order"] == master["order"]
    if grid == "16":
        assert data == master
    indices = [master["photon_edges_mev"].index(edge) for edge in edges]
    blocks = [slice(a, b) for a, b in zip(indices, indices[1:])]
    for before, after in zip(master["materials"], data["materials"]):
        for key in ("neutron_total", "neutron_excess", "neutron_transfer", "prompt_production"):
            assert before[key] == after[key]
        for key in ("photon_total", "photon_excess"):
            np.testing.assert_allclose(after[key], [np.mean(before[key][block]) for block in blocks])
        prompt = np.asarray(before["prompt_transfer"])
        expected_prompt = np.stack([prompt[:, :, block].sum(axis=-1) for block in blocks], axis=-1)
        assert np.shape(after["prompt_transfer"]) == (2, 24, 14 + subdivisions)
        np.testing.assert_allclose(after["prompt_transfer"], expected_prompt)
        transfer = np.asarray(before["photon_transfer"])
        expected_transfer = np.stack([
            np.stack([transfer[:, inc, out].sum(axis=2).mean(axis=1) for out in blocks], axis=-1)
            for inc in blocks
        ], axis=1)
        assert np.shape(after["photon_transfer"]) == (2, 14 + subdivisions, 14 + subdivisions)
        np.testing.assert_allclose(after["photon_transfer"], expected_transfer)

    data["materials"][0]["neutron_transfer"][0][0][0] = 123
    data["metadata"]["seeds"]["photoatomic"] = 0
    assert master == original


def test_adaptive_grid_bisects_largest_ratio_and_breaks_ties_at_higher_energy(study):
    indices = study["photon_edge_indices"]
    equal = [1.0]*30
    assert indices("adaptive8", equal)[14:] == [14, 15, 16, 17, 18, 19, 20, 22, 30]
    equal[-1] = 100
    assert indices("adaptive8", equal)[14:] == [14, 15, 16, 18, 22, 26, 28, 29, 30]


@pytest.mark.parametrize(("key", "value", "message"), [
    ("order", True, "P1"),
    ("order", 0, "P1"),
    ("neutron_edges_mev", [14.2, 14, .1], "neutron_edges_mev"),
    ("photon_edges_mev", HIGH_PHOTON_EDGES + [.5, .3, .1], "photon_edges_mev"),
    ("photon_edges_mev", HIGH_PHOTON_EDGES + [.5 - i*.025 for i in range(17)], "photon_edges_mev"),
    ("metadata", {}, "metadata.spectra"),
    ("metadata", {"spectra": {"neutron": "flat in energy", "photon": "Gaussian"}}, "metadata.spectra"),
])
def test_validate_master_contract(study, master, key, value, message):
    with pytest.raises(ValueError, match=message):
        study["validate_master"](dict(master, **{key: value}))


@pytest.mark.parametrize(("key", "value"), [
    ("samples_per_energy", 0),
    ("samples_per_energy", True),
    ("samples_per_energy", 1 << 32),
    ("source_neutron_samples", 0),
    ("source_neutron_samples", -1),
    ("source_neutron_samples", 5.0),
    ("seeds", {"neutron_production": 1, "prompt_photon": 2}),
    ("seeds", {"neutron_production": 1, "prompt_photon": 2, "photoatomic": -1}),
    ("seeds", {"neutron_production": 1, "prompt_photon": True, "photoatomic": 3}),
    ("seeds", {"neutron_production": 1 << 64, "prompt_photon": 2, "photoatomic": 3}),
])
def test_reject_bad_generation_metadata(study, master, key, value):
    master["metadata"][key] = value
    with pytest.raises(ValueError, match=rf"metadata\.{key}"):
        study["validate_master"](master)


@pytest.mark.parametrize(("key", "value"), [
    ("neutron_transfer", np.zeros((2, 24, 23)).tolist()),
    ("photon_total", [1]*29),
    ("photon_total", [1]*29 + [0]),
    ("photon_excess", [float("inf")]*30),
    ("prompt_transfer", np.zeros((2, 24, 29)).tolist()),
    ("photon_transfer", np.zeros((1, 30, 30)).tolist()),
    ("prompt_production", [0]*23 + [True]),
])
def test_reject_bad_master_arrays(study, master, key, value):
    master["materials"][1][key] = value
    with pytest.raises(ValueError, match=rf"collimator\.{key}"):
        study["validate_master"](master)


def test_cli_default_grids_and_paired_totals(study, master, tmp_path, monkeypatch):
    source = tmp_path / "master.json"
    output = tmp_path / "output"
    master["metadata"].update(samples_per_energy=7, source_neutron_samples=48,
                              seeds=dict(neutron_production=0, prompt_photon=5102, photoatomic=(1 << 64) - 1))
    data = json.dumps(master).encode("utf-8")
    source.write_bytes(data)
    # Apply large shared seed fluctuations plus view-specific paired differences.
    calls = []

    def response(system, config):
        options = config["options"]
        calls.append((config["photon_groups"], options["seed"]))
        assert options["ray_count"] == 117 and options["max_iterations"] == 100
        assert options["tolerance"] == 1e-13 and config["mode"] == "combined"
        assert [detector["center"][2] for detector in config["detectors"]] == [.45, .45, -.45, -.45]
        for detector in config["detectors"]:
            assert (detector["cosine_bins"], detector["direction_azimuths"]) == (16, 32)
        response = np.asarray([detector["response"] for detector in config["detectors"]])
        assert not response[:, :38].any()
        np.testing.assert_array_equal(response[0] + response[1], response[2] + response[3])
        np.testing.assert_array_equal(response[:2, 38:].sum(axis=0), 1)
        source_density = config["source"]
        assert np.flatnonzero(source_density[0]).tolist() == [3]
        volumes = config["detectors"][0]["volumes"]
        np.testing.assert_allclose(volumes @ source_density[:, 3], 1e6)
        i = options["seed"] - 9401
        rates = np.array([4., 8., 10., 12.])*(10+i)
        if config["photon_groups"] != 30:
            rates += [i, 1, -i, 2]
        scattered = np.zeros((4, *source_density.shape))
        scattered[:, 0, 3] = rates*.2 / 5e5
        scattered[:, 1, 3] = rates*.8 / 5e5
        report = dict(converged=True, iterations=10)
        return dict(rates=rates, direct=np.zeros_like(scattered), scattered=scattered,
                    reports=[dict(forward=report, adjoint=report) for _ in rates])

    monkeypatch.setattr(pyalea, "detector_response", response)
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), str(source), str(output), "--sets", "3", "--ray-count", "117"])
    study["main"]()
    assert calls == [(p, seed) for p in (16, 18, 22, 30, 22) for seed in range(9401, 9404)]
    summary = json.loads((output / "summary.json").read_text())
    assert summary["material_metadata"] == master["metadata"]
    assert summary["master_sha256"] == hashlib.sha256(data).hexdigest()
    assert list(summary["grids"]) == ["2", "4", "8", "16", "adaptive8"]
    assert source.read_bytes() == data
    pairs = summary["paired_totals_vs_16"]
    assert set(pairs) == {"2", "4", "8", "adaptive8"}
    for pair in pairs.values():
        for view in ("upper", "lower"):
            assert pair[view]["standard_error_counts_per_s"] == pytest.approx(1/np.sqrt(3))
        assert pair["upper"]["mean_difference_counts_per_s"] == 2
        assert pair["lower"]["mean_difference_counts_per_s"] == 1
        assert pair["both_views"]["mean_difference_counts_per_s"] == 3
        assert pair["both_views"]["standard_error_counts_per_s"] == 0
    with (output / "rates.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 5*3*4
    for row in rows:
        lower = float(row["scattered_g_lower"])
        upper = float(row["scattered_g_upper"])
        assert upper == pytest.approx(4*lower)
        assert 5e5*(lower + upper) == pytest.approx(float(row["forward_counts_per_s"]))


def test_cli_one_grid_native_and_replay(study, master, tmp_path):
    source = tmp_path / "master.json"
    output = tmp_path / "native"
    del master["metadata"]["source_neutron_samples"]
    source.write_text(json.dumps(master), encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(EXAMPLE), str(source), str(output), "--grid", "2",
         "--sets", "1", "--ray-count", "4096", "--seed", "9402"], text=True, capture_output=True,
    )
    assert result.returncode == 0, result.stderr
    summary = json.loads((output / "summary.json").read_text(encoding="utf-8"))
    assert summary["seeds"] == [9402] and summary["options"]["seed"] == 9402
    assert summary["paired_totals_vs_16"] is None
    assert list(summary["grids"]) == ["2"]
    assert summary["performance"]["elapsed_seconds"] > 0
    if sys.platform in ("linux", "darwin"):
        assert summary["performance"]["peak_rss_bytes"] > 0
    assert summary["direct_counts_per_s"] == 0
    with (output / "rates.csv").open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == ["grid", "seed", "view", "low_mev", "high_mev", "forward_counts_per_s",
                                     "scattered_g_lower", "scattered_g_upper"]
        rows = list(reader)
    assert [(row["view"], float(row["low_mev"]), float(row["high_mev"])) for row in rows] == [
        ("upper", .1, .3), ("upper", .3, .5), ("lower", .1, .3), ("lower", .3, .5)]
    forward = np.asarray([float(row["forward_counts_per_s"]) for row in rows])
    greens = np.asarray([[float(row["scattered_g_lower"]), float(row["scattered_g_upper"])] for row in rows])
    emissions = summary["source"]["region_emission_per_s"]
    assert (forward > 0).all()
    np.testing.assert_allclose(greens @ [emissions["lower"], emissions["upper"]], forward, rtol=1e-10, atol=1e-12)
    camera = runpy.run_path(str(EXAMPLE.with_name("03_random_ray_camera.py")))
    system, base = camera["camera"]()
    config = study["camera_config"](base, study["coarsen_photons"](master, "2"), ray_count=4096)
    replay, _ = study["solve_seed"](system, config, seed=9402, grid="2", source_group=3)
    np.testing.assert_allclose([row["forward_counts_per_s"] for row in replay], forward, rtol=1e-12, atol=1e-14)
    np.testing.assert_allclose(
        [[row["scattered_g_lower"], row["scattered_g_upper"]] for row in replay], greens, rtol=1e-12, atol=1e-17)


def test_cli_rejects_explicit_zero_override(study, master, tmp_path):
    source = tmp_path / "master.json"
    output = tmp_path / "invalid"
    master["metadata"]["source_neutron_samples"] = 0
    source.write_text(json.dumps(master), encoding="utf-8")
    result = subprocess.run([sys.executable, str(EXAMPLE), str(source), str(output)],
                            text=True, capture_output=True)
    assert result.returncode == 1
    assert "metadata.source_neutron_samples" in result.stderr
    assert not output.exists()
