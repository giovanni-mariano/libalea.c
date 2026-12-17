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


EXAMPLE = Path(__file__).resolve().parents[3] / "examples/python/camera_photon_split.py"


@pytest.fixture(scope="module")
def study():
    return runpy.run_path(str(EXAMPLE))


@pytest.fixture
def fine(study):
    neutron_edges, photon_edges = study["D039C"]["SPECTRAL_GRIDS"]["fine"]
    n, p = len(neutron_edges) - 1, len(photon_edges) - 1
    neutron = np.eye(n)*.08 + np.eye(n, k=1)*.025
    photon = np.eye(p)*.05 + np.eye(p, k=1)*.04
    photon[0, -2:] = [.02, .03]
    photon[-2, -2:] = [.07, .15]
    photon[-1, -1] = .21
    anisotropy = -.15 * photon
    anisotropy[-2, -2] = .2 * photon[-2, -2]
    prompt = np.tile(np.linspace(.001, .004, p), (n, 1))

    def material(scale):
        return dict(
            neutron_total=[.65*scale]*n, neutron_excess=[.01*scale]*n,
            neutron_transfer=(scale*np.stack((neutron, .1*neutron))).tolist(),
            photon_total=(scale*np.linspace(.3, .9, p)).tolist(),
            photon_excess=(scale*np.linspace(.02, .04, p)).tolist(),
            photon_transfer=(scale*np.stack((photon, anisotropy))).tolist(),
            prompt_production=[.06*scale]*n,
            prompt_transfer=(scale*np.stack((prompt, -.12*prompt))).tolist(),
        )

    return dict(neutron_edges_mev=list(neutron_edges), photon_edges_mev=list(photon_edges),
                order=1, materials=[material(1), material(1.25)],
                metadata=dict(spectra=dict(neutron="flat in energy", photon="flat in energy"),
                              seeds={"photoatomic": 4103}, source_neutron_group=3,
                              materials=[{"name": "panel"}, {"name": "collimator"}]))


def test_merge_both_moments_and_independent_copy(study, fine):
    original = deepcopy(fine)
    merged = study["merge_low_photons"](fine)
    assert fine == original
    assert merged["order"] == fine["order"]
    assert merged["neutron_edges_mev"] == fine["neutron_edges_mev"]
    assert merged["photon_edges_mev"] == fine["photon_edges_mev"][:-2] + [0.1]
    assert merged["metadata"]["photon_group_merge"]["removed_edge_mev"] == .3
    assert merged["metadata"]["photon_group_merge"]["original_photon_edges_mev"] == fine["photon_edges_mev"]

    # Map 16 outgoing groups into 15; average the equally wide incident groups.
    outgoing = np.eye(16, 15)
    outgoing[-1, -1] = 1
    incoming = outgoing.T.copy()
    incoming[-1, -2:] = .5
    for before, after in zip(fine["materials"], merged["materials"]):
        for key in ("neutron_total", "neutron_excess", "neutron_transfer", "prompt_production"):
            assert after[key] == before[key]
        for key in ("photon_total", "photon_excess"):
            np.testing.assert_allclose(after[key], incoming @ np.asarray(before[key]))
        np.testing.assert_allclose(after["prompt_transfer"], np.asarray(before["prompt_transfer"]) @ outgoing)
        np.testing.assert_allclose(
            after["photon_transfer"], incoming @ np.asarray(before["photon_transfer"]) @ outgoing)

    merged["neutron_edges_mev"][0] = 20
    merged["metadata"]["seeds"]["photoatomic"] = 1
    merged["materials"][0]["neutron_transfer"][0][0][0] = 10
    merged["materials"][0]["prompt_production"][0] = 0
    assert fine == original


@pytest.mark.parametrize(("key", "value", "error"), [
    ("photon_edges_mev", [20, 10, 5, 2, 1, .5, .1], "grid pair"),
    ("neutron_edges_mev", [14.2, 14, 10, 5, 1, .1], "grid pair"),
    ("order", 0, "P1"),
    ("order", True, "P1"),
    ("metadata", {"spectra": {"neutron": "flat in energy", "photon": "Gaussian"}}, r"metadata\.spectra"),
    ("materials", [{}], "two dictionaries"),
])
def test_merge_rejects_bad_package(study, fine, key, value, error):
    with pytest.raises(ValueError, match=error):
        study["merge_low_photons"](dict(fine, **{key: value}))


@pytest.mark.parametrize(("key", "value"), [
    ("photon_total", [1]*15),
    ("photon_excess", [float("inf")]*16),
    ("photon_transfer", np.zeros((1, 16, 16)).tolist()),
    ("prompt_transfer", np.zeros((2, 24, 15)).tolist()),
])
def test_merge_rejects_bad_arrays(study, fine, key, value):
    fine["materials"][1][key] = value
    with pytest.raises(ValueError, match=rf"collimator\.{key}"):
        study["merge_low_photons"](fine)


def rates_result(config, rates):
    source = config["source"]
    groups = np.flatnonzero(source[0])
    assert groups.tolist() == [3]
    volumes = config["detectors"][0]["volumes"]
    np.testing.assert_allclose(volumes[:2], 3*np.pi**2)
    assert np.sum(volumes @ source) == pytest.approx(1e6)
    scattered = np.zeros((2, *source.shape))
    scattered[:, :2, 3] = np.asarray(rates)[:, None] / 1e6
    report = dict(converged=True, iterations=10)
    return dict(rates=np.asarray(rates), direct=np.zeros_like(scattered), scattered=scattered,
                reports=[dict(forward=report, adjoint=report) for _ in range(2)])


def test_compare_pairs_chords_and_estimates_se_on_differences(study, fine, monkeypatch):
    calls = []

    def response(system, config):
        options = config["options"]
        p = config["photon_groups"]
        calls.append((system, options, p))
        assert config["mode"] == "combined"
        assert options["ray_count"] == 123 and options["max_iterations"] == 100
        assert options["tolerance"] == 1e-13
        assert [detector["center"][2] for detector in config["detectors"]] == [.45, -.45]
        for detector in config["detectors"]:
            assert (detector["cosine_bins"], detector["direction_azimuths"]) == (16, 32)
            assert detector["response"] == ([0]*38 + [1]*2 if p == 16 else [0]*38 + [1])
        i = options["seed"] - 9401
        rates = np.array([100*(i+1), 200*(i+1)])
        if p == 16:
            rates += [i+1, 7]
        return rates_result(config, rates)

    monkeypatch.setattr(pyalea, "detector_response", response)
    merged = study["merge_low_photons"](fine)
    rows, summary = study["compare"](fine, merged, ray_count=123)
    assert len({id(system) for system, _, _ in calls}) == 1
    assert [(options["seed"], p) for _, options, p in calls] == [
        (seed, p) for seed in range(9401, 9405) for p in (15, 16)]
    for i, (upper, lower) in enumerate(zip(rows[::2], rows[1::2]), start=1):
        assert (upper["seed"], lower["seed"]) == (9400+i, 9400+i)
        assert (upper["view"], lower["view"]) == ("upper", "lower")
        assert (upper["difference_counts_per_s"], lower["difference_counts_per_s"]) == (i, 7)
    upper, lower = (summary["views"][view] for view in ("upper", "lower"))
    assert upper["merged_mean_counts_per_s"] == 250
    assert upper["split_mean_counts_per_s"] == 252.5
    assert upper["difference_mean_counts_per_s"] == 2.5
    assert upper["difference_standard_error_counts_per_s"] == pytest.approx(np.sqrt(5/12))
    assert lower["difference_standard_error_counts_per_s"] == 0
    assert lower["difference_mean_counts_per_s"] == 7


@pytest.mark.parametrize(("failure", "message"), [
    ("direct", "expected zero direct"),
    ("reciprocity", "forward .* folded .* differ"),
    ("convergence", "invalid adjoint report"),
    ("nan", "nonfinite scattered"),
])
def test_compare_rejects_failed_checks(study, fine, monkeypatch, failure, message):
    def response(_, config):
        result = rates_result(config, [1., 2.])
        if failure == "direct":
            result["direct"][0, 0, 3] = 1e-7
        elif failure == "reciprocity":
            result["rates"][0] += 1e-3
        elif failure == "convergence":
            result["reports"][0]["adjoint"] = {"converged": False, "iterations": 100}
        else:
            result["scattered"][0, 0, 3] = np.nan
        return result

    monkeypatch.setattr(pyalea, "detector_response", response)
    with pytest.raises(RuntimeError, match=rf"merged, seed 9401.*{message}"):
        study["compare"](fine, study["merge_low_photons"](fine), sets=1)


def test_cli_and_merged_package_replay(study, fine, tmp_path):
    source = tmp_path / "fine.json"
    original = json.dumps(fine).encode("utf-8")
    source.write_bytes(original)
    output = tmp_path / "output"
    result = subprocess.run(
        [sys.executable, str(EXAMPLE), str(source), str(output), "--sets", "1",
         "--ray-count", "4096", "--seed", "9402"], text=True, capture_output=True,
    )
    assert result.returncode == 0, result.stderr
    assert source.read_bytes() == original
    saved = (output / "merged.json").read_bytes()
    merged = json.loads(saved)
    assert merged == study["merge_low_photons"](fine)
    summary = json.loads((output / "summary.json").read_text(encoding="utf-8"))
    assert summary["material_sha256"] == hashlib.sha256(original).hexdigest()
    assert summary["merged_sha256"] == hashlib.sha256(saved).hexdigest()
    assert summary["options"]["seed"] == 9402
    assert summary["seeds"] == [9402]
    assert summary["detector_bounds_mev"] == [.1, .5]
    assert summary["direct_counts_per_s"] == 0
    assert summary["reciprocity"]["max_abs_error_counts_per_s"] <= 1e-12

    with (output / "rates.csv").open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == ["seed", "view", "merged_counts_per_s", "split_counts_per_s",
                                     "difference_counts_per_s"]
        rows = list(reader)
    assert [(int(row["seed"]), row["view"]) for row in rows] == [(9402, "upper"), (9402, "lower")]
    for row in rows:
        merged_rate, split_rate, difference = (float(row[field]) for field in reader.fieldnames[2:])
        assert merged_rate > 0 and split_rate > 0
        assert difference == pytest.approx(split_rate - merged_rate)
        view = summary["views"][row["view"]]
        assert view["difference_standard_error_counts_per_s"] is None
        assert view["difference_mean_counts_per_s"] == difference

    camera = runpy.run_path(str(EXAMPLE.with_name("03_random_ray_camera.py")))
    system, base = camera["camera"]()
    replay = study["camera_config"](base, merged, ray_count=summary["options"]["ray_count"])
    rates, _ = study["checked_rates"](system, replay, summary["seeds"][0], "replay")
    np.testing.assert_allclose(rates, [float(row["merged_counts_per_s"]) for row in rows],
                               rtol=1e-12, atol=1e-14)


def test_cli_rejects_overwriting_input(tmp_path):
    path = tmp_path / "merged.json"
    path.write_text("input", encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(EXAMPLE), str(path), str(tmp_path)], text=True, capture_output=True,
    )
    assert result.returncode != 0
    assert "overwrite the input material package" in result.stderr
    assert path.read_text(encoding="utf-8") == "input"
