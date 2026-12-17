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


EXAMPLE = Path(__file__).resolve().parents[3] / "examples/python/camera_angular.py"


@pytest.fixture(scope="module")
def study():
    return runpy.run_path(str(EXAMPLE))


@pytest.fixture
def master(study):
    n, p = 24, 30
    neutron = np.eye(n)*.08 + np.eye(n, k=1)*.025 + np.eye(n, k=6)*.02 + np.eye(n, k=12)*.015
    photon = np.eye(p)*.05 + np.eye(p, k=1)*.04
    prompt = np.tile(np.linspace(.0005, .0025, p), (n, 1))

    def material(scale):
        def moments(matrix):
            weights = [1, .10, -.04, .025, -.018, .013, -.01, .008]
            return (scale * np.asarray(weights)[:, None, None] * matrix).tolist()

        return dict(
            neutron_total=[.65*scale]*n, neutron_excess=[.01*scale]*n,
            photon_total=[.5*scale]*p, photon_excess=[.02*scale]*p,
            prompt_production=[.06*scale]*n, neutron_transfer=moments(neutron),
            photon_transfer=moments(photon), prompt_transfer=moments(prompt),
        )

    return dict(order=7, neutron_edges_mev=list(study["NEUTRON_EDGES"]),
                photon_edges_mev=list(study["PHOTON_EDGES"]),
                materials=[material(1), material(1.25)],
                metadata=dict(spectra=dict(neutron="flat in energy", photon="flat in energy"),
                              samples_per_energy=4, source_neutron_samples=1024,
                              seeds=dict(neutron_production=4101, prompt_photon=4102, photoatomic=4103),
                              materials=[{"name": "panel"}, {"name": "collimator"}]))


@pytest.mark.parametrize("order", [1, 3, 5, 7])
def test_truncates_all_transfer_planes_and_copies_input(study, master, order):
    study["validate_master"](master)
    original = deepcopy(master)
    truncated = study["truncate_materials"](master, order)
    assert truncated == (master if order == 7 else dict(
        master, order=order, materials=[
            dict(material, **{key: material[key][:order+1] for key in study["TRANSFER_KEYS"]})
            for material in master["materials"]]))
    truncated["materials"][0]["prompt_transfer"][order][0][0] = 123
    truncated["materials"][1]["photon_total"][0] = 0
    truncated["metadata"]["seeds"]["photoatomic"] = 0
    assert master == original


@pytest.mark.parametrize(("key", "value", "message"), [
    ("order", 5, "P7"),
    ("order", True, "P7"),
    ("neutron_edges_mev", [14.2, 14, .1], "neutron_edges_mev"),
    ("photon_edges_mev", [20, 10, .1], "photon_edges_mev"),
    ("metadata", {}, "metadata.spectra"),
    ("materials", [{}], "two dictionaries"),
])
def test_reject_invalid_master(study, master, key, value, message):
    with pytest.raises(ValueError, match=message):
        study["validate_master"](dict(master, **{key: value}))


@pytest.mark.parametrize(("key", "value"), [
    ("coefficient_units", "m^-1"),
    ("source_neutron_group", 2),
    ("material_order", ["collimator", "panel"]),
    ("seeds", dict(neutron_production=1, prompt_photon=-1, photoatomic=3)),
    ("source_neutron_samples", 0),
    ("materials", [{"name": "collimator"}, {"name": "panel"}]),
])
def test_reject_invalid_metadata(study, master, key, value):
    master["metadata"][key] = value
    with pytest.raises(ValueError, match=rf"metadata\.{key}"):
        study["validate_master"](master)


@pytest.mark.parametrize(("key", "value"), [
    ("neutron_transfer", np.zeros((7, 24, 24)).tolist()),
    ("prompt_transfer", np.zeros((8, 24, 29)).tolist()),
    ("photon_transfer", np.zeros((8, 29, 30)).tolist()),
    ("photon_excess", [float("inf")]*30),
    ("neutron_excess", [-.01]*24),
    ("prompt_production", [0]*23 + [True]),
])
def test_reject_invalid_material_arrays(study, master, key, value):
    master["materials"][1][key] = value
    with pytest.raises(ValueError, match=rf"collimator\.{key}"):
        study["validate_master"](master)


@pytest.mark.parametrize(("key", "degree", "value", "message"), [
    ("neutron_transfer", 0, -.01, "nonnegative P0"),
    ("prompt_transfer", 7, .01, r"\|Pl\| <= P0"),
    ("photon_transfer", 7, -.1, r"\|Pl\| <= P0"),
    ("neutron_transfer", 0, .66, "production budget"),
    ("prompt_transfer", 0, .06, "production budget"),
    ("photon_transfer", 0, .53, "production budget"),
])
def test_reject_moment_and_production_violations(study, master, key, degree, value, message):
    master["materials"][0][key][degree][0][0] = value
    # Even a P1 solve validates the full P7 material package.
    with pytest.raises(ValueError, match=rf"panel\.{key}.*{message}"):
        study["compare"](master, orders=(1,), sets=1)


def rates_result(config, direct, scattered):
    basis = (len(direct), *config["source"].shape)
    direct_green, scattered_green = np.zeros(basis), np.zeros(basis)
    direct_green[:, 0, 3] = np.asarray(direct)*.2 / 5e5
    direct_green[:, 1, 3] = np.asarray(direct)*.8 / 5e5
    scattered_green[:, 0, 3] = np.asarray(scattered)*.3 / 5e5
    scattered_green[:, 1, 3] = np.asarray(scattered)*.7 / 5e5
    report = dict(converged=True, iterations=10)
    return dict(rates=np.asarray(direct) + scattered, direct=direct_green, scattered=scattered_green,
                reports=[dict(forward=report, adjoint=report) for _ in direct])


def test_default_cli_pairs_orders_and_preserves_signed_rates(study, master, tmp_path, monkeypatch):
    source = tmp_path / "master.json"
    output = tmp_path / "output"
    original = json.dumps(master).encode()
    source.write_bytes(original)
    calls = []

    def response(system, config):
        order, options = config["order"], config["options"]
        calls.append((id(system), order, options["seed"]))
        assert options["ray_count"] == 8192 and options["max_iterations"] == 500
        assert options["tolerance"] == 1e-13 and config["mode"] == "combined"
        assert [detector["center"][2] for detector in config["detectors"]] == [.45]*4 + [-.45]*4
        expected = np.zeros((4, 54))
        expected[0, :7] = 1
        expected[1, 7:11] = 1
        expected[2, 11:24] = 1
        expected[3, 24:] = 1
        for i, detector in enumerate(config["detectors"]):
            assert (detector["cosine_bins"], detector["direction_azimuths"]) == (16, 32)
            np.testing.assert_array_equal(detector["response"], expected[i % 4])
        for material, original_material in zip(config["materials"], master["materials"]):
            for key in study["TRANSFER_KEYS"]:
                assert material[key] == original_material[key][:order + 1]
        source_density = config["source"]
        volumes = config["detectors"][0]["volumes"]
        np.testing.assert_allclose(volumes[:2], 3*np.pi**2)
        assert np.flatnonzero(source_density[0]).tolist() == [3]
        assert np.flatnonzero(source_density[1]).tolist() == [3]
        assert not source_density[2:].any()
        np.testing.assert_allclose((volumes @ source_density).sum(), 1e6)
        j = options["seed"] - 9401
        scatter = np.arange(10., 18.) + 100*j
        scatter[0] += (order - 7)*(j + 1)
        scatter[1] = -j - .5 if order == 1 else scatter[1]
        return rates_result(config, [30, 0, 0, 0, 30, 0, 0, 0], scatter)

    monkeypatch.setattr(pyalea, "detector_response", response)
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), str(source), str(output), "--sets", "3"])
    study["main"]()
    assert len({system for system, _, _ in calls}) == 1
    assert [(order, seed) for _, order, seed in calls] == [
        (order, seed) for order in (1, 3, 5, 7) for seed in range(9401, 9404)]
    assert source.read_bytes() == original
    summary = json.loads((output / "summary.json").read_text())
    assert summary["master_sha256"] == hashlib.sha256(original).hexdigest()
    assert summary["material_metadata"] == master["metadata"]
    assert summary["orders"]["1"]["negative_scattered_count"] == 3
    assert summary["orders"]["1"]["minimum_scattered_counts_per_s"] == pytest.approx(-2.5)
    assert summary["orders"]["7"]["negative_scattered_count"] == 0
    pairs = summary["paired_vs_p7"]
    assert set(pairs) == {"1", "3", "5"}
    for component in ("scattered", "total"):
        assert pairs["1"][0][f"{component}_mean_difference_counts_per_s"] == pytest.approx(-12)
        assert pairs["1"][0][f"{component}_standard_error_counts_per_s"] == pytest.approx(6/np.sqrt(3))
    with (output / "rates.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 4*3*8
    assert float(rows[1]["scattered_counts_per_s"]) == pytest.approx(-.5)
    assert float(rows[1]["scattered_g_lower"]) < 0 and float(rows[1]["scattered_g_upper"]) < 0
    for row in rows:
        direct, scattered, total = [float(row[f"{kind}_counts_per_s"]) for kind in ("direct", "scattered", "total")]
        assert direct + scattered == pytest.approx(total)


def test_compare_defaults(study, master, monkeypatch):
    def response(_, config):
        assert config["options"]["ray_count"] == 8192
        assert config["options"]["max_iterations"] == 500
        return rates_result(config, [0.]*8, [1.]*8)

    monkeypatch.setattr(pyalea, "detector_response", response)
    _, summary = study["compare"](master, orders=(7,), sets=1)
    assert summary["options"]["ray_count"] == 8192
    assert summary["options"]["max_iterations"] == 500


@pytest.mark.parametrize(("failure", "message"), [
    ("nonfinite", "nonfinite scattered"),
    ("reciprocity", "forward .* folded .* differ"),
    ("convergence", "invalid adjoint report"),
])
def test_solver_rejects_bad_results(study, master, monkeypatch, failure, message):
    def response(_, config):
        result = rates_result(config, [0.]*8, [1.]*8)
        if failure == "nonfinite":
            result["scattered"][0, 0, 3] = np.nan
        elif failure == "reciprocity":
            result["rates"][0] += .01
        else:
            result["reports"][0]["adjoint"] = dict(converged=False, iterations=200)
        return result

    monkeypatch.setattr(pyalea, "detector_response", response)
    with pytest.raises(RuntimeError, match=rf"P7, seed 9401.*{message}"):
        study["compare"](master, orders=(7,), sets=1)


def test_native_cli_p7_and_green_replay(study, master, tmp_path):
    source = tmp_path / "master.json"
    output = tmp_path / "native"
    source.write_text(json.dumps(master), encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(EXAMPLE), str(source), str(output), "--order", "7", "--sets", "1",
         "--ray-count", "512", "--seed", "9402", "--cosine-bins", "6", "--direction-azimuths", "8",
         "--max-iterations", "123"], text=True, capture_output=True,
    )
    assert result.returncode == 0, result.stderr
    summary = json.loads((output / "summary.json").read_text())
    assert list(summary["orders"]) == ["7"] and summary["paired_vs_p7"] is None
    assert summary["seeds"] == [9402] and summary["source"]["group_index"] == 3
    assert (summary["cosine_bins"], summary["direction_azimuths"]) == (6, 8)
    assert summary["options"]["max_iterations"] == 123
    assert summary["performance"]["elapsed_seconds"] > 0
    with (output / "rates.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 8
    assert [i for i, row in enumerate(rows) if float(row["direct_counts_per_s"]) > 0] == [0, 4]
    assert all(float(rows[i]["scattered_counts_per_s"]) > 0 for i in (3, 7))
    emissions = summary["source"]["region_emission_per_s"]
    for row in rows:
        reconstructed = {}
        for component in ("direct", "scattered"):
            reconstructed[component] = sum(float(row[f"{component}_g_{half}"]) * emissions[half]
                                           for half in ("lower", "upper"))
            assert reconstructed[component] == pytest.approx(float(row[f"{component}_counts_per_s"]), abs=1e-12)
        assert sum(reconstructed.values()) == pytest.approx(float(row["total_counts_per_s"]), rel=1e-10, abs=1e-12)

    camera = runpy.run_path(str(EXAMPLE.with_name("03_random_ray_camera.py")))
    system, base = camera["camera"]()
    config = study["camera_config"](base, master, ray_count=512, cosine_bins=6, direction_azimuths=8,
                                    max_iterations=123)
    replay, _ = study["solve_seed"](system, config, seed=9402)
    for key in ("direct_counts_per_s", "scattered_counts_per_s", "total_counts_per_s",
                "direct_g_lower", "direct_g_upper", "scattered_g_lower", "scattered_g_upper"):
        np.testing.assert_allclose([row[key] for row in replay], [float(row[key]) for row in rows],
                                   rtol=1e-12, atol=1e-17)
