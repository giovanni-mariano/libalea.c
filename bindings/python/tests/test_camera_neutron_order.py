# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import csv
import hashlib
import json
import runpy
import sys
from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest

import pyalea


EXAMPLE = Path(__file__).resolve().parents[3] / "examples/python/camera_neutron_order.py"


@pytest.fixture(scope="module")
def study():
    return runpy.run_path(str(EXAMPLE))


@pytest.fixture
def packages(study):
    angular = study["ANGULAR"]
    n, p = 24, 30

    def material(scale):
        weights = np.array([1., .07, -.03, .02, -.01, .008, -.005, .004, .003, -.002, .001, -.001])
        neutron = .08*np.eye(n) + .03*np.eye(n, k=1) + .02*np.eye(n, k=6)
        photon = .04*np.eye(p) + .03*np.eye(p, k=1)
        prompt = np.full((n, p), .001)
        return dict(
            neutron_total=[.65*scale]*n, neutron_excess=[.01*scale]*n,
            photon_total=[.5*scale]*p, photon_excess=[.02*scale]*p, prompt_production=[.06*scale]*n,
            neutron_transfer=(scale * weights[:, None, None] * neutron).tolist(),
            photon_transfer=(scale * weights[:, None, None] * photon).tolist(),
            prompt_transfer=(scale * weights[:, None, None] * prompt).tolist(),
        )

    full = dict(order=11, neutron_edges_mev=list(angular["NEUTRON_EDGES"]),
                photon_edges_mev=list(angular["PHOTON_EDGES"]),
                metadata=dict(spectra=dict(neutron="flat in energy", photon="flat in energy"),
                              samples_per_energy=4, source_neutron_samples=1024),
                materials=[material(1), material(1.25)])
    master = deepcopy(full)
    master["order"] = 7
    for data in master["materials"]:
        for key in angular["TRANSFER_KEYS"]:
            del data[key][8:]
    return json.dumps(master, indent=1).encode() + b"\n", full


def test_extension_is_bound_to_raw_bytes_and_copies_only_neutron_planes(study, packages):
    raw, full = packages
    extension = study["make_extension"](raw, full)
    assert set(extension) == {"master_sha256", "neutron_transfer"}
    assert extension["master_sha256"] == hashlib.sha256(raw).hexdigest()
    assert extension["neutron_transfer"] == [m["neutron_transfer"][8:12] for m in full["materials"]]
    assert study["validate_extension"](raw, extension) == json.loads(raw)
    with pytest.raises(ValueError, match="does not match the P7 master bytes"):
        study["validate_extension"](raw.replace(b"\n", b"\r\n"), extension)
    original = full["materials"][0]["neutron_transfer"][8][0][0]
    extension["neutron_transfer"][0][0][0][0] = 123
    assert full["materials"][0]["neutron_transfer"][8][0][0] == original


@pytest.mark.parametrize(("field", "message"), [
    ("lower_neutron", "must match the P7 master exactly"),
    ("lower_photon", "must match the P7 master exactly"),
    ("total", "must match the P7 master exactly"),
    ("metadata", "metadata must match"),
    ("sampling", "requires 4 draws and 1024"),
    ("upper_shape", "finite numeric array of shape"),
    ("upper_nonfinite", "finite numeric array of shape"),
    ("upper_bound", r"\|Pl\| <= P0"),
])
def test_make_extension_rejects_incompatible_packages(study, packages, field, message):
    raw, full = packages
    if field == "lower_neutron":
        full["materials"][0]["neutron_transfer"][1][0][0] *= .5
    elif field == "lower_photon":
        full["materials"][0]["photon_transfer"][1][0][0] *= .5
    elif field == "total":
        full["materials"][0]["neutron_total"][0] += .1
    elif field == "metadata":
        full["metadata"]["source_neutron_samples"] = 512
    elif field == "sampling":
        master = json.loads(raw)
        master["metadata"]["source_neutron_samples"] = full["metadata"]["source_neutron_samples"] = 512
        raw = json.dumps(master).encode()
    elif field == "upper_shape":
        full["materials"][0]["neutron_transfer"][8][0].pop()
    elif field == "upper_nonfinite":
        full["materials"][0]["neutron_transfer"][8][0][0] = float("nan")
    else:
        full["materials"][0]["neutron_transfer"][8][0][0] = -.1
    with pytest.raises(ValueError, match=message):
        study["make_extension"](raw, full)


@pytest.mark.parametrize(("field", "message"), [
    ("digest", "64-digit hexadecimal"),
    ("schema", "must contain master_sha256 and neutron_transfer"),
    ("shape", r"collimator\.neutron_transfer.*shape"),
    ("bound", r"collimator\.neutron_transfer.*\|Pl\| <= P0"),
])
def test_validate_extension_rejects_malformed_input(study, packages, field, message):
    raw, full = packages
    extension = study["make_extension"](raw, full)
    if field == "digest":
        extension["master_sha256"] = "0"*63
    elif field == "schema":
        extension["photon_transfer"] = []
    elif field == "shape":
        extension["neutron_transfer"][1].pop()
    else:
        extension["neutron_transfer"][1][0][0][0] = -.2
    with pytest.raises(ValueError, match=message):
        study["validate_extension"](raw, extension)


@pytest.mark.parametrize("order", [7, 9, 11])
def test_neutron_models_keep_exact_planes_and_inert_photons(study, packages, order):
    raw, full = packages
    extension = study["make_extension"](raw, full)
    original = deepcopy(extension)
    master = json.loads(raw)
    model = study["neutron_materials"](master, extension, order)
    assert model["order"] == order
    assert model["neutron_edges_mev"] == master["neutron_edges_mev"]
    assert model["photon_edges_mev"] == [20, .1]
    for material, reference in zip(model["materials"], full["materials"]):
        assert material["neutron_total"] == reference["neutron_total"]
        assert material["neutron_excess"] == reference["neutron_excess"]
        assert material["neutron_transfer"] == reference["neutron_transfer"][:order + 1]
        assert material["photon_total"] == material["photon_excess"] == [0.]
        for key, shape in (("photon_transfer", (order + 1, 1, 1)),
                           ("prompt_production", (24,)), ("prompt_transfer", (order + 1, 24, 1))):
            np.testing.assert_array_equal(material[key], np.zeros(shape))
    model["materials"][0]["neutron_transfer"][-1][0][0] = 123
    assert master == json.loads(raw)
    assert extension == original


@pytest.mark.parametrize("converges", [True, False])
def test_run_case_uses_six_neutron_responses_and_preserves_failures(study, packages, monkeypatch, converges):
    raw, full = packages
    extension = study["make_extension"](raw, full)

    def direct_green(_, config):
        green = np.zeros((6, *config["source"].shape))
        green[:, 0, 3] = 2/5e5
        green[:, 1, 3] = 3/5e5
        green[:, 2, 3] = 1  # Passive transport region.
        green[:, 0, 24] = 1  # Inert photon group.
        return green

    def response(_, config):
        assert config["order"] == 9 and config["mode"] == "forward"
        assert (config["neutron_groups"], config["photon_groups"]) == (24, 1)
        assert config["options"]["seed"] == 9403
        assert config["options"]["max_iterations"] == 500
        assert config["options"]["tolerance"] == 1e-13
        assert [detector["center"][2] for detector in config["detectors"]] == [.45]*3 + [-.45]*3
        assert len(config["materials"][0]["neutron_transfer"]) == 10
        expected = np.zeros((3, 25))
        expected[0, :7] = 1
        expected[1, 7:11] = 1
        expected[2, 11:24] = 1
        for i, detector in enumerate(config["detectors"]):
            assert (detector["cosine_bins"], detector["direction_azimuths"]) == (16, 32)
            np.testing.assert_array_equal(detector["response"], expected[i % 3])
        for density in config["source"][:2]:
            assert np.flatnonzero(density).tolist() == [3]
        if not converges:
            raise RuntimeError("detector_response forward solve did not converge after 500 iterations")
        return dict(rates=np.arange(1., 7.), reports=[dict(forward=dict(
            converged=True, iterations=10, residual=1e-14))]*6)

    monkeypatch.setattr(pyalea, "direct_green", direct_green)
    monkeypatch.setattr(pyalea, "detector_response", response)
    case = study["run_case"](raw, extension, order=9, ray_count=16384, seed=9403)
    assert case["converged"] is converges and len(case["rates"]) == 6
    assert case["iterations"] == (10 if converges else 500)
    assert case["residual"] == (1e-14 if converges else None)
    for i, row in enumerate(case["rates"], start=1):
        assert row["direct_counts_per_s"] == pytest.approx(5)
        if converges:
            assert row["scattered_counts_per_s"] == pytest.approx(i - 5)
        else:
            assert row["scattered_counts_per_s"] is None and row["total_counts_per_s"] is None


def mock_attempt(study, *, order, ray_count, seed, converged=True):
    rates = []
    for i, (view, species, low, high) in enumerate(study["CHANNELS"]):
        value = (100 + order)*(seed - 9400) + i
        if ray_count < 32768:
            value -= 3
        rates.append(dict(view=view, species=species, low_mev=low, high_mev=high, direct_counts_per_s=2.,
                          scattered_counts_per_s=value if converged else None,
                          total_counts_per_s=value + 2 if converged else None))
    return dict(order=order, ray_count=ray_count, seed=seed, rates=rates, converged=converged,
                iterations=90 if converged else 500, residual=8e-14 if converged else None,
                error=None if converged else "detector_response forward solve did not converge after 500 iterations",
                elapsed_seconds=1.)


def test_pair_orders_and_null_only_incomplete_comparisons(study):
    rays, seeds = (16384, 32768), (9401, 9402, 9403)
    attempts = [mock_attempt(study, order=order, ray_count=count, seed=seed,
                             converged=(order, count, seed) != (11, 16384, 9402))
                for count in rays for order in (7, 9, 11) for seed in seeds]
    summary = study["aggregate"](reversed(attempts), ray_counts=rays, seeds=seeds)
    assert summary["recorded_attempts"] == 18 and summary["failed_attempts"] == 1
    pairs = summary["paired_orders"]
    assert [(row["order"], row["reference_order"]) for row in pairs] == [(7, 9), (9, 11)]*2
    assert pairs[1]["failed_seeds"] == [9402] and pairs[1]["successful_pairs"] == 2
    for i, pair in enumerate(pairs):
        for channel in pair["channels"]:
            if i == 1:
                assert channel["mean_difference_counts_per_s"] is None
                assert channel["standard_error_counts_per_s"] is None
            else:
                assert channel["mean_difference_counts_per_s"] == -4
                assert channel["standard_error_counts_per_s"] == pytest.approx(2/np.sqrt(3))


def test_cli_default_schedule_and_outputs(study, packages, tmp_path, monkeypatch):
    raw, full = packages
    master_path, extension_path, output = tmp_path / "p7.json", tmp_path / "extension.json", tmp_path / "out"
    master_path.write_bytes(raw)
    extension = study["make_extension"](raw, full)
    extension_path.write_text(json.dumps(extension))

    def run_case(master_bytes, higher, **options):
        assert master_bytes == raw and higher == extension
        return mock_attempt(study, **options)

    monkeypatch.setitem(study["main"].__globals__, "run_case", run_case)
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), str(master_path), str(extension_path), str(output)])
    study["main"]()
    attempts = [json.loads(line) for line in (output / "attempts.jsonl").read_text().splitlines()]
    assert [(row["ray_count"], row["order"], row["seed"]) for row in attempts] == [
        (count, order, seed) for count in (16384, 32768) for order in (7, 9, 11) for seed in range(9401, 9409)]
    with (output / "rates.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 48*6 and {row["species"] for row in rows} == {"neutron"}
    summary = json.loads((output / "summary.json").read_text())
    assert summary["recorded_attempts"] == 48
    assert summary["master_sha256"] == hashlib.sha256(raw).hexdigest()
    assert summary["extension_sha256"] == hashlib.sha256(extension_path.read_bytes()).hexdigest()


def test_native_p11_forward_smoke(study, packages):
    raw, full = packages
    extension = study["make_extension"](raw, full)
    attempt = study["run_case"](raw, extension, order=11, ray_count=512, seed=9402)
    assert attempt["converged"] and attempt["iterations"] > 0 and attempt["residual"] <= 1e-13
    assert [i for i, row in enumerate(attempt["rates"]) if row["direct_counts_per_s"] > 0] == [0, 3]
    for row in attempt["rates"]:
        assert row["direct_counts_per_s"] + row["scattered_counts_per_s"] == pytest.approx(row["total_counts_per_s"])
