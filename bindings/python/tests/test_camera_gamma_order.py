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


EXAMPLE = Path(__file__).resolve().parents[3] / "examples/python/camera_gamma_order.py"


@pytest.fixture(scope="module")
def study():
    return runpy.run_path(str(EXAMPLE))


@pytest.fixture
def master(study):
    angular = study["ANGULAR"]
    n, p = 24, 30

    def material(scale):
        moments = np.array([1., .07, -.03, .02, -.01, .008, -.005, .004])[:, None, None]
        prompt_moments = np.array([1., .31, -.12, .05, -.01, .008, -.005, .004])[:, None, None]
        neutron = .08*np.eye(n) + .03*np.eye(n, k=1) + .02*np.eye(n, k=6)
        photon = .04*np.eye(p) + .03*np.eye(p, k=1)
        prompt = np.full((n, p), .001)
        return dict(
            neutron_total=[.65*scale]*n, neutron_excess=[.01*scale]*n,
            photon_total=[.5*scale]*p, photon_excess=[.02*scale]*p, prompt_production=[.06*scale]*n,
            neutron_transfer=(scale * moments * neutron).tolist(),
            photon_transfer=(scale * moments * photon).tolist(),
            prompt_transfer=(scale * prompt_moments * prompt).tolist(),
        )

    return dict(order=7, neutron_edges_mev=list(angular["NEUTRON_EDGES"]),
                photon_edges_mev=list(angular["PHOTON_EDGES"]),
                metadata=dict(spectra=dict(neutron="flat in energy", photon="flat in energy")),
                materials=[material(1), material(1.25)])


@pytest.mark.parametrize("case", ["isotropic", "neutron", "prompt", "photon", "full"])
def test_controls_keep_fixed_p7_shape_and_only_selected_high_moments(study, master, case):
    original = deepcopy(master)
    control = study["case_materials"](master, case)
    study["ANGULAR"]["validate_master"](control)
    assert control["order"] == 7
    for before, after in zip(master["materials"], control["materials"]):
        for key in ("neutron_total", "neutron_excess", "photon_total", "photon_excess", "prompt_production"):
            assert before[key] == after[key]
        for block, shape in (("neutron", (8, 24, 24)), ("prompt", (8, 24, 30)), ("photon", (8, 30, 30))):
            key = f"{block}_transfer"
            assert np.shape(after[key]) == shape
            assert before[key][0] == after[key][0]
            assert np.any(before[key][1:])
            if case in (block, "full"):
                assert before[key] == after[key]
            else:
                np.testing.assert_array_equal(after[key][1:], np.zeros((7, *shape[1:])))
    control["materials"][0]["prompt_transfer"][0][0][0] = 123
    assert master == original


def test_rejects_bad_master_shape_and_case(study, master):
    with pytest.raises(ValueError, match="case must be one of"):
        study["run_case"](master, case="other", ray_count=512, seed=9401)
    master["materials"][0]["prompt_transfer"].pop()
    with pytest.raises(ValueError, match=r"panel\.prompt_transfer.*shape"):
        study["run_case"](master, case="isotropic", ray_count=512, seed=9401)


def zero_direct(_, config):
    return np.zeros((8, *config["source"].shape))


def forward_result(rates):
    report = dict(converged=True, iterations=110, residual=9e-14)
    return dict(rates=np.asarray(rates), reports=[dict(forward=report, adjoint=None)]*8)


def test_run_case_sets_gamma_bins_and_keeps_signed_rates(study, master, monkeypatch):
    rates = [-1., 5., 8., 12., 3., 4., 7., 14.]

    def response(_, config):
        assert config["order"] == 7 and config["mode"] == "forward"
        assert (config["neutron_groups"], config["photon_groups"]) == (24, 30)
        options = config["options"]
        assert (options["ray_count"], options["seed"]) == (16384, 9403)
        assert options["max_iterations"] == 500 and options["tolerance"] == 1e-13
        assert [detector["center"][2] for detector in config["detectors"]] == [.45]*4 + [-.45]*4
        edges = master["photon_edges_mev"]
        split_low, split_high = (24 + edges.index(edge) for edge in (.5, 2))
        expected = np.zeros((4, 54))
        expected[0, split_low:] = 1
        expected[1, split_high:split_low] = 1
        expected[2, 24:split_high] = 1
        expected[3, 24:] = 1
        for i, detector in enumerate(config["detectors"]):
            assert (detector["cosine_bins"], detector["direction_azimuths"]) == (16, 32)
            np.testing.assert_array_equal(detector["response"], expected[i % 4])
        volumes = config["detectors"][0]["volumes"]
        np.testing.assert_allclose((volumes @ config["source"]).sum(), 1e6)
        assert np.flatnonzero(config["source"][0]).tolist() == [3]
        assert config["materials"][0]["prompt_transfer"] == master["materials"][0]["prompt_transfer"]
        assert not np.any(config["materials"][0]["neutron_transfer"][1:])
        return forward_result(rates)

    monkeypatch.setattr(pyalea, "direct_green", zero_direct)
    monkeypatch.setattr(pyalea, "detector_response", response)
    attempt = study["run_case"](master, case="prompt", ray_count=16384, seed=9403)
    assert attempt["case"] == "prompt" and attempt["converged"]
    assert attempt["iterations"] == 110 and attempt["residual"] == 9e-14
    assert attempt["broadband_minus_bands_counts_per_s"] == dict(upper=0., lower=0.)
    assert [row["scattered_counts_per_s"] for row in attempt["rates"]] == rates
    assert [row["total_counts_per_s"] for row in attempt["rates"]] == rates
    assert all(row["direct_counts_per_s"] == 0 for row in attempt["rates"])


@pytest.mark.parametrize(("failure", "message"), [
    ("closure", "lower: gamma broadband .* and sum of bands .* differ"),
    ("direct", "expected zero direct gamma rates"),
    ("unrelated", "detector_response failed"),
])
def test_run_case_rejects_invalid_results_and_propagates_unrelated_errors(study, master, monkeypatch, failure, message):
    def direct(system, config):
        green = zero_direct(system, config)
        if failure == "direct":
            green[0, 0, 3] = 1e-12
        return green

    def response(_, config):
        if failure == "unrelated":
            raise RuntimeError("detector_response failed")
        return forward_result([1., 2., 3., 6., 4., 5., 6., 15.001 if failure == "closure" else 15.])

    monkeypatch.setattr(pyalea, "direct_green", direct)
    monkeypatch.setattr(pyalea, "detector_response", response)
    with pytest.raises(RuntimeError, match=message):
        study["run_case"](master, case="full", ray_count=16384, seed=9401)


def test_run_case_records_explicit_nonconvergence(study, master, monkeypatch):
    def response(_, config):
        raise RuntimeError("detector_response forward solve did not converge after 631 iterations")

    monkeypatch.setattr(pyalea, "direct_green", zero_direct)
    monkeypatch.setattr(pyalea, "detector_response", response)
    attempt = study["run_case"](master, case="full", ray_count=16384, seed=9401)
    assert not attempt["converged"]
    assert attempt["iterations"] == 631 and attempt["residual"] is None
    assert attempt["broadband_minus_bands_counts_per_s"] == dict(upper=None, lower=None)
    assert len(attempt["rates"]) == 8
    assert all(row["direct_counts_per_s"] == 0 and row["total_counts_per_s"] is None
               and row["scattered_counts_per_s"] is None for row in attempt["rates"])


def mock_attempt(study, *, case, ray_count, seed, converged=True):
    baseline = np.array([[100, 30, 50], [-1, 40, 60]], dtype=float)
    neutron = np.array([[1, 2, -1], [1, -2, 3]])
    prompt = np.array([[.5, -1, 2], [-.5, .5, 1]])
    photon = np.array([[-2, .5, .5], [2, -3, 1]])
    interaction = np.array([[3, -4, 1], [0, 1, -2]])
    effects = dict(isotropic=0, neutron=neutron, prompt=prompt, photon=photon,
                   full=neutron+prompt+photon+interaction)
    bands = (baseline + effects[case]) * (seed - 9400)
    totals = np.column_stack((bands, bands.sum(axis=1))).ravel()
    rates = [dict(view=view, species=species, low_mev=low, high_mev=high, direct_counts_per_s=0.,
                  total_counts_per_s=float(value) if converged else None,
                  scattered_counts_per_s=float(value) if converged else None)
             for (view, species, low, high), value in zip(study["CHANNELS"], totals)]
    return dict(case=case, order=7, ray_count=ray_count, seed=seed, rates=rates, converged=converged,
                iterations=90 if converged else 631, residual=8e-14 if converged else None,
                error=None if converged else "detector_response forward solve did not converge after 631 iterations",
                broadband_minus_bands_counts_per_s=dict.fromkeys(study["VIEWS"], 0. if converged else None),
                elapsed_seconds=1.)


def test_aggregate_computes_per_seed_effects_and_paired_se(study):
    seeds, ray_count = (9401, 9402, 9403), 16384
    attempts = [mock_attempt(study, case=case, ray_count=ray_count, seed=seed)
                for case in study["CASES"] for seed in seeds]
    summary = study["aggregate"](reversed(attempts), ray_count=ray_count, seeds=seeds)
    assert summary["recorded_attempts"] == summary["expected_attempts"] == 15
    assert summary["failed_attempts"] == 0 and summary["max_abs_broadband_error_counts_per_s"] == 0
    expected = dict(full=2.5, neutron=1, prompt=.5, photon=-2, interaction=3)
    for name, effect in summary["effects"].items():
        coef = expected[name]
        assert effect["successful_pairs"] == effect["expected_pairs"] == 3
        assert effect["failed_seeds"] == effect["missing_seeds"] == []
        assert [row["difference_counts_per_s"][0] for row in effect["seed_differences"]] == [
            coef, 2*coef, 3*coef]
        channel = effect["channels"][0]
        assert channel["mean_difference_counts_per_s"] == 2*coef
        assert channel["standard_error_counts_per_s"] == pytest.approx(abs(coef)/np.sqrt(3))
    for row in summary["effects"]["interaction"]["seed_differences"]:
        assert row["difference_counts_per_s"][3] == 0

    one_seed = study["aggregate"]([a for a in attempts if a["seed"] == 9401], ray_count=ray_count, seeds=(9401,))
    for name, effect in one_seed["effects"].items():
        assert effect["channels"][0]["mean_difference_counts_per_s"] == expected[name]
        assert effect["channels"][0]["standard_error_counts_per_s"] is None


def test_incomplete_pairs_null_only_required_effects(study):
    seeds, ray_count = (9401, 9402, 9403), 16384
    attempts = [mock_attempt(study, case=case, ray_count=ray_count, seed=seed,
                             converged=(case, seed) != ("prompt", 9402))
                for case in study["CASES"] for seed in seeds if (case, seed) != ("full", 9403)]
    summary = study["aggregate"](attempts, ray_count=ray_count, seeds=seeds)
    effects = summary["effects"]
    assert summary["recorded_attempts"] == 14 and summary["failed_attempts"] == 1
    for name, missing, failed in (("full", [9403], []), ("prompt", [], [9402]), ("interaction", [9403], [9402])):
        effect = effects[name]
        assert effect["missing_seeds"] == missing and effect["failed_seeds"] == failed
        assert all(row["mean_difference_counts_per_s"] is None and row["standard_error_counts_per_s"] is None
                   for row in effect["channels"])
        assert [row["seed"] for row in effect["seed_differences"] if row["difference_counts_per_s"] is None] == sorted(
            missing + failed)
    assert effects["neutron"]["channels"][0]["mean_difference_counts_per_s"] == 2
    assert effects["photon"]["channels"][0]["mean_difference_counts_per_s"] == -4
    with pytest.raises(ValueError, match="duplicate attempt"):
        study["aggregate"](attempts + [attempts[0]], ray_count=ray_count, seeds=seeds)


def test_cli_default_schedule_and_outputs(study, master, tmp_path, monkeypatch):
    source = tmp_path / "p7.json"
    output = tmp_path / "output"
    source.write_text(json.dumps(master))

    def run_case(_, *, case, ray_count, seed):
        return mock_attempt(study, case=case, ray_count=ray_count, seed=seed,
                            converged=(case, seed) != ("full", 9402))

    monkeypatch.setitem(study["main"].__globals__, "run_case", run_case)
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), str(source), str(output)])
    study["main"]()
    attempts = [json.loads(line) for line in (output / "attempts.jsonl").read_text().splitlines()]
    assert [(a["case"], a["ray_count"], a["seed"]) for a in attempts] == [
        (case, 16384, seed) for case in study["CASES"] for seed in range(9401, 9409)]
    with (output / "rates.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 40*8
    failed = [row for row in rows if row["converged"] == "False"]
    assert len(failed) == 8 and all(row["total_counts_per_s"] == "" for row in failed)
    summary = json.loads((output / "summary.json").read_text())
    assert summary["master_sha256"] == hashlib.sha256(source.read_bytes()).hexdigest()
    assert summary["failed_attempts"] == 1
    assert summary["effects"]["full"]["failed_seeds"] == [9402]
    assert summary["effects"]["interaction"]["channels"][0]["mean_difference_counts_per_s"] is None


def test_native_prompt_anisotropy_changes_gamma_response(study, master):
    isotropic = study["run_case"](master, case="isotropic", ray_count=512, seed=9402)
    prompt = study["run_case"](master, case="prompt", ray_count=512, seed=9402)
    for attempt in (isotropic, prompt):
        assert attempt["converged"]
        assert attempt["iterations"] > 0 and attempt["residual"] <= 1e-13
        assert all(row["direct_counts_per_s"] == 0 for row in attempt["rates"])
        assert all(abs(error) < 1e-12 for error in attempt["broadband_minus_bands_counts_per_s"].values())
    prompt_rates = np.array([row["total_counts_per_s"] for row in prompt["rates"]])
    isotropic_rates = np.array([row["total_counts_per_s"] for row in isotropic["rates"]])
    assert np.max(np.abs(prompt_rates - isotropic_rates)) > 1e-8
