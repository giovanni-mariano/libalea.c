# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import csv
import json
import runpy
import sys
from pathlib import Path

import numpy as np
import pytest

import pyalea


EXAMPLE = Path(__file__).resolve().parents[3] / "examples/python/camera_stability.py"


@pytest.fixture(scope="module")
def study():
    return runpy.run_path(str(EXAMPLE))


@pytest.fixture
def master(study):
    angular = study["ANGULAR"]
    n, p = 24, 30

    def material(scale):
        weights = np.array([1., .07, -.03, .02, -.01, .008, -.005, .004])[:, None, None]
        neutron = .08*np.eye(n) + .03*np.eye(n, k=1) + .02*np.eye(n, k=6)
        photon = .04*np.eye(p) + .03*np.eye(p, k=1)
        prompt = np.full((n, p), .001)
        return dict(
            neutron_total=[.65*scale]*n, neutron_excess=[.01*scale]*n,
            photon_total=[.5*scale]*p, photon_excess=[.02*scale]*p,
            prompt_production=[.06*scale]*n,
            neutron_transfer=(scale * weights * neutron).tolist(),
            photon_transfer=(scale * weights * photon).tolist(),
            prompt_transfer=(scale * weights * prompt).tolist(),
        )

    return dict(order=7, neutron_edges_mev=list(angular["NEUTRON_EDGES"]),
                photon_edges_mev=list(angular["PHOTON_EDGES"]),
                materials=[material(1), material(1.25)],
                metadata=dict(spectra=dict(neutron="flat in energy", photon="flat in energy")))


def direct_green(_, config):
    green = np.zeros((8, *config["source"].shape))
    green[:, 0, 3] = 2/5e5
    green[:, 1, 3] = 3/5e5
    green[:, 2, 3] = 1  # Passive region.
    green[:, 0, 0] = 1  # Source-free group.
    return green


def test_run_case_uses_forward_and_folds_direct(study, master, monkeypatch):
    def response(_, config):
        assert config["mode"] == "forward" and config["order"] == 5
        assert config["neutron_groups"] == 24 and config["photon_groups"] == 30
        assert config["options"]["ray_count"] == 16384
        assert config["options"]["seed"] == 9413
        assert config["options"]["max_iterations"] == 500
        assert config["options"]["tolerance"] == 1e-13
        assert len(config["detectors"]) == 8
        for detector in config["detectors"]:
            assert (detector["cosine_bins"], detector["direction_azimuths"]) == (16, 32)
        assert len(config["materials"][0]["prompt_transfer"]) == 6
        assert np.flatnonzero(config["source"][0]).tolist() == [3]
        report = dict(converged=True, iterations=132, residual=9e-14)
        return dict(rates=np.arange(1., 9.), reports=[dict(forward=report, adjoint=None)]*8)

    monkeypatch.setattr(pyalea, "direct_green", direct_green)
    monkeypatch.setattr(pyalea, "detector_response", response)
    attempt = study["run_case"](master, order=5, ray_count=16384, seed=9413)
    assert attempt["converged"] and attempt["error"] is None
    assert attempt["iterations"] == 132 and attempt["residual"] == 9e-14
    assert len(master["materials"][0]["prompt_transfer"]) == 8
    assert attempt["elapsed_seconds"] > 0
    for i, row in enumerate(attempt["rates"], start=1):
        assert row["direct_counts_per_s"] == pytest.approx(5)
        assert row["total_counts_per_s"] == i
        assert row["scattered_counts_per_s"] == pytest.approx(i - 5)
    json.dumps(attempt, allow_nan=False)


@pytest.mark.parametrize("as_exception", [True, False])
def test_run_case_records_explicit_nonconvergence(study, master, monkeypatch, as_exception):
    def response(_, config):
        if as_exception:
            raise RuntimeError("detector_response forward solve did not converge after 631 iterations")
        report = dict(converged=False, iterations=631, residual=.043)
        return dict(reports=[dict(forward=report, adjoint=None)]*8)

    monkeypatch.setattr(pyalea, "direct_green", direct_green)
    monkeypatch.setattr(pyalea, "detector_response", response)
    attempt = study["run_case"](master, order=7, ray_count=8192, seed=9401)
    assert not attempt["converged"]
    assert attempt["iterations"] == 631
    assert attempt["residual"] == (None if as_exception else .043)
    assert "did not converge" in attempt["error"]
    assert len(attempt["rates"]) == 8
    for row in attempt["rates"]:
        assert row["direct_counts_per_s"] == pytest.approx(5)
        assert row["total_counts_per_s"] is None
        assert row["scattered_counts_per_s"] is None
    json.dumps(attempt, allow_nan=False)


@pytest.mark.parametrize("failure", [
    RuntimeError("detector_response failed"),
    RuntimeError("unrelated failure: detector_response forward solve did not converge after 5 iterations"),
    ValueError("invalid transport inputs"),
])
def test_run_case_propagates_unrelated_errors(study, master, monkeypatch, failure):
    def response(_, config):
        raise failure

    monkeypatch.setattr(pyalea, "direct_green", direct_green)
    monkeypatch.setattr(pyalea, "detector_response", response)
    with pytest.raises(type(failure)) as caught:
        study["run_case"](master, order=7, ray_count=8192, seed=9401)
    assert caught.value is failure


def mock_attempt(study, *, order, ray_count, seed, converged=True):
    i = seed - 9400
    rates = []
    for channel, (view, species, low, high) in enumerate(study["CHANNELS"]):
        value = 100*i + channel
        if order == 5:
            value += 2*i
        if ray_count == 8192:
            value -= 3*i
        rates.append(dict(view=view, species=species, low_mev=low, high_mev=high, direct_counts_per_s=2.,
                          scattered_counts_per_s=float(value) if converged else None,
                          total_counts_per_s=float(value + 2) if converged else None))
    return dict(order=order, ray_count=ray_count, seed=seed, rates=rates, converged=converged,
                iterations=90 if converged else 640, residual=8e-14 if converged else None,
                error=None if converged else "detector_response forward solve did not converge after 640 iterations",
                elapsed_seconds=1.)


def test_aggregate_pairs_order_and_density_by_seed(study):
    seeds = (9401, 9402, 9403)
    rays = (16384, 8192)  # Reference by largest count, independent of input order.
    attempts = [mock_attempt(study, order=order, ray_count=count, seed=seed)
                for order in (5, 7) for count in rays for seed in seeds]
    summary = study["aggregate"](reversed(attempts), ray_counts=rays, seeds=seeds)
    assert summary["recorded_attempts"] == summary["expected_attempts"] == 12
    assert summary["failed_attempts"] == 0
    for row in summary["paired_orders"]:
        assert row["order"] == 5 and row["reference_order"] == 7
        assert row["successful_pairs"] == row["expected_pairs"] == 3
        for channel in row["channels"]:
            assert channel["mean_difference_counts_per_s"] == 4
            assert channel["standard_error_counts_per_s"] == pytest.approx(2/np.sqrt(3))
    for row in summary["paired_ray_counts"]:
        assert row["ray_count"] == 8192 and row["reference_ray_count"] == 16384
        assert row["order"] == row["reference_order"]
        for channel in row["channels"]:
            assert channel["mean_difference_counts_per_s"] == -6
            assert channel["standard_error_counts_per_s"] == pytest.approx(3/np.sqrt(3))


def test_aggregate_nulls_only_affected_comparisons(study):
    seeds = (9401, 9402, 9403)
    rays = (8192, 16384)
    attempts = [
        mock_attempt(study, order=order, ray_count=count, seed=seed,
                     converged=(order, count, seed) != (7, 8192, 9402))
        for order in (5, 7) for count in rays for seed in seeds
        if (order, count, seed) != (7, 8192, 9403)
    ]
    summary = study["aggregate"](attempts, ray_counts=rays, seeds=seeds)
    assert summary["recorded_attempts"] == 11 and summary["failed_attempts"] == 1
    for row in (summary["paired_orders"][0], summary["paired_ray_counts"][1]):
        assert row["failed_seeds"] == [9402] and row["missing_seeds"] == [9403]
        assert row["successful_pairs"] == 1 and row["expected_pairs"] == 3
        assert all(channel["mean_difference_counts_per_s"] is None
                   and channel["standard_error_counts_per_s"] is None for channel in row["channels"])
    assert summary["paired_orders"][1]["channels"][0]["mean_difference_counts_per_s"] == 4
    assert summary["paired_ray_counts"][0]["channels"][0]["mean_difference_counts_per_s"] == -6
    with pytest.raises(ValueError, match="duplicate attempt"):
        study["aggregate"](attempts + [attempts[0]], ray_counts=rays, seeds=seeds)


def test_cli_default_schedule_and_attempt_logs(study, master, tmp_path, monkeypatch):
    source = tmp_path / "master.json"
    source.write_text(json.dumps(master))
    output = tmp_path / "stability"

    def run_case(_, *, order, ray_count, seed):
        return mock_attempt(study, order=order, ray_count=ray_count, seed=seed,
                            converged=(order, ray_count, seed) != (7, 8192, 9402))

    monkeypatch.setitem(study["main"].__globals__, "run_case", run_case)
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), str(source), str(output)])
    study["main"]()
    attempts = [json.loads(line) for line in (output / "attempts.jsonl").read_text().splitlines()]
    assert [(a["order"], a["ray_count"], a["seed"]) for a in attempts] == [
        (order, ray_count, seed) for ray_count in (8192, 16384)
        for order in (5, 7) for seed in range(9401, 9409)]
    with (output / "rates.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 32*8
    failed = [row for row in rows if row["converged"] == "False"]
    assert len(failed) == 8
    assert all(row["iterations"] == "640" and row["residual"] == ""
               and row["total_counts_per_s"] == "" and row["direct_counts_per_s"] == "2.0" for row in failed)
    summary = json.loads((output / "summary.json").read_text())
    assert summary["paired_orders"][0]["failed_seeds"] == [9402]
    assert summary["paired_orders"][0]["channels"][0]["mean_difference_counts_per_s"] is None
    assert summary["paired_orders"][1]["channels"][0]["mean_difference_counts_per_s"] == 9


def test_native_forward_and_direct_replay(study, master):
    attempt = study["run_case"](master, order=5, ray_count=512, seed=9402)
    assert attempt["converged"]
    assert attempt["iterations"] > 0 and attempt["residual"] <= 1e-13
    assert [i for i, row in enumerate(attempt["rates"]) if row["direct_counts_per_s"] > 0] == [0, 4]
    for i in (3, 7):
        assert attempt["rates"][i]["scattered_counts_per_s"] > 0
    assert all(row["direct_counts_per_s"] + row["scattered_counts_per_s"]
               == pytest.approx(row["total_counts_per_s"], rel=1e-12, abs=1e-12) for row in attempt["rates"])
