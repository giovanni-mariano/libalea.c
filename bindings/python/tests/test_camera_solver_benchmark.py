# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import hashlib
import json
import runpy
from pathlib import Path

import numpy as np
import pytest


ROOT = Path(__file__).resolve().parents[3]
EXAMPLE = ROOT / "examples/python/camera_solver_benchmark.py"
INPUTS = tuple(ROOT / "plan/d039d" / name for name in ("p7.json", "neutron_p11.json", "photon_p11.json"))


@pytest.fixture(scope="module")
def benchmark():
    return runpy.run_path(str(EXAMPLE))


@pytest.mark.parametrize(("solver", "moments"), [("classic", 5400), ("compact", 3150)])
def test_forward_case_uses_physical_planes_and_reports_storage(benchmark, monkeypatch, solver, moments):
    master, neutron, _ = [json.loads(path.read_bytes()) for path in INPUTS]

    def detector_response(system, config):
        assert config["mode"] == "forward"
        assert config["angular_orders"] == {"neutron": 9, "photon": 4, "prompt": 0}
        assert config["options"]["solver"] == solver
        assert config["options"]["seed"] == 9402
        assert config["options"]["ray_count"] == 512
        assert config["options"]["tolerance"] == 1e-13
        assert config["options"]["max_iterations"] == 500
        assert len(config["detectors"]) == 8
        volumes = config["detectors"][0]["volumes"]
        assert config["source"].shape == (75, 54)
        assert (config["source"] * volumes[:, None]).sum() == pytest.approx(1e6)
        for i, material in enumerate(config["materials"]):
            p7 = master["materials"][i]
            assert material["neutron_transfer"] == p7["neutron_transfer"] + neutron["neutron_transfer"][i][:2]
            assert material["photon_transfer"] == p7["photon_transfer"][:5]
            assert material["prompt_transfer"] == p7["prompt_transfer"][:1]
        return dict(solver=solver, moments_per_region=moments, rates=np.arange(1., 9.),
                    reports=[dict(forward=dict(converged=True, iterations=10, residual=1e-14))])

    monkeypatch.setattr(benchmark["pyalea"], "detector_response", detector_response)
    attempt = benchmark["run_case"](INPUTS, solver=solver, ray_count=512, seed=9402)
    assert attempt["status"] == "ok", attempt.get("error")
    assert attempt["moments_per_region"] == moments
    assert attempt["theoretical_moment_field_bytes"] == 75 * moments * 8
    assert attempt["rates_counts_per_s"] == list(range(1, 9))
    assert attempt["elapsed_seconds"] >= 0
    assert attempt["peak_rss_bytes"] is None or attempt["peak_rss_bytes"] > 0


@pytest.mark.parametrize(("failure", "status", "message"), [
    ("solver", "invalid", "expected solver compact"),
    ("count", "invalid", "3150 moments per region"),
    ("rates", "invalid", "8 finite forward rates"),
    ("nonconvergence", "nonconverged", "did not converge"),
])
def test_forward_case_records_failures(benchmark, monkeypatch, failure, status, message):
    initial = dict(neutron_groups=24, photon_groups=30, source=np.empty((75, 54)))
    monkeypatch.setitem(benchmark["run_case"].__globals__, "camera_config", lambda *a, **k: (None, initial))

    def detector_response(system, config):
        if failure == "nonconvergence":
            raise RuntimeError("detector_response forward solve did not converge after 500 iterations")
        return dict(solver="classic" if failure == "solver" else "compact",
                    moments_per_region=5400 if failure == "count" else 3150,
                    rates=np.full(8, np.nan if failure == "rates" else 1.),
                    reports=[dict(forward=dict(converged=True, iterations=17, residual=1e-14))])

    monkeypatch.setattr(benchmark["pyalea"], "detector_response", detector_response)
    attempt = benchmark["run_case"](INPUTS, solver="compact", ray_count=512, seed=9402)
    assert attempt["status"] == status
    assert message in attempt["error"]
    if failure == "nonconvergence":
        assert attempt["iterations"] == 500
    assert "rates_counts_per_s" not in attempt


def test_paired_rate_tolerance_and_metrics(benchmark):
    classic = dict(seed=9401, status="ok", rates_counts_per_s=[0., 1.] * 4,
                   elapsed_seconds=3., peak_rss_bytes=3000, iterations=17)
    compact = dict(classic, elapsed_seconds=2., peak_rss_bytes=2000, iterations=23,
                   rates_counts_per_s=[9e-13, 1. + 9e-11] * 4)
    compare = benchmark["compare_pair"]
    pair = compare(classic, compact)
    assert pair["passed"] and pair["classic_over_compact_time"] == 1.5
    assert pair["compact_minus_classic_seconds"] == -1.
    assert pair["compact_minus_classic_peak_rss_bytes"] == -1000
    compact["rates_counts_per_s"][0] = 2e-12
    compact["peak_rss_bytes"] = None
    pair = compare(classic, compact)
    assert not pair["passed"] and pair["mismatched_channel_indices"] == [0]
    assert pair["compact_minus_classic_peak_rss_bytes"] is None


def test_fresh_worker_returns_invalid_input_error(benchmark, tmp_path):
    invalid = (*INPUTS[:2], INPUTS[0])
    attempt = benchmark["run_worker"](invalid, tmp_path, solver="compact", ray_count=32, seed=7)
    assert attempt["status"] == "invalid"
    assert attempt["seed"] == 7 and attempt["ray_count"] == 32
    assert "photon extension must contain" in attempt["error"]


@pytest.mark.parametrize("fail", [False, True])
def test_cli_alternates_and_keeps_failed_pairs(benchmark, monkeypatch, tmp_path, fail):
    calls = []

    def run_worker(inputs, directory, *, solver, ray_count, seed):
        assert tuple(inputs) == INPUTS and directory == tmp_path
        assert ray_count == 16384
        calls.append((seed, solver))
        bad = fail and seed == 9402 and solver == "compact"
        return dict(requested_solver=solver, seed=seed, status="nonconverged" if bad else "ok",
                    rates_counts_per_s=[1.] * 8, elapsed_seconds=1., peak_rss_bytes=None)

    monkeypatch.setitem(benchmark["main"].__globals__, "run_worker", run_worker)
    status = benchmark["main"]([*map(str, INPUTS), str(tmp_path)])
    assert calls == [(9401, "classic"), (9401, "compact"), (9402, "compact"), (9402, "classic"),
                     (9403, "classic"), (9403, "compact")]
    assert status == int(fail)
    summary = json.loads((tmp_path / "summary.json").read_text())
    assert summary["inputs"]["master"]["sha256"] == hashlib.sha256(INPUTS[0].read_bytes()).hexdigest()
    assert len(summary["attempts"]) == 6 and len(summary["channels"]) == 8
    assert summary["passed"] is not fail
    assert [pair["passed"] for pair in summary["pairs"]] == [True, not fail, True]
    assert summary["median_classic_over_compact_time"] == (None if fail else 1.)
