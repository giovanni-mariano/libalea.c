# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import csv
import json
import runpy
from pathlib import Path

import numpy as np
import pytest


ROOT = Path(__file__).resolve().parents[3]
EXAMPLE = ROOT / "examples/python/camera_spatial.py"
LEVELS = {"base": 75, "z2": 147, "x2z2": 291}
AXES_LEVELS = {"base": 75, "z2": 147, "x2": 147}
BANDS = (("neutron", 0.1, 10), ("neutron", 10, 14), ("neutron", 14, 14.2),
         ("photon", 0.1, 0.5), ("photon", 0.5, 2), ("photon", 2, 20))
CHANNELS = tuple((view, *band) for view in ("upper", "lower") for band in BANDS)


@pytest.fixture(scope="module")
def spatial():
    return runpy.run_path(str(EXAMPLE))["main"].__globals__


@pytest.fixture(scope="module")
def packages(spatial):
    raw, neutron, photon = (path.read_bytes() for path in spatial["INPUTS"])
    return raw, json.loads(neutron), json.loads(photon)


@pytest.mark.parametrize("level", LEVELS | AXES_LEVELS)
def test_camera_config_refines_only_metal(spatial, packages, level):
    seed, ray_count = 9401, 32
    _, base = spatial["D040"]["camera_config"](*packages, solver="compact", seed=seed, ray_count=ray_count)
    _, config = spatial["camera_config"](*packages, level=level, seed=seed, ray_count=ray_count)
    assert list(spatial["REGIONS"].items()) == list(LEVELS.items())
    regions = (LEVELS | AXES_LEVELS)[level]
    assert spatial["CHANNELS"] == CHANNELS
    assert {k: v for k, v in config.items() if k not in ("meshes", "source", "detectors")} == {
        k: v for k, v in base.items() if k not in ("meshes", "source", "detectors")
    }
    assert config["meshes"][:2] == base["meshes"][:2]
    assert config["source"].shape == (regions, 54)
    np.testing.assert_array_equal(config["source"][:75], base["source"])
    assert not config["source"][75:].any()
    n = config["neutron_groups"]
    for (view, species, low, high), detector in zip(CHANNELS, config["detectors"], strict=True):
        baseline = base["detectors"][0 if view == "upper" else 4]
        assert {k: v for k, v in detector.items() if k not in ("response", "volumes")} == {
            k: v for k, v in baseline.items() if k not in ("response", "volumes")
        }
        volumes = detector["volumes"]
        assert volumes.shape == (regions,)
        np.testing.assert_array_equal(volumes[:75], baseline["volumes"])
        assert not volumes[75:].any()
        assert (config["source"] * volumes[:, None]).sum() == pytest.approx(1e6)
        edges = np.asarray(spatial["ANGULAR"][f"{species.upper()}_EDGES"])
        midpoints = (edges[:-1] + edges[1:]) / 2
        response = np.asarray(detector["response"])
        selected, other = (response[:n], response[n:]) if species == "neutron" else (response[n:], response[:n])
        assert not other.any() and selected.any()
        np.testing.assert_array_equal(selected, (low <= midpoints) & (midpoints < high))

    if level == "base":
        assert config["meshes"] == base["meshes"]
        return
    assert len(config["meshes"]) == 14
    x_edges = (4.5, 4.75, 5, 5.375, 5.75, 6.125, 6.5)
    original_z = (-.85, -.45, 0, .45, .85)
    refined_z = (-1.175, -.85, -.65, -.45, -.225, 0, .225, .45, .65, .85, 1.175)
    for i, mesh in enumerate(config["meshes"][2:]):
        lo, hi = x_edges[i // 2:i // 2 + 2]
        y = 0.42 if i % 2 == 0 else 1.2
        assert mesh["kind"] == "box" and mesh["remainder"] is False
        assert mesh["lo"] == [lo, -y, -1.5]
        assert mesh["hi"] == [hi, y, 1.5]
        x_cuts, y_cuts, z_cuts = mesh["cuts"]
        assert x_cuts == ([(lo + hi) / 2] if level in ("x2", "x2z2") else [])
        assert y_cuts == []
        assert z_cuts == pytest.approx(original_z if level == "x2" else refined_z)


@pytest.mark.parametrize(("level", "failure", "status", "error"), [
    ("x2z2", None, "ok", None),
    ("x2", None, "ok", None),
    ("x2z2", "exception", "nonconverged", "did not converge"),
    ("x2z2", "report", "nonconverged", "did not converge"),
    ("x2z2", "residual", "invalid", "invalid forward residual"),
    ("x2z2", "rates", "invalid", "12 finite forward rates"),
    ("x2z2", "negative total", "invalid", "total=-1.25, scattered=-1.25"),
    ("x2z2", "negative scattered", "invalid", "total=30.5, scattered=-0.5"),
    ("x2z2", "direct", "invalid", "expected zero direct rate"),
    ("x2z2", "solver", "invalid", "expected Compact"),
])
def test_run_case_checks_results_and_preserves_diagnostics(spatial, monkeypatch, level, failure, status, error):
    def direct_green(system, config):
        source = config["source"]
        matrix = np.zeros((12, *source.shape))
        matrix[[2, 8]] = (source > 0) * 31e-6
        if failure == "direct":
            matrix[3] = matrix[2]
        return matrix

    def detector_response(system, config):
        if failure == "exception":
            raise RuntimeError("detector_response forward solve did not converge after 500 iterations")
        rates = np.ones(12)
        rates[[2, 8]] = 31.5
        if failure == "rates":
            rates[0] = np.nan
        if failure == "negative total":
            rates[0] = -1.25
        if failure == "negative scattered":
            rates[2] = 30.5
        return dict(solver="classic" if failure == "solver" else "compact", moments_per_region=3150,
                    rates=rates, reports=[dict(forward=dict(converged=failure != "report", iterations=12,
                                                            residual=1e-12 if failure == "residual" else 1e-13))])

    times = iter((1., 3.))
    monkeypatch.setitem(spatial, "perf_counter", lambda: next(times))
    monkeypatch.setattr(spatial["pyalea"], "direct_green", direct_green)
    monkeypatch.setattr(spatial["pyalea"], "detector_response", detector_response)
    attempt = spatial["run_case"](level=level, ray_count=32, seed=9401)
    assert attempt["status"] == status, attempt
    assert attempt["regions"] == (LEVELS | AXES_LEVELS)[level]
    assert attempt["peak_rss_bytes"] is None or attempt["peak_rss_bytes"] > 0
    if failure != "direct":
        assert attempt["elapsed_seconds"] == 2.
    if failure == "exception":
        assert attempt["iterations"] == 500
    if failure == "residual":
        assert attempt["residual"] == 1e-12
    if error is not None:
        assert error in attempt["error"] and "rates" not in attempt
        return
    assert len(attempt["rates"]) == 12
    for i, row in enumerate(attempt["rates"]):
        assert tuple(row[key] for key in ("view", "species", "low_mev", "high_mev")) == CHANNELS[i]
        assert row["direct_per_s"] == pytest.approx(31. if i in (2, 8) else 0.)
        assert row["scattered_per_s"] == pytest.approx(.5 if i in (2, 8) else 1.)


@pytest.mark.parametrize("level", ("base", "x2"))
def test_fresh_worker_keeps_input_error(spatial, tmp_path, level):
    attempt = spatial["run_worker"](tmp_path, tmp_path, level=level, ray_count=32, seed=9401)
    assert attempt["status"] == "invalid"
    assert attempt["seed"] == 9401 and attempt["ray_count"] == 32
    assert "p7.json" in attempt["error"]


@pytest.mark.parametrize(("sets", "schedule", "failure"), [
    (1, None, None), (8, None, None), (1, None, "nonconverged"), (1, None, "direct mismatch"),
    (1, "--axes-only", None), (2, "--axes-only", "seed drift"), (2, "--axes-only", "failed base"),
    (1, "--all-levels", "nonconverged"),
])
def test_batch_only_publishes_complete_rates(spatial, monkeypatch, tmp_path, sets, schedule, failure):
    levels = {None: LEVELS, "--axes-only": AXES_LEVELS, "--all-levels": LEVELS | AXES_LEVELS}[schedule]

    def run_worker(directory, input_dir, *, level, ray_count, seed):
        assert directory == tmp_path and input_dir == ROOT / "plan/d039d"
        assert ray_count == 32768
        attempt = dict(level=level, seed=seed, ray_count=ray_count, regions=levels[level],
                       elapsed_seconds=2., peak_rss_bytes=3000, iterations=10, residual=1e-14)
        if level == "z2" and failure == "nonconverged":
            return dict(attempt, status="nonconverged", error="failed solve")
        if (seed, level, failure) == (9402, "base", "failed base"):
            return dict(attempt, status="nonconverged", error="failed solve")
        direct = [0., 0., 31., 0., 0., 0.] * 2
        if level == "z2" and failure == "direct mismatch":
            direct[2] += 1e-7
        if schedule == "--axes-only":
            # Both shifts are within tolerance relative to base, but not each other.
            direct[2] += {"base": 0., "z2": 2.5e-9, "x2": -2.5e-9}[level]
        if seed == 9402 and failure == "seed drift":
            direct[2] -= 1e-7
        rates = [
            dict(view=view, species=species, low_mev=low, high_mev=high,
                 direct_per_s=rate, total_per_s=rate + 1, scattered_per_s=1.)
            for (view, species, low, high), rate in zip(CHANNELS, direct)
        ]
        return dict(attempt, status="ok", rates=rates, direct_per_s=direct)

    monkeypatch.setitem(spatial, "run_worker", run_worker)
    args = [str(tmp_path), "--jobs", "2"] + ([] if sets == 8 else ["--sets", str(sets)])
    if schedule:
        args.append(schedule)
    assert spatial["main"](args) == int(failure is not None)
    diagnostics = tmp_path / "attempts.jsonl"
    attempts = [json.loads(line) for line in diagnostics.read_text().splitlines()]
    cases = [(level, seed) for seed in range(9401, 9401 + sets) for level in levels]
    assert [(a["level"], a["seed"]) for a in attempts] == cases
    output = tmp_path / "rates.csv"
    if failure:
        assert not output.exists()
        if failure == "seed drift":
            assert all(a["status"] == "ok" for a in attempts[:3])
            assert all(a["error"] == "direct rates differ from base seed 9401" for a in attempts[3:])
        elif failure == "failed base":
            assert attempts[-3]["error"] == "failed solve"
            assert all(a["status"] == "ok" for a in attempts[-2:])
        else:
            assert "failed solve" in attempts[1]["error"] or "direct rates differ" in attempts[1]["error"]
        return
    with output.open(newline="") as handle:
        reader = csv.DictReader(handle)
        assert reader.fieldnames == (
            "level seed ray_count regions elapsed_seconds peak_rss_bytes iterations residual "
            "view species low_mev high_mev direct_per_s total_per_s scattered_per_s"
        ).split()
        rows = list(reader)
    assert len(rows) == sets * 3 * 12
    assert [(row["level"], int(row["seed"])) for row in rows] == [case for case in cases for _ in CHANNELS]
    assert {(row["view"], row["species"], float(row["low_mev"]), float(row["high_mev"]))
            for row in rows} == set(CHANNELS)
