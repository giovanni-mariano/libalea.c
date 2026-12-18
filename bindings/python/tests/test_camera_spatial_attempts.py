# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import csv
import json
import random
import subprocess
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[3]
SCRIPT = ROOT / "tests/reference/camera_spatial_attempts.py"
REGIONS = {"base": 75, "z2": 147, "x2": 147, "x2z2": 291}
SEEDS = range(9401, 9409)
OUTPUT_FIELDS = ("level", "seed", "ray_count", "status", "iterations", "elapsed_seconds",
                 "peak_rss_bytes", "view", "species", "low_mev", "high_mev", "rr_per_s",
                 "shift_from_base_per_s", "mc_per_s", "mc_se_per_s", "mc_minus_rr_per_s",
                 "repeat_per_s", "repeat_se_per_s", "repeat_minus_rr_per_s")


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def channel(row):
    return row["view"], row["species"], float(row["low_mev"]), float(row["high_mev"])


@pytest.fixture
def attempts():
    mc = read_csv(ROOT / "plan/d041e/comparison.csv")
    keys = [channel(row) for row in mc]
    reference = {}
    for subdir in ("neutron", "refine"):
        for row in read_csv(ROOT / "plan/d039d" / subdir / "rates.csv"):
            key = channel(row)
            if row["ray_count"] == "32768" and row["order"] == "9" and key in keys:
                if subdir == "neutron" or row["photon_order"] == "4":
                    reference[int(row["seed"]), key] = row
    result = []
    for index, (level, regions) in enumerate(REGIONS.items()):
        for seed in SEEDS:
            scores = []
            for key in keys:
                ref = reference[seed, key]
                direct = float(ref["direct_counts_per_s"])
                total = float(ref["total_counts_per_s"]) + index * (seed - 9400) / 1000
                view, species, low, high = key
                scores.append(dict(view=view, species=species, low_mev=low, high_mev=high,
                                   direct_per_s=direct, total_per_s=total, scattered_per_s=total - direct))
            result.append(dict(status="ok", level=level, seed=seed, ray_count=32768, regions=regions,
                               iterations=80 + index, elapsed_seconds=15.5 + index, peak_rss_bytes=None,
                               direct_per_s=[score["direct_per_s"] for score in scores],
                               rates=list(reversed(scores)), residual=8e-14))
    random.Random(42).shuffle(result)
    return result


def run_cli(tmp_path, attempts, *, double=False):
    path = tmp_path / "attempts.jsonl"
    path.write_text("".join(json.dumps(attempt) + "\n" for attempt in attempts), encoding="utf-8")
    command = [sys.executable, "-B", "-S", str(SCRIPT), str(path)]
    if double:
        command.append("--double")
    return subprocess.run(command, cwd=tmp_path, capture_output=True, text=True)


@pytest.mark.parametrize("double", [False, True])
def test_comparison(tmp_path, attempts, double):
    seeds = (9408,) if double else SEEDS
    if double:
        attempts = [attempt for attempt in attempts if attempt["seed"] in seeds]
        for attempt in attempts:
            attempt["ray_count"] = 65536
            for score in attempt["rates"]:
                # The doubled base uses a different chord set from D039d.
                score["total_per_s"] += 0.125
                score["scattered_per_s"] += 0.125
    lookup = {(attempt["level"], attempt["seed"]): attempt for attempt in attempts}
    failed = lookup["z2", 9408]
    failed.update(status="nonconverged", iterations=500, error="forward solve did not converge")
    del failed["rates"], failed["residual"]
    result = run_cli(tmp_path, attempts, double=double)
    assert result.returncode == 0, result.stderr
    reader = csv.DictReader(result.stdout.splitlines())
    assert reader.fieldnames == list(OUTPUT_FIELDS)
    rows = list(reader)
    mc, repeat = ({channel(row): row for row in read_csv(ROOT / "plan/d041e" / path)}
                  for path in ("comparison.csv", "repeat_comparison.csv"))
    assert len(rows) == len(REGIONS) * len(seeds) * len(mc)
    assert {(row["level"], int(row["seed"]), channel(row)) for row in rows} == {
        (level, seed, key) for level in REGIONS for seed in seeds for key in mc
    }

    for row in rows:
        key = channel(row)
        level, seed = row["level"], int(row["seed"])
        attempt = lookup[level, seed]
        assert row["status"] == attempt["status"]
        assert int(row["ray_count"]) == attempt["ray_count"]
        assert int(row["iterations"]) == attempt["iterations"]
        assert float(row["elapsed_seconds"]) == attempt["elapsed_seconds"]
        assert row["peak_rss_bytes"] == ""
        mc_rate, mc_se = (mc[key][field] for field in ("mc_per_s", "mc_se_per_s"))
        repeat_rate, repeat_se = (repeat[key][field] for field in ("mc_per_s", "mc_se_per_s"))
        assert (row["mc_per_s"], row["mc_se_per_s"]) == (mc_rate, mc_se)
        assert (row["repeat_per_s"], row["repeat_se_per_s"]) == (repeat_rate, repeat_se)
        if attempt is failed:
            for field in ("rr_per_s", "shift_from_base_per_s", "mc_minus_rr_per_s",
                          "repeat_minus_rr_per_s"):
                assert row[field] == ""
            continue
        rate_field = "scattered_per_s" if key[1] == "neutron" else "total_per_s"
        rr = next(score[rate_field] for score in attempt["rates"] if channel(score) == key)
        assert float(row["rr_per_s"]) == rr
        assert float(row["mc_minus_rr_per_s"]) == pytest.approx(float(mc_rate) - rr)
        assert float(row["repeat_minus_rr_per_s"]) == pytest.approx(float(repeat_rate) - rr)
        if level == "base":
            assert row["shift_from_base_per_s"] == ""
        else:
            base = next(score[rate_field] for score in lookup["base", seed]["rates"]
                        if channel(score) == key)
            assert float(row["shift_from_base_per_s"]) == pytest.approx(rr - base)


def test_failed_base_without_metrics(tmp_path, attempts):
    failed = next(attempt for attempt in attempts if (attempt["level"], attempt["seed"]) == ("base", 9403))
    failed.clear()
    failed.update(level="base", seed=9403, ray_count=32768, status="invalid", error="could not start worker")
    result = run_cli(tmp_path, attempts)
    assert result.returncode == 0, result.stderr
    rows = [row for row in csv.DictReader(result.stdout.splitlines()) if row["seed"] == "9403"]
    assert len(rows) == 48
    for row in rows:
        assert row["shift_from_base_per_s"] == ""
        assert row["mc_per_s"] and row["repeat_per_s"]
        if row["level"] == "base":
            assert row["status"] == "invalid"
            for field in ("iterations", "elapsed_seconds", "peak_rss_bytes", "rr_per_s",
                          "mc_minus_rr_per_s", "repeat_minus_rr_per_s"):
                assert row[field] == ""
        else:
            assert row["rr_per_s"] and row["mc_minus_rr_per_s"] and row["repeat_minus_rr_per_s"]


@pytest.mark.parametrize(("updates", "message"), [
    (None, "missing solve"),
    ({}, "duplicate solve"),
    ({"ray_count": 65536}, "unexpected solve schedule"),
    ({"seed": 9409}, "unexpected solve schedule"),
    ({"level": "z4"}, "unexpected solve schedule"),
    ({"regions": 291}, "unexpected region count"),
    ({"status": "missing"}, "unexpected solve status"),
    ({"status": "nonconverged"}, "missing an error"),
    ({"residual": 2e-13}, "invalid solve residual"),
    ({"iterations": True}, "invalid iterations"),
    ({"peak_rss_bytes": -1}, "invalid peak_rss_bytes"),
    ({"elapsed_seconds": "15.5"}, "invalid elapsed_seconds"),
    ({"direct_per_s": [0.0] * 12}, "direct rate changed"),
])
def test_invalid_attempts(tmp_path, attempts, updates, message):
    index = next(i for i, record in enumerate(attempts) if i > 0 and record["level"] == "x2")
    if updates is None:
        attempts.pop(index)
    elif updates:
        attempts[index].update(updates)
    else:
        attempts.append(attempts[index])
    assert_rejected(run_cli(tmp_path, attempts), message)


@pytest.mark.parametrize(("updates", "message"), [
    (None, "missing channel"),
    ({}, "duplicate channel"),
    ({"high_mev": 21}, "unexpected or duplicate channel"),
    ({"scattered_per_s": -1}, "invalid rate"),
    ({"scattered_per_s": 0.0}, "rate closure failed"),
    ({"direct_per_s": 0.01}, "photon direct rate must be zero"),
])
def test_invalid_channels(tmp_path, attempts, updates, message):
    scores = next(record["rates"] for record in attempts if record["level"] == "x2")
    index = next(i for i, score in enumerate(scores) if score["species"] == "photon")
    if updates is None:
        scores.pop(index)
    elif updates:
        scores[index].update(updates)
    else:
        scores.append(scores[index])
    assert_rejected(run_cli(tmp_path, attempts), message)


def test_production_base_must_match_d039d(tmp_path, attempts):
    base = next(record for record in attempts if (record["level"], record["seed"]) == ("base", 9408))
    base["rates"][0]["total_per_s"] += 0.125
    base["rates"][0]["scattered_per_s"] += 0.125
    assert_rejected(run_cli(tmp_path, attempts), "base total rate differs from D039d for seed 9408")


def test_double_requires_seed_9408_and_all_levels(tmp_path, attempts):
    rows = [dict(record, ray_count=65536) for record in attempts if record["seed"] == 9408]
    assert_rejected(run_cli(tmp_path, rows), "unexpected solve schedule")
    assert_rejected(run_cli(tmp_path, rows[:-1], double=True), "missing solve")
    rows[-1]["seed"] = 9407
    assert_rejected(run_cli(tmp_path, rows, double=True), "unexpected solve schedule")


def assert_rejected(result, message):
    assert result.returncode == 1
    assert message in result.stderr
    assert result.stdout == ""
