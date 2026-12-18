# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import csv
import math
import random
import runpy
import subprocess
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[3]
SCRIPT = ROOT / "tests/reference/compare_camera_spatial.py"
REGIONS = {"base": 75, "z2": 147, "x2z2": 291}
SEEDS = range(9401, 9409)
CHANNEL_FIELDS = ("view", "species", "low_mev", "high_mev")
RATE_FIELDS = ("level", "seed", "ray_count", "regions", "elapsed_seconds", "peak_rss_bytes",
               "iterations", "residual", *CHANNEL_FIELDS,
               "direct_per_s", "total_per_s", "scattered_per_s")
OUTPUT_FIELDS = ("level", *CHANNEL_FIELDS, "rr_per_s", "rr_se_per_s", "previous_level",
                 "shift_per_s", "shift_se_per_s", "mc_per_s", "mc_se_per_s", "z",
                 "repeat_per_s", "repeat_se_per_s", "repeat_z")
MC_PATH = ROOT / "plan/d041e"


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def write_rows(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def channel(row):
    return row["view"], row["species"], float(row["low_mev"]), float(row["high_mev"])


@pytest.fixture
def rates():
    rows = []
    for filename in ("neutron", "refine"):
        for ref in read_rows(ROOT / "plan/d039d" / filename / "rates.csv"):
            if ref["order"] != "9" or ref["ray_count"] != "32768":
                continue
            if filename == "refine" and (ref["photon_order"] != "4"
                                         or channel(ref)[2:] == (0.1, 20.0)):
                continue
            seed = int(ref["seed"])
            direct = float(ref["direct_counts_per_s"])
            total = float(ref["total_counts_per_s"])
            for level, regions in REGIONS.items():
                # Vary shifts by seed, with opposite signs in the two steps.
                delta = {"base": 0, "z2": 0.002, "x2z2": -0.003}[level] * (seed - 9400)
                rows.append(dict(
                    level=level, seed=seed, ray_count=32768, regions=regions,
                    elapsed_seconds=1.5, peak_rss_bytes=10_000_000, iterations=56, residual=9e-14,
                    **{field: ref[field] for field in CHANNEL_FIELDS}, direct_per_s=direct,
                    total_per_s=total + delta, scattered_per_s=total + delta - direct,
                ))
    assert len(rows) == 288
    random.Random(42).shuffle(rows)
    return rows


def axes_rates(rows):
    return [dict(row, level="x2", regions=147) if row["level"] == "x2z2" else row.copy()
            for row in rows]


def run_cli(tmp_path, rows, fields=RATE_FIELDS, *, axes_only=False):
    path = tmp_path / "rates.csv"
    write_rows(path, fields, rows)
    command = [sys.executable, "-B", "-S", str(SCRIPT), str(path)]
    if axes_only:
        command.append("--axes-only")
    return subprocess.run(command, cwd=tmp_path, capture_output=True, text=True)


def sample_stats(values):
    mean = sum(values) / 8
    se = math.sqrt(sum((value - mean)**2 for value in values) / (7 * 8))
    return mean, se


@pytest.mark.parametrize("axes_only", [False, True])
def test_comparison(tmp_path, rates, axes_only):
    if axes_only:
        rates = axes_rates(rates)
        previous_levels = {"base": "", "z2": "base", "x2": "base"}
    else:
        previous_levels = {"base": "", "z2": "base", "x2z2": "z2"}
    result = run_cli(tmp_path, rates, axes_only=axes_only)
    assert result.returncode == 0, result.stderr
    reader = csv.DictReader(result.stdout.splitlines())
    assert reader.fieldnames == list(OUTPUT_FIELDS)
    rows = list(reader)
    samples = {(row["level"], row["seed"], channel(row)): row for row in rates}
    mc, repeat = ({channel(row): row for row in read_rows(MC_PATH / filename)}
                  for filename in ("comparison.csv", "repeat_comparison.csv"))
    assert len(rows) == 36
    assert {(row["level"], channel(row)) for row in rows} == {
        (level, key) for level in previous_levels for key in mc
    }
    assert [row["level"] for row in rows[::12]] == list(previous_levels)

    for row in rows:
        level, key = row["level"], channel(row)
        field = "scattered_per_s" if key[1] == "neutron" else "total_per_s"
        current = [samples[level, seed, key][field] for seed in SEEDS]
        rr, rr_se = sample_stats(current)
        assert float(row["rr_per_s"]) == pytest.approx(rr)
        assert float(row["rr_se_per_s"]) == pytest.approx(rr_se)
        for source, rate_field, se_field, z_field in (
            (mc, "mc_per_s", "mc_se_per_s", "z"),
            (repeat, "repeat_per_s", "repeat_se_per_s", "repeat_z"),
        ):
            rate, se = (float(source[key][name]) for name in ("mc_per_s", "mc_se_per_s"))
            assert float(row[rate_field]) == rate
            assert float(row[se_field]) == se
            assert float(row[z_field]) == pytest.approx((rate - rr) / math.hypot(se, rr_se))

        previous_level = previous_levels[level]
        assert row["previous_level"] == previous_level
        if previous_level:
            previous = [samples[previous_level, seed, key][field] for seed in SEEDS]
            shift, shift_se = sample_stats([c - p for c, p in zip(current, previous)])
            assert float(row["shift_per_s"]) == pytest.approx(shift)
            assert float(row["shift_se_per_s"]) == pytest.approx(shift_se)
        else:
            assert row["shift_per_s"] == row["shift_se_per_s"] == ""


@pytest.mark.parametrize("axes_only", [False, True])
def test_schedule_requires_matching_mode(tmp_path, rates, axes_only):
    if not axes_only:
        rates = axes_rates(rates)
    result = run_cli(tmp_path, rates, axes_only=axes_only)
    assert result.returncode == 1
    assert "unexpected solve schedule" in result.stderr
    assert result.stdout == ""


@pytest.mark.parametrize(("updates", "message"), [
    (None, "missing rate"),
    ({"regions": 291}, "unexpected solve schedule"),
    ({"scattered_per_s": 0.0}, "rate closure failed"),
])
def test_invalid_axes_only_rates(tmp_path, rates, updates, message):
    rows = axes_rates(rates)
    row = next(row for row in rows if row["level"] == "x2")
    if updates is None:
        rows.remove(row)
    else:
        row.update(updates)
    result = run_cli(tmp_path, rows, axes_only=True)
    assert result.returncode == 1
    assert message in result.stderr
    assert result.stdout == ""


def test_blank_rss_and_additive_rate_tolerance(tmp_path, rates):
    for row in rates:
        row["peak_rss_bytes"] = None
    row = next(row for row in rates if row["level"] == "base" and row["direct_per_s"] == 0)
    delta = row["total_per_s"] * 1e-10 + 0.5e-12
    row["total_per_s"] += delta
    row["scattered_per_s"] += delta
    result = run_cli(tmp_path, rates)
    assert result.returncode == 0, result.stderr


def test_zero_mc_se(tmp_path, monkeypatch, capsys, rates):
    for filename in ("comparison.csv", "repeat_comparison.csv"):
        source = read_rows(MC_PATH / filename)
        source[0]["mc_se_per_s"] = "0"
        write_rows(tmp_path / filename, list(source[0]), source)
    path = tmp_path / "rates.csv"
    write_rows(path, RATE_FIELDS, rates)
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    monkeypatch.setattr(sys, "argv", [str(SCRIPT), str(path)])
    main = runpy.run_path(str(SCRIPT))["main"]
    monkeypatch.setitem(main.__globals__, "MC_REFERENCE", tmp_path)
    main()
    rows = list(csv.DictReader(capsys.readouterr().out.splitlines()))
    affected = [row for row in rows if channel(row) == channel(source[0])]
    assert len(affected) == 3
    for row in affected:
        assert float(row["rr_se_per_s"]) > 0
        assert float(row["mc_se_per_s"]) == float(row["repeat_se_per_s"]) == 0
        assert row["z"] == row["repeat_z"] == ""


@pytest.mark.parametrize(("updates", "message"), [
    (None, "missing rate"),
    ({}, "duplicate rate"),
    ({"level": "z4"}, "unexpected solve schedule"),
    ({"seed": 9409}, "unexpected solve schedule"),
    ({"ray_count": 16384}, "unexpected solve schedule"),
    ({"regions": 74}, "unexpected solve schedule"),
    ({"high_mev": 20}, "unexpected channel"),
    ({"peak_rss_bytes": 0}, "invalid solve diagnostics"),
    ({"peak_rss_bytes": -1}, "invalid solve diagnostics"),
    ({"elapsed_seconds": "nan"}, "invalid solve diagnostics"),
    ({"iterations": 0}, "invalid solve diagnostics"),
    ({"iterations": 1001}, "invalid solve diagnostics"),
    ({"iterations": 57}, "inconsistent solve diagnostics"),
    ({"residual": 2e-13}, "invalid solve diagnostics"),
    ({"direct_per_s": "inf"}, "invalid rate"),
    ({"scattered_per_s": -0.01}, "invalid rate"),
    ({"scattered_per_s": 1.0}, "rate closure failed"),
    ({"direct_per_s": 1.0}, "photon direct rate must be zero"),
])
def test_invalid_rates(tmp_path, rates, updates, message):
    row = next(row for row in rates if row["level"] == "base" and row["species"] == "photon"
               and float(row["low_mev"]) == 0.1)
    if updates is None:
        rates.remove(row)
    elif updates:
        row.update(updates)
    else:
        rates.append(row.copy())
    result = run_cli(tmp_path, rates)
    assert result.returncode == 1
    assert message in result.stderr
    assert result.stdout == ""


def test_invalid_header(tmp_path, rates):
    result = run_cli(tmp_path, rates, fields=(*RATE_FIELDS[1:], RATE_FIELDS[0]))
    assert result.returncode == 1
    assert "unexpected rates header" in result.stderr
    assert result.stdout == ""


def test_direct_rate_must_be_invariant(tmp_path, rates):
    row = next(row for row in rates if row["level"] == "z2" and row["direct_per_s"] > 0)
    row["direct_per_s"] += 0.05
    row["total_per_s"] += 0.05
    result = run_cli(tmp_path, rates)
    assert result.returncode == 1
    assert "direct rate changed" in result.stderr
    assert result.stdout == ""


@pytest.mark.parametrize("species", ["neutron", "photon"])
def test_base_is_checked_per_seed(tmp_path, rates, species):
    first, second = sorted(
        (row for row in rates if row["level"] == "base" and row["view"] == "upper"
         and row["species"] == species and float(row["low_mev"]) == 0.1),
        key=lambda row: row["seed"],
    )[:2]
    assert first["scattered_per_s"] != second["scattered_per_s"]
    first["seed"], second["seed"] = second["seed"], first["seed"]
    result = run_cli(tmp_path, rates)
    assert result.returncode == 1
    assert "rate differs from D039d for seed" in result.stderr
    assert result.stdout == ""
