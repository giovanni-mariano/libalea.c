# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import csv
import math
import runpy
import subprocess
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[3]
SCRIPT = ROOT / "tests/reference/compare_camera_spectrum.py"
NEUTRON = ROOT / "plan/d039d/neutron/rates.csv"
PHOTON = ROOT / "plan/d039d/refine/rates.csv"
HEADER = ("view", "species", "history", "estimator", "energy_min_mev", "energy_max_mev",
          "sum", "sum_squared", "counts_per_s", "standard_error_per_s")


@pytest.fixture
def mc_rows():
    rows = []
    bands = {"neutron": [(0.1, 10), (10, 14), (14, 14.2)],
             "photon": [(0.1, 0.5), (0.5, 2), (2, 20)]}
    for view in ("lower", "upper"):
        for species, windows in bands.items():
            for low, high in windows:
                # The total crossing second moment includes the cross term.
                crossing = [("all", 5, 13)]
                if species == "neutron":
                    crossing = [("all", 15, 225), ("uncollided", 10, 100), ("collided", 5, 25)]
                scores = [(history, "crossing", total, squared)
                          for history, total, squared in crossing]
                scores.append(("collided", "next_event", len(rows) + 1, len(rows) + 1))
                for history, estimator, total, squared in scores:
                    values = (view, species, history, estimator, low, high,
                              total, squared, total * 0.05, 0.2)
                    rows.append(dict(zip(HEADER, values)))
    return rows


def write_rows(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def run_cli(tmp_path, rows):
    path = tmp_path / "spectrum.csv"
    write_rows(path, HEADER, rows)
    return subprocess.run([sys.executable, "-S", str(SCRIPT), str(path)], cwd=tmp_path,
                          capture_output=True, text=True)


def rr_samples(path, view, low, high, order):
    samples = {}
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            if row["view"] != view or row["ray_count"] != "32768":
                continue
            if (float(row["low_mev"]), float(row["high_mev"])) != (low, high):
                continue
            if path == NEUTRON and int(row["order"]) == order:
                samples[int(row["seed"])] = float(row["scattered_counts_per_s"])
            if path == PHOTON and row["order"] == "9" and int(row["photon_order"]) == order:
                samples[int(row["seed"])] = float(row["total_counts_per_s"])
    assert set(samples) == set(range(9401, 9409))
    return samples


def sample_stats(values):
    mean = sum(values) / 8
    se = math.sqrt(sum((value - mean)**2 for value in values) / (7 * 8))
    return mean, se


def test_comparison(tmp_path, mc_rows):
    result = run_cli(tmp_path, mc_rows)
    assert result.returncode == 0, result.stderr
    reader = csv.DictReader(result.stdout.splitlines())
    assert reader.fieldnames == ["view", "species", "low_mev", "high_mev", "mc_per_s",
                                 "mc_se_per_s", "rr_per_s", "rr_se_per_s", "difference_per_s",
                                 "combined_se_per_s", "z", "order_shift_per_s",
                                 "order_shift_se_per_s"]
    rows = list(reader)
    mc = {(row["view"], row["species"], row["energy_min_mev"], row["energy_max_mev"]): row
          for row in mc_rows if row["estimator"] == "next_event"}
    keys = [(row["view"], row["species"], float(row["low_mev"]), float(row["high_mev"]))
            for row in rows]
    assert len(rows) == len(set(keys)) == 12
    assert set(keys) == mc.keys()
    for row, key in zip(rows, keys):
        view, species, low, high = key
        path, nominal_order, higher_order = (NEUTRON, 9, 11) if species == "neutron" else (PHOTON, 4, 9)
        nominal = rr_samples(path, view, low, high, nominal_order)
        higher = rr_samples(path, view, low, high, higher_order)
        rr, rr_se = sample_stats(list(nominal.values()))
        shift, shift_se = sample_stats([higher[seed] - nominal[seed] for seed in nominal])
        mc_rate, mc_se = mc[key]["counts_per_s"], mc[key]["standard_error_per_s"]
        difference = mc_rate - rr
        combined = math.sqrt(mc_se**2 + rr_se**2)
        expected = (mc_rate, mc_se, rr, rr_se, difference, combined, difference / combined,
                    shift, shift_se)
        assert [float(row[field]) for field in reader.fieldnames[4:]] == pytest.approx(
            expected, rel=1e-12, abs=1e-15)


@pytest.mark.parametrize("se", ("", "0"))
def test_unavailable_uncertainty(tmp_path, mc_rows, se):
    row = mc_rows[-1]
    row["standard_error_per_s"] = se
    if not se:
        row.update(sum=0, sum_squared=0, counts_per_s=0)
    result = run_cli(tmp_path, mc_rows)
    assert result.returncode == 0, result.stderr
    affected = next(row for row in csv.DictReader(result.stdout.splitlines())
                    if row["view"] == "upper" and row["species"] == "photon"
                    and float(row["high_mev"]) == 20)
    assert affected["combined_se_per_s"] == affected["z"] == ""
    assert affected["mc_se_per_s"] == ("0.0" if se else "")
    assert affected["order_shift_se_per_s"]


@pytest.mark.parametrize("se", ("-0.1", "nan", "inf", "junk"))
def test_invalid_uncertainty(tmp_path, mc_rows, se):
    mc_rows[-1]["standard_error_per_s"] = se
    result = run_cli(tmp_path, mc_rows)
    assert result.returncode == 1
    assert "invalid MC standard error" in result.stderr
    assert result.stdout == ""


@pytest.mark.parametrize(("updates", "message"), [
    (None, "missing MC key"),
    ({}, "duplicate MC key"),
    ({"energy_max_mev": 9.9}, "unexpected MC window"),
    ({"estimator": "next_event"}, "unexpected MC key"),
    ({"counts_per_s": 1}, "neutron crossing closure failed"),
    ({"sum": 14}, "neutron crossing closure failed"),
])
def test_invalid_mc(tmp_path, mc_rows, updates, message):
    if updates is None:
        mc_rows.pop(0)
    elif updates:
        mc_rows[0].update(updates)
    else:
        mc_rows.append(mc_rows[0])
    result = run_cli(tmp_path, mc_rows)
    assert result.returncode == 1
    assert message in result.stderr
    assert result.stdout == ""


@pytest.mark.parametrize(("path", "species", "selection"), [
    (NEUTRON, "neutron", {"order": "11", "ray_count": "32768"}),
    (PHOTON, "photon", {"order": "9", "photon_order": "4", "high_mev": "0.5"}),
])
@pytest.mark.parametrize(("updates", "message"), [
    (None, "missing reference key"),
    ({}, "duplicate reference key"),
    ({"seed": "9409"}, "unexpected reference key"),
    ({"high_mev": "14.1"}, "unexpected reference key"),
    ({"converged": "False"}, "did not converge"),
])
def test_invalid_reference(tmp_path, monkeypatch, path, species, selection, updates, message):
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    read_reference = runpy.run_path(str(SCRIPT))["read_reference"]
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        rows = list(reader)
    index = next(i for i, row in enumerate(rows) if all(row[k] == v for k, v in selection.items()))
    row = rows.pop(index)
    if updates is not None:
        rows.append(row | updates)
        if not updates:
            rows.append(row)
    invalid = tmp_path / "rates.csv"
    write_rows(invalid, reader.fieldnames, rows)
    with pytest.raises(ValueError, match=message):
        read_reference(invalid, species)
