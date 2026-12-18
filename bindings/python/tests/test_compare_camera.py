# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import csv
import runpy
import subprocess
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[3]
SCRIPT = ROOT / "tests/reference/compare_camera.py"
HEADER = ("view,species,history,energy_min_mev,energy_max_mev,sum,sum_squared,"
          "counts_per_s,standard_error_per_s")


@pytest.fixture
def mc_rows():
    return [f"{view},{component}" for view in ("lower", "upper") for component in (
        "neutron,all,0.1,14.2,330,330,33,1.8",
        "neutron,uncollided,0.1,14.2,310,310,31,1.7",
        "neutron,collided,0.1,14.2,20,20,2,0.4",
        "photon,all,0.1,20,0,0,0,",
    )]


def run_cli(tmp_path, rows):
    rates = tmp_path / "rates.csv"
    rates.write_text("\n".join([HEADER, *rows, ""]), encoding="utf-8")
    return subprocess.run([sys.executable, "-S", str(SCRIPT), str(rates)], cwd=tmp_path,
                          capture_output=True, text=True)


def test_comparison(tmp_path, mc_rows):
    result = run_cli(tmp_path, mc_rows)
    assert result.returncode == 0, result.stderr
    reader = csv.DictReader(result.stdout.splitlines())
    assert reader.fieldnames == ["view", "species", "history", "mc_per_s", "mc_se_per_s",
                                 "rr_per_s", "rr_se_per_s", "difference_per_s"]
    rows = list(reader)
    data = {(row["view"], row["species"], row["history"]): row for row in rows}
    assert len(rows) == len(data) == 8
    expected = {
        ("upper", "neutron", "all"): (33.577330575271255, 0.07988001007569837),
        ("upper", "neutron", "uncollided"): (30.973016779859666, 0.0),
        ("upper", "neutron", "collided"): (2.6043137954115902, 0.079880010075699),
        ("upper", "photon", "all"): (0.8384251952705747, 0.009736299908761584),
        ("lower", "neutron", "all"): (33.51358376866639, 0.11328278559644031),
        ("lower", "neutron", "uncollided"): (30.973016779859613, 0.0),
        ("lower", "neutron", "collided"): (2.540566988806778, 0.1132827855964403),
        ("lower", "photon", "all"): (0.8041265627475543, 0.018913438243084422),
    }
    assert data.keys() == expected.keys()
    for key, (rr, rr_se) in expected.items():
        row = data[key]
        assert float(row["rr_per_s"]) == pytest.approx(rr, rel=1e-12)
        assert float(row["rr_se_per_s"]) == pytest.approx(rr_se, rel=1e-12)
        assert float(row["difference_per_s"]) == pytest.approx(float(row["mc_per_s"]) - rr)
    collided = data["upper", "neutron", "collided"]
    assert float(collided["mc_per_s"]) == 2.0
    assert float(collided["mc_se_per_s"]) == 0.4
    assert data["upper", "photon", "all"]["mc_se_per_s"] == ""


@pytest.mark.parametrize("problem", ("missing MC key", "duplicate MC key", "unexpected MC window"))
def test_invalid_mc(tmp_path, mc_rows, problem):
    first = mc_rows.pop(0)
    mc_rows.extend({"missing MC key": [], "duplicate MC key": [first, first],
                    "unexpected MC window": [first.replace("14.2", "14.1")]}[problem])
    result = run_cli(tmp_path, mc_rows)
    assert result.returncode == 1
    assert problem in result.stderr
    assert result.stdout == ""


@pytest.mark.parametrize("problem", ("missing", "duplicate", "window", "nonconvergence"))
def test_invalid_reference(tmp_path, problem):
    compare = runpy.run_path(str(SCRIPT))
    with (ROOT / "plan/d039d/neutron/rates.csv").open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        rows = list(reader)
    index = next(i for i, row in enumerate(rows)
                 if row["order"] == "9" and row["ray_count"] == "32768")
    row = rows.pop(index)
    rows.extend({"missing": [], "duplicate": [row, row],
                 "window": [row | {"high_mev": "15"}],
                 "nonconvergence": [row | {"converged": "False"}]}[problem])
    path = tmp_path / "rates.csv"
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=reader.fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    message = {"missing": "missing reference key", "duplicate": "duplicate reference key",
               "window": "unexpected reference key", "nonconvergence": "did not converge"}
    with pytest.raises(ValueError, match=message[problem]):
        compare["read_reference"](path, "neutron")
