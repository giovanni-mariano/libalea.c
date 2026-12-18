# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import copy
import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest


SCRIPT = Path(__file__).resolve().parents[3] / "tests/reference/compare_camera_bias.py"


@pytest.fixture
def reports():
    components = [("neutron", "all"), ("neutron", "uncollided"),
                  ("neutron", "collided"), ("photon", "all")]
    tallies = [dict(shape="disk", center=[6.7, 0, height], radius=.13, mu_min=.965,
                    particle=species, history=history,
                    energy_edges=[.1, 14.2 if species == "neutron" else 20.], response=[1.])
               for height in (.45, -.45) for species, history in components]
    rates = [dict(view="upper" if tally["center"][2] > 0 else "lower",
                  species=tally["particle"], history=tally["history"],
                  energy_min_mev=.1, energy_max_mev=tally["energy_edges"][1],
                  counts_per_s=10. + i, standard_error_per_s=4.)
             for i, tally in enumerate(tallies)]
    control = dict(provenance=dict(
        model="D038 continuous-energy tokamak camera", length_unit="cm", energy_unit="MeV",
        data_root="/data/ace", material_sha256="a" * 64, mcnp_deck="D038 camera", coupled=True,
        source=dict(particle="neutron", energy=14.1, emission_per_s=1e6,
                    space=dict(type="torus", major_radius=3., minor_radius=1.),
                    angle=dict(type="isotropic")),
        tallies=tallies, seed=9401, jobs=2), histories_requested=1000, histories_completed=1000,
        elapsed_seconds=30., rates=rates)
    biased = copy.deepcopy(control)
    biased["provenance"]["source"]["angle"]["sphere_bias"] = dict(
        center=[6.7, 0, 0], radius=.6, fraction=.5)
    biased["provenance"]["seed"] = 9402
    biased["provenance"]["data_root"] = "/another/machine/ace"
    biased.update(histories_requested=2000, histories_completed=2000, elapsed_seconds=20.)
    for row in biased["rates"]:
        row["counts_per_s"] += .5
        row["standard_error_per_s"] = 2.
    return control, biased


def run_cli(tmp_path, reports):
    paths = [tmp_path / name for name in ("control.json", "biased.json")]
    for path, report in zip(paths, reports):
        path.write_text(json.dumps(report), encoding="utf-8")
    return subprocess.run([sys.executable, "-S", str(SCRIPT), *map(str, paths)], cwd=tmp_path,
                          capture_output=True, text=True)


def test_comparison(tmp_path, reports):
    reports[1]["rates"].reverse()
    result = run_cli(tmp_path, reports)
    assert result.returncode == 0, result.stderr
    reader = csv.DictReader(result.stdout.splitlines())
    rows = list(reader)
    assert reader.fieldnames == ["view", "species", "history", "control_per_s", "control_se_per_s",
                                 "biased_per_s", "biased_se_per_s", "variance_gain", "time_gain"]
    assert len(rows) == 8
    for row, control in zip(rows, reports[0]["rates"]):
        for field in ("view", "species", "history"):
            assert row[field] == control[field]
        assert float(row["control_per_s"]) == control["counts_per_s"]
        assert float(row["biased_per_s"]) == control["counts_per_s"] + .5
        assert float(row["control_se_per_s"]) == 4.
        assert float(row["biased_se_per_s"]) == 2.
        assert float(row["variance_gain"]) == pytest.approx(2.)
        assert float(row["time_gain"]) == pytest.approx(6.)


@pytest.mark.parametrize("report_index", [0, 1])
def test_insufficient_scores(tmp_path, reports, report_index):
    rates = reports[report_index]["rates"]
    rates[0].update(counts_per_s=0., standard_error_per_s=None)
    rates[1]["standard_error_per_s"] = 0.
    rates[2]["standard_error_per_s"] = None
    result = run_cli(tmp_path, reports)
    assert result.returncode == 0, result.stderr
    rows = list(csv.DictReader(result.stdout.splitlines()))
    side = ("control", "biased")[report_index]
    assert float(rows[0][f"{side}_per_s"]) == 0.
    assert rows[0][f"{side}_se_per_s"] == ""
    assert float(rows[1][f"{side}_se_per_s"]) == 0.
    assert rows[2][f"{side}_se_per_s"] == ""
    for row in rows[:3]:
        assert row["variance_gain"] == row["time_gain"] == ""


@pytest.mark.parametrize(("path", "value", "message"), [
    (("provenance", "source", "angle", "sphere_bias"), None, "sphere_bias"),
    (("provenance", "source", "angle", "sphere_bias", "fraction"), 0., "sphere_bias"),
    (("provenance", "source", "energy"), 14., "source"),
    (("provenance", "source", "emission_per_s"), 2e6, "source"),
    (("provenance", "mcnp_deck"), "another deck", "mcnp_deck"),
    (("provenance", "coupled"), False, "coupled"),
    (("provenance", "material_sha256"), "b" * 64, "material_sha256"),
    (("provenance", "tallies", 0, "radius"), .2, "tallies"),
    (("provenance", "jobs"), 1, "jobs"),
    (("provenance", "seed"), 9401, "different seeds"),
    (("histories_completed",), 1999, "histories_completed"),
    (("elapsed_seconds",), 0., "elapsed_seconds"),
    (("rates", 0, "energy_max_mev"), 14.3, "energy window"),
    (("rates", 0, "view"), "other", "rate keys"),
    (("rates", 0, "history"), "collided", "duplicate rate key"),
])
def test_report_mismatch(tmp_path, reports, path, value, message):
    target = reports[1]
    for field in path[:-1]:
        target = target[field]
    target[path[-1]] = value
    result = run_cli(tmp_path, reports)
    assert result.returncode == 1
    assert message in result.stderr
    assert result.stdout == ""


def test_bias_required_only_on_biased_report(tmp_path, reports):
    for pair in ((reports[0], reports[0]), (reports[1], reports[0])):
        result = run_cli(tmp_path, pair)
        assert result.returncode == 1
        assert "expected" in result.stderr
        assert result.stdout == ""
