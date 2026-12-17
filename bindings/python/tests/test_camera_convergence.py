# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import csv
import runpy
import sys
from pathlib import Path

import numpy as np
import pytest

import pyalea


ROOT = Path(__file__).resolve().parents[3]
EXAMPLE = ROOT / "examples/python/camera_convergence.py"


@pytest.fixture(scope="module")
def study():
    return runpy.run_path(str(EXAMPLE))


@pytest.fixture
def baseline(study):
    return study["D038"]["load_materials"](ROOT / "plan/tokamak_camera_materials.json")[0]


@pytest.fixture
def records(baseline):
    rows = []
    for isotope, material, scale, first in zip(
            ("Fe56", "W184"), baseline["materials"], (.7, 1.), (4102, 5102)):
        reference = np.asarray(material["neutron_transfer"])[:, 0] * scale
        rows.extend((isotope, 1, 4101, g, *reference[:, g]) for g in range(5))
        for draws in (1, 4, 16, 64, 256, 1024):
            for index in range(8):
                row = reference.copy()
                row[0, 0] += .00001*(index + 1)/np.sqrt(draws)
                row[1, 1] -= .00002*(index + 1)/np.sqrt(draws)
                rows.extend((isotope, draws, first + index, g, *row[:, g]) for g in range(5))
    return rows[::-1]  # The CSV need not be sorted.


def write_rows(path, records):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("isotope", "draws", "seed", "outgoing", "p0", "p1"))
        writer.writerows(records)
    return path


def read_output(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


@pytest.mark.parametrize(("offset", "value", "message"), [
    (None, "missing", "missing row"),
    (None, "duplicate", "duplicate row"),
    (0, "Ni58", "unexpected row"),
    (1, "2", "unexpected row"),
    (2, "4102", "unexpected row"),
    (3, 5, "unexpected row"),
    (4, "inf", "finite"),
    (5, "NaN", "finite"),
    (4, -1, "P0"),
    (5, -1, "P1"),
    (3, "0.5", "invalid number"),
])
def test_invalid_rows(study, records, tmp_path, offset, value, message):
    if offset is not None:
        bad = list(records[0])
        bad[offset] = value
        records[0] = bad
    elif value == "missing":
        records.pop()
    else:
        records.append(records[0])
    path = write_rows(tmp_path / "rows.csv", records)
    with pytest.raises(ValueError, match=message):
        study["read_rows"](path)


def test_replacement_keeps_other_coefficients_fixed(study, baseline, records, tmp_path):
    rows = study["read_rows"](write_rows(tmp_path / "rows.csv", records))
    patched = study["replace_rows"](baseline, rows)
    for i, key in enumerate((("Fe56", 4, 4104), ("W184", 4, 5104))):
        original = baseline["materials"][i]
        before = np.asarray(original["neutron_transfer"])
        after = patched[key]["neutron_transfer"]
        expected = np.zeros_like(before)
        expected[0, 0, 0] = .000015
        expected[1, 0, 1] = -.000030
        np.testing.assert_allclose(after - before, expected, rtol=0, atol=3e-17)
        for name in original.keys() - {"neutron_transfer"}:
            assert patched[key][name] == original[name]
        np.testing.assert_array_equal(patched[key[0], 1, 4101]["neutron_transfer"], before)


@pytest.mark.parametrize(("key", "value", "message"), [
    (("Fe56", 1, 4101), 0.3, "fixed D038 contribution"),
    (("W184", 1, 4101), 0.3, "reproduce the D038 collimator"),
    (("W184", 1024, 5102), 0.3, "production budget"),
])
def test_replacement_rejects_nonphysical_material(study, baseline, records, tmp_path, key, value, message):
    rows = study["read_rows"](write_rows(tmp_path / "rows.csv", records))
    rows[key][0, 0] = value
    with pytest.raises(ValueError, match=message):
        study["replace_rows"](baseline, rows)


def test_cli_paired_seed_statistics_and_draw_subset(study, baseline, records, tmp_path, monkeypatch):
    path = write_rows(tmp_path / "rows.csv", records)
    out = tmp_path / "output"
    original = [np.asarray(m["neutron_transfer"])[0, 0, 0] for m in baseline["materials"]]
    direct_calls = []
    forward_seeds = []

    def direct_green(system, config):
        direct_calls.append(config)
        rows = np.zeros((4, 75, 11))
        rows[::2, :2, 0] = 3e-6
        return rows

    def detector_response(system, config):
        assert config["mode"] == "forward"
        seed = config["options"]["seed"]
        forward_seeds.append(seed)
        delta_fe, delta_w = [
            np.asarray(material["neutron_transfer"])[0, 0, 0] - value
            for material, value in zip(config["materials"], original)
        ]
        assert delta_fe == pytest.approx(delta_w, abs=1e-16)
        counts = 10 + 1e5*delta_fe + 3e5*delta_w + 2*(seed - 9401)
        return {"rates": counts + np.array([3, 0, 3, 0])}

    monkeypatch.setattr(pyalea, "direct_green", direct_green)
    monkeypatch.setattr(pyalea, "detector_response", detector_response)
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), str(path), str(out), "--draws", "4", "--ray-count", "4096"])
    study["main"]()

    assert len(direct_calls) == 1
    config = direct_calls[0]
    assert config["options"]["ray_count"] == 4096
    for i, d in enumerate(config["detectors"]):
        assert (d["radial_bins"], d["disk_azimuths"], d["cosine_bins"], d["direction_azimuths"]) == (2, 4, 48, 64)
        assert d["response"] == ([1]*5 + [0]*6 if i % 2 == 0 else [0]*5 + [1]*6)
        assert (d["volumes"]*config["source"][:, 0]).sum() == pytest.approx(1e6)
    assert np.count_nonzero(config["source"]) == 2
    assert forward_seeds == [9401, 9402]*9
    rates = read_output(out / "rates.csv")
    assert len(rates) == 4*2*9
    assert {r["ray_count"] for r in rates} == {"4096"}
    assert {(r["case"], int(r["draws"])) for r in rates} == {("sample", 4), ("reference", 1)}
    assert {(int(r["fe56_seed"]), int(r["w184_seed"])) for r in rates} == {
        (4101, 4101), *zip(range(4102, 4110), range(5102, 5110)),
    }
    stats = read_output(out / "rate_summary.csv")
    ref, sample = [r for r in stats if r["channel"] == "upper n"]
    assert ref["material_sd_counts_per_s"] == ref["material_se_counts_per_s"] == ""
    assert float(ref["mean_collided_counts_per_s"]) == pytest.approx(11)
    assert float(sample["mean_collided_counts_per_s"]) == pytest.approx(20)
    assert float(sample["material_sd_counts_per_s"]) == pytest.approx(2*np.sqrt(6))
    assert float(sample["material_se_counts_per_s"]) == pytest.approx(np.sqrt(3))
    assert float(sample["transport_sd_counts_per_s"]) == pytest.approx(np.sqrt(2))
    assert float(sample["transport_se_counts_per_s"]) == pytest.approx(1)
    coefficients = read_output(out / "coefficients.csv")
    assert len(coefficients) == 2*6*5*2
    assert {int(r["draws"]) for r in coefficients} == {1, 4, 16, 64, 256, 1024}
    row = next(r for r in coefficients if (r["isotope"], r["draws"], r["outgoing"], r["moment"])
               == ("W184", "1024", "0", "P0"))
    assert float(row["reference_cm1"]) == original[1]
    step = .00001/32
    assert float(row["mean_cm1"]) == pytest.approx(original[1] + 4.5*step)
    assert float(row["sample_sd_cm1"]) == pytest.approx(step*np.sqrt(6))
    assert float(row["standard_error_cm1"]) == pytest.approx(step*np.sqrt(6/8))


def test_one_transport_set_has_no_transport_error(study):
    pairs = [(4102, 5102), (4103, 5103)]
    raw, summary = study["transport_rows"]("sample", 1, pairs, ["upper n"], [3.],
                                           np.array([[[1.]], [[3.]]]), 8192)
    assert [row["direct_counts_per_s"] for row in raw] == [3., 3.]
    assert [row["collided_counts_per_s"] for row in raw] == [1., 3.]
    assert summary[0]["material_se_counts_per_s"] == pytest.approx(1)
    assert summary[0]["transport_sd_counts_per_s"] is None
    assert summary[0]["transport_se_counts_per_s"] is None
