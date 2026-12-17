# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import csv
import hashlib
import json
import runpy
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import pyalea


EXAMPLE = Path(__file__).resolve().parents[3] / "examples/python/07_material_camera.py"


@pytest.fixture
def material_data():
    def material(scale):
        nn = np.eye(5)*.11 + np.eye(5, k=1)*.07
        pp = np.eye(6)*.09 + np.eye(6, k=1)*.04
        prompt = np.full((5, 6), .008)
        return dict(
            neutron_total=[.65*scale]*5, neutron_excess=[.01*scale]*5,
            photon_total=[.4*scale]*6, photon_excess=[.02*scale]*6,
            neutron_transfer=(scale*np.stack((nn, .12*nn))).tolist(),
            photon_transfer=(scale*np.stack((pp, -.1*pp))).tolist(),
            prompt_production=[.06*scale]*5,
            prompt_transfer=(scale*np.stack((prompt, -.08*prompt))).tolist(),
        )

    return dict(neutron_edges_mev=[14.2, 14, 10, 5, 1, .1],
                photon_edges_mev=[20, 10, 5, 2, 1, .5, .1], order=1,
                materials=[material(1), material(1.5)],
                metadata=dict(evaluation="synthetic P1", group_order=["neutron", "photon"],
                              materials=[{"name": "panel"}, {"name": "collimator"}]))


@pytest.fixture
def material_file(tmp_path, material_data):
    path = tmp_path / "materials.json"
    path.write_text(json.dumps(material_data), encoding="utf-8")
    return path


def test_material_camera_cli(material_file, material_data, tmp_path):
    output = tmp_path / "camera"
    result = subprocess.run(
        [sys.executable, str(EXAMPLE), str(material_file), str(output),
         "--ray-count", "4096", "--cosine-bins", "8", "--direction-azimuths", "12"],
        text=True, capture_output=True,
    )
    assert result.returncode == 0, result.stderr
    matrix = pyalea.green_matrix_read(output / "camera.grn")
    report = json.loads((output / "report.json").read_text(encoding="utf-8"))
    provenance = json.loads(matrix["metadata"])
    assert provenance == report["provenance"]
    assert provenance["material_sha256"] == hashlib.sha256(material_file.read_bytes()).hexdigest()
    assert provenance["material_metadata"] == material_data["metadata"]
    for key in ("neutron_edges_mev", "photon_edges_mev", "order"):
        assert provenance[key] == material_data[key]
    assert provenance["mode"] == "combined"
    assert provenance["options"]["ray_count"] == 4096
    assert [sample["seed"] for sample in report["samples"]] == [9401, 9402]
    assert matrix["first_seed"] == 9401
    assert (matrix["neutron_groups"], matrix["photon_groups"]) == (5, 6)
    assert matrix["direct"].shape == (4, 75, 11)
    assert matrix["scattered"].shape == (2, 4, 75, 11)
    assert np.isfinite(matrix["direct"]).all()
    assert np.isfinite(matrix["scattered"]).all()
    channels = ["upper n", "upper gamma", "lower n", "lower gamma"]
    for i, detector in enumerate(provenance["detectors"]):
        assert detector["channel"] == channels[i]
        assert detector["response"] == ([1]*5 + [0]*6 if i % 2 == 0 else [0]*5 + [1]*6)
        assert (detector["radial_bins"], detector["disk_azimuths"]) == (2, 4)
        assert (detector["cosine_bins"], detector["direction_azimuths"]) == (8, 12)

    source = provenance["source"]
    assert source["group_index"] == 0 and source["energy_mev"] == 14.1
    assert source["spatial"] == "uniform torus" and source["angular"] == "isotropic"
    np.testing.assert_allclose(matrix["volumes"][:, :2], 3*np.pi**2)
    assert not matrix["volumes"][:, 2:].any()
    density = np.zeros_like(matrix["direct"][:1])
    density[0, :2, 0] = 1e6 / (6*np.pi**2)
    assert source["emission_per_s"] == 1e6
    assert source["density_per_cm3_s"] == pytest.approx(density[0, 0, 0])
    folded = pyalea.green_matrix_fold(matrix, density)
    direct = (matrix["direct"]*density*matrix["volumes"][:, :, None]).sum(axis=(1, 2))
    with (output / "rates.csv").open(newline="") as stream:
        rows = {(row["detector"], row["component"]): row for row in csv.DictReader(stream)}
    assert len(rows) == 12
    for i, name in enumerate(channels):
        total, error = folded["mean"][0, i], folded["standard_error"][0, i]
        assert float(rows[name, "direct"]["counts_per_s"]) == pytest.approx(direct[i])
        assert float(rows[name, "direct"]["standard_error_per_s"]) == 0
        assert float(rows[name, "scattered"]["counts_per_s"]) == pytest.approx(total - direct[i])
        assert float(rows[name, "total"]["counts_per_s"]) == pytest.approx(total)
        assert error > 0
        for component in ("scattered", "total"):
            assert float(rows[name, component]["standard_error_per_s"]) == pytest.approx(error)
        if i % 2:
            assert direct[i] == 0 and total > 0  # DT neutrons produce all detected gamma rays.
        for sample in report["samples"]:
            check = sample["channels"][name]
            assert check["forward"]["converged"] and check["adjoint"]["converged"]
            assert check["forward_counts_per_s"] == pytest.approx(
                check["folded_counts_per_s"], rel=1e-10, abs=1e-12)


def test_material_camera_default_quadrature_one_set(material_file):
    solve = runpy.run_path(str(EXAMPLE))["solve"]
    matrix, report = solve(material_file, ray_count=4096, sets=1, seed=9402)
    assert matrix["scattered"].shape[0] == 1
    assert matrix["first_seed"] == report["samples"][0]["seed"] == 9402
    for detector in report["provenance"]["detectors"]:
        assert (detector["cosine_bins"], detector["direction_azimuths"]) == (48, 64)
    for row in report["rates"]:
        assert row["standard_error_per_s"] == (0.0 if row["component"] == "direct" else None)


@pytest.mark.parametrize(("key", "value"), [
    ("neutron_edges_mev", [.1, 1, 5, 10, 14, 14.2]),
    ("photon_edges_mev", [20, 10, 5, 2, 1, .1, 0]),
    ("order", True),
    ("order", 33),
    ("metadata", []),
    ("materials", [{}]),
])
def test_invalid_material_json(material_data, tmp_path, key, value):
    load = runpy.run_path(str(EXAMPLE))["load_materials"]
    path = tmp_path / "invalid.json"
    path.write_text(json.dumps(dict(material_data, **{key: value})), encoding="utf-8")
    with pytest.raises(ValueError, match=key):
        load(path)


@pytest.mark.parametrize(("key", "value"), [
    ("group_order", ["photon", "neutron"]),
    ("material_order", ["collimator", "panel"]),
    ("materials", [{"name": "collimator"}, {"name": "panel"}]),
])
def test_material_camera_rejects_reversed_metadata(material_data, tmp_path, key, value):
    load = runpy.run_path(str(EXAMPLE))["load_materials"]
    material_data["metadata"][key] = value
    if key != "group_order":
        material_data["materials"].reverse()
    path = tmp_path / "reversed.json"
    path.write_text(json.dumps(material_data), encoding="utf-8")
    with pytest.raises(ValueError, match=rf"metadata\.{key}"):
        load(path)


@pytest.mark.parametrize(("key", "value"), [
    ("neutron_transfer", [[0]*5]*5),
    ("photon_excess", [float("nan")]*6),
    ("prompt_transfer", [[[0]*5]*6]*2),
    ("prompt_production", None),
])
def test_invalid_material_arrays(material_data, tmp_path, key, value):
    load = runpy.run_path(str(EXAMPLE))["load_materials"]
    material_data["materials"][0][key] = value
    path = tmp_path / "invalid.json"
    path.write_text(json.dumps(material_data), encoding="utf-8")
    with pytest.raises(ValueError, match=rf"panel\.{key}"):
        load(path)
