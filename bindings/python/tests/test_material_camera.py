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
COARSE_NEUTRON = [14.2, 14, 10, 5, 1, .1]
COARSE_PHOTON = [20, 10, 5, 2, 1, .5, .1]
INTERMEDIATE_NEUTRON = [14.2, 14.15, 14.05, 14, 12, 10, 7.5, 5, 3, 1, .5, .25, .1]
INTERMEDIATE_PHOTON = [20, 10, 7.5, 5, 3, 2, 1, .5, .1]
FINE_NEUTRON = [14.2, 14.175, 14.15, 14.125, 14.075, 14.05, 14.025, 14, 13,
                12, 11, 10, 8.75, 7.5, 6.25, 5, 4, 3, 2, 1, .75, .5, .375, .25, .1]
FINE_PHOTON = [20, 15, 10, 8.75, 7.5, 6.25, 5, 4, 3, 2.5, 2, 1.5, 1, .75, .5, .3, .1]


def synthetic_materials(neutron_edges, photon_edges):
    n, p = len(neutron_edges) - 1, len(photon_edges) - 1

    def material(scale):
        nn = np.eye(n)*.11 + np.eye(n, k=1)*.07
        pp = np.eye(p)*.09 + np.eye(p, k=1)*.04
        prompt = np.full((n, p), .048/p)
        return dict(
            neutron_total=[.65*scale]*n, neutron_excess=[.01*scale]*n,
            photon_total=[.4*scale]*p, photon_excess=[.02*scale]*p,
            neutron_transfer=(scale*np.stack((nn, .12*nn))).tolist(),
            photon_transfer=(scale*np.stack((pp, -.1*pp))).tolist(),
            prompt_production=[.06*scale]*n,
            prompt_transfer=(scale*np.stack((prompt, -.08*prompt))).tolist(),
        )

    return dict(neutron_edges_mev=neutron_edges, photon_edges_mev=photon_edges, order=1,
                materials=[material(1), material(1.5)],
                metadata=dict(evaluation="synthetic P1", group_order=["neutron", "photon"],
                              materials=[{"name": "panel"}, {"name": "collimator"}]))


@pytest.fixture
def material_data():
    return synthetic_materials(COARSE_NEUTRON, COARSE_PHOTON)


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


@pytest.mark.parametrize(("grid", "neutron_edges", "photon_edges", "source_index", "source_bounds"), [
    ("coarse", COARSE_NEUTRON, COARSE_PHOTON, 0, [14, 14.2]),
    ("intermediate", INTERMEDIATE_NEUTRON, INTERMEDIATE_PHOTON, 1, [14.05, 14.15]),
    ("fine", FINE_NEUTRON, FINE_PHOTON, 3, [14.075, 14.125]),
])
def test_spectral_camera(grid, neutron_edges, photon_edges, source_index, source_bounds, tmp_path):
    material = tmp_path / "materials.json"
    data = synthetic_materials(neutron_edges, photon_edges)
    data["metadata"]["source_neutron_group"] = 0  # Lookup must use the edges.
    material.write_text(json.dumps(data), encoding="utf-8")
    output = tmp_path / "spectral"
    result = subprocess.run(
        [sys.executable, str(EXAMPLE), str(material), str(output), "--spectral",
         "--ray-count", "4096", "--sets", "1", "--cosine-bins", "8", "--direction-azimuths", "12"],
        text=True, capture_output=True,
    )
    assert result.returncode == 0, result.stderr

    n, p = len(neutron_edges) - 1, len(photon_edges) - 1
    matrix = pyalea.green_matrix_read(output / "camera.grn")
    report = json.loads((output / "report.json").read_text(encoding="utf-8"))
    provenance = json.loads(matrix["metadata"])
    assert provenance == report["provenance"]
    assert provenance["spectral_grid"] == grid
    assert provenance["neutron_edges_mev"] == neutron_edges
    assert provenance["photon_edges_mev"] == photon_edges
    assert provenance["collapse_spectra"] == dict(neutron="flat in energy", photon="flat in energy")
    assert provenance["options"]["tolerance"] == 1e-13
    assert report["performance"]["elapsed_seconds"] > 0
    if sys.platform in ("linux", "darwin"):
        assert report["performance"]["peak_rss_bytes"] > 0
    assert (matrix["neutron_groups"], matrix["photon_groups"]) == (n, p)
    assert matrix["direct"].shape == (22, 75, n+p)
    assert matrix["scattered"].shape == (1, 22, 75, n+p)
    assert matrix["volumes"].shape == (22, 75)
    np.testing.assert_allclose(matrix["volumes"][:, :2], 3*np.pi**2)
    assert not matrix["volumes"][:, 2:].any()
    assert not matrix["direct"][:, 2:].any()
    assert not matrix["scattered"][:, :, 2:].any()

    source = provenance["source"]
    assert source["group_index"] == source_index
    assert source["energy_bounds_mev"] == source_bounds
    assert source["energy_mev"] == 14.1 and source["spectrum"] == "monoenergetic"
    density = np.zeros_like(matrix["direct"][:1])
    density[0, :2, source_index] = source["density_per_cm3_s"]
    emissions = density * matrix["volumes"][:, :, None]
    np.testing.assert_allclose(emissions.sum(axis=(1, 2)), 1e6)
    folded = pyalea.green_matrix_fold(matrix, density)["mean"][0]
    direct = (matrix["direct"] * emissions).sum(axis=(1, 2))
    scattered = (matrix["scattered"][0] * emissions).sum(axis=(1, 2))

    with (output / "rates.csv").open(newline="") as stream:
        rows = {(row["detector"], row["component"]): float(row["counts_per_s"])
                for row in csv.DictReader(stream)}
    assert len(rows) == 66
    detectors = provenance["detectors"]
    assert len(detectors) == 22
    checks = report["samples"][0]["channels"]
    assert len(checks) == 22
    i = 0
    for view in ("upper", "lower"):
        for species, edges, bins in (("neutron", neutron_edges, COARSE_NEUTRON),
                                     ("photon", photon_edges, COARSE_PHOTON)):
            for high, low in zip(bins, bins[1:]):
                detector = detectors[i]
                assert (detector["view"], detector["species"]) == (view, species)
                assert detector["energy_bounds_mev"] == [low, high]
                expected = [int(a <= high and b >= low) for a, b in zip(edges, edges[1:])]
                expected = expected + [0]*p if species == "neutron" else [0]*n + expected
                assert detector["response"] == expected

                name = detector["channel"]
                assert rows[name, "direct"] == pytest.approx(direct[i])
                assert rows[name, "scattered"] == pytest.approx(scattered[i])
                assert rows[name, "total"] == pytest.approx(folded[i])
                check = checks[name]
                assert check["forward"]["converged"] and check["adjoint"]["converged"]
                assert check["folded_counts_per_s"] == pytest.approx(folded[i])
                assert check["forward_counts_per_s"] == pytest.approx(folded[i], rel=1e-10, abs=1e-12)
                if species == "neutron" and high == 14.2:
                    assert direct[i] > 0
                else:
                    assert direct[i] == 0
                if species == "photon":
                    assert scattered[i] > 0
                i += 1


@pytest.mark.parametrize(("spectral", "changes", "error"), [
    (False, {}, "neutron_edges_mev"),
    (True, {"photon_edges_mev": FINE_PHOTON}, "grid pair"),
    (True, {"neutron_edges_mev": [14.16 if e == 14.15 else e for e in INTERMEDIATE_NEUTRON]},
     "neutron_edges_mev"),
    (True, {"photon_edges_mev": INTERMEDIATE_PHOTON[::-1]}, "photon_edges_mev"),
    (True, {"order": 0}, "order must be 1"),
    (True, {"metadata": {"spectra": {"neutron": "Gaussian", "photon": "flat in energy"}}},
     r"metadata\.spectra"),
])
def test_spectral_camera_rejects_invalid_input(spectral, changes, error, tmp_path):
    load = runpy.run_path(str(EXAMPLE))["load_materials"]
    data = synthetic_materials(INTERMEDIATE_NEUTRON, INTERMEDIATE_PHOTON)
    path = tmp_path / "invalid.json"
    path.write_text(json.dumps(dict(data, **changes)), encoding="utf-8")
    with pytest.raises(ValueError, match=error):
        load(path, spectral=spectral)


def test_spectral_camera_rejects_coarse_array_on_fine_grid(material_data, tmp_path):
    load = runpy.run_path(str(EXAMPLE))["load_materials"]
    data = synthetic_materials(FINE_NEUTRON, FINE_PHOTON)
    data["materials"][0]["prompt_transfer"] = material_data["materials"][0]["prompt_transfer"]
    path = tmp_path / "invalid.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    with pytest.raises(ValueError, match=r"panel\.prompt_transfer.*\(2, 24, 16\)"):
        load(path, spectral=True)
