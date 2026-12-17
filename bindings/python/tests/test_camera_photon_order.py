# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

import csv
import hashlib
import json
import runpy
import sys
from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest

import pyalea


EXAMPLE = Path(__file__).resolve().parents[3] / "examples/python/camera_photon_order.py"


@pytest.fixture(scope="module")
def study():
    return runpy.run_path(str(EXAMPLE))


@pytest.fixture
def packages(study):
    angular = study["GAMMA"]["ANGULAR"]
    n, p = 24, 30

    def material(scale):
        weights = np.array([1., .12, -.04, .025, -.018, .013, -.01, .008, -.005, .004, .003, -.002])
        neutron = .08*np.eye(n) + .03*np.eye(n, k=1) + .02*np.eye(n, k=6)
        photon = .16*np.eye(p) + .07*np.eye(p, k=1)
        prompt = np.full((n, p), .001)
        return dict(
            neutron_total=[.65*scale]*n, neutron_excess=[.01*scale]*n,
            photon_total=[.5*scale]*p, photon_excess=[.02*scale]*p, prompt_production=[.06*scale]*n,
            neutron_transfer=(scale * weights[:, None, None] * neutron).tolist(),
            photon_transfer=(scale * weights[:, None, None] * photon).tolist(),
            prompt_transfer=(scale * weights[:, None, None] * prompt).tolist(),
        )

    full = dict(order=11, neutron_edges_mev=list(angular["NEUTRON_EDGES"]),
                photon_edges_mev=list(angular["PHOTON_EDGES"]),
                metadata=dict(spectra=dict(neutron="flat in energy", photon="flat in energy"),
                              samples_per_energy=4, source_neutron_samples=1024),
                materials=[material(1), material(1.25)])
    master = deepcopy(full)
    master["order"] = 7
    for data in master["materials"]:
        for key in angular["TRANSFER_KEYS"]:
            del data[key][8:]
    raw = json.dumps(master).encode()
    neutron = study["NEUTRON"]["make_extension"](raw, full)
    photon = study["make_photon_extension"](raw, full)
    return raw, neutron, photon, full


@pytest.fixture
def refined_packages(study, packages):
    raw, neutron, _, full = packages
    photon = study["make_photon_extension"](raw, full, refine=True)
    return raw, neutron, photon, full


def test_make_extension_checks_truncation_and_copies_only_photon_planes(study, packages):
    raw, _, photon, full = packages
    assert set(photon) == {"master_sha256", "photon_transfer"}
    assert photon["master_sha256"] == hashlib.sha256(raw).hexdigest()
    assert photon["photon_transfer"] == [m["photon_transfer"][8:10] for m in full["materials"]]
    original = full["materials"][0]["photon_transfer"][8][0][0]
    photon["photon_transfer"][0][0][0][0] = 123
    assert full["materials"][0]["photon_transfer"][8][0][0] == original
    full["materials"][0]["neutron_transfer"][1][0][0] *= .5
    with pytest.raises(ValueError, match="must match the P7 master exactly"):
        study["make_photon_extension"](raw, full)


@pytest.mark.parametrize(("failure", "message"), [
    ("digest", "64-digit hexadecimal"),
    ("wrong_master", "does not match the P7 master bytes"),
    ("shape", r"panel\.photon_transfer.*shape"),
    ("nan", r"panel\.photon_transfer.*finite"),
    ("string", r"panel\.photon_transfer.*numeric"),
    ("moment_bound", r"panel\.photon_transfer.*\|Pl\| <= P0"),
    ("neutron_invalid", r"extension\.neutron_transfer must contain"),
])
def test_validate_extensions_rejects_bad_inputs(study, packages, failure, message):
    raw, neutron, photon, _ = packages
    if failure == "digest":
        photon["master_sha256"] = "0"*63
    elif failure == "wrong_master":
        raw += b"\n"
        neutron["master_sha256"] = hashlib.sha256(raw).hexdigest()
    elif failure == "shape":
        photon["photon_transfer"][0].pop()
    elif failure == "nan":
        photon["photon_transfer"][0][0][0][0] = float("nan")
    elif failure == "string":
        photon["photon_transfer"][0][0][0][0] = "0"
    elif failure == "moment_bound":
        photon["photon_transfer"][0][0][0][0] = -.17
    else:
        neutron["neutron_transfer"].pop()
    with pytest.raises(ValueError, match=message):
        study["validate_extensions"](raw, neutron, photon)


@pytest.mark.parametrize("order", range(10))
def test_models_vary_only_photon_order_at_fixed_p9_shape(study, packages, order):
    raw, neutron, photon, full = packages
    originals = deepcopy((neutron, photon))
    master = study["validate_extensions"](raw, neutron, photon)
    model = study["photon_materials"](master, neutron, photon, order)
    assert model["order"] == 9
    for material, reference in zip(model["materials"], full["materials"]):
        for key in ("neutron_total", "neutron_excess", "photon_total", "photon_excess", "prompt_production"):
            assert material[key] == reference[key]
        assert material["neutron_transfer"] == reference["neutron_transfer"][:10]
        assert material["prompt_transfer"][0] == reference["prompt_transfer"][0]
        assert not np.any(material["prompt_transfer"][1:])
        assert material["photon_transfer"][:order + 1] == reference["photon_transfer"][:order + 1]
        assert not np.any(material["photon_transfer"][order + 1:])
        assert np.shape(material["photon_transfer"]) == (10, 30, 30)
        assert np.shape(material["prompt_transfer"]) == (10, 24, 30)
    model["materials"][0]["neutron_transfer"][8][0][0] = 123
    model["materials"][1]["photon_transfer"][9][0][0] = 321
    assert master == json.loads(raw)
    assert (neutron, photon) == originals


def test_rejects_invalid_order(study, packages):
    raw, neutron, photon, _ = packages
    with pytest.raises(ValueError, match="photon_order must be an integer from 0 to 9"):
        study["run_case"](raw, neutron, photon, photon_order=10, ray_count=512, seed=9401)


@pytest.mark.parametrize(("outcome", "message"), [
    ("converged", None),
    ("nonconvergence", None),
    ("closure", "lower: gamma broadband .* and sum of bands .* differ"),
    ("direct", "expected zero direct gamma rates"),
    ("unrelated", "detector_response failed"),
])
def test_run_case_checks_forward_gamma_results(study, packages, monkeypatch, outcome, message):
    raw, neutron, photon, full = packages
    signed_rates = [-1., 5., 8., 12., 3., 4., 7., 14.]

    def direct(_, config):
        result = np.zeros((8, *config["source"].shape))
        if outcome == "direct":
            result[0, 0, 3] = 1e-12
        return result

    def response(_, config):
        assert config["order"] == 9 and config["mode"] == "forward"
        assert config["options"]["max_iterations"] == 500 and config["options"]["tolerance"] == 1e-13
        assert (config["options"]["ray_count"], config["options"]["seed"]) == (16384, 9403)
        for material, reference in zip(config["materials"], full["materials"]):
            assert material["neutron_transfer"] == reference["neutron_transfer"][:10]
            assert all(not np.any(material[k][6:]) for k in ("photon_transfer", "prompt_transfer"))
        for detector in config["detectors"]:
            assert (detector["cosine_bins"], detector["direction_azimuths"]) == (16, 32)
            assert not any(detector["response"][:24])
        volumes = config["detectors"][0]["volumes"]
        np.testing.assert_allclose((volumes @ config["source"]).sum(), 1e6)
        if outcome == "nonconvergence":
            raise RuntimeError("detector_response forward solve did not converge after 631 iterations")
        if outcome == "unrelated":
            raise RuntimeError("detector_response failed")
        rates = signed_rates.copy()
        if outcome == "closure":
            rates[-1] += .01
        report = dict(converged=True, iterations=110, residual=9e-14)
        return dict(rates=np.array(rates), reports=[dict(forward=report, adjoint=None)]*8)

    monkeypatch.setattr(pyalea, "direct_green", direct)
    monkeypatch.setattr(pyalea, "detector_response", response)
    options = dict(photon_order=5, ray_count=16384, seed=9403)
    if message:
        with pytest.raises(RuntimeError, match=message):
            study["run_case"](raw, neutron, photon, **options)
        return
    attempt = study["run_case"](raw, neutron, photon, **options)
    assert (attempt["photon_order"], attempt["order"]) == (5, 9)
    if outcome == "converged":
        assert attempt["converged"] and attempt["residual"] == 9e-14
        assert attempt["broadband_minus_bands_counts_per_s"] == dict(upper=0., lower=0.)
        assert [row["scattered_counts_per_s"] for row in attempt["rates"]] == signed_rates
    else:
        assert not attempt["converged"] and attempt["iterations"] == 631 and attempt["residual"] is None
        assert all(row["scattered_counts_per_s"] is None for row in attempt["rates"])


def mock_attempt(study, *, photon_order, ray_count, seed, converged=True):
    i = seed - 9400
    bands = np.array([[i*i, -i, 0], [3*i, 2*i, 6*i]], dtype=float)
    bands += (9 - photon_order) * i * np.array([[1., .5, .25], [-.5, 1., 0.]])
    totals = np.column_stack((bands, bands.sum(axis=1))).ravel()
    rates = [dict(view=view, species=species, low_mev=low, high_mev=high, direct_counts_per_s=0.,
                  total_counts_per_s=float(value) if converged else None,
                  scattered_counts_per_s=float(value) if converged else None)
             for (view, species, low, high), value in zip(study["CHANNELS"], totals)]
    return dict(photon_order=photon_order, order=max(9, photon_order), ray_count=ray_count, seed=seed, rates=rates,
                converged=converged, iterations=90 if converged else 631,
                residual=8e-14 if converged else None, elapsed_seconds=1., error=None)


def test_aggregate_reports_paired_se_and_ratio_of_means(study):
    ray_count, seeds = 16384, (9401, 9402, 9403)
    attempts = [mock_attempt(study, photon_order=order, ray_count=ray_count, seed=seed)
                for order in range(10) for seed in seeds]
    summary = study["aggregate"](reversed(attempts), ray_count=ray_count, seeds=seeds)
    assert summary["recorded_attempts"] == summary["expected_attempts"] == 30
    assert summary["failed_attempts"] == 0 and summary["max_abs_broadband_error_counts_per_s"] == 0
    assert summary["order"] == summary["reference_photon_order"] == 9
    assert "solver_orders" not in summary
    assert [row["photon_order"] for row in summary["paired_orders"]] == list(range(10))
    for order, comparison in enumerate(summary["paired_orders"]):
        assert comparison["reference_photon_order"] == 9
        channel = comparison["channels"][0]
        shift = 2*(9 - order)
        assert channel["mean_difference_counts_per_s"] == shift
        assert channel["standard_error_counts_per_s"] == pytest.approx((9 - order)/np.sqrt(3))
        assert channel["p9_mean_counts_per_s"] == pytest.approx(14/3)
        assert "reference_mean_counts_per_s" not in channel and "relative_difference_with_2se" not in channel
        assert channel["candidate_mean_counts_per_s"] == pytest.approx(14/3 + shift)
        assert channel["relative_shift"] == pytest.approx(shift/(14/3))
        assert comparison["channels"][1]["p9_mean_counts_per_s"] == -2
        assert comparison["channels"][2]["p9_mean_counts_per_s"] == 0
        assert comparison["channels"][1]["relative_shift"] is None
        assert comparison["channels"][2]["relative_shift"] is None
    one_seed = study["aggregate"]([a for a in attempts if a["seed"] == 9401], ray_count=ray_count, seeds=(9401,))
    assert one_seed["paired_orders"][0]["channels"][0]["mean_difference_counts_per_s"] == 9
    assert one_seed["paired_orders"][0]["channels"][0]["standard_error_counts_per_s"] is None


def test_missing_or_failed_candidates_never_use_surviving_pairs(study):
    ray_count, seeds = 16384, (9401, 9402, 9403)
    attempts = [mock_attempt(study, photon_order=order, ray_count=ray_count, seed=seed,
                             converged=(order, seed) != (3, 9402))
                for order in range(10) for seed in seeds if (order, seed) != (3, 9403)]
    summary = study["aggregate"](attempts, ray_count=ray_count, seeds=seeds)
    failed = summary["paired_orders"][3]
    assert failed["failed_seeds"] == [9402] and failed["missing_seeds"] == [9403]
    assert failed["successful_pairs"] == 1
    assert all(row["mean_difference_counts_per_s"] is None and row["standard_error_counts_per_s"] is None
               and row["relative_shift"] is None for row in failed["channels"])
    assert failed["channels"][0]["p9_mean_counts_per_s"] == pytest.approx(14/3)
    assert summary["paired_orders"][0]["channels"][0]["mean_difference_counts_per_s"] == 18
    missing_p9 = [a for a in attempts if (a["photon_order"], a["seed"]) != (9, 9401)]
    partial = study["aggregate"](missing_p9, ray_count=ray_count, seeds=seeds)
    assert all(pair["channels"][0]["p9_mean_counts_per_s"] is None
               and pair["channels"][0]["mean_difference_counts_per_s"] is None for pair in partial["paired_orders"])
    with pytest.raises(ValueError, match="duplicate attempt"):
        study["aggregate"](attempts + [attempts[0]], ray_count=ray_count, seeds=seeds)


def test_cli_default_schedule_and_hashes(study, packages, tmp_path, monkeypatch):
    raw, neutron, photon, _ = packages
    master_path, neutron_path, photon_path = (tmp_path / name for name in ("p7.json", "n.json", "p.json"))
    master_path.write_bytes(raw)
    neutron_path.write_text(json.dumps(neutron))
    photon_path.write_text(json.dumps(photon))
    output = tmp_path / "output"

    def run_case(master_bytes, n, p, **options):
        assert master_bytes == raw and n == neutron and p == photon
        return mock_attempt(study, **options)

    monkeypatch.setitem(study["main"].__globals__, "run_case", run_case)
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), str(master_path), str(neutron_path), str(photon_path), str(output)])
    study["main"]()
    attempts = [json.loads(line) for line in (output / "attempts.jsonl").read_text().splitlines()]
    assert [(a["photon_order"], a["ray_count"], a["seed"]) for a in attempts] == [
        (order, 16384, seed) for order in range(10) for seed in range(9401, 9409)]
    with (output / "rates.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 80*8 and all(row["order"] == "9" for row in rows)
    summary = json.loads((output / "summary.json").read_text())
    assert summary["master_sha256"] == hashlib.sha256(raw).hexdigest()
    assert summary["neutron_extension_sha256"] == hashlib.sha256(neutron_path.read_bytes()).hexdigest()
    assert summary["photon_extension_sha256"] == hashlib.sha256(photon_path.read_bytes()).hexdigest()


def test_native_p9_forward_smoke(study, packages):
    raw, neutron, photon, _ = packages
    attempt = study["run_case"](raw, neutron, photon, photon_order=9, ray_count=512, seed=9402)
    assert attempt["converged"] and attempt["iterations"] > 0 and attempt["residual"] <= 1e-13
    assert all(row["direct_counts_per_s"] == 0 for row in attempt["rates"])
    assert all(row["total_counts_per_s"] > 0 for row in attempt["rates"])
    assert all(abs(error) < 1e-12 for error in attempt["broadband_minus_bands_counts_per_s"].values())


def test_refined_extension_copies_four_planes_and_is_mode_specific(study, packages, refined_packages):
    raw, neutron, photon_p9, _ = packages
    _, _, photon_p11, full = refined_packages
    assert set(photon_p11) == set(photon_p9) == {"master_sha256", "photon_transfer"}
    assert photon_p11["master_sha256"] == hashlib.sha256(raw).hexdigest()
    assert photon_p11["photon_transfer"] == [m["photon_transfer"][8:12] for m in full["materials"]]
    assert [block[:2] for block in photon_p11["photon_transfer"]] == photon_p9["photon_transfer"]
    study["validate_extensions"](raw, neutron, photon_p11, refine=True)
    with pytest.raises(ValueError, match=r"shape \(4, 30, 30\)"):
        study["validate_extensions"](raw, neutron, photon_p9, refine=True)
    with pytest.raises(ValueError, match=r"shape \(2, 30, 30\)"):
        study["validate_extensions"](raw, neutron, photon_p11)
    photon_p11["photon_transfer"][0][-1][0][0] = -.17
    assert full["materials"][0]["photon_transfer"][11][0][0] != -.17
    with pytest.raises(ValueError, match=r"\|Pl\| <= P0"):
        study["validate_extensions"](raw, neutron, photon_p11, refine=True)


@pytest.mark.parametrize("order", [2, 4, 9, 11])
def test_refined_models_use_p9_neutrons_and_pad_for_p11(study, packages, refined_packages, order):
    raw, neutron, photon, full = refined_packages
    master = study["validate_extensions"](raw, neutron, photon, refine=True)
    model = study["photon_materials"](master, neutron, photon, order, refine=True)
    basis = max(9, order)
    assert model["order"] == basis
    if order != 11:
        assert model == study["photon_materials"](master, neutron, packages[2], order)
    for data, original in zip(model["materials"], full["materials"]):
        for key in ("neutron_total", "neutron_excess", "photon_total", "photon_excess", "prompt_production"):
            assert data[key] == original[key]
        assert np.shape(data["neutron_transfer"]) == (basis + 1, 24, 24)
        assert np.shape(data["photon_transfer"]) == (basis + 1, 30, 30)
        assert np.shape(data["prompt_transfer"]) == (basis + 1, 24, 30)
        assert data["neutron_transfer"][:10] == original["neutron_transfer"][:10]
        assert not np.any(data["neutron_transfer"][10:])
        if order == 11:
            assert np.any(original["neutron_transfer"][10:])
        assert data["photon_transfer"][:order + 1] == original["photon_transfer"][:order + 1]
        assert not np.any(data["photon_transfer"][order + 1:])
        assert data["prompt_transfer"][0] == original["prompt_transfer"][0]
        assert not np.any(data["prompt_transfer"][1:])
    with pytest.raises(ValueError, match="in refine mode"):
        study["photon_materials"](master, neutron, photon, 8, refine=True)


def test_refined_aggregate_reports_both_references_and_two_se_scale(study):
    ray_count, seeds = 32768, (9401, 9402, 9403)
    attempts = [mock_attempt(study, photon_order=order, ray_count=ray_count, seed=seed)
                for order in (2, 4, 9, 11) for seed in seeds]
    summary = study["aggregate"](reversed(attempts), ray_count=ray_count, seeds=seeds, refine=True)
    assert summary["expected_attempts"] == summary["recorded_attempts"] == 12
    assert summary["solver_orders"] == {"2": 9, "4": 9, "9": 9, "11": 11}
    assert summary["reference_photon_orders"] == [9, 11]
    pairs = [(2, 9), (4, 9), (2, 11), (4, 11), (9, 11)]
    assert [(a["photon_order"], a["reference_photon_order"]) for a in summary["paired_orders"]] == pairs
    for comparison, (candidate, reference) in zip(summary["paired_orders"], pairs):
        diff = 2*(reference - candidate)
        error = (reference - candidate)/np.sqrt(3)
        reference_mean = 14/3 + 2*(9 - reference)
        channel = comparison["channels"][0]
        assert channel["mean_difference_counts_per_s"] == diff
        assert channel["standard_error_counts_per_s"] == pytest.approx(error)
        assert channel["reference_mean_counts_per_s"] == pytest.approx(reference_mean)
        assert channel["candidate_mean_counts_per_s"] == pytest.approx(reference_mean + diff)
        assert channel["relative_shift"] == pytest.approx(diff/reference_mean)
        assert channel["relative_difference_with_2se"] == pytest.approx((abs(diff) + 2*error)/reference_mean)
        for idx in (1, 2):
            assert comparison["channels"][idx]["reference_mean_counts_per_s"] <= 0
            assert comparison["channels"][idx]["relative_shift"] is None
            assert comparison["channels"][idx]["relative_difference_with_2se"] is None

    single = study["aggregate"]([a for a in attempts if a["seed"] == 9403],
                                ray_count=ray_count, seeds=(9403,), refine=True)
    for pair in single["paired_orders"]:
        channel = pair["channels"][0]
        assert channel["relative_shift"] is not None
        assert channel["standard_error_counts_per_s"] is None
        assert channel["relative_difference_with_2se"] is None

    p11 = next(a for a in attempts if a["photon_order"] == 11)
    with pytest.raises(ValueError, match="unexpected or duplicate attempt"):
        study["aggregate"]([dict(p11, order=9)], ray_count=ray_count, seeds=seeds, refine=True)


def test_refined_aggregate_nulls_only_affected_pairs(study):
    ray_count, seeds = 32768, (9401, 9402, 9403)
    attempts = [mock_attempt(study, photon_order=order, ray_count=ray_count, seed=seed,
                             converged=(order, seed) != (2, 9402))
                for order in (2, 4, 9, 11) for seed in seeds if (order, seed) != (11, 9403)]
    summary = study["aggregate"](attempts, ray_count=ray_count, seeds=seeds, refine=True)
    assert summary["recorded_attempts"] == 11 and summary["failed_attempts"] == 1
    expected = [([9402], []), ([], []), ([9402], [9403]), ([], [9403]), ([], [9403])]
    for comparison, (failed, missing) in zip(summary["paired_orders"], expected):
        assert comparison["failed_seeds"] == failed and comparison["missing_seeds"] == missing
        channel = comparison["channels"][0]
        if failed or missing:
            for key in ("mean_difference_counts_per_s", "standard_error_counts_per_s",
                        "relative_shift", "relative_difference_with_2se"):
                assert channel[key] is None
        else:
            assert channel["mean_difference_counts_per_s"] == 10
    assert summary["paired_orders"][0]["channels"][0]["reference_mean_counts_per_s"] == pytest.approx(14/3)
    assert summary["paired_orders"][-1]["channels"][0]["reference_mean_counts_per_s"] is None


def test_refined_cli_default_schedule_and_outputs(study, refined_packages, tmp_path, monkeypatch):
    raw, neutron, photon, _ = refined_packages
    master_path, neutron_path, photon_path = (tmp_path / name for name in ("p7.json", "n.json", "p.json"))
    master_path.write_bytes(raw)
    neutron_path.write_text(json.dumps(neutron))
    photon_path.write_text(json.dumps(photon))
    output = tmp_path / "output"

    def run_case(master_bytes, n, p, *, refine, **options):
        assert master_bytes == raw and n == neutron and p == photon and refine is True
        return mock_attempt(study, **options)

    monkeypatch.setitem(study["main"].__globals__, "run_case", run_case)
    monkeypatch.setattr(sys, "argv",
                        [str(EXAMPLE), str(master_path), str(neutron_path), str(photon_path), str(output), "--refine"])
    study["main"]()
    attempts = [json.loads(line) for line in (output / "attempts.jsonl").read_text().splitlines()]
    assert [(a["photon_order"], a["order"], a["ray_count"], a["seed"]) for a in attempts] == [
        (order, max(9, order), 32768, seed) for order in (2, 4, 9, 11) for seed in range(9401, 9409)]
    with (output / "rates.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 32*8 and all(int(row["order"]) == max(9, int(row["photon_order"])) for row in rows)
    summary = json.loads((output / "summary.json").read_text())
    assert summary["expected_attempts"] == 32
    assert summary["photon_extension_sha256"] == hashlib.sha256(photon_path.read_bytes()).hexdigest()


def test_native_p11_refinement_smoke(study, refined_packages):
    raw, neutron, photon, _ = refined_packages
    attempt = study["run_case"](raw, neutron, photon, photon_order=11, ray_count=512, seed=9402, refine=True)
    assert attempt["converged"] and attempt["iterations"] > 0 and attempt["residual"] <= 1e-13
    assert (attempt["order"], attempt["photon_order"]) == (11, 11)
    assert all(row["direct_counts_per_s"] == 0 for row in attempt["rates"])
    assert all(row["total_counts_per_s"] > 0 for row in attempt["rates"])
    assert all(abs(error) < 1e-12 for error in attempt["broadband_minus_bands_counts_per_s"].values())
