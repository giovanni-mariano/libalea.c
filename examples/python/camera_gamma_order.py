#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Isolate the angular transfer blocks that affect the camera gamma rates."""

import argparse
import csv
import hashlib
import json
import runpy
from pathlib import Path
from time import perf_counter

import numpy as np
import pyalea


HERE = Path(__file__).resolve().parent
STABILITY = runpy.run_path(str(HERE / "camera_stability.py"))
ANGULAR = STABILITY["ANGULAR"]
D039C = STABILITY["D039C"]
VIEWS = ANGULAR["VIEWS"]
MEASURED_BINS_MEV = ((0.1, 0.5), (0.5, 2), (2, 20), (0.1, 20))
CHANNELS = tuple((view, "photon", low, high) for view in VIEWS for low, high in MEASURED_BINS_MEV)
LONE_CASES = ("neutron", "prompt", "photon")
CASES = ("isotropic", *LONE_CASES, "full")
DEFAULT_RAY_COUNT = 16384
RATE_FIELDS = ("case", *STABILITY["RATE_FIELDS"])
ATTEMPT_FIELDS = ("case", "order", "ray_count", "seed", "converged", "iterations", "residual")


def case_materials(master, case):
    """Keep the P7 shape and zero high moments in the selected transfer blocks."""
    if case not in CASES:
        raise ValueError(f"case must be one of {CASES}")
    data = ANGULAR["truncate_materials"](master, 7)
    if case != "full":
        for material in data["materials"]:
            for key in ANGULAR["TRANSFER_KEYS"]:
                if key != f"{case}_transfer":
                    material[key][1:] = np.zeros_like(material[key][1:]).tolist()
    return data


def camera_config(base, data, ray_count):
    config = ANGULAR["camera_config"](base, data, ray_count, STABILITY["COSINE_BINS"],
                                      STABILITY["DIRECTION_AZIMUTHS"], STABILITY["MAX_ITERATIONS"])
    neutron_groups = config["neutron_groups"]
    edges = data["photon_edges_mev"]
    apertures = [detector for detector, channel in zip(config["detectors"], ANGULAR["CHANNELS"])
                 if channel[1] == "photon"]
    config["detectors"] = [
        dict(aperture, response=[0]*neutron_groups + [int(a <= high and b >= low) for a, b in zip(edges, edges[1:])])
        for aperture in apertures for low, high in MEASURED_BINS_MEV
    ]
    return config


def check_rates(attempt):
    """Return converged gamma totals and the signed closure residual by view."""
    label = f"{attempt['case']}, seed {attempt['seed']}"
    rows = attempt["rates"]
    channels = tuple((row["view"], row["species"], row["low_mev"], row["high_mev"]) for row in rows)
    if channels != CHANNELS:
        raise ValueError(f"{label}: unexpected rate channels")
    if any(row["direct_counts_per_s"] != 0 for row in rows):
        raise RuntimeError(f"{label}: expected zero direct gamma rates")
    if type(attempt["converged"]) is not bool:
        raise ValueError(f"{label}: expected a boolean convergence status")
    if not attempt["converged"]:
        return None, dict.fromkeys(VIEWS)
    totals = np.asarray([row["total_counts_per_s"] for row in rows], dtype=float)
    scattered = np.asarray([row["scattered_counts_per_s"] for row in rows], dtype=float)
    if not (np.isfinite(totals).all() and np.array_equal(totals, scattered)):
        raise RuntimeError(f"{label}: expected finite, equal total and scattered gamma rates")
    closure = {}
    for view, bands in zip(VIEWS, totals.reshape(len(VIEWS), len(MEASURED_BINS_MEV))):
        subtotal, broadband = bands[:-1].sum(), bands[-1]
        if not np.isclose(subtotal, broadband, rtol=D039C["RECIPROCITY_RTOL"], atol=D039C["RECIPROCITY_ATOL"]):
            raise RuntimeError(f"{label}, {view}: gamma broadband {broadband:.16g} and "
                               f"sum of bands {subtotal:.16g} counts/s differ")
        closure[view] = float(broadband - subtotal)
    return totals, closure


def run_case(master, *, case, ray_count, seed):
    """Run one forward gamma case and return a JSON-serializable attempt."""
    if type(ray_count) is not int or ray_count < 1:
        raise ValueError("ray_count must be a positive integer")
    if type(seed) is not int or not 0 <= seed <= D039C["SEED_MASK"]:
        raise ValueError("seed must be an unsigned 64-bit integer")
    start = perf_counter()
    ANGULAR["validate_master"](master)
    data = case_materials(master, case)
    system, base = runpy.run_path(str(HERE / "03_random_ray_camera.py"))["camera"]()
    config = camera_config(base, data, ray_count)
    attempt = STABILITY["solve_forward"](system, config, seed=seed, channels=CHANNELS, started=start)
    attempt["case"] = case
    _, closure = check_rates(attempt)
    attempt["broadband_minus_bands_counts_per_s"] = closure
    return attempt


def effect_summary(effect, by_case, seeds):
    required = CASES if effect == "interaction" else ("isotropic", effect)
    missing, failed, differences, per_seed = [], [], [], []
    for seed in seeds:
        keys = [(case, seed) for case in required]
        seed_missing = any(key not in by_case for key in keys)
        seed_failed = any(by_case[key] is None for key in keys if key in by_case)
        if seed_missing:
            missing.append(seed)
        if seed_failed:
            failed.append(seed)
        delta = None
        if not (seed_missing or seed_failed):
            baseline = by_case["isotropic", seed]
            if effect == "interaction":
                lone_changes = [by_case[case, seed] - baseline for case in LONE_CASES]
                delta = (by_case["full", seed] - baseline) - np.sum(lone_changes, axis=0)
            else:
                delta = by_case[effect, seed] - baseline
            differences.append(delta)
        per_seed.append(dict(seed=seed, difference_counts_per_s=None if delta is None else delta.tolist()))
    complete = not missing and not failed
    mean = np.mean(differences, axis=0).tolist() if complete else [None]*len(CHANNELS)
    error = ((np.std(differences, axis=0, ddof=1) / np.sqrt(len(seeds))).tolist()
             if complete and len(seeds) > 1 else [None]*len(CHANNELS))
    return dict(
        required_cases=list(required), expected_pairs=len(seeds), successful_pairs=len(differences),
        missing_seeds=missing, failed_seeds=failed, seed_differences=per_seed,
        channels=[
            dict(view=view, species=species, low_mev=low, high_mev=high, mean_difference_counts_per_s=value,
                 standard_error_counts_per_s=se)
            for (view, species, low, high), value, se in zip(CHANNELS, mean, error)
        ],
    )


def aggregate(attempts, *, ray_count, seeds):
    """Pair gamma effects by seed and summarize them using all expected pairs."""
    if type(ray_count) is not int or ray_count < 1:
        raise ValueError("ray_count must be a positive integer")
    seeds = tuple(seeds)
    if (not seeds or any(type(seed) is not int or not 0 <= seed <= D039C["SEED_MASK"] for seed in seeds)
            or len(set(seeds)) != len(seeds)):
        raise ValueError("seeds must contain distinct unsigned 64-bit integers")
    expected = {(case, seed) for case in CASES for seed in seeds}
    by_case = {}
    max_closure = None
    for attempt in attempts:
        key = (attempt["case"], attempt["seed"])
        if (key not in expected or key in by_case or attempt["order"] != 7
                or attempt["ray_count"] != ray_count):
            raise ValueError(f"unexpected or duplicate attempt {key}")
        totals, closure = check_rates(attempt)
        by_case[key] = totals
        if totals is not None:
            error = max(abs(value) for value in closure.values())
            max_closure = error if max_closure is None else max(max_closure, error)
    return dict(
        cases=list(CASES), order=7, ray_count=ray_count, seeds=list(seeds),
        expected_attempts=len(expected), recorded_attempts=len(by_case),
        failed_attempts=sum(value is None for value in by_case.values()),
        mode="forward", max_iterations=STABILITY["MAX_ITERATIONS"], tolerance=1e-13,
        cosine_bins=STABILITY["COSINE_BINS"], direction_azimuths=STABILITY["DIRECTION_AZIMUTHS"],
        source_energy_mev=D039C["DT_ENERGY"], source_emission_per_s=D039C["EMISSION"],
        max_abs_broadband_error_counts_per_s=max_closure,
        effects={effect: effect_summary(effect, by_case, seeds) for effect in ("full", *LONE_CASES, "interaction")},
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("master", type=Path, help="low16 P7 material package")
    parser.add_argument("directory", type=Path, help="output directory")
    parser.add_argument("--ray-count", type=D039C["positive_int"], default=DEFAULT_RAY_COUNT, help="chords per set")
    parser.add_argument("--sets", type=D039C["positive_int"], default=8, help="paired chord sets per case")
    parser.add_argument("--seed", type=int, default=D039C["FIRST_SEED"], help="first of the consecutive seeds")
    args = parser.parse_args()
    if not 0 <= args.seed <= D039C["SEED_MASK"]:
        parser.error("--seed must be an unsigned 64-bit integer")
    try:
        attempts_path = args.directory / "attempts.jsonl"
        rates_path = args.directory / "rates.csv"
        summary_path = args.directory / "summary.json"
        if any(path.resolve() == args.master.resolve() for path in (attempts_path, rates_path, summary_path)):
            raise ValueError("an output path would overwrite the master package")
        raw = args.master.read_bytes()
        master = json.loads(raw)
        ANGULAR["validate_master"](master)
        seeds = [(args.seed + i) & D039C["SEED_MASK"] for i in range(args.sets)]
        args.directory.mkdir(parents=True, exist_ok=True)
        start = perf_counter()
        attempts = []
        with attempts_path.open("w", encoding="utf-8") as log, rates_path.open(
                "w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=RATE_FIELDS)
            writer.writeheader()
            for case in CASES:
                for seed in seeds:
                    attempt = run_case(master, case=case, ray_count=args.ray_count, seed=seed)
                    attempts.append(attempt)
                    log.write(json.dumps(attempt, allow_nan=False) + "\n")
                    log.flush()
                    fields = {key: attempt[key] for key in ATTEMPT_FIELDS}
                    writer.writerows(dict(fields, **row) for row in attempt["rates"])
                    stream.flush()
        summary = aggregate(attempts, ray_count=args.ray_count, seeds=seeds)
        summary.update(master_file=args.master.name, master_sha256=hashlib.sha256(raw).hexdigest(),
                       material_metadata=master["metadata"], elapsed_seconds=perf_counter() - start,
                       libalea=pyalea.version())
        summary_path.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    except (OSError, ValueError, RuntimeError, OverflowError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    print(f"Recorded {len(attempts)} attempts ({summary['failed_attempts']} failed) in {args.directory}")


if __name__ == "__main__":
    main()
