#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Compare forward P5 and P7 camera stability across paired chord sets."""

import argparse
import csv
import hashlib
import json
import re
import runpy
from pathlib import Path
from time import perf_counter

import numpy as np
import pyalea


HERE = Path(__file__).resolve().parent
ANGULAR = runpy.run_path(str(HERE / "camera_angular.py"))
D039C = ANGULAR["D039C"]
CHANNELS = ANGULAR["CHANNELS"]
ORDERS = (5, 7)
DEFAULT_RAYS = (8192, 16384)
MAX_ITERATIONS = 500
COSINE_BINS = 16
DIRECTION_AZIMUTHS = 32
NONCONVERGENCE = re.compile(r"detector_response forward solve did not converge after (\d+) iterations")
RATE_FIELDS = ("order", "ray_count", "seed", "converged", "iterations", "residual",
               "view", "species", "low_mev", "high_mev",
               "direct_counts_per_s", "scattered_counts_per_s", "total_counts_per_s")


def run_case(master, *, order, ray_count, seed):
    """Run one forward case and return a JSON-serializable attempt."""
    if type(order) is not int or order not in ORDERS:
        raise ValueError(f"order must be one of {ORDERS}")
    if type(ray_count) is not int or ray_count < 1:
        raise ValueError("ray_count must be a positive integer")
    if type(seed) is not int or not 0 <= seed <= D039C["SEED_MASK"]:
        raise ValueError("seed must be an unsigned 64-bit integer")
    start = perf_counter()
    ANGULAR["validate_master"](master)
    data = ANGULAR["truncate_materials"](master, order)
    system, base = runpy.run_path(str(HERE / "03_random_ray_camera.py"))["camera"]()
    config = ANGULAR["camera_config"](base, data, ray_count, COSINE_BINS, DIRECTION_AZIMUTHS, MAX_ITERATIONS)
    return solve_forward(system, config, seed=seed, channels=CHANNELS, started=start)


def solve_forward(system, config, *, seed, channels, started):
    """Score one forward case and keep explicit nonconvergence in its attempt."""
    config = dict(config, mode="forward", options=dict(config["options"], seed=seed))
    order, ray_count = config["order"], config["options"]["ray_count"]
    volumes = np.stack([detector["volumes"] for detector in config["detectors"]])
    direct_green = pyalea.direct_green(system, config)
    direct = (direct_green * volumes[:, :, None] * config["source"]).sum(axis=(1, 2))
    if not np.isfinite(direct).all():
        raise RuntimeError(f"P{order}, {ray_count} chords, seed {seed}: nonfinite direct rates")

    forward = None
    residual = None
    error = None
    try:
        result = pyalea.detector_response(system, config)
    except RuntimeError as exc:
        match = NONCONVERGENCE.fullmatch(str(exc))
        if match is None:
            raise
        converged = False
        iterations = int(match[1])
        error = str(exc)
    else:
        # The forward report is shared across the detector rows.
        report = result["reports"][0]["forward"]
        converged, iterations = report["converged"], report["iterations"]
        residual = report.get("residual")
        if type(converged) is not bool or type(iterations) is not int or iterations < int(converged):
            raise RuntimeError(f"P{order}, {ray_count} chords, seed {seed}: invalid forward report")
        if residual is not None:
            if not np.isfinite(residual):
                raise RuntimeError(f"P{order}, {ray_count} chords, seed {seed}: nonfinite forward residual")
            residual = float(residual)
        if converged:
            forward = np.asarray(result["rates"], dtype=float)
            if forward.shape != direct.shape or not np.isfinite(forward).all():
                raise RuntimeError(f"P{order}, {ray_count} chords, seed {seed}: invalid forward rates")
        else:
            error = f"detector_response forward solve did not converge after {iterations} iterations"

    scattered = forward - direct if converged else [None]*len(channels)
    if converged and not np.isfinite(scattered).all():
        raise RuntimeError(f"P{order}, {ray_count} chords, seed {seed}: nonfinite scattered rates")
    rates = [
        dict(view=view, species=species, low_mev=low, high_mev=high,
             direct_counts_per_s=float(direct[i]),
             scattered_counts_per_s=float(scattered[i]) if converged else None,
             total_counts_per_s=float(forward[i]) if converged else None)
        for i, (view, species, low, high) in enumerate(channels)
    ]
    return dict(order=order, ray_count=ray_count, seed=seed, converged=converged,
                iterations=iterations, residual=residual, error=error,
                elapsed_seconds=perf_counter() - started, rates=rates)


def paired_comparison(by_case, seeds, case, reference, channels=CHANNELS):
    missing_seeds, failed_seeds, differences = [], [], []
    for seed in seeds:
        left, right = (by_case.get((*key, seed)) for key in (case, reference))
        if any(attempt is not None and not attempt["converged"] for attempt in (left, right)):
            failed_seeds.append(seed)
        if left is None or right is None:
            missing_seeds.append(seed)
        elif left["converged"] and right["converged"]:
            differences.append(left["scattered"] - right["scattered"])
    complete = not missing_seeds and not failed_seeds
    mean = np.mean(differences, axis=0) if complete else [None]*len(channels)
    error = (np.std(differences, ddof=1, axis=0) / np.sqrt(len(seeds))
             if complete and len(seeds) > 1 else [None]*len(channels))
    return dict(
        order=case[0], ray_count=case[1], reference_order=reference[0], reference_ray_count=reference[1],
        expected_pairs=len(seeds), successful_pairs=len(differences),
        missing_seeds=missing_seeds, failed_seeds=failed_seeds,
        channels=[
            dict(view=view, species=species, low_mev=low, high_mev=high,
                 mean_difference_counts_per_s=None if value is None else float(value),
                 standard_error_counts_per_s=None if se is None else float(se))
            for (view, species, low, high), value, se in zip(channels, mean, error)
        ],
    )


def aggregate(attempts, *, ray_counts, seeds):
    """Join attempts by order, chord count and seed and summarize scattered differences."""
    summary = aggregate_cases(attempts, ray_counts=ray_counts, seeds=seeds, orders=ORDERS,
                              channels=CHANNELS, order_pairs=((5, 7),))
    summary["paired_order_difference"] = "P5 minus P7 at the same chord count"
    return summary


def aggregate_cases(attempts, *, ray_counts, seeds, orders, channels, order_pairs):
    """Summarize same-seed order and chord-count pairs for a set of channels."""
    ray_counts = tuple(ray_counts)
    seeds = tuple(seeds)
    if (not ray_counts or len(set(ray_counts)) != len(ray_counts)
            or any(type(count) is not int or count < 1 for count in ray_counts)):
        raise ValueError("ray_counts must contain distinct positive integers")
    if (not seeds or len(set(seeds)) != len(seeds)
            or any(type(seed) is not int or not 0 <= seed <= D039C["SEED_MASK"] for seed in seeds)):
        raise ValueError("seeds must contain distinct unsigned 64-bit integers")
    expected = {(order, ray_count, seed) for order in orders for ray_count in ray_counts for seed in seeds}
    by_case = {}
    for attempt in attempts:
        key = (attempt["order"], attempt["ray_count"], attempt["seed"])
        if key not in expected or key in by_case:
            raise ValueError(f"unexpected or duplicate attempt {key}")
        rates = attempt["rates"]
        labels = tuple((row["view"], row["species"], row["low_mev"], row["high_mev"]) for row in rates)
        if labels != channels:
            raise ValueError(f"unexpected rate channels for attempt {key}")
        scattered = None
        if attempt["converged"]:
            scattered = np.asarray([row["scattered_counts_per_s"] for row in rates], dtype=float)
            if not np.isfinite(scattered).all():
                raise ValueError(f"nonfinite scattered rates for attempt {key}")
        by_case[key] = dict(converged=attempt["converged"], scattered=scattered)

    largest = max(ray_counts)
    return dict(
        orders=list(orders), ray_counts=list(ray_counts), seeds=list(seeds),
        expected_attempts=len(expected), recorded_attempts=len(by_case),
        failed_attempts=sum(not attempt["converged"] for attempt in by_case.values()),
        mode="forward", max_iterations=MAX_ITERATIONS, tolerance=1e-13,
        cosine_bins=COSINE_BINS, direction_azimuths=DIRECTION_AZIMUTHS,
        paired_orders=[
            paired_comparison(by_case, seeds, (left, count), (right, count), channels)
            for count in ray_counts for left, right in order_pairs
        ],
        paired_ray_difference="chord count minus largest chord count at the same order",
        paired_ray_counts=[
            paired_comparison(by_case, seeds, (order, count), (order, largest), channels)
            for order in orders for count in ray_counts if count != largest
        ],
    )


def write_attempts(cases, attempts_path, rates_path):
    """Write each attempt as it completes and return the collected records."""
    attempts = []
    with attempts_path.open("w", encoding="utf-8") as log, rates_path.open(
            "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=RATE_FIELDS)
        writer.writeheader()
        for attempt in cases:
            attempts.append(attempt)
            log.write(json.dumps(attempt, allow_nan=False) + "\n")
            log.flush()
            fields = {key: attempt[key] for key in RATE_FIELDS[:6]}
            writer.writerows(dict(fields, **row) for row in attempt["rates"])
            stream.flush()
    return attempts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("master", type=Path, help="low16 P7 material package")
    parser.add_argument("directory", type=Path, help="output directory")
    parser.add_argument("--rays", nargs="+", type=D039C["positive_int"], default=DEFAULT_RAYS,
                        help="chords per set (default: 8192 16384)")
    parser.add_argument("--sets", type=D039C["positive_int"], default=8, help="paired chord sets per case")
    parser.add_argument("--seed", type=int, default=D039C["FIRST_SEED"], help="first of the consecutive seeds")
    args = parser.parse_args()
    if not 0 <= args.seed <= D039C["SEED_MASK"]:
        parser.error("--seed must be an unsigned 64-bit integer")
    if len(set(args.rays)) != len(args.rays):
        parser.error("--rays must contain distinct chord counts")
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
        cases = (run_case(master, order=order, ray_count=ray_count, seed=seed)
                 for ray_count in args.rays for order in ORDERS for seed in seeds)
        attempts = write_attempts(cases, attempts_path, rates_path)
        summary = aggregate(attempts, ray_counts=args.rays, seeds=seeds)
        summary.update(master_file=args.master.name, master_sha256=hashlib.sha256(raw).hexdigest(),
                       material_metadata=master["metadata"], elapsed_seconds=perf_counter() - start,
                       libalea=pyalea.version())
        summary_path.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    except (OSError, ValueError, RuntimeError, OverflowError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    print(f"Recorded {len(attempts)} attempts ({summary['failed_attempts']} failed) in {args.directory}")


if __name__ == "__main__":
    main()
