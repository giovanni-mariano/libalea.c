#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Compare photon scattering orders with P9 neutron transfer and P0 prompt production."""

import argparse
import csv
import hashlib
import json
import re
import runpy
from copy import deepcopy
from pathlib import Path
from time import perf_counter

import numpy as np
import pyalea


HERE = Path(__file__).resolve().parent
GAMMA = runpy.run_path(str(HERE / "camera_gamma_order.py"))
NEUTRON = runpy.run_path(str(HERE / "camera_neutron_order.py"))
STABILITY = GAMMA["STABILITY"]
D039C = GAMMA["D039C"]
CHANNELS = GAMMA["CHANNELS"]
MASTER_ORDER = NEUTRON["MASTER_ORDER"]
REFERENCE_ORDER = 9
PHOTON_ORDERS = tuple(range(REFERENCE_ORDER + 1))
REFINED_ORDER = 11
REFINED_ORDERS = (2, 4, 9, REFINED_ORDER)
REFINED_PAIRS = ((2, 9), (4, 9), (2, 11), (4, 11), (9, 11))
REFINED_RAY_COUNT = 32768
RATE_FIELDS = ("photon_order", *STABILITY["RATE_FIELDS"])
ATTEMPT_FIELDS = ("photon_order", "order", "ray_count", "seed", "converged", "iterations", "residual")


def make_photon_extension(master_bytes, full_p11, *, refine=False):
    """Verify the full P11 package and copy photon planes 8–9 or 8–11."""
    neutron_extension = NEUTRON["make_extension"](master_bytes, full_p11)
    last_order = REFINED_ORDER if refine else REFERENCE_ORDER
    return dict(
        master_sha256=neutron_extension["master_sha256"],
        photon_transfer=[deepcopy(material["photon_transfer"][MASTER_ORDER + 1:last_order + 1])
                         for material in full_p11["materials"]],
    )


def validate_extensions(master_bytes, neutron_extension, photon_extension, *, refine=False):
    """Check both extensions against the same raw P7 master."""
    master = NEUTRON["validate_extension"](master_bytes, neutron_extension)
    if not isinstance(photon_extension, dict) or set(photon_extension) != {"master_sha256", "photon_transfer"}:
        raise ValueError("photon extension must contain master_sha256 and photon_transfer")
    digest = photon_extension["master_sha256"]
    if not isinstance(digest, str) or re.fullmatch(r"[a-fA-F0-9]{64}", digest) is None:
        raise ValueError("photon extension.master_sha256 must be a 64-digit hexadecimal digest")
    if digest.lower() != hashlib.sha256(master_bytes).hexdigest():
        raise ValueError("photon extension.master_sha256 does not match the P7 master bytes")
    blocks = photon_extension["photon_transfer"]
    if not isinstance(blocks, list) or len(blocks) != 2:
        raise ValueError("photon extension.photon_transfer must contain panel then collimator")
    photon_groups = len(master["photon_edges_mev"]) - 1
    last_order = REFINED_ORDER if refine else REFERENCE_ORDER
    shape = (last_order - MASTER_ORDER, photon_groups, photon_groups)
    for name, block, material in zip(D039C["MATERIAL_ORDER"], blocks, master["materials"]):
        label = f"photon extension {name}.photon_transfer"
        values = np.asarray(block, dtype=object)
        if values.shape != shape or not all(type(value) in (int, float) for value in values.flat):
            raise ValueError(f"{label} must be a finite numeric array of shape {shape}")
        values = values.astype(float)
        if not np.isfinite(values).all():
            raise ValueError(f"{label} must be a finite numeric array of shape {shape}")
        if (np.abs(values) > np.asarray(material["photon_transfer"][0])).any():
            raise ValueError(f"{label} requires |Pl| <= P0")
    return master


def photon_materials(master, neutron_extension, photon_extension, photon_order, *, refine=False):
    """Keep neutron transfer at P9 and prompt production at P0 on the selected solver basis."""
    orders = REFINED_ORDERS if refine else PHOTON_ORDERS
    if type(photon_order) is not int or photon_order not in orders:
        if refine:
            raise ValueError("photon_order must be one of 2, 4, 9 and 11 in refine mode")
        raise ValueError("photon_order must be an integer from 0 to 9")
    solver_order = max(REFERENCE_ORDER, photon_order)
    data = GAMMA["ANGULAR"]["truncate_materials"](master, MASTER_ORDER)
    data["order"] = solver_order
    for material, neutron, photon in zip(data["materials"], neutron_extension["neutron_transfer"],
                                        photon_extension["photon_transfer"]):
        material["neutron_transfer"].extend(deepcopy(neutron[:REFERENCE_ORDER - MASTER_ORDER]))
        if solver_order > REFERENCE_ORDER:
            material["neutron_transfer"].extend(np.zeros(
                (solver_order - REFERENCE_ORDER, *np.shape(material["neutron_transfer"][0]))).tolist())
        material["photon_transfer"].extend(deepcopy(photon[:solver_order - MASTER_ORDER]))
        omitted = material["photon_transfer"][photon_order + 1:]
        material["photon_transfer"][photon_order + 1:] = np.zeros_like(omitted).tolist()
        material["prompt_transfer"][1:] = np.zeros(
            (solver_order, *np.shape(material["prompt_transfer"][0]))).tolist()
    return data


def run_case(master_bytes, neutron_extension, photon_extension, *, photon_order, ray_count, seed, refine=False):
    """Run one forward photon order and return a JSON-serializable attempt."""
    if type(ray_count) is not int or ray_count < 1:
        raise ValueError("ray_count must be a positive integer")
    if type(seed) is not int or not 0 <= seed <= D039C["SEED_MASK"]:
        raise ValueError("seed must be an unsigned 64-bit integer")
    start = perf_counter()
    master = validate_extensions(master_bytes, neutron_extension, photon_extension, refine=refine)
    data = photon_materials(master, neutron_extension, photon_extension, photon_order, refine=refine)
    system, base = runpy.run_path(str(HERE / "03_random_ray_camera.py"))["camera"]()
    config = GAMMA["camera_config"](base, data, ray_count)
    attempt = STABILITY["solve_forward"](system, config, seed=seed, channels=CHANNELS, started=start)
    attempt["photon_order"] = photon_order
    _, closure = GAMMA["check_rates"](dict(attempt, case=f"photon P{photon_order}"))
    attempt["broadband_minus_bands_counts_per_s"] = closure
    return attempt


def aggregate(attempts, *, ray_count, seeds, refine=False):
    """Compare photon orders using the full set of paired seeds."""
    if type(ray_count) is not int or ray_count < 1:
        raise ValueError("ray_count must be a positive integer")
    seeds = tuple(seeds)
    if (not seeds or any(type(seed) is not int or not 0 <= seed <= D039C["SEED_MASK"] for seed in seeds)
            or len(set(seeds)) != len(seeds)):
        raise ValueError("seeds must contain distinct unsigned 64-bit integers")
    orders = REFINED_ORDERS if refine else PHOTON_ORDERS
    pairs = REFINED_PAIRS if refine else tuple((order, REFERENCE_ORDER) for order in orders)
    expected = {(order, ray_count, seed) for order in orders for seed in seeds}
    by_case = {}
    max_closure = None
    for attempt in attempts:
        order = attempt["photon_order"]
        key = (order, attempt["ray_count"], attempt["seed"])
        if (type(order) is not int or key not in expected or key in by_case
                or attempt["order"] != max(REFERENCE_ORDER, order)):
            raise ValueError(f"unexpected or duplicate attempt {key}")
        totals, closure = GAMMA["check_rates"](dict(attempt, case=f"photon P{order}"))
        by_case[key] = dict(converged=attempt["converged"], scattered=totals)
        if totals is not None:
            error = max(abs(value) for value in closure.values())
            max_closure = error if max_closure is None else max(max_closure, error)

    means = {}
    for order in orders:
        attempts_for_order = [by_case.get((order, ray_count, seed)) for seed in seeds]
        if all(attempt is not None and attempt["converged"] for attempt in attempts_for_order):
            means[order] = np.mean([attempt["scattered"] for attempt in attempts_for_order], axis=0).tolist()
        else:
            means[order] = [None]*len(CHANNELS)

    comparisons = []
    for order, reference_order in pairs:
        comparison = STABILITY["paired_comparison"](
            by_case, seeds, (order, ray_count), (reference_order, ray_count), CHANNELS)
        comparison["photon_order"] = comparison.pop("order")
        comparison["reference_photon_order"] = comparison.pop("reference_order")
        for channel, candidate, reference in zip(comparison["channels"], means[order], means[reference_order]):
            difference = channel["mean_difference_counts_per_s"]
            valid_shift = difference is not None and reference is not None and reference > 0
            if refine:
                error = channel["standard_error_counts_per_s"]
                channel.update(
                    candidate_mean_counts_per_s=candidate, reference_mean_counts_per_s=reference,
                    relative_shift=difference / reference if valid_shift else None,
                    relative_difference_with_2se=(abs(difference) + 2 * error) / reference
                    if valid_shift and error is not None else None,
                )
            else:
                channel.update(candidate_mean_counts_per_s=candidate, p9_mean_counts_per_s=reference,
                               relative_shift=difference / reference if valid_shift else None)
        comparisons.append(comparison)
    basis = (dict(solver_orders={str(order): max(REFERENCE_ORDER, order) for order in orders},
                  reference_photon_orders=[REFERENCE_ORDER, REFINED_ORDER])
             if refine else dict(order=REFERENCE_ORDER, reference_photon_order=REFERENCE_ORDER))
    return dict(
        photon_orders=list(orders), **basis,
        neutron_order=REFERENCE_ORDER, prompt_order=0, ray_count=ray_count, seeds=list(seeds),
        expected_attempts=len(expected), recorded_attempts=len(by_case),
        failed_attempts=sum(not attempt["converged"] for attempt in by_case.values()),
        mode="forward", max_iterations=STABILITY["MAX_ITERATIONS"], tolerance=1e-13,
        cosine_bins=STABILITY["COSINE_BINS"], direction_azimuths=STABILITY["DIRECTION_AZIMUTHS"],
        source_energy_mev=D039C["DT_ENERGY"], source_emission_per_s=D039C["EMISSION"],
        max_abs_broadband_error_counts_per_s=max_closure, paired_orders=comparisons,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("master", type=Path, help="low16 P7 material package")
    parser.add_argument("neutron_extension", type=Path, help="neutron transfer planes 8–11")
    parser.add_argument("photon_extension", type=Path, help="photon transfer planes 8–9 (8–11 with --refine)")
    parser.add_argument("directory", type=Path, help="output directory")
    parser.add_argument("--refine", action="store_true", help="compare photon orders P2, P4, P9 and P11")
    parser.add_argument("--ray-count", type=D039C["positive_int"],
                        help="chords per set (default: 16384, or 32768 with --refine)")
    parser.add_argument("--sets", type=D039C["positive_int"], default=8, help="paired chord sets per photon order")
    parser.add_argument("--seed", type=int, default=D039C["FIRST_SEED"], help="first of the consecutive seeds")
    args = parser.parse_args()
    if not 0 <= args.seed <= D039C["SEED_MASK"]:
        parser.error("--seed must be an unsigned 64-bit integer")
    ray_count = args.ray_count or (REFINED_RAY_COUNT if args.refine else GAMMA["DEFAULT_RAY_COUNT"])
    orders = REFINED_ORDERS if args.refine else PHOTON_ORDERS
    refine_option = {"refine": True} if args.refine else {}
    try:
        attempts_path = args.directory / "attempts.jsonl"
        rates_path = args.directory / "rates.csv"
        summary_path = args.directory / "summary.json"
        inputs = (args.master, args.neutron_extension, args.photon_extension)
        if {path.resolve() for path in inputs} & {path.resolve() for path in (attempts_path, rates_path, summary_path)}:
            raise ValueError("an output path would overwrite an input package")
        raw, neutron_raw, photon_raw = (path.read_bytes() for path in inputs)
        neutron_extension, photon_extension = json.loads(neutron_raw), json.loads(photon_raw)
        master = validate_extensions(raw, neutron_extension, photon_extension, refine=args.refine)
        seeds = [(args.seed + i) & D039C["SEED_MASK"] for i in range(args.sets)]
        args.directory.mkdir(parents=True, exist_ok=True)
        start = perf_counter()
        attempts = []
        with attempts_path.open("w", encoding="utf-8") as log, rates_path.open(
                "w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=RATE_FIELDS)
            writer.writeheader()
            for order in orders:
                for seed in seeds:
                    attempt = run_case(raw, neutron_extension, photon_extension,
                                       photon_order=order, ray_count=ray_count, seed=seed, **refine_option)
                    attempts.append(attempt)
                    log.write(json.dumps(attempt, allow_nan=False) + "\n")
                    log.flush()
                    fields = {key: attempt[key] for key in ATTEMPT_FIELDS}
                    writer.writerows(dict(fields, **row) for row in attempt["rates"])
                    stream.flush()
        summary = aggregate(attempts, ray_count=ray_count, seeds=seeds, refine=args.refine)
        summary.update(master_file=args.master.name, master_sha256=hashlib.sha256(raw).hexdigest(),
                       neutron_extension_file=args.neutron_extension.name,
                       neutron_extension_sha256=hashlib.sha256(neutron_raw).hexdigest(),
                       photon_extension_file=args.photon_extension.name,
                       photon_extension_sha256=hashlib.sha256(photon_raw).hexdigest(),
                       material_metadata=master["metadata"], elapsed_seconds=perf_counter() - start,
                       libalea=pyalea.version())
        summary_path.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    except (OSError, ValueError, RuntimeError, OverflowError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    print(f"Recorded {len(attempts)} attempts ({summary['failed_attempts']} failed) in {args.directory}")


if __name__ == "__main__":
    main()
