#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Compare neutron-only P7, P9 and P11 camera rates on paired chord sets."""

import argparse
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
STABILITY = runpy.run_path(str(HERE / "camera_stability.py"))
ANGULAR = STABILITY["ANGULAR"]
D039C = STABILITY["D039C"]
CHANNELS = tuple(channel for channel in ANGULAR["CHANNELS"] if channel[1] == "neutron")
ORDERS = (7, 9, 11)
DEFAULT_RAYS = (16384, 32768)
MASTER_ORDER = 7
EXTENDED_ORDER = 11
EXTENSION_PLANES = EXTENDED_ORDER - MASTER_ORDER
INERT_PHOTON_EDGES = (20, 0.1)


def validate_higher_planes(planes, p0, label):
    p0 = np.asarray(p0, dtype=float)
    shape = (EXTENSION_PLANES, *p0.shape)
    values = np.asarray(planes, dtype=object)
    if values.shape != shape or not all(type(value) in (int, float) for value in values.flat):
        raise ValueError(f"{label} must be a finite numeric array of shape {shape}")
    values = values.astype(float)
    if not np.isfinite(values).all():
        raise ValueError(f"{label} must be a finite numeric array of shape {shape}")
    if (np.abs(values) > p0).any():
        raise ValueError(f"{label} requires |Pl| <= P0")


def make_extension(master_bytes, full_p11):
    """Extract planes 8–11 from a full P11 package matching the raw P7 master."""
    master = json.loads(master_bytes)
    ANGULAR["validate_master"](master)
    if (not isinstance(full_p11, dict) or type(full_p11.get("order")) is not int
            or full_p11["order"] != EXTENDED_ORDER):
        raise ValueError("the full package must use order 11 (P11)")
    if full_p11.get("metadata") != master["metadata"]:
        raise ValueError("full P11 metadata must match the P7 master exactly")
    metadata = master["metadata"]
    if metadata.get("samples_per_energy") != 4 or metadata.get("source_neutron_samples") != 1024:
        raise ValueError("extension generation requires 4 draws and 1024 source neutron draws")

    materials = full_p11.get("materials")
    if not isinstance(materials, list) or len(materials) != 2:
        raise ValueError("full P11 materials must contain panel then collimator")
    truncated = dict(full_p11, order=MASTER_ORDER, materials=[])
    neutron_transfer = []
    for name, material, reference in zip(D039C["MATERIAL_ORDER"], materials, master["materials"]):
        if not isinstance(material, dict):
            raise ValueError(f"{name} P11 material must be an object")
        lower = dict(material)
        for key in ANGULAR["TRANSFER_KEYS"]:
            transfer = material.get(key)
            if not isinstance(transfer, list) or len(transfer) != EXTENDED_ORDER + 1:
                raise ValueError(f"{name}.{key} must have 12 moment planes in the full P11 package")
            lower[key] = transfer[:MASTER_ORDER + 1]
            validate_higher_planes(transfer[MASTER_ORDER + 1:], reference[key][0], f"{name}.{key} planes 8–11")
        truncated["materials"].append(lower)
        neutron_transfer.append(deepcopy(material["neutron_transfer"][MASTER_ORDER + 1:]))
    ANGULAR["validate_master"](truncated)
    if truncated != master:
        raise ValueError("full P11 truncated through plane 7 must match the P7 master exactly")
    return dict(master_sha256=hashlib.sha256(master_bytes).hexdigest(), neutron_transfer=neutron_transfer)


def validate_extension(master_bytes, extension):
    """Check the extension against its exact master bytes and return the P7 package."""
    if not isinstance(extension, dict) or set(extension) != {"master_sha256", "neutron_transfer"}:
        raise ValueError("extension must contain master_sha256 and neutron_transfer")
    digest = extension["master_sha256"]
    if not isinstance(digest, str) or re.fullmatch(r"[a-fA-F0-9]{64}", digest) is None:
        raise ValueError("extension.master_sha256 must be a 64-digit hexadecimal digest")
    if digest.lower() != hashlib.sha256(master_bytes).hexdigest():
        raise ValueError("extension.master_sha256 does not match the P7 master bytes")
    master = json.loads(master_bytes)
    ANGULAR["validate_master"](master)
    blocks = extension["neutron_transfer"]
    if not isinstance(blocks, list) or len(blocks) != 2:
        raise ValueError("extension.neutron_transfer must contain panel then collimator")
    for name, block, material in zip(D039C["MATERIAL_ORDER"], blocks, master["materials"]):
        validate_higher_planes(block, material["neutron_transfer"][0], f"extension {name}.neutron_transfer")
    return master


def neutron_materials(master, extension, order):
    """Construct a neutron comparison model from a validated master and extension."""
    if type(order) is not int or order not in ORDERS:
        raise ValueError(f"order must be one of {ORDERS}")
    n = len(ANGULAR["NEUTRON_EDGES"]) - 1
    materials = []
    for material, higher in zip(master["materials"], extension["neutron_transfer"]):
        materials.append(dict(
            neutron_total=list(material["neutron_total"]),
            neutron_excess=list(material["neutron_excess"]),
            neutron_transfer=deepcopy(material["neutron_transfer"] + higher[:order - MASTER_ORDER]),
            photon_total=[0.0], photon_excess=[0.0], photon_transfer=[[[0.0]] for _ in range(order + 1)],
            prompt_production=[0.0]*n, prompt_transfer=[[[0.0] for _ in range(n)] for _ in range(order + 1)],
        ))
    return dict(order=order, materials=materials, neutron_edges_mev=list(master["neutron_edges_mev"]),
                photon_edges_mev=list(INERT_PHOTON_EDGES))


def run_case(master_bytes, extension, *, order, ray_count, seed):
    """Run one forward neutron case and return a JSON-serializable attempt."""
    if type(ray_count) is not int or ray_count < 1:
        raise ValueError("ray_count must be a positive integer")
    if type(seed) is not int or not 0 <= seed <= D039C["SEED_MASK"]:
        raise ValueError("seed must be an unsigned 64-bit integer")
    start = perf_counter()
    master = validate_extension(master_bytes, extension)
    data = neutron_materials(master, extension, order)
    system, base = runpy.run_path(str(HERE / "03_random_ray_camera.py"))["camera"]()
    config = ANGULAR["camera_config"](base, data, ray_count, STABILITY["COSINE_BINS"],
                                      STABILITY["DIRECTION_AZIMUTHS"], STABILITY["MAX_ITERATIONS"])
    config["detectors"] = [detector for channel, detector in zip(ANGULAR["CHANNELS"], config["detectors"])
                           if channel[1] == "neutron"]
    return STABILITY["solve_forward"](system, config, seed=seed, channels=CHANNELS, started=start)


def aggregate(attempts, *, ray_counts, seeds):
    """Pair P7−P9 and P9−P11 at each chord count and compare chord densities."""
    summary = STABILITY["aggregate_cases"](
        attempts, ray_counts=ray_counts, seeds=seeds, orders=ORDERS,
        channels=CHANNELS, order_pairs=((7, 9), (9, 11)),
    )
    summary["paired_order_difference"] = "P7 minus P9 and P9 minus P11 at the same chord count"
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("master", type=Path, help="low16 P7 material package")
    parser.add_argument("extension", type=Path, help="neutron transfer planes 8–11 for the P7 package")
    parser.add_argument("directory", type=Path, help="output directory")
    parser.add_argument("--rays", nargs="+", type=D039C["positive_int"], default=DEFAULT_RAYS,
                        help="chords per set (default: 16384 32768)")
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
        inputs = {args.master.resolve(), args.extension.resolve()}
        if any(path.resolve() in inputs for path in (attempts_path, rates_path, summary_path)):
            raise ValueError("an output path would overwrite an input package")
        raw = args.master.read_bytes()
        extension_raw = args.extension.read_bytes()
        extension = json.loads(extension_raw)
        master = validate_extension(raw, extension)
        seeds = [(args.seed + i) & D039C["SEED_MASK"] for i in range(args.sets)]
        args.directory.mkdir(parents=True, exist_ok=True)
        start = perf_counter()
        cases = (run_case(raw, extension, order=order, ray_count=count, seed=seed)
                 for count in args.rays for order in ORDERS for seed in seeds)
        attempts = STABILITY["write_attempts"](cases, attempts_path, rates_path)
        summary = aggregate(attempts, ray_counts=args.rays, seeds=seeds)
        summary.update(master_file=args.master.name, master_sha256=hashlib.sha256(raw).hexdigest(),
                       extension_file=args.extension.name, extension_sha256=hashlib.sha256(extension_raw).hexdigest(),
                       material_metadata=master["metadata"], elapsed_seconds=perf_counter() - start,
                       libalea=pyalea.version())
        summary_path.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    except (OSError, ValueError, RuntimeError, OverflowError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    print(f"Recorded {len(attempts)} attempts ({summary['failed_attempts']} failed) in {args.directory}")


if __name__ == "__main__":
    main()
