#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Compare spatial refinement of the D040 camera on paired chord sets."""

import argparse
import csv
import json
import os
import runpy
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import perf_counter

import numpy as np
import pyalea


HERE = Path(__file__).resolve().parent
D040 = runpy.run_path(str(HERE / "camera_solver_benchmark.py"))
D039C = D040["D039C"]
ANGULAR = D040["GAMMA"]["ANGULAR"]
X = runpy.run_path(str(HERE / "03_random_ray_camera.py"))["X"]
INPUTS = tuple(HERE.parents[1] / "plan/d039d" / name
               for name in ("p7.json", "neutron_p11.json", "photon_p11.json"))
REGIONS = {"base": 75, "z2": 147, "x2z2": 291}
AXES_REGIONS = {"base": REGIONS["base"], "z2": REGIONS["z2"], "x2": 147}
ALL_REGIONS = REGIONS | AXES_REGIONS
CHANNELS = tuple(
    (view, species, low, high)
    for view in ANGULAR["VIEWS"]
    for species, bands in (
        ("neutron", ((0.1, 10), (10, 14), (14, 14.2))),
        ("photon", D040["GAMMA"]["MEASURED_BINS_MEV"][:-1]),
    )
    for low, high in bands
)
TOLERANCE = D040["TOLERANCE"]
METRIC_FIELDS = ("level", "seed", "ray_count", "regions", "elapsed_seconds",
                 "peak_rss_bytes", "iterations", "residual")
RATE_FIELDS = (*METRIC_FIELDS, "view", "species", "low_mev", "high_mev",
               "direct_per_s", "total_per_s", "scattered_per_s")


def camera_config(raw, neutron, photon, *, level, ray_count, seed):
    """Keep the D040 transport setup and refine only the 12 metal meshes."""
    regions = ALL_REGIONS[level]
    system, config = D040["camera_config"](raw, neutron, photon, solver="compact",
                                           ray_count=ray_count, seed=seed)
    apertures = {view: detector for (view, _, _, _), detector in
                 zip(D040["CHANNELS"], config["detectors"])}
    n, p = config["neutron_groups"], config["photon_groups"]
    detectors = []
    for view, species, low, high in CHANNELS:
        edges = ANGULAR[f"{species.upper()}_EDGES"]
        mask = [int(a <= high and b >= low) for a, b in zip(edges, edges[1:])]
        response = mask + [0] * p if species == "neutron" else [0] * n + mask
        detectors.append(dict(apertures[view], response=response))
    config["detectors"] = detectors
    if level == "base":
        return system, config

    meshes = config["meshes"]
    # Plasma and vacuum occupy the first two cells. Each slab then has
    # an inner cell and an outer cell, both clipped by the original CSG.
    for slab, (left, right) in enumerate(zip(X, X[1:])):
        x_cuts = [(left + right) / 2] if level in ("x2", "x2z2") else []
        for strip, half_y in enumerate((0.42, 1.2)):
            cell = 2 + 2 * slab + strip
            z_cuts = meshes[cell]["cuts"]
            if level != "x2":
                z_edges = [-1.5, *z_cuts, 1.5]
                z_cuts = [cut for lo, hi in zip(z_edges, z_edges[1:])
                          for cut in ((lo + hi) / 2, hi)][:-1]
            meshes[cell] = dict(kind="box", lo=[left, -half_y, -1.5],
                                hi=[right, half_y, 1.5], cuts=[x_cuts, [], z_cuts],
                                remainder=False)

    # Metal and vacuum rows already carry zero emission and zero active volume.
    extra = regions - REGIONS["base"]
    config["source"] = np.pad(config["source"], ((0, extra), (0, 0)))
    for detector in config["detectors"]:
        detector["volumes"] = np.pad(detector["volumes"], (0, extra))
    return system, config


def run_case(inputs=INPUTS, *, level, ray_count, seed):
    """Run one solve and return a JSON-serializable attempt with rates on success.

    Call in a fresh process for a per-solve peak RSS measurement.
    """
    attempt = dict(level=level, seed=seed, ray_count=ray_count, status="invalid")
    try:
        if level not in ALL_REGIONS:
            raise ValueError(f"unknown spatial level {level!r}")
        if type(ray_count) is not int or ray_count < 1:
            raise ValueError("ray_count must be a positive integer")
        if type(seed) is not int or not 0 <= seed <= D039C["SEED_MASK"]:
            raise ValueError("seed must be an unsigned 64-bit integer")
        raw, neutron, photon = (path.read_bytes() for path in inputs)
        system, config = camera_config(raw, json.loads(neutron), json.loads(photon),
                                       level=level, ray_count=ray_count, seed=seed)
        source = config["source"]
        attempt["regions"] = regions = ALL_REGIONS[level]
        volumes = np.stack([detector["volumes"] for detector in config["detectors"]])
        green = pyalea.direct_green(system, config)
        if green.shape != (len(CHANNELS), *source.shape) or source.shape[0] != regions:
            raise ValueError("unexpected direct Green matrix shape")
        direct = (green * volumes[:, :, None] * source).sum(axis=(1, 2))
        if not np.isfinite(direct).all():
            raise ValueError("nonfinite direct rates")
        attempt["direct_per_s"] = direct.tolist()
        for channel, rate in zip(CHANNELS, direct):
            if channel[1:] == ("neutron", 14, 14.2):
                if rate <= 0:
                    raise ValueError(f"{channel}: expected a positive direct neutron rate")
            elif rate != 0:
                raise ValueError(f"{channel}: expected zero direct rate")

        started = perf_counter()
        try:
            result = pyalea.detector_response(system, config)
        finally:
            attempt["elapsed_seconds"] = perf_counter() - started

        moments = sum(config[f"{species}_groups"] * count for species, count in
                      zip(("neutron", "photon"), D040["MOMENTS_PER_GROUP"]["compact"]))
        if result.get("solver") != "compact" or result.get("moments_per_region") != moments:
            raise ValueError(f"expected Compact with {moments} moments per region")
        report = result["reports"][0]["forward"]
        converged, iterations = report["converged"], report["iterations"]
        if type(converged) is not bool or type(iterations) is not int or iterations < int(converged):
            raise ValueError("invalid forward convergence report")
        attempt["iterations"] = iterations
        residual = float(report["residual"])
        if np.isfinite(residual):
            attempt["residual"] = residual
        if not converged:
            attempt.update(status="nonconverged", error="forward solve did not converge")
        else:
            if not 0 <= residual <= TOLERANCE:
                raise ValueError(f"invalid forward residual {residual!r}")
            total = np.asarray(result["rates"], dtype=float)
            if total.shape != direct.shape or not np.isfinite(total).all():
                raise ValueError(f"expected {len(CHANNELS)} finite forward rates")
            scattered = total - direct
            if not np.isfinite(scattered).all():
                raise ValueError("nonfinite scattered rates")
            negative = np.flatnonzero((total < 0) | (scattered < 0))
            if negative.size:
                details = ", ".join(f"{CHANNELS[i]} total={total[i]:.17g}, scattered={scattered[i]:.17g}"
                                    for i in negative)
                raise ValueError(f"negative rates (counts/s) for {details}")
            attempt["rates"] = [
                dict(view=view, species=species, low_mev=low, high_mev=high,
                     direct_per_s=float(d), total_per_s=float(t), scattered_per_s=float(s))
                for (view, species, low, high), d, t, s in zip(CHANNELS, direct, total, scattered)
            ]
            attempt["status"] = "ok"
    except RuntimeError as exc:
        match = D040["STABILITY"]["NONCONVERGENCE"].fullmatch(str(exc))
        if match:
            attempt.update(status="nonconverged", iterations=int(match[1]))
        attempt["error"] = str(exc)
    except (OSError, ValueError, OverflowError, TypeError, KeyError, IndexError) as exc:
        attempt["error"] = str(exc)
    attempt["peak_rss_bytes"] = D040["peak_rss_bytes"]()
    return attempt


def run_worker(directory, input_dir, *, level, ray_count, seed):
    """Run one case in a fresh interpreter with one transport and BLAS thread."""
    command = [sys.executable, str(Path(__file__).resolve()), str(directory),
               "--input-dir", str(input_dir), "--worker", level,
               "--ray-count", str(ray_count), "--seed", str(seed)]
    identity = dict(level=level, ray_count=ray_count, seed=seed)
    failure = dict(identity, status="invalid")
    try:
        process = subprocess.run(command, capture_output=True, text=True, errors="replace",
                                 env=dict(os.environ, ALEA_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"))
    except OSError as exc:
        return dict(failure, error=f"could not start worker: {exc}")

    if process.returncode:
        return dict(failure, error=f"worker exited with {process.returncode}",
                    stderr=process.stderr, stdout=process.stdout)
    try:
        attempt = json.loads(process.stdout)
        if (not isinstance(attempt, dict)
                or any(attempt.get(key) != value for key, value in identity.items())
                or attempt.get("status") not in ("ok", "invalid", "nonconverged")):
            raise ValueError("unexpected worker result")
        # Reject malformed or nonfinite worker data before writing diagnostics.
        json.dumps(attempt, allow_nan=False)
    except ValueError as exc:
        return dict(failure, error=f"could not read worker result: {exc}",
                    stderr=process.stderr, stdout=process.stdout)
    if process.stderr:
        attempt["stderr"] = process.stderr
    return attempt


def write_rates(path, attempts):
    """Publish the complete CSV with a same-directory atomic rename."""
    temporary = None
    try:
        with NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=path.parent,
                                prefix=".rates-", delete=False) as handle:
            temporary = Path(handle.name)
            writer = csv.DictWriter(handle, RATE_FIELDS, lineterminator="\n")
            writer.writeheader()
            for attempt in attempts:
                metrics = {field: attempt[field] for field in METRIC_FIELDS}
                writer.writerows(dict(metrics, **row) for row in attempt["rates"])
        temporary.replace(path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", metavar="OUTPUT", type=Path)
    parser.add_argument("--input-dir", type=Path, default=INPUTS[0].parent,
                        help="directory with the D039d material packages")
    parser.add_argument("--ray-count", type=D039C["positive_int"], default=32768)
    parser.add_argument("--sets", type=D039C["positive_int"], default=8)
    parser.add_argument("--seed", type=int, default=9401, help="first of the consecutive seeds")
    parser.add_argument("--jobs", type=D039C["positive_int"], default=4)
    schedule = parser.add_mutually_exclusive_group()
    schedule.add_argument("--axes-only", dest="levels", action="store_const", const=AXES_REGIONS,
                          help="run base, z2 and x2 on each seed")
    schedule.add_argument("--all-levels", dest="levels", action="store_const", const=ALL_REGIONS,
                          help="run all four spatial levels on each seed")
    parser.set_defaults(levels=REGIONS)
    parser.add_argument("--worker", choices=ALL_REGIONS, help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    seed_count = 1 if args.worker else args.sets
    if not 0 <= args.seed <= args.seed + seed_count - 1 <= D039C["SEED_MASK"]:
        parser.error("seeds must be unsigned 64-bit integers")
    if args.worker:
        inputs = tuple(args.input_dir / path.name for path in INPUTS)
        attempt = run_case(inputs, level=args.worker, ray_count=args.ray_count, seed=args.seed)
        print(json.dumps(attempt, allow_nan=False))
        return 0

    output = args.directory / "rates.csv"
    diagnostics = args.directory / "attempts.jsonl"
    attempts = []
    reference = None
    cases = [(level, seed) for seed in range(args.seed, args.seed + args.sets) for level in args.levels]

    def solve(case):
        level, seed = case
        return run_worker(args.directory, args.input_dir, level=level, ray_count=args.ray_count, seed=seed)

    try:
        args.directory.mkdir(parents=True, exist_ok=True)
        if output.exists():
            raise FileExistsError(f"{output} already exists")
        with diagnostics.open("x", encoding="utf-8") as log, ThreadPoolExecutor(max_workers=args.jobs) as pool:
            for attempt in pool.map(solve, cases):
                if attempt["status"] == "ok":
                    if reference is None:
                        reference = attempt
                    if not np.allclose(attempt["direct_per_s"], reference["direct_per_s"],
                                       rtol=D040["RATE_RTOL"], atol=D040["RATE_ATOL"]):
                        attempt.update(status="invalid",
                                       error=f"direct rates differ from {reference['level']} seed {reference['seed']}")
                attempts.append(attempt)
                log.write(json.dumps(attempt, allow_nan=False) + "\n")
                log.flush()
                print(f"{attempt['level']} seed {attempt['seed']} {attempt['status']}", flush=True)

        if all(attempt["status"] == "ok" for attempt in attempts):
            write_rates(output, attempts)
            print(f"Wrote {output}")
            return 0
    except (OSError, ValueError, csv.Error) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    print(f"Spatial study failed. See {diagnostics}", file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
