#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Benchmark Classic and Compact on paired D039d.5 camera chord sets."""

import argparse
import hashlib
import json
import os
import runpy
import subprocess
import sys
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
import pyalea


HERE = Path(__file__).resolve().parent
PHOTON = runpy.run_path(str(HERE / "camera_photon_order.py"))
GAMMA = PHOTON["GAMMA"]
D039C = PHOTON["D039C"]
STABILITY = PHOTON["STABILITY"]
CHANNELS = PHOTON["CHANNELS"]
ANGULAR_ORDERS = dict(neutron=9, photon=4, prompt=0)
SOLVERS = ("classic", "compact")
MOMENTS_PER_GROUP = {
    "classic": ((max(ANGULAR_ORDERS.values()) + 1)**2,) * 2,
    "compact": tuple((max(ANGULAR_ORDERS[species], ANGULAR_ORDERS["prompt"]) + 1)**2
                     for species in ("neutron", "photon")),
}
TOLERANCE = 1e-13
RATE_RTOL = 1e-10
RATE_ATOL = 1e-12


def camera_config(raw, neutron, photon, *, solver, ray_count, seed):
    master = PHOTON["validate_extensions"](raw, neutron, photon, refine=True)
    data = PHOTON["photon_materials"](master, neutron, photon, ANGULAR_ORDERS["photon"], refine=True)
    for material in data["materials"]:
        for species, order in ANGULAR_ORDERS.items():
            del material[f"{species}_transfer"][order + 1:]
    system, base = runpy.run_path(str(HERE / "03_random_ray_camera.py"))["camera"]()
    config = GAMMA["camera_config"](base, data, ray_count)
    config["angular_orders"] = dict(ANGULAR_ORDERS)
    config["mode"] = "forward"
    config["options"].update(solver=solver, seed=seed, tolerance=TOLERANCE)
    return system, config


def peak_rss_bytes():
    if sys.platform == "linux":
        # VmHWM describes the process image after exec.
        try:
            for line in Path("/proc/self/status").read_text().splitlines():
                if line.startswith("VmHWM:"):
                    return int(line.split()[1]) * 1024
        except OSError:
            pass
    if sys.platform in ("linux", "darwin"):
        import resource

        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return rss * 1024 if sys.platform == "linux" else rss
    return None


def run_case(inputs, *, solver, ray_count, seed):
    """Run one forward solve and preserve errors in the attempt report."""
    attempt = dict(requested_solver=solver, seed=seed, ray_count=ray_count, status="invalid")
    try:
        raw, neutron, photon = (path.read_bytes() for path in inputs)
        system, config = camera_config(raw, json.loads(neutron), json.loads(photon),
                                       solver=solver, ray_count=ray_count, seed=seed)
        n, p = config["neutron_groups"], config["photon_groups"]
        regions = config["source"].shape[0]
        neutron_moments, photon_moments = MOMENTS_PER_GROUP[solver]
        expected = n * neutron_moments + p * photon_moments
        attempt.update(regions=regions, expected_moments_per_region=expected,
                       theoretical_moment_field_bytes=regions * expected * np.dtype(np.float64).itemsize)
        started = perf_counter()
        try:
            result = pyalea.detector_response(system, config)
        finally:
            attempt["elapsed_seconds"] = perf_counter() - started

        resolved, moments = result.get("solver"), result.get("moments_per_region")
        if resolved != solver or type(moments) is not int or moments != expected:
            raise ValueError(f"expected solver {solver} with {expected} moments per region, "
                             f"got {resolved!r} with {moments!r}")
        attempt.update(solver=resolved, moments_per_region=moments)
        report = result["reports"][0]["forward"]
        converged, iterations = report["converged"], report["iterations"]
        if type(converged) is not bool or type(iterations) is not int or iterations < int(converged):
            raise ValueError("invalid forward convergence report")
        attempt["iterations"] = iterations
        if not converged:
            attempt.update(status="nonconverged", error="forward solve did not converge")
        else:
            residual = float(report["residual"])
            if not 0 <= residual <= TOLERANCE:
                raise ValueError(f"invalid forward residual {residual!r}")
            rates = np.asarray(result["rates"], dtype=float)
            if rates.shape != (len(CHANNELS),) or not np.isfinite(rates).all():
                raise ValueError(f"expected {len(CHANNELS)} finite forward rates")
            attempt.update(status="ok", residual=residual, rates_counts_per_s=rates.tolist())
    except RuntimeError as exc:
        match = STABILITY["NONCONVERGENCE"].fullmatch(str(exc))
        if match:
            attempt.update(status="nonconverged", iterations=int(match[1]))
        attempt["error"] = str(exc)
    except (OSError, ValueError, OverflowError, TypeError, KeyError, IndexError) as exc:
        attempt["error"] = str(exc)
    attempt["peak_rss_bytes"] = peak_rss_bytes()
    return attempt


def run_worker(inputs, directory, *, solver, ray_count, seed):
    command = [sys.executable, str(Path(__file__).resolve()), *map(str, inputs), str(directory),
               "--worker", solver, "--ray-count", str(ray_count), "--seed", str(seed)]
    failure = dict(requested_solver=solver, seed=seed, ray_count=ray_count, status="invalid")
    try:
        process = subprocess.run(command, capture_output=True, text=True)
        if process.returncode:
            return dict(failure, error=process.stderr.strip() or f"worker exited with {process.returncode}")
        return json.loads(process.stdout)
    except (OSError, ValueError) as exc:
        return dict(failure, error=f"could not read worker result: {exc}")


def compare_pair(classic, compact):
    pair = dict(seed=classic["seed"], passed=False)
    if any(attempt["status"] != "ok" for attempt in (classic, compact)):
        return dict(pair, error="both solver attempts must converge and pass validation")
    reference, candidate = (np.asarray(attempt["rates_counts_per_s"]) for attempt in (classic, compact))
    differences = candidate - reference
    matches = np.isclose(candidate, reference, rtol=RATE_RTOL, atol=RATE_ATOL)
    classic_time, compact_time = (attempt["elapsed_seconds"] for attempt in (classic, compact))
    classic_rss, compact_rss = (attempt["peak_rss_bytes"] for attempt in (classic, compact))
    pair.update(
        passed=bool(matches.all()),
        rate_differences_counts_per_s=differences.tolist(),
        mismatched_channel_indices=np.flatnonzero(~matches).tolist(),
        compact_minus_classic_seconds=compact_time - classic_time,
        classic_over_compact_time=classic_time / compact_time if compact_time > 0 else None,
        compact_minus_classic_peak_rss_bytes=(compact_rss - classic_rss
                                             if None not in (classic_rss, compact_rss) else None),
    )
    return pair


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("master", type=Path, help="low16 P7 material package")
    parser.add_argument("neutron_extension", type=Path, help="neutron transfer planes 8–11")
    parser.add_argument("photon_extension", type=Path, help="photon transfer planes 8–11")
    parser.add_argument("directory", type=Path, help="directory for summary.json")
    parser.add_argument("--ray-count", type=D039C["positive_int"], default=16384)
    parser.add_argument("--sets", type=D039C["positive_int"], default=3)
    parser.add_argument("--seed", type=int, default=9401, help="first of the consecutive seeds")
    parser.add_argument("--worker", choices=SOLVERS, help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    if not 0 <= args.seed <= D039C["SEED_MASK"]:
        parser.error("--seed must be an unsigned 64-bit integer")
    inputs = (args.master, args.neutron_extension, args.photon_extension)
    if args.worker:
        attempt = run_case(inputs, solver=args.worker, ray_count=args.ray_count, seed=args.seed)
        print(json.dumps(attempt, allow_nan=False))
        return 0

    output = args.directory / "summary.json"
    try:
        if output.resolve() in {path.resolve() for path in inputs}:
            raise ValueError("the report would overwrite an input package")
        packages = [dict(path=str(path), sha256=hashlib.sha256(path.read_bytes()).hexdigest()) for path in inputs]
        args.directory.mkdir(parents=True, exist_ok=True)
        attempts, pairs = [], []
        seeds = [(args.seed + i) & D039C["SEED_MASK"] for i in range(args.sets)]
        for i, seed in enumerate(seeds):
            by_solver = {}
            for solver in (SOLVERS if i % 2 == 0 else reversed(SOLVERS)):
                attempt = run_worker(inputs, args.directory, solver=solver, ray_count=args.ray_count, seed=seed)
                by_solver[solver] = attempt
                attempts.append(attempt)
                print(f"Seed {seed}, {solver}: {attempt['status']}", flush=True)
            pairs.append(compare_pair(**by_solver))

        passed = all(pair["passed"] for pair in pairs)
        speedups = [pair.get("classic_over_compact_time") for pair in pairs]
        summary = dict(
            passed=passed, inputs=dict(zip(("master", "neutron_extension", "photon_extension"), packages)),
            libalea=pyalea.version(), platform=sys.platform, alea_num_threads=os.getenv("ALEA_NUM_THREADS"),
            angular_orders=ANGULAR_ORDERS, ray_count=args.ray_count, seeds=seeds, tolerance=TOLERANCE,
            source_energy_mev=D039C["DT_ENERGY"], source_emission_per_s=D039C["EMISSION"],
            cosine_bins=STABILITY["COSINE_BINS"], direction_azimuths=STABILITY["DIRECTION_AZIMUTHS"],
            max_iterations=STABILITY["MAX_ITERATIONS"],
            timing_scope="detector_response wall time in a fresh process",
            memory_scope="whole worker peak RSS and theoretical bytes for one double-precision moment field",
            rate_rtol=RATE_RTOL, rate_atol_counts_per_s=RATE_ATOL,
            channels=[dict(view=view, species=species, low_mev=low, high_mev=high)
                      for view, species, low, high in CHANNELS],
            attempts=attempts, pairs=pairs,
            median_classic_over_compact_time=(median(speedups) if passed and None not in speedups else None),
        )
        output.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    except (OSError, ValueError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    print(f"Wrote {output}")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
