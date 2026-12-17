#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Vary the D038 Fe-56 and W-184 first-incident-group neutron moments.

Read the complete generator CSV and the repository's D038 material package.
Write coefficients.csv, rates.csv and rate_summary.csv. Use --draws to select
transport runs and ALEA_NUM_THREADS=1 with --jobs for single-threaded workers.
"""

import argparse
import csv
import math
import multiprocessing
import runpy
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from functools import partial
from itertools import islice
from pathlib import Path
from time import perf_counter

import numpy as np
import pyalea


HERE = Path(__file__).resolve().parent
D038 = runpy.run_path(str(HERE / "07_material_camera.py"))
BASELINE = HERE.parents[1] / "plan/tokamak_camera_materials.json"
DRAWS = (1, 4, 16, 64, 256, 1024)
ISOTOPES = ("Fe56", "W184")
SEED_PAIRS = tuple(zip(range(4102, 4110), range(5102, 5110)))
REFERENCE_SEED = 4101
N = len(D038["NEUTRON_EDGES"]) - 1
P = len(D038["PHOTON_EDGES"]) - 1
BUDGET_RTOL = 1e-13  # Match the native coupled material validation.


def read_rows(path):
    rows = {
        (isotope, draws, seed): np.full((2, N), np.nan)
        for isotope, seeds in zip(ISOTOPES, zip(*SEED_PAIRS))
        for draws in DRAWS
        for seed in seeds
    }
    rows.update({(isotope, 1, REFERENCE_SEED): np.full((2, N), np.nan) for isotope in ISOTOPES})
    columns = ("isotope", "draws", "seed", "outgoing", "p0", "p1")
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.reader(stream)
        header = next(reader, [])
        if sorted(header) != sorted(columns):
            raise ValueError(f"{path}: expected CSV columns {', '.join(columns)}")
        for line, record in enumerate(reader, 2):
            if len(record) != len(columns):
                raise ValueError(f"{path}:{line}: expected six fields")
            fields = dict(zip(header, record))
            try:
                key = (fields["isotope"], int(fields["draws"]), int(fields["seed"]))
                outgoing = int(fields["outgoing"])
                p0, p1 = float(fields["p0"]), float(fields["p1"])
            except ValueError as exc:
                raise ValueError(f"{path}:{line}: invalid number") from exc
            if key not in rows or not 0 <= outgoing < N:
                raise ValueError(f"{path}:{line}: unexpected row {(*key, outgoing)}")
            if not np.isnan(rows[key][0, outgoing]):
                raise ValueError(f"{path}:{line}: duplicate row {(*key, outgoing)}")
            if not (math.isfinite(p0) and math.isfinite(p1)):
                raise ValueError(f"{path}:{line}: moments must be finite")
            if p0 < 0 or abs(p1) > p0:
                raise ValueError(f"{path}:{line}: require P0 >= 0 and |P1| <= P0")
            rows[key][:, outgoing] = p0, p1
    for key, moments in rows.items():
        missing = np.flatnonzero(np.isnan(moments[0]))
        if missing.size:
            raise ValueError(f"{path}: missing row {(*key, missing[0])}")
    return rows


def replace_rows(data, rows):
    """Return one patched material per isotope sample after checking all budgets."""
    if data["order"] != 1:
        raise ValueError("the D038 reference must use P1")
    panel, collimator = data["materials"]
    patched = {}
    for isotope, material in zip(ISOTOPES, (panel, collimator)):
        transfer = np.asarray(material["neutron_transfer"], dtype=float)
        baseline = transfer[:, 0, :]
        reference = rows[isotope, 1, REFERENCE_SEED]
        if isotope == "W184" and not np.allclose(reference, baseline, rtol=1e-13, atol=1e-15):
            raise ValueError("W184 seed 4101 must reproduce the D038 collimator row")
        fixed = baseline - reference
        if (fixed[0] < -1e-15).any() or (np.abs(fixed[1]) > fixed[0] + 1e-15).any():
            raise ValueError(f"{isotope} seed 4101 leaves an invalid fixed D038 contribution")
        budget = material["neutron_total"][0] + material["neutron_excess"][0]
        for key, replacement in rows.items():
            if key[0] != isotope:
                continue
            revised = baseline + (replacement - reference)
            retained = revised[0].sum()
            if not np.isfinite(retained) or retained > budget * (1 + BUDGET_RTOL):
                raise ValueError(f"{key}: P0 sum {retained} exceeds the D038 production budget {budget}")
            if (revised[0] < 0).any() or (np.abs(revised[1]) > revised[0]).any():
                raise ValueError(f"{key}: invalid updated P0 or P1 moments")
            updated = transfer.copy()
            updated[:, 0, :] = revised
            patched[key] = dict(material, neutron_transfer=updated)
    return patched


def statistics(samples):
    count = len(samples)
    sd = np.std(samples, ddof=1) if count > 1 else None
    return np.mean(samples), sd, sd / math.sqrt(count) if sd is not None else None


def coefficient_summary(rows):
    for isotope, seeds in zip(ISOTOPES, zip(*SEED_PAIRS)):
        reference = rows[isotope, 1, REFERENCE_SEED]
        for draws in DRAWS:
            samples = np.stack([rows[isotope, draws, seed] for seed in seeds])
            for outgoing in range(N):
                for moment in range(2):
                    mean, sd, se = statistics(samples[:, moment, outgoing])
                    yield dict(isotope=isotope, draws=draws, outgoing=outgoing, moment=f"P{moment}",
                               samples=len(seeds), reference_cm1=reference[moment, outgoing],
                               mean_cm1=mean, sample_sd_cm1=sd, standard_error_cm1=se)


def setup_camera(materials, ray_count):
    camera = runpy.run_path(str(HERE / "03_random_ray_camera.py"))
    system, config = camera["camera"]()
    for i, detector in enumerate(config["detectors"]):
        response = [1]*N + [0]*P if i % 2 == 0 else [0]*N + [1]*P
        detector.update(response=response, cosine_bins=48, direction_azimuths=64)
    volumes = config["detectors"][0]["volumes"]
    source = np.zeros((len(volumes), N + P))
    # 14.1 MeV falls in incident neutron group zero.
    source[volumes > 0, 0] = D038["EMISSION"] / volumes.sum()
    options = dict(config["options"], ray_count=ray_count, max_iterations=100)
    config.update(neutron_groups=N, photon_groups=P, order=1, materials=materials,
                  source=source, mode="forward", options=options)
    return system, config, camera["CHANNELS"]


def forward_package(package, *, ray_count, sets):
    fe_seed, w_seed, materials = package
    system, config, _ = setup_camera(materials, ray_count)
    totals = []
    for seed in range(D038["FIRST_SEED"], D038["FIRST_SEED"] + sets):
        config["options"]["seed"] = seed
        try:
            result = pyalea.detector_response(system, config)
        except (ValueError, RuntimeError) as exc:
            raise RuntimeError(f"Fe56/W184 seeds {fe_seed}/{w_seed}, transport seed {seed}: {exc}") from exc
        # The binding raises on nonconvergence.
        if not np.isfinite(result["rates"]).all():
            raise RuntimeError(f"Fe56/W184 seeds {fe_seed}/{w_seed}, transport seed {seed}: nonfinite rates")
        totals.append(result["rates"])
    return np.stack(totals)


def transport_rows(case, draws, pairs, channels, direct, collided, ray_count):
    raw, summary = [], []
    for (fe_seed, w_seed), package in zip(pairs, collided):
        for t, rates in enumerate(package, D038["FIRST_SEED"]):
            for channel, direct_rate, collided_rate in zip(channels, direct, rates):
                raw.append(dict(case=case, draws=draws, fe56_seed=fe_seed, w184_seed=w_seed,
                                transport_seed=t, channel=channel, direct_counts_per_s=direct_rate,
                                collided_counts_per_s=collided_rate, ray_count=ray_count))
    for i, channel in enumerate(channels):
        rates = collided[:, :, i]
        # Keep the other seed axis paired before computing each sample variance.
        mean, material_sd, material_se = statistics(rates.mean(axis=1))
        _, transport_sd, transport_se = statistics(rates.mean(axis=0))
        summary.append(dict(case=case, draws=draws, channel=channel, material_samples=len(pairs),
                            transport_sets=rates.shape[1], mean_collided_counts_per_s=mean,
                            material_sd_counts_per_s=material_sd, material_se_counts_per_s=material_se,
                            transport_sd_counts_per_s=transport_sd, transport_se_counts_per_s=transport_se))
    return raw, summary


def run_camera(data, patched, draws, ray_count, sets, jobs):
    started = perf_counter()
    baseline = data["materials"]
    system, config, channels = setup_camera(baseline, ray_count)
    volumes = np.stack([d["volumes"] for d in config["detectors"]])
    direct = (pyalea.direct_green(system, config)*volumes[:, :, None]*config["source"]).sum(axis=(1, 2))
    if not np.isfinite(direct).all():
        raise RuntimeError("nonfinite direct rates")
    forward = partial(forward_package, ray_count=ray_count, sets=sets)
    rates, summary = [], []
    reference = ((REFERENCE_SEED, REFERENCE_SEED),)
    batches = [("reference", 1, reference, [(*reference[0], baseline)])]
    for level in draws:
        packages = [
            (fe, w, [patched["Fe56", level, fe], patched["W184", level, w]])
            for fe, w in SEED_PAIRS
        ]
        batches.append(("sample", level, SEED_PAIRS, packages))

    pool = (ProcessPoolExecutor(max_workers=jobs, mp_context=multiprocessing.get_context("spawn"))
            if jobs > 1 else nullcontext())
    with pool as executor:
        run = executor.map if executor else map
        results = run(forward, (package for _, _, _, packages in batches for package in packages))
        for case, level, pairs, packages in batches:
            collided = np.stack(list(islice(results, len(packages)))) - direct
            raw, stats = transport_rows(case, level, pairs, channels, direct, collided, ray_count)
            rates.extend(raw)
            summary.extend(stats)
            print(f"{case} at {level} draws: {len(pairs)*sets} forward solves complete "
                  f"at {perf_counter() - started:.2f} s", flush=True)
    return rates, summary


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rows_csv", type=Path)
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--ray-count", type=D038["positive_int"], default=8192, help="chords per set")
    parser.add_argument("--sets", type=D038["positive_int"], default=2, help="common transport seeds per package")
    parser.add_argument("--draws", type=int, choices=DRAWS, nargs="+", default=DRAWS,
                        help="draw levels for camera runs (coefficient statistics always include all levels)")
    parser.add_argument("--jobs", type=D038["positive_int"], default=1, help="parallel material packages")
    args = parser.parse_args()
    try:
        rows = read_rows(args.rows_csv)
        data, _ = D038["load_materials"](BASELINE)
        patched = replace_rows(data, rows)
        rates, summary = run_camera(data, patched, sorted(set(args.draws)), args.ray_count, args.sets, args.jobs)
        args.outdir.mkdir(parents=True, exist_ok=True)
        write_csv(args.outdir / "coefficients.csv", list(coefficient_summary(rows)))
        write_csv(args.outdir / "rates.csv", rates)
        write_csv(args.outdir / "rate_summary.csv", summary)
    except (OSError, ValueError, RuntimeError, OverflowError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
