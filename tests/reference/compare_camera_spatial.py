#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Compare D041f spatial refinements with the two D041e Monte Carlo runs.

Rates are counts/s at 1e6 source neutrons/s. Neutron comparisons use
scattered rates and photon comparisons use total rates.
"""

import argparse
import csv
import math
import sys

from compare_camera import REFERENCE, SEEDS, WINDOWS, read_rows
from compare_camera_spectrum import KEYS, mean_and_se


MC_REFERENCE = REFERENCE.with_name("d041e")
REGIONS = {"base": 75, "z2": 147, "x2z2": 291}
AXES_REGIONS = {"base": 75, "z2": 147, "x2": 147}
PREVIOUS_LEVEL = {"z2": "base", "x2": "base", "x2z2": "z2"}
RAY_COUNT = "32768"
TOLERANCE = 1e-13
MAX_ITERATIONS = 1000  # 500 per species in the two-stage forward solve.
RATE_RTOL = 1e-10
RATE_ATOL = 1e-12
CHANNEL_FIELDS = ("view", "species", "low_mev", "high_mev")
COMPONENTS = ("direct", "total", "scattered")
RATE_FIELDS = ("level", "seed", "ray_count", "regions", "elapsed_seconds", "peak_rss_bytes",
               "iterations", "residual", *CHANNEL_FIELDS,
               *(f"{component}_per_s" for component in COMPONENTS))
OUTPUT_FIELDS = ("level", *CHANNEL_FIELDS, "rr_per_s", "rr_se_per_s", "previous_level",
                 "shift_per_s", "shift_se_per_s", "mc_per_s", "mc_se_per_s", "z",
                 "repeat_per_s", "repeat_se_per_s", "repeat_z")


def channel(row):
    return row["view"], row["species"], (float(row["low_mev"]), float(row["high_mev"]))


def rate_matches(value, reference):
    return abs(value - reference) <= RATE_ATOL + RATE_RTOL * abs(reference)


def read_rates(path, regions=REGIONS):
    rates, solves = {}, {}
    with open(path, newline="", encoding="utf-8") as stream:
        reader = csv.reader(stream, strict=True)
        if next(reader, None) != list(RATE_FIELDS):
            raise ValueError(f"{path}: unexpected rates header")
        for values in reader:
            location = f"{path}:{reader.line_num}"
            if len(values) != len(RATE_FIELDS):
                raise ValueError(f"{location}: malformed rates row")
            row = dict(zip(RATE_FIELDS, values))
            level, seed = row["level"], row["seed"]
            if (level not in regions or seed not in SEEDS or row["ray_count"] != RAY_COUNT
                    or row["regions"] != str(regions[level])):
                raise ValueError(f"{location}: unexpected solve schedule for {level}, seed {seed}")
            key = channel(row)
            if key not in KEYS:
                raise ValueError(f"{location}: unexpected channel {key}")
            score = level, seed, key
            if score in rates:
                raise ValueError(f"{location}: duplicate rate for {score}")

            elapsed = float(row["elapsed_seconds"])
            rss = int(row["peak_rss_bytes"]) if row["peak_rss_bytes"] else None
            iterations = int(row["iterations"])
            residual = float(row["residual"])
            if not (math.isfinite(elapsed) and elapsed >= 0 and (rss is None or rss > 0)
                    and 1 <= iterations <= MAX_ITERATIONS and 0 <= residual <= TOLERANCE):
                raise ValueError(f"{location}: invalid solve diagnostics for {level}, seed {seed}")
            diagnostics = elapsed, rss, iterations, residual
            if diagnostics != solves.setdefault((level, seed), diagnostics):
                raise ValueError(f"{location}: inconsistent solve diagnostics for {level}, seed {seed}")

            direct, total, scattered = (float(row[f"{component}_per_s"]) for component in COMPONENTS)
            if any(not math.isfinite(rate) or rate < 0 for rate in (direct, total, scattered)):
                raise ValueError(f"{location}: invalid rate for {score}")
            if key[1] == "photon" and direct != 0:
                raise ValueError(f"{location}: photon direct rate must be zero for {score}")
            if direct > total or not rate_matches(scattered, total - direct):
                raise ValueError(f"{location}: rate closure failed for {score}")
            rates[score] = direct, total, scattered

    for level in regions:
        for seed in SEEDS:
            for key in KEYS:
                score = level, seed, key
                if score not in rates:
                    raise ValueError(f"{path}: missing rate for {score}")
                if not rate_matches(rates[score][0], rates["base", SEEDS[0], key][0]):
                    raise ValueError(f"{path}: direct rate changed for {score}")
    return rates


def read_base_reference(path, species):
    photon = species == "photon"
    columns = tuple(f"{component}_counts_per_s" for component in COMPONENTS)
    fields = (*CHANNEL_FIELDS, "order", "ray_count", "seed", "converged", *columns)
    if photon:
        fields += ("photon_order",)
    expected = {(seed, key) for seed in SEEDS for key in KEYS if key[1] == species}
    rates = {}
    for row in read_rows(path, fields):
        if row["ray_count"] != RAY_COUNT or row["order"] != "9":
            continue
        if photon and row["photon_order"] != "4":
            continue
        key = channel(row)
        if photon and key[1:] == (species, WINDOWS[species]):
            continue
        score = row["seed"], key
        if score not in expected or score in rates:
            raise ValueError(f"{path}: unexpected or duplicate reference rate for {score}")
        if row["converged"] != "True":
            raise ValueError(f"{path}: reference solve did not converge for {score}")
        values = tuple(float(row[column]) for column in columns)
        if any(not math.isfinite(value) or value < 0 for value in values):
            raise ValueError(f"{path}: invalid reference rate for {score}")
        rates[score] = values
    if missing := expected.difference(rates):
        raise ValueError(f"{path}: missing reference rate for {min(missing)}")
    return rates


def check_base(rates):
    for species, filename in (("neutron", "neutron/rates.csv"), ("photon", "refine/rates.csv")):
        reference = read_base_reference(REFERENCE / filename, species)
        for (seed, key), baseline in reference.items():
            for component, actual, expected in zip(COMPONENTS, rates["base", seed, key], baseline):
                if not rate_matches(actual, expected):
                    raise ValueError(f"base {component} rate differs from D039d for seed {seed}, "
                                     f"{key}: {actual:.17g} vs {expected:.17g}")


def read_mc(path):
    rates = {}
    for row in read_rows(path, (*CHANNEL_FIELDS, "mc_per_s", "mc_se_per_s")):
        key = channel(row)
        if key not in KEYS or key in rates:
            raise ValueError(f"{path}: unexpected or duplicate MC rate for {key}")
        rate, se = float(row["mc_per_s"]), float(row["mc_se_per_s"])
        if any(not math.isfinite(value) or value < 0 for value in (rate, se)):
            raise ValueError(f"{path}: invalid MC rate or standard error for {key}")
        rates[key] = rate, se
    if missing := set(KEYS).difference(rates):
        raise ValueError(f"{path}: missing MC rate for {min(missing)}")
    return rates


def compare_mc(mc, rr, rr_se):
    rate, se = mc
    z = (rate - rr) / math.hypot(se, rr_se) if se > 0 else None
    return rate, se, z


def compare(path, *, axes_only=False):
    regions = AXES_REGIONS if axes_only else REGIONS
    rates = read_rates(path, regions)
    check_base(rates)
    mc = read_mc(MC_REFERENCE / "comparison.csv")
    repeat = read_mc(MC_REFERENCE / "repeat_comparison.csv")
    rows = []
    for level in regions:
        previous_level = PREVIOUS_LEVEL.get(level)
        for key in KEYS:
            view, species, band = key
            component = COMPONENTS.index("scattered" if species == "neutron" else "total")
            samples = [rates[level, seed, key][component] for seed in SEEDS]
            rr, rr_se = mean_and_se(samples)
            shift, shift_se = None, None
            if previous_level is not None:
                shift, shift_se = mean_and_se([
                    sample - rates[previous_level, seed, key][component]
                    for seed, sample in zip(SEEDS, samples)
                ])
            rows.append((level, view, species, *band, rr, rr_se, previous_level, shift, shift_se,
                         *compare_mc(mc[key], rr, rr_se), *compare_mc(repeat[key], rr, rr_se)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rates", metavar="RATES_CSV")
    parser.add_argument("--axes-only", action="store_true",
                        help="require base, z2 and x2 rates and compare both refinements to base")
    args = parser.parse_args()
    try:
        rows = compare(args.rates, axes_only=args.axes_only)
    except (OSError, ValueError, OverflowError, csv.Error) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(OUTPUT_FIELDS)
    writer.writerows(rows)


if __name__ == "__main__":
    main()
