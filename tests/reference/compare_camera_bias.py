#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Compare analogue and sphere-biased camera_continuous.py report.json files."""

import argparse
import csv
import json
import math
import sys
from pathlib import Path


KEY_FIELDS = ("view", "species", "history")
PHYSICS_FIELDS = ("model", "length_unit", "energy_unit", "material_sha256",
                  "mcnp_deck", "coupled", "source", "tallies")


def finite_number(value):
    return type(value) in (int, float) and math.isfinite(value)


def read_report(path, *, biased):
    report = json.loads(path.read_text(encoding="utf-8"))
    provenance = report["provenance"]
    angle = provenance["source"]["angle"]
    if angle["type"] != "isotropic" or ("sphere_bias" in angle) != biased:
        expected = "an isotropic angle with sphere_bias" if biased else "an analogue isotropic angle"
        raise ValueError(f"{path}: expected {expected}")
    if biased:
        bias = angle.pop("sphere_bias")
        if not (isinstance(bias, dict) and {"center", "radius", "fraction"} <= bias.keys()
                and isinstance(bias["center"], list) and len(bias["center"]) == 3
                and all(map(finite_number, bias["center"]))
                and finite_number(bias["radius"]) and bias["radius"] > 0
                and finite_number(bias["fraction"]) and 0 < bias["fraction"] < 1):
            raise ValueError(f"{path}: invalid sphere_bias")

    n = report["histories_completed"]
    requested = report["histories_requested"]
    if type(n) is not int or type(requested) is not int or n < 1 or n != requested:
        raise ValueError(f"{path}: histories_completed must equal positive histories_requested")
    seed, jobs = provenance["seed"], provenance["jobs"]
    if type(seed) is not int or not 0 <= seed < 2**64:
        raise ValueError(f"{path}: invalid seed")
    if type(jobs) is not int or not 1 <= jobs <= n:
        raise ValueError(f"{path}: invalid jobs")
    elapsed = report["elapsed_seconds"]
    if not finite_number(elapsed) or elapsed <= 0:
        raise ValueError(f"{path}: elapsed_seconds must be positive and finite")

    rates = {}
    for row in report["rates"]:
        key = tuple(row[field] for field in KEY_FIELDS)
        if key in rates:
            raise ValueError(f"{path}: duplicate rate key {key}")
        low, high = row["energy_min_mev"], row["energy_max_mev"]
        if not (finite_number(low) and finite_number(high) and 0 <= low < high):
            raise ValueError(f"{path}: invalid energy window for {key}")
        rate, se = row["counts_per_s"], row["standard_error_per_s"]
        if not finite_number(rate) or rate < 0 or (
                se is not None and (not finite_number(se) or se < 0)):
            raise ValueError(f"{path}: invalid rate or standard error for {key}")
        rates[key] = (low, high), rate, se
    if not rates:
        raise ValueError(f"{path}: no rate rows")
    return provenance, n, elapsed, rates


def compare(control_path, biased_path):
    control, n0, t0, rates0 = read_report(control_path, biased=False)
    biased, nb, tb, ratesb = read_report(biased_path, biased=True)
    for field in (*PHYSICS_FIELDS, "jobs"):
        if control[field] != biased[field]:
            raise ValueError(f"provenance mismatch for {field}")
    if control["seed"] == biased["seed"]:
        raise ValueError("control and biased reports must use different seeds")
    if rates0.keys() != ratesb.keys():
        raise ValueError("rate keys differ between reports")

    rows = []
    for key, (window, rate0, s0) in rates0.items():
        biased_window, rateb, sb = ratesb[key]
        if window != biased_window:
            raise ValueError(f"energy window mismatch for {key}")
        variance_gain = time_gain = None
        if (min(n0, nb) > 1 and rate0 > 0 and rateb > 0
                and s0 is not None and sb is not None and s0 > 0 and sb > 0):
            se_ratio_squared = (s0 / sb)**2
            variance_gain = (n0 / nb) * se_ratio_squared
            time_gain = (t0 / tb) * se_ratio_squared
        rows.append((*key, rate0, s0, rateb, sb, variance_gain, time_gain))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("control", metavar="CONTROL_REPORT_JSON", type=Path)
    parser.add_argument("biased", metavar="BIASED_REPORT_JSON", type=Path)
    args = parser.parse_args()
    try:
        rows = compare(args.control, args.biased)
    except (OSError, ValueError, KeyError, TypeError, OverflowError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow((*KEY_FIELDS, "control_per_s", "control_se_per_s", "biased_per_s",
                     "biased_se_per_s", "variance_gain", "time_gain"))
    writer.writerows(rows)


if __name__ == "__main__":
    main()
