#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Report D041f camera rates in counts/s for each attempt and energy band."""

import argparse
import csv
import json
import math
import sys

from compare_camera_spatial import (
    AXES_REGIONS, CHANNEL_FIELDS, COMPONENTS, KEYS, MAX_ITERATIONS, MC_REFERENCE,
    RAY_COUNT, REFERENCE, REGIONS, SEEDS, TOLERANCE, channel, rate_matches,
    read_base_reference, read_mc,
)


ALL_REGIONS = AXES_REGIONS | REGIONS
METRICS = ("iterations", "elapsed_seconds", "peak_rss_bytes")
OUTPUT_FIELDS = ("level", "seed", "ray_count", "status", *METRICS, *CHANNEL_FIELDS,
                 "rr_per_s", "shift_from_base_per_s", "mc_per_s", "mc_se_per_s",
                 "mc_minus_rr_per_s", "repeat_per_s", "repeat_se_per_s", "repeat_minus_rr_per_s")


def nonnegative(value):
    return type(value) in (float, int) and math.isfinite(value) and value >= 0


def validate_diagnostics(record):
    status = record["status"]
    if status not in ("ok", "invalid", "nonconverged"):
        raise ValueError(f"unexpected solve status {status!r}")
    ok = status == "ok"
    iterations, elapsed, rss = (record.get(field) for field in METRICS)
    if ((ok or iterations is not None)
            and (type(iterations) is not int or not int(ok) <= iterations <= MAX_ITERATIONS)):
        raise ValueError("invalid iterations")
    if (ok or elapsed is not None) and not nonnegative(elapsed):
        raise ValueError("invalid elapsed_seconds")
    if (ok and "peak_rss_bytes" not in record) or (rss is not None and (type(rss) is not int or rss <= 0)):
        raise ValueError("invalid peak_rss_bytes")
    residual = record.get("residual")
    if (ok or residual is not None) and (not nonnegative(residual) or (ok and residual > TOLERANCE)):
        raise ValueError("invalid solve residual")
    if not ok and (not isinstance(record.get("error"), str) or not record["error"].strip()):
        raise ValueError("failed solve is missing an error")


def read_rates(rows, direct):
    rates = {}
    if not isinstance(rows, list):
        raise ValueError("expected a list of channel rates")
    for row in rows:
        key = channel(row)
        if key not in KEYS or key in rates:
            raise ValueError(f"unexpected or duplicate channel {key}")
        uncollided, total, scattered = (row[f"{component}_per_s"] for component in COMPONENTS)
        if not all(nonnegative(rate) for rate in (uncollided, total, scattered)):
            raise ValueError(f"invalid rate for {key}")
        if key[1] == "photon" and uncollided != 0:
            raise ValueError(f"photon direct rate must be zero for {key}")
        if not rate_matches(uncollided, direct[key]):
            raise ValueError(f"channel direct rate differs from the direct vector for {key}")
        if uncollided > total or not rate_matches(scattered, total - uncollided):
            raise ValueError(f"rate closure failed for {key}")
        rates[key] = uncollided, total, scattered
    if missing := set(KEYS).difference(rates):
        raise ValueError(f"missing channel {min(missing)}")
    return rates


def read_attempts(path, seeds, ray_count):
    expected = {(level, seed) for level in ALL_REGIONS for seed in seeds}
    attempts, rates = {}, {}
    direct_reference = None
    with open(path, encoding="utf-8") as stream:
        for line_num, line in enumerate(stream, 1):
            try:
                record = json.loads(line)
                level, seed = record["level"], record["seed"]
                case = level, seed
                if (type(seed) is not int or type(record["ray_count"]) is not int
                        or case not in expected or record["ray_count"] != ray_count):
                    raise ValueError(f"unexpected solve schedule for {case}")
                if case in attempts:
                    raise ValueError(f"duplicate solve for {case}")
                validate_diagnostics(record)
                ok = record["status"] == "ok"
                if ok or "regions" in record:
                    if type(record["regions"]) is not int or record["regions"] != ALL_REGIONS[level]:
                        raise ValueError(f"unexpected region count for {case}")
                direct = record.get("direct_per_s")
                if ok or direct is not None:
                    if (not isinstance(direct, list) or len(direct) != len(KEYS)
                            or not all(nonnegative(rate) for rate in direct)):
                        raise ValueError("invalid direct rate vector")
                    direct = dict(zip(KEYS, direct))
                    if any(value != 0 for key, value in direct.items() if key[1] == "photon"):
                        raise ValueError("photon direct rate must be zero")
                    if direct_reference is None:
                        direct_reference = direct
                    for key in KEYS:
                        if not rate_matches(direct[key], direct_reference[key]):
                            raise ValueError(f"direct rate changed for {case}, {key}")
                if ok:
                    rates[case] = read_rates(record["rates"], direct)
                attempts[case] = record
            except (KeyError, TypeError, ValueError, OverflowError) as exc:
                raise ValueError(f"{path}:{line_num}: {exc}") from exc
    if missing := expected.difference(attempts):
        raise ValueError(f"{path}: missing solve for {min(missing)}")
    return attempts, rates


def check_production_base(rates):
    for species, filename in (("neutron", "neutron/rates.csv"), ("photon", "refine/rates.csv")):
        reference = read_base_reference(REFERENCE / filename, species)
        for (seed, key), baseline in reference.items():
            case = "base", int(seed)
            if case not in rates:
                continue
            for component, actual, expected in zip(COMPONENTS, rates[case][key], baseline):
                if not rate_matches(actual, expected):
                    raise ValueError(f"base {component} rate differs from D039d for seed {seed}, "
                                     f"{key}: {actual:.17g} vs {expected:.17g}")


def compare(path, *, double=False):
    seeds = (9408,) if double else tuple(map(int, SEEDS))
    ray_count = 65536 if double else int(RAY_COUNT)
    attempts, rates = read_attempts(path, seeds, ray_count)
    if not double:
        check_production_base(rates)
    mc = read_mc(MC_REFERENCE / "comparison.csv")
    repeat = read_mc(MC_REFERENCE / "repeat_comparison.csv")
    rows = []
    for level in ALL_REGIONS:
        for seed in seeds:
            case = level, seed
            record = attempts[case]
            metrics = tuple(record.get(field) for field in METRICS)
            for key in KEYS:
                view, species, band = key
                mc_rate, mc_se = mc[key]
                repeat_rate, repeat_se = repeat[key]
                rr = shift = mc_difference = repeat_difference = None
                if case in rates:
                    component = COMPONENTS.index("scattered" if species == "neutron" else "total")
                    rr = rates[case][key][component]
                    mc_difference = mc_rate - rr
                    repeat_difference = repeat_rate - rr
                    base = "base", seed
                    if level != "base" and base in rates:
                        shift = rr - rates[base][key][component]
                rows.append((level, seed, ray_count, record["status"], *metrics, view, species, *band,
                             rr, shift, mc_rate, mc_se, mc_difference,
                             repeat_rate, repeat_se, repeat_difference))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("attempts", metavar="ATTEMPTS_JSONL")
    parser.add_argument("--double", action="store_true", help="require seed 9408 at 65536 chords")
    args = parser.parse_args()
    try:
        rows = compare(args.attempts, double=args.double)
    except (OSError, ValueError, OverflowError, csv.Error) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(OUTPUT_FIELDS)
    writer.writerows(rows)


if __name__ == "__main__":
    main()
