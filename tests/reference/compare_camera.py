#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Compare camera_continuous.py rates with the D039d Random Ray reference."""

import argparse
import csv
import math
import statistics
import sys
from pathlib import Path


REFERENCE = Path(__file__).resolve().parents[2] / "plan/d039d"
VIEWS = ("upper", "lower")
SEEDS = tuple(str(seed) for seed in range(9401, 9409))
WINDOWS = {"neutron": (0.1, 14.2), "photon": (0.1, 20.0)}
NEUTRON_BINS = ((0.1, 10.0), (10.0, 14.0), (14.0, 14.2))
PHOTON_BANDS = ((0.1, 0.5), (0.5, 2.0), (2.0, 20.0))
COMPONENTS = {"neutron": {"all": "total", "uncollided": "direct", "collided": "scattered"},
              "photon": {"all": "total"}}
KEY_FIELDS = ("view", "species", "history")
KEYS = [(view, species, history) for view in VIEWS
        for species, histories in COMPONENTS.items() for history in histories]


def read_rows(path, fields):
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream, strict=True)
        if missing := set(fields).difference(reader.fieldnames or ()):
            raise ValueError(f"{path}: missing columns {', '.join(sorted(missing))}")
        for row in reader:
            if None in row or any(row[field] is None for field in fields):
                raise ValueError(f"{path}:{reader.line_num}: malformed row")
            yield row


def finite_rate(value):
    rate = float(value)
    if not math.isfinite(rate):
        raise ValueError(f"non-finite rate or standard error {value!r}")
    return rate


def read_reference(path, species):
    photon = species == "photon"
    windows = (WINDOWS[species],) if photon else NEUTRON_BINS
    expected = {(view, seed, window) for view in VIEWS for seed in SEEDS for window in windows}
    columns = {history: f"{component}_counts_per_s"
               for history, component in COMPONENTS[species].items()}
    fields = ("order", "ray_count", "seed", "converged", "view", "species", "low_mev", "high_mev",
              *columns.values())
    if photon:
        fields += ("photon_order",)
    rates = {}
    for row in read_rows(path, fields):
        if row["order"] != "9" or row["ray_count"] != "32768":
            continue
        if photon and row["photon_order"] != "4":
            continue
        window = float(row["low_mev"]), float(row["high_mev"])
        if photon and window in PHOTON_BANDS:
            continue
        key = row["view"], row["seed"], window
        if row["species"] != species or key not in expected:
            raise ValueError(f"{path}: unexpected reference key {key} for {row['species']}")
        if key in rates:
            raise ValueError(f"{path}: duplicate reference key {key}")
        if row["converged"] != "True":
            raise ValueError(f"{path}: reference solve did not converge for {key}")
        rates[key] = {history: finite_rate(row[column]) for history, column in columns.items()}
    if missing := expected.difference(rates):
        raise ValueError(f"{path}: missing reference key {min(missing)}")

    reference = {}
    for view in VIEWS:
        for history in columns:
            # Aggregate each ray set before computing its between-seed uncertainty.
            samples = [math.fsum(rates[view, seed, window][history] for window in windows)
                       for seed in SEEDS]
            reference[view, species, history] = (
                statistics.mean(samples), statistics.stdev(samples) / math.sqrt(len(samples)))
    return reference


def compare(mc_path):
    fields = (*KEY_FIELDS, "energy_min_mev", "energy_max_mev", "counts_per_s", "standard_error_per_s")
    mc = {}
    for row in read_rows(mc_path, fields):
        key = tuple(row[field] for field in KEY_FIELDS)
        if key not in KEYS:
            raise ValueError(f"{mc_path}: unexpected MC key {key}")
        if key in mc:
            raise ValueError(f"{mc_path}: duplicate MC key {key}")
        window = float(row["energy_min_mev"]), float(row["energy_max_mev"])
        if window != WINDOWS[row["species"]]:
            raise ValueError(f"{mc_path}: unexpected MC window {window} for {key}")
        se = row["standard_error_per_s"].strip()
        mc[key] = finite_rate(row["counts_per_s"]), finite_rate(se) if se else None
    if missing := set(KEYS).difference(mc):
        raise ValueError(f"{mc_path}: missing MC key {min(missing)}")

    rr = read_reference(REFERENCE / "neutron/rates.csv", "neutron")
    rr.update(read_reference(REFERENCE / "refine/rates.csv", "photon"))
    return [(*key, *mc[key], *rr[key], mc[key][0] - rr[key][0]) for key in KEYS]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mc_rates", metavar="MC_RATES_CSV", type=Path)
    args = parser.parse_args()
    try:
        rows = compare(args.mc_rates)
    except (OSError, ValueError, OverflowError, csv.Error) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow((*KEY_FIELDS, "mc_per_s", "mc_se_per_s", "rr_per_s", "rr_se_per_s",
                     "difference_per_s"))
    writer.writerows(rows)


if __name__ == "__main__":
    main()
