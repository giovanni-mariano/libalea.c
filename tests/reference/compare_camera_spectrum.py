#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Compare collided next-event camera spectra with the D039d Random Ray rates.

Both inputs give counts/s for 1e6 source neutrons/s. Energy bands in MeV
include the low edge and exclude the high edge.
"""

import argparse
import csv
import math
import statistics
import sys
from pathlib import Path

from compare_camera import NEUTRON_BINS, PHOTON_BANDS, REFERENCE, SEEDS, VIEWS, WINDOWS, read_rows


BANDS = {"neutron": NEUTRON_BINS, "photon": PHOTON_BANDS}
KEYS = [(view, species, band) for view in VIEWS for species, bands in BANDS.items()
        for band in bands]
CROSSING = {"neutron": ("all", "uncollided", "collided"), "photon": ("all",)}
MC_KEYS = {(*key, history, "crossing") for key in KEYS for history in CROSSING[key[1]]}
MC_KEYS.update((*key, "collided", "next_event") for key in KEYS)
MC_FIELDS = ("view", "species", "history", "estimator", "energy_min_mev", "energy_max_mev",
             "sum", "sum_squared", "counts_per_s", "standard_error_per_s")
OUTPUT_FIELDS = ("view", "species", "low_mev", "high_mev", "mc_per_s", "mc_se_per_s",
                 "rr_per_s", "rr_se_per_s", "difference_per_s", "combined_se_per_s", "z",
                 "order_shift_per_s", "order_shift_se_per_s")


def read_spectrum(path):
    scores = {}
    for row in read_rows(path, MC_FIELDS):
        view, species = row["view"], row["species"]
        band = float(row["energy_min_mev"]), float(row["energy_max_mev"])
        if band not in BANDS.get(species, ()):
            raise ValueError(f"{path}: unexpected MC window {band} for {species}")
        key = view, species, band, row["history"], row["estimator"]
        if key not in MC_KEYS:
            raise ValueError(f"{path}: unexpected MC key {key}")
        if key in scores:
            raise ValueError(f"{path}: duplicate MC key {key}")
        total, squared, rate = (float(row[field]) for field in ("sum", "sum_squared", "counts_per_s"))
        if any(not math.isfinite(value) or value < 0 for value in (total, squared, rate)):
            raise ValueError(f"{path}: invalid MC moments or rate for {key}")
        raw_se = row["standard_error_per_s"].strip()
        se = None
        if raw_se:
            message = f"{path}: invalid MC standard error {raw_se!r} for {key}"
            try:
                se = float(raw_se)
            except ValueError as exc:
                raise ValueError(message) from exc
            if not math.isfinite(se) or se < 0:
                raise ValueError(message)
        scores[key] = total, rate, se
    if missing := MC_KEYS.difference(scores):
        raise ValueError(f"{path}: missing MC key {min(missing)}")

    for view in VIEWS:
        for band in NEUTRON_BINS:
            total, direct, collided = (scores[view, "neutron", band, history, "crossing"]
                                       for history in CROSSING["neutron"])
            # First moments and rates close even when the history scores covary.
            if any(not math.isclose(t, d + c, rel_tol=1e-10)
                   for t, d, c in zip(total[:2], direct[:2], collided[:2])):
                raise ValueError(f"{path}: neutron crossing closure failed for {view} {band}")
    return scores


def mean_and_se(samples):
    return statistics.mean(samples), statistics.stdev(samples) / math.sqrt(len(samples))


def read_reference(path, species):
    photon = species == "photon"
    orders = ("4", "9") if photon else ("9", "11")
    order_field = "photon_order" if photon else "order"
    rate_field = "total_counts_per_s" if photon else "scattered_counts_per_s"
    fields = ("view", "species", "low_mev", "high_mev", "ray_count", "seed", "converged",
              "order", rate_field)
    if photon:
        fields += ("photon_order",)
    channels = [key for key in KEYS if key[1] == species]
    expected = {(*key, order, seed) for key in channels for order in orders for seed in SEEDS}
    rates = {}
    for row in read_rows(path, fields):
        order = row[order_field]
        if row["ray_count"] != "32768" or order not in orders or (photon and row["order"] != "9"):
            continue
        band = float(row["low_mev"]), float(row["high_mev"])
        if photon and row["species"] == species and band == WINDOWS[species]:
            continue
        key = row["view"], row["species"], band, order, row["seed"]
        if key not in expected:
            raise ValueError(f"{path}: unexpected reference key {key}")
        if key in rates:
            raise ValueError(f"{path}: duplicate reference key {key}")
        if row["converged"] != "True":
            raise ValueError(f"{path}: reference solve did not converge for {key}")
        rate = float(row[rate_field])
        if not math.isfinite(rate):
            raise ValueError(f"{path}: non-finite reference rate for {key}")
        rates[key] = rate
    if missing := expected.difference(rates):
        raise ValueError(f"{path}: missing reference key {min(missing)}")

    reference = {}
    nominal_order, higher_order = orders
    for key in channels:
        nominal = [rates[(*key, nominal_order, seed)] for seed in SEEDS]
        shifts = [rates[(*key, higher_order, seed)] - rate for seed, rate in zip(SEEDS, nominal)]
        reference[key] = (*mean_and_se(nominal), *mean_and_se(shifts))
    return reference


def compare(path):
    mc = read_spectrum(path)
    rr = read_reference(REFERENCE / "neutron/rates.csv", "neutron")
    rr.update(read_reference(REFERENCE / "refine/rates.csv", "photon"))
    rows = []
    for key in KEYS:
        view, species, band = key
        _, mc_rate, mc_se = mc[(*key, "collided", "next_event")]
        rr_rate, rr_se, shift, shift_se = rr[key]
        difference = mc_rate - rr_rate
        combined_se = z = None
        if mc_se is not None and mc_se > 0:
            combined_se = math.hypot(mc_se, rr_se)
            z = difference / combined_se
        rows.append((view, species, *band, mc_rate, mc_se, rr_rate, rr_se, difference, combined_se, z,
                     shift, shift_se))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spectrum", metavar="SPECTRUM_CSV", type=Path)
    args = parser.parse_args()
    try:
        rows = compare(args.spectrum)
    except (OSError, ValueError, OverflowError, csv.Error) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(OUTPUT_FIELDS)
    writer.writerows(rows)


if __name__ == "__main__":
    main()
