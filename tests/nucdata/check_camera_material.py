#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Smoke check camera material packages against independent ACE totals."""

import argparse
import json
import math
import sys


FINE_NEUTRON_EDGES = [
    14.2, 14.175, 14.15, 14.125, 14.075, 14.05, 14.025, 14, 13, 12, 11, 10,
    8.75, 7.5, 6.25, 5, 4, 3, 2, 1, 0.75, 0.5, 0.375, 0.25, 0.1,
]
FINE_PHOTON_UPPER_EDGES = [20, 15, 10, 8.75, 7.5, 6.25, 5, 4, 3, 2.5, 2, 1.5, 1, 0.75]
GRIDS = {
    "coarse": ([14.2, 14, 10, 5, 1, 0.1], [20, 10, 5, 2, 1, 0.5, 0.1], 0),
    "intermediate": (
        [14.2, 14.15, 14.05, 14, 12, 10, 7.5, 5, 3, 1, 0.5, 0.25, 0.1],
        [20, 10, 7.5, 5, 3, 2, 1, 0.5, 0.1],
        1,
    ),
    "fine": (FINE_NEUTRON_EDGES, FINE_PHOTON_UPPER_EDGES + [0.5, 0.3, 0.1], 3),
    "low16": (FINE_NEUTRON_EDGES, FINE_PHOTON_UPPER_EDGES + [i / 40 for i in range(20, 3, -1)], 3),
}
FIRST_GROUP_TOTALS = {
    # Independent integration over the first D038 group for each species.
    "panel": (0.21976410, 0.24418538),
    "collimator": (0.33944720, 1.03077722),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_vector(values, count, label, nonnegative=False):
    require(len(values) == count, f"{label} must contain {count} coefficients")
    for i, value in enumerate(values):
        require(math.isfinite(value), f"{label}[{i}] must be finite")
        if nonnegative:
            require(value >= 0, f"{label}[{i}] must be nonnegative")


def check_transfer(planes, order, incoming, outgoing, limits, label):
    require(len(planes) == order + 1, f"{label} must have {order + 1} moment planes")
    for degree, plane in enumerate(planes):
        require(len(plane) == incoming, f"{label}[{degree}] must have {incoming} rows")
        for g, row in enumerate(plane):
            check_vector(row, outgoing, f"{label}[{degree}][{g}]", nonnegative=degree == 0)
            if degree == 0:
                retained = math.fsum(row)
                require(retained <= limits[g] * (1 + 1e-13),
                        f"{label}[0][{g}] retains {retained:.17g} above its budget {limits[g]:.17g}")
            else:
                require(all(abs(value) <= p0 for value, p0 in zip(row, planes[0][g])),
                        f"{label}[{degree}][{g}] exceeds its P0 moment")


def flat_total_above(edges, totals, lower_edge):
    stop = edges.index(lower_edge)
    return math.fsum((edges[g] - edges[g + 1]) * totals[g] for g in range(stop)) / (edges[0] - lower_edge)


def check_materials(package, grid="coarse", source_samples=None):
    neutron_edges, photon_edges, source_group = GRIDS[grid]
    require(package["neutron_edges_mev"] == neutron_edges, "unexpected neutron group edges")
    require(package["photon_edges_mev"] == photon_edges, "unexpected photon group edges")
    order = package["order"]
    require(type(order) is int and 0 <= order <= 32, "order must be an integer from 0 to 32")
    mats = package["materials"]
    require(len(mats) == 2, "expected two camera materials")
    metadata = package["metadata"]
    require(metadata["source_neutron_energy_mev"] == 14.1, "unexpected source neutron energy")
    require(type(metadata["source_neutron_group"]) is int and metadata["source_neutron_group"] == source_group,
            f"expected source neutron group {source_group} for {grid}")
    if source_samples is None:
        require("source_neutron_samples" not in metadata, "unexpected source neutron sampling override")
    else:
        actual = metadata["source_neutron_samples"]
        require(type(actual) is int and actual == source_samples, "unexpected source neutron sampling override")
    names = [entry["name"] for entry in metadata["materials"]]
    require(names == list(FIRST_GROUP_TOTALS), "expected panel then collimator in provenance")
    n, p = len(neutron_edges) - 1, len(photon_edges) - 1
    totals = []
    for name, material in zip(names, mats):
        for key, count in (("neutron_total", n), ("neutron_excess", n),
                           ("photon_total", p), ("photon_excess", p), ("prompt_production", n)):
            check_vector(material[key], count, f"{name} {key}", nonnegative=True)
        first_group_totals = []
        for species, edges, lower_edge, expected in zip(
                ("neutron", "photon"), (neutron_edges, photon_edges), (14, 10), FIRST_GROUP_TOTALS[name]):
            groups = len(edges) - 1
            total = material[f"{species}_total"]
            coarse_total = flat_total_above(edges, total, lower_edge)
            require(math.isclose(coarse_total, expected, rel_tol=1e-6),
                    f"{name} {species} D038 group 0 total {coarse_total:.10g} differs from {expected:.8f} cm^-1")
            first_group_totals.append(coarse_total)
            budget = [t + x for t, x in zip(total, material[f"{species}_excess"])]
            check_transfer(material[f"{species}_transfer"], order, groups, groups, budget,
                           f"{name} {species}_transfer")
        check_transfer(material["prompt_transfer"], order, n, p, material["prompt_production"],
                       f"{name} prompt_transfer")
        require(math.fsum(material["prompt_transfer"][0][source_group]) > 0,
                f"{name} has no retained prompt photons in neutron group {source_group}")
        totals.append((name, *first_group_totals))
    return totals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", type=argparse.FileType("r"), help="camera_material JSON file")
    parser.add_argument("--grid", choices=GRIDS, default="coarse", help="expected grid (default: coarse)")
    parser.add_argument("--source-samples", type=int, help="expected source-only sampling override")
    args = parser.parse_args()
    with args.package as stream:
        try:
            totals = check_materials(json.load(stream), args.grid, args.source_samples)
        except (KeyError, TypeError, ValueError, OverflowError) as error:
            print(f"camera material check failed: {error}", file=sys.stderr)
            return 1
    for name, neutron, photon in totals:
        print(f"{name} D038 group 0 totals in cm^-1: neutron {neutron:.10g}, photon {photon:.10g}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
