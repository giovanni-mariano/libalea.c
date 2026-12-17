#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Smoke check the D038 material package against independent ACE totals."""

import argparse
import json
import math
import sys


NEUTRON_EDGES = [14.2, 14, 10, 5, 1, 0.1]
PHOTON_EDGES = [20, 10, 5, 2, 1, 0.5, 0.1]
FIRST_GROUP_TOTALS = {
    # Independent integration of the Lib80x and eprdata14 pointwise totals.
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


def check_materials(package):
    require(package["neutron_edges_mev"] == NEUTRON_EDGES, "unexpected neutron group edges")
    require(package["photon_edges_mev"] == PHOTON_EDGES, "unexpected photon group edges")
    order = package["order"]
    require(type(order) is int and 0 <= order <= 32, "order must be an integer from 0 to 32")
    mats = package["materials"]
    require(len(mats) == 2, "expected two camera materials")
    names = [entry["name"] for entry in package["metadata"]["materials"]]
    require(names == list(FIRST_GROUP_TOTALS), "expected panel then collimator in provenance")
    n, p = len(NEUTRON_EDGES) - 1, len(PHOTON_EDGES) - 1
    totals = []
    for name, material in zip(names, mats):
        for key, count in (("neutron_total", n), ("neutron_excess", n),
                           ("photon_total", p), ("photon_excess", p), ("prompt_production", n)):
            check_vector(material[key], count, f"{name} {key}", nonnegative=True)
        for species, groups, expected in zip(("neutron", "photon"), (n, p), FIRST_GROUP_TOTALS[name]):
            total = material[f"{species}_total"]
            require(math.isclose(total[0], expected, rel_tol=1e-6),
                    f"{name} {species} group 0 total {total[0]:.10g} differs from {expected:.8f} cm^-1")
            budget = [t + x for t, x in zip(total, material[f"{species}_excess"])]
            check_transfer(material[f"{species}_transfer"], order, groups, groups, budget,
                           f"{name} {species}_transfer")
        check_transfer(material["prompt_transfer"], order, n, p, material["prompt_production"],
                       f"{name} prompt_transfer")
        require(math.fsum(material["prompt_transfer"][0][0]) > 0,
                f"{name} has no retained prompt photons in neutron group 0")
        totals.append((name, material["neutron_total"][0], material["photon_total"][0]))
    return totals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", type=argparse.FileType("r"), help="camera_material JSON file")
    args = parser.parse_args()
    with args.package as stream:
        try:
            totals = check_materials(json.load(stream))
        except (KeyError, TypeError, ValueError, OverflowError) as error:
            print(f"camera material check failed: {error}", file=sys.stderr)
            return 1
    for name, neutron, photon in totals:
        print(f"{name} group 0 totals in cm^-1: neutron {neutron:.10g}, photon {photon:.10g}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
