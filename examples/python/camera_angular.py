#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Compare P1, P3, P5 and P7 camera responses from one low16 material package."""

import argparse
import csv
import hashlib
import json
import runpy
import sys
from copy import deepcopy
from pathlib import Path
from time import perf_counter

import numpy as np
import pyalea


HERE = Path(__file__).resolve().parent
PHOTON_GRID = runpy.run_path(str(HERE / "camera_photon_grid.py"))
D039C = PHOTON_GRID["D039C"]
NEUTRON_EDGES = PHOTON_GRID["NEUTRON_EDGES"]
PHOTON_EDGES = PHOTON_GRID["MASTER_PHOTON_EDGES"]
VIEWS = PHOTON_GRID["VIEWS"]
ORDERS = (1, 3, 5, 7)
TRANSFER_KEYS = ("neutron_transfer", "prompt_transfer", "photon_transfer")
BUDGET_RTOL = 1e-13  # Match coupled material packing.
MEASURED_BINS = (("neutron", 14, 14.2), ("neutron", 10, 14), ("neutron", 0.1, 10),
                 ("photon", 0.1, 20))
CHANNELS = tuple((view, species, low, high) for view in VIEWS for species, low, high in MEASURED_BINS)
SOURCE_GROUP = int(np.searchsorted(-np.asarray(NEUTRON_EDGES), -D039C["DT_ENERGY"], side="left") - 1)
RATE_FIELDS = ("order", "seed", "view", "species", "low_mev", "high_mev",
               "direct_counts_per_s", "scattered_counts_per_s", "total_counts_per_s",
               "direct_g_lower", "direct_g_upper", "scattered_g_lower", "scattered_g_upper")


def validate_material(material, name, n, p):
    shapes = dict(
        neutron_total=(n,), neutron_excess=(n,), neutron_transfer=(8, n, n),
        photon_total=(p,), photon_excess=(p,), photon_transfer=(8, p, p),
        prompt_production=(n,), prompt_transfer=(8, n, p),
    )
    if not isinstance(material, dict):
        raise ValueError(f"{name} material must be an object")
    arrays = {}
    for key, shape in shapes.items():
        values = np.asarray(material.get(key), dtype=object)
        if values.shape != shape or not all(type(value) in (int, float) for value in values.flat):
            raise ValueError(f"{name}.{key} must be a finite numeric array of shape {shape}")
        values = values.astype(float)
        if not np.isfinite(values).all():
            raise ValueError(f"{name}.{key} must be a finite numeric array of shape {shape}")
        if key in TRANSFER_KEYS:
            if (values[0] < 0).any():
                raise ValueError(f"{name}.{key} must have nonnegative P0")
            if (np.abs(values[1:]) > values[0]).any():
                raise ValueError(f"{name}.{key} requires |Pl| <= P0")
        elif (values < 0).any():
            raise ValueError(f"{name}.{key} must be nonnegative")
        arrays[key] = values

    with np.errstate(over="ignore", invalid="ignore"):
        limits = {
            "neutron_transfer": arrays["neutron_total"] + arrays["neutron_excess"],
            "photon_transfer": arrays["photon_total"] + arrays["photon_excess"],
            "prompt_transfer": arrays["prompt_production"],
        }
        row_sums = {key: arrays[key][0].sum(axis=1) for key in TRANSFER_KEYS}
        for key, limit in limits.items():
            row_sum = row_sums[key]
            if (not np.isfinite(row_sum).all()
                    or not np.isfinite(limit).all()
                    or (row_sum - limit > limit * BUDGET_RTOL).any()):
                raise ValueError(f"{name}.{key} exceeds its P0 production budget")
        extra_neutron = arrays["neutron_excess"] + arrays["prompt_production"]
        if (not np.isfinite(arrays["neutron_total"] + extra_neutron).all()
                or not np.isfinite(row_sums["neutron_transfer"] + row_sums["prompt_transfer"]).all()):
            raise ValueError(f"{name} combined neutron and prompt production must be finite")
    if (((arrays["neutron_total"] == 0) & (extra_neutron > 0)).any()
            or ((arrays["photon_total"] == 0) & (arrays["photon_excess"] > 0)).any()):
        raise ValueError(f"{name} has nonzero excess or production in a zero-total group")


def validate_master(data):
    """Validate a flat low16 P7 package before any angular planes are dropped."""
    if not isinstance(data, dict):
        raise ValueError("the master package must be a JSON object")
    for key, expected in (("neutron_edges_mev", NEUTRON_EDGES), ("photon_edges_mev", PHOTON_EDGES)):
        edges = data.get(key)
        if (not isinstance(edges, list) or not all(type(edge) in (int, float) for edge in edges)
                or tuple(edges) != expected):
            raise ValueError(f"{key} must match the D039c low16 grid")
    if type(data.get("order")) is not int or data["order"] != 7:
        raise ValueError("the master must use order 7 (P7)")
    metadata = data.get("metadata")
    if not isinstance(metadata, dict):
        raise ValueError("metadata must be an object")
    spectra = metadata.get("spectra")
    if not isinstance(spectra, dict) or any(
            spectra.get(species) != weight for species, weight in D039C["COLLAPSE_SPECTRA"].items()):
        raise ValueError("metadata.spectra must describe flat neutron and photon weighting")
    expected_metadata = dict(coefficient_units="cm^-1", group_order=list(D039C["GROUP_ORDER"]),
                             material_order=list(D039C["MATERIAL_ORDER"]),
                             source_neutron_energy_mev=D039C["DT_ENERGY"], source_neutron_group=SOURCE_GROUP)
    for key, expected in expected_metadata.items():
        if metadata.get(key, expected) != expected:
            raise ValueError(f"metadata.{key} must be {expected}")
    if "materials" in metadata:
        compositions = metadata["materials"]
        if (not isinstance(compositions, list) or not all(isinstance(item, dict) for item in compositions)
                or [item.get("name") for item in compositions] != list(D039C["MATERIAL_ORDER"])):
            raise ValueError("metadata.materials must describe panel then collimator")
    if "seeds" in metadata:
        seeds = metadata["seeds"]
        if not isinstance(seeds, dict) or any(
                type(seeds.get(key)) is not int or not 0 <= seeds[key] <= D039C["SEED_MASK"]
                for key in ("neutron_production", "prompt_photon", "photoatomic")):
            raise ValueError("metadata.seeds must record unsigned 64-bit neutron, prompt and photoatomic seeds")
    for key in ("samples_per_energy", "source_neutron_samples"):
        if key in metadata and (type(metadata[key]) is not int or not 1 <= metadata[key] <= (1 << 32) - 1):
            raise ValueError(f"metadata.{key} must be a positive unsigned 32-bit integer")
    json.dumps(metadata, allow_nan=False)

    materials = data.get("materials")
    if not isinstance(materials, list) or len(materials) != 2:
        raise ValueError("materials must contain two dictionaries in panel, collimator order")
    for name, material in zip(D039C["MATERIAL_ORDER"], materials):
        validate_material(material, name, len(NEUTRON_EDGES) - 1, len(PHOTON_EDGES) - 1)


def truncate_materials(master, order):
    """Copy a validated P7 package and keep only planes 0 through order."""
    if type(order) is not int or order not in ORDERS:
        raise ValueError(f"order must be one of {ORDERS}")
    data = deepcopy(master)
    data["order"] = order
    for material in data["materials"]:
        for key in TRANSFER_KEYS:
            material[key] = material[key][:order + 1]
    return data


def camera_config(base, data, ray_count, cosine_bins, direction_azimuths, max_iterations):
    config = PHOTON_GRID["PHOTON_SPLIT"]["camera_config"](base, data, ray_count)
    n, p = config["neutron_groups"], config["photon_groups"]
    responses = []
    for species, low, high in MEASURED_BINS:
        edges = NEUTRON_EDGES if species == "neutron" else PHOTON_EDGES
        mask = [int(a <= high and b >= low) for a, b in zip(edges, edges[1:])]
        responses.append(mask + [0]*p if species == "neutron" else [0]*n + mask)
    config["detectors"] = [
        dict(aperture, response=response, cosine_bins=cosine_bins, direction_azimuths=direction_azimuths)
        for aperture in config["detectors"] for response in responses
    ]
    config["options"]["max_iterations"] = max_iterations
    return config


def solve_seed(system, config, seed):
    order = config["order"]
    context = f"P{order}, seed {seed}"
    try:
        result = pyalea.detector_response(system, dict(config, options=dict(config["options"], seed=seed)))
    except (ValueError, RuntimeError) as exc:
        raise RuntimeError(f"{context}: {exc}") from exc
    for key in ("rates", "direct", "scattered"):
        if not np.isfinite(result[key]).all():
            raise RuntimeError(f"{context}: nonfinite {key}")
    volumes = np.stack([detector["volumes"] for detector in config["detectors"]])
    emission = volumes[:, :, None] * config["source"]
    direct = (result["direct"] * emission).sum(axis=(1, 2))
    scattered = (result["scattered"] * emission).sum(axis=(1, 2))
    folded = direct + scattered
    forward = result["rates"]
    direct_g = result["direct"][:, :2, SOURCE_GROUP]
    scattered_g = result["scattered"][:, :2, SOURCE_GROUP]
    rows = []
    for i, (view, species, low, high) in enumerate(CHANNELS):
        channel = f"{context}, {view} {species} {low:g}–{high:g} MeV"
        for direction in ("forward", "adjoint"):
            report = result["reports"][i].get(direction)
            if (not report or not report["converged"] or report["iterations"] < 1
                    or not np.isfinite(list(report.values())).all()):
                raise RuntimeError(f"{channel}: invalid {direction} report")
        if not np.isclose(forward[i], folded[i], rtol=D039C["RECIPROCITY_RTOL"],
                          atol=D039C["RECIPROCITY_ATOL"]):
            raise RuntimeError(f"{channel}: forward {forward[i]:.16g} and folded {folded[i]:.16g} counts/s differ")
        rows.append(dict(order=order, seed=seed, view=view, species=species, low_mev=low, high_mev=high,
                         direct_counts_per_s=float(direct[i]), scattered_counts_per_s=float(scattered[i]),
                         total_counts_per_s=float(forward[i]),
                         direct_g_lower=float(direct_g[i, 0]), direct_g_upper=float(direct_g[i, 1]),
                         scattered_g_lower=float(scattered_g[i, 0]), scattered_g_upper=float(scattered_g[i, 1])))
    return rows, float(np.max(np.abs(forward - folded)))


def paired_differences(rates):
    """Compute per-channel statistics on same-seed differences from P7."""
    if set(rates) != set(ORDERS):
        return None
    summary = {}
    for order in ORDERS[:-1]:
        differences = rates[order] - rates[7]
        pairs = len(differences)
        mean = differences.mean(axis=0)
        standard_error = differences.std(axis=0, ddof=1) / np.sqrt(pairs) if pairs > 1 else None
        rows = []
        for i, (view, species, low, high) in enumerate(CHANNELS):
            row = dict(view=view, species=species, low_mev=low, high_mev=high)
            for j, component in enumerate(("scattered", "total")):
                row[f"{component}_mean_difference_counts_per_s"] = float(mean[i, j])
                row[f"{component}_standard_error_counts_per_s"] = (
                    float(standard_error[i, j]) if standard_error is not None else None)
            rows.append(row)
        summary[str(order)] = rows
    return summary


def compare(master, *, orders=ORDERS, sets=4, ray_count=8192, seed=D039C["FIRST_SEED"],
            cosine_bins=16, direction_azimuths=32, max_iterations=500):
    start = perf_counter()
    validate_master(master)
    if min(sets, ray_count, cosine_bins, direction_azimuths, max_iterations) < 1:
        raise ValueError("sets, ray_count, quadrature and max_iterations must be positive")
    if not 0 <= seed <= D039C["SEED_MASK"]:
        raise ValueError("seed must be an unsigned 64-bit integer")
    system, base = runpy.run_path(str(HERE / "03_random_ray_camera.py"))["camera"]()
    seeds = [(seed + i) & D039C["SEED_MASK"] for i in range(sets)]
    rows, rates, order_reports = [], {}, {}
    for order in orders:
        order_start = perf_counter()
        data = truncate_materials(master, order)
        config = camera_config(base, data, ray_count, cosine_bins, direction_azimuths, max_iterations)
        order_rows = []
        max_error = 0.0
        for sample_seed in seeds:
            seed_rows, error = solve_seed(system, config, sample_seed)
            order_rows.extend(seed_rows)
            max_error = max(max_error, error)
        rows.extend(order_rows)
        components = np.asarray([[row["scattered_counts_per_s"], row["total_counts_per_s"]]
                                 for row in order_rows]).reshape(sets, len(CHANNELS), 2)
        rates[order] = components
        order_reports[str(order)] = dict(
            elapsed_seconds=perf_counter() - order_start, max_abs_reciprocity_error_counts_per_s=max_error,
            negative_scattered_count=int((components[..., 0] < 0).sum()),
            minimum_scattered_counts_per_s=float(components[..., 0].min()),
        )

    volumes = base["detectors"][0]["volumes"]
    half_emissions = D039C["EMISSION"] * volumes[:2] / volumes.sum()
    performance = dict(elapsed_seconds=perf_counter() - start)
    if sys.platform in ("linux", "darwin"):
        import resource

        peak_rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        performance["peak_rss_bytes"] = peak_rss * (1024 if sys.platform == "linux" else 1)
    return rows, dict(
        orders=order_reports, seeds=seeds, neutron_edges_mev=list(NEUTRON_EDGES),
        photon_edges_mev=list(PHOTON_EDGES), measured_bins=MEASURED_BINS,
        source=dict(energy_mev=D039C["DT_ENERGY"], group_index=SOURCE_GROUP,
                    emission_per_s=D039C["EMISSION"], region_volumes_cm3=dict(zip(("lower", "upper"), volumes[:2])),
                    region_emission_per_s=dict(zip(("lower", "upper"), half_emissions))),
        options=dict(base["options"], seed=seed, ray_count=ray_count, tolerance=1e-13, max_iterations=max_iterations),
        mode="combined", cosine_bins=cosine_bins, direction_azimuths=direction_azimuths,
        focus=base["focus"], libalea=pyalea.version(),
        reciprocity=dict(relative_tolerance=D039C["RECIPROCITY_RTOL"],
                         absolute_tolerance_counts_per_s=D039C["RECIPROCITY_ATOL"]),
        paired_difference="order minus P7", paired_vs_p7=paired_differences(rates), performance=performance,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("master", type=Path, help="low16 P7 material package")
    parser.add_argument("directory", type=Path, help="output directory")
    parser.add_argument("--order", type=int, choices=ORDERS, help="run a single order (default: all four)")
    parser.add_argument("--sets", type=D039C["positive_int"], default=4, help="paired chord sets")
    parser.add_argument("--ray-count", type=D039C["positive_int"], default=8192, help="chords per set")
    parser.add_argument("--seed", type=int, default=D039C["FIRST_SEED"], help="first of the consecutive seeds")
    parser.add_argument("--cosine-bins", type=D039C["positive_int"], default=16, help="aperture cosine bins")
    parser.add_argument("--direction-azimuths", type=D039C["positive_int"], default=32, help="aperture azimuth bins")
    parser.add_argument("--max-iterations", type=D039C["positive_int"], default=500, help="source iteration cap")
    args = parser.parse_args()
    if not 0 <= args.seed <= D039C["SEED_MASK"]:
        parser.error("--seed must be an unsigned 64-bit integer")
    try:
        rates_path = args.directory / "rates.csv"
        summary_path = args.directory / "summary.json"
        if any(path.resolve() == args.master.resolve() for path in (rates_path, summary_path)):
            raise ValueError("an output path would overwrite the master package")
        raw = args.master.read_bytes()
        master = json.loads(raw)
        orders = (args.order,) if args.order else ORDERS
        rows, summary = compare(master, orders=orders, sets=args.sets, seed=args.seed, ray_count=args.ray_count,
                                cosine_bins=args.cosine_bins, direction_azimuths=args.direction_azimuths,
                                max_iterations=args.max_iterations)
        summary.update(master_file=args.master.name, master_sha256=hashlib.sha256(raw).hexdigest(),
                       material_metadata=master["metadata"])
        summary_text = json.dumps(summary, indent=2, allow_nan=False) + "\n"
        args.directory.mkdir(parents=True, exist_ok=True)
        with rates_path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=RATE_FIELDS)
            writer.writeheader()
            writer.writerows(rows)
        summary_path.write_text(summary_text, encoding="utf-8")
    except (OSError, ValueError, RuntimeError, OverflowError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    print(f"Checked {len(orders)} angular order(s) on {args.sets} chord set(s). Saved results to {args.directory}")


if __name__ == "__main__":
    main()
