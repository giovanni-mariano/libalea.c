#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Compare uniform and adaptive low-energy photon grids from one D039c.2 master."""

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
PHOTON_SPLIT = runpy.run_path(str(HERE / "camera_photon_split.py"))
D039C = PHOTON_SPLIT["D039C"]
NEUTRON_EDGES, FINE_PHOTON_EDGES = D039C["SPECTRAL_GRIDS"]["fine"]
LOW_GROUPS = 16
MASTER_PHOTON_EDGES = FINE_PHOTON_EDGES[:-3] + tuple(i / 40 for i in range(20, 3, -1))
GRIDS = ("2", "4", "8", "16", "adaptive8")
VIEWS = PHOTON_SPLIT["VIEWS"]
MEASURED_BINS_MEV = ((0.1, 0.3), (0.3, 0.5))
CHANNELS = tuple((view, low, high) for view in VIEWS for low, high in MEASURED_BINS_MEV)
RATE_FIELDS = ("grid", "seed", "view", "low_mev", "high_mev", "forward_counts_per_s",
               "scattered_g_lower", "scattered_g_upper")


def validate_master(data):
    """Validate the fine neutron grid and the 30-group photon master package."""
    if not isinstance(data, dict):
        raise ValueError("the master package must be a JSON object")
    for key, expected in (("neutron_edges_mev", NEUTRON_EDGES), ("photon_edges_mev", MASTER_PHOTON_EDGES)):
        edges = data.get(key)
        if (not isinstance(edges, list) or not all(type(edge) in (int, float) for edge in edges)
                or tuple(edges) != expected):
            raise ValueError(f"{key} must match the D039c.2 master grid")
    if type(data.get("order")) is not int or data["order"] != 1:
        raise ValueError("the master must use order 1 (P1)")
    metadata = data.get("metadata")
    if not isinstance(metadata, dict):
        raise ValueError("metadata must be an object")
    spectra = metadata.get("spectra")
    if not isinstance(spectra, dict) or any(
            spectra.get(species) != weight for species, weight in D039C["COLLAPSE_SPECTRA"].items()):
        raise ValueError("metadata.spectra must describe flat neutron and photon weighting")
    expected_metadata = dict(coefficient_units="cm^-1", group_order=list(D039C["GROUP_ORDER"]),
                             material_order=list(D039C["MATERIAL_ORDER"]))
    for key, expected in expected_metadata.items():
        if metadata.get(key, expected) != expected:
            raise ValueError(f"metadata.{key} must be {expected}")
    if "seeds" in metadata:
        seeds = metadata["seeds"]
        seed_keys = ("neutron_production", "prompt_photon", "photoatomic")
        if not isinstance(seeds, dict) or any(
                type(seeds.get(key)) is not int or not 0 <= seeds[key] <= D039C["SEED_MASK"]
                for key in seed_keys):
            raise ValueError("metadata.seeds must record unsigned 64-bit neutron, prompt and photoatomic seeds")
    for key in ("samples_per_energy", "source_neutron_samples"):
        if key in metadata:
            count = metadata[key]
            if type(count) is not int or not 1 <= count <= (1 << 32) - 1:
                raise ValueError(f"metadata.{key} must be an integer from 1 to {(1 << 32) - 1}")
    if "materials" in metadata:
        compositions = metadata["materials"]
        if (not isinstance(compositions, list) or not all(isinstance(item, dict) for item in compositions)
                or [item.get("name") for item in compositions] != list(D039C["MATERIAL_ORDER"])):
            raise ValueError("metadata.materials must describe panel then collimator")
    json.dumps(metadata, allow_nan=False)

    n, p = len(NEUTRON_EDGES) - 1, len(MASTER_PHOTON_EDGES) - 1
    shapes = dict(
        neutron_total=(n,), neutron_excess=(n,), neutron_transfer=(2, n, n),
        photon_total=(p,), photon_excess=(p,), photon_transfer=(2, p, p),
        prompt_production=(n,), prompt_transfer=(2, n, p),
    )
    materials = data.get("materials")
    if not isinstance(materials, list) or len(materials) != 2:
        raise ValueError("materials must contain two dictionaries in panel, collimator order")
    for name, material in zip(D039C["MATERIAL_ORDER"], materials):
        if not isinstance(material, dict):
            raise ValueError(f"{name} material must be an object")
        for key, shape in shapes.items():
            values = np.asarray(material.get(key), dtype=object)
            if (values.shape != shape or not all(type(value) in (int, float) for value in values.flat)
                    or not np.isfinite(values.astype(float)).all()):
                raise ValueError(f"{name}.{key} must be a finite numeric array of shape {shape}")
    if min(materials[1]["photon_total"][-LOW_GROUPS:]) <= 0:
        raise ValueError("collimator.photon_total must be positive below 0.5 MeV")


def photon_edge_indices(grid, tungsten_total):
    """Return master edge indices that define the requested photon grid."""
    master_groups = len(MASTER_PHOTON_EDGES) - 1
    low_start = master_groups - LOW_GROUPS
    if grid == "adaptive8":
        midpoint = low_start + LOW_GROUPS // 2
        bins = [(low_start, midpoint), (midpoint, master_groups)]

        def contrast(index):
            first, last = bins[index]
            totals = tungsten_total[first:last]
            # The maximum-to-minimum ratio has the same ordering as the log range.
            return max(totals) / min(totals)

        while len(bins) < 8:
            # Bins are in descending energy order. max keeps the first in a tie.
            index = max((i for i, (a, b) in enumerate(bins) if b - a > 1), key=contrast)
            first, last = bins[index]
            mid = (first + last) // 2
            bins[index:index + 1] = [(first, mid), (mid, last)]
        return list(range(low_start)) + [first for first, _ in bins] + [master_groups]
    if grid not in GRIDS:
        raise ValueError(f"unknown photon grid {grid}")
    return list(range(low_start)) + list(range(low_start, master_groups + 1, LOW_GROUPS // int(grid)))


def coarsen_photons(master, grid):
    """Collapse a validated master onto the requested grid without mutating it."""
    indices = photon_edge_indices(grid, master["materials"][1]["photon_total"])
    data = deepcopy(master)
    if grid == "16":
        return data
    photon_edges = master["photon_edges_mev"]
    data["photon_edges_mev"] = [photon_edges[i] for i in indices]
    data["metadata"]["photon_grid_collapse"] = dict(
        grid=grid, master_photon_edges_mev=list(photon_edges),
        incoming_weighting="energy interval width", outgoing_aggregation="sum",
    )
    widths = -np.diff(photon_edges)
    widths[-LOW_GROUPS:] = 1 / 40  # These intervals are equal by construction.
    outgoing = np.zeros((len(widths), len(indices) - 1))
    incoming = outgoing.T.copy()
    for j, (first, last) in enumerate(zip(indices, indices[1:])):
        outgoing[first:last, j] = 1
        incoming[j, first:last] = widths[first:last] / widths[first:last].sum()
    for name, material in zip(D039C["MATERIAL_ORDER"], data["materials"]):
        with np.errstate(over="ignore", invalid="ignore"):
            collapsed = dict(
                photon_total=incoming @ np.asarray(material["photon_total"], dtype=float),
                photon_excess=incoming @ np.asarray(material["photon_excess"], dtype=float),
                photon_transfer=incoming @ (np.asarray(material["photon_transfer"], dtype=float) @ outgoing),
                prompt_transfer=np.asarray(material["prompt_transfer"], dtype=float) @ outgoing,
            )
        for key, values in collapsed.items():
            if not np.isfinite(values).all():
                raise ValueError(f"{name}.{key} overflowed while coarsening photon groups")
            material[key] = values.tolist()
    return data


def camera_config(base, data, ray_count):
    config = PHOTON_SPLIT["camera_config"](base, data, ray_count)
    n = config["neutron_groups"]
    edges = data["photon_edges_mev"]
    config["detectors"] = [
        dict(detector, response=[0]*n + [int(a <= high and b >= low) for a, b in zip(edges, edges[1:])])
        for detector in config["detectors"] for low, high in MEASURED_BINS_MEV
    ]
    return config


def solve_seed(system, config, seed, grid, source_group):
    context = f"grid {grid}, seed {seed}"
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
    folded = direct + (result["scattered"] * emission).sum(axis=(1, 2))
    forward = result["rates"]
    rows = []
    for i, (view, low, high) in enumerate(CHANNELS):
        channel = f"{context}, {view} {low:g}–{high:g} MeV"
        for direction in ("forward", "adjoint"):
            report = result["reports"][i].get(direction)
            if (not report or not report["converged"] or report["iterations"] < 1
                    or not np.isfinite(list(report.values())).all()):
                raise RuntimeError(f"{channel}: invalid {direction} report")
        if direct[i] != 0:
            raise RuntimeError(f"{channel}: expected zero direct counts/s, got {direct[i]:.16g}")
        if not np.isclose(forward[i], folded[i], rtol=D039C["RECIPROCITY_RTOL"],
                          atol=D039C["RECIPROCITY_ATOL"]):
            raise RuntimeError(f"{channel}: forward {forward[i]:.16g} and folded {folded[i]:.16g} counts/s differ")
        lower_g, upper_g = result["scattered"][i, :2, source_group]
        rows.append(dict(grid=grid, seed=seed, view=view, low_mev=low, high_mev=high,
                         forward_counts_per_s=float(forward[i]),
                         scattered_g_lower=float(lower_g), scattered_g_upper=float(upper_g)))
    return rows, float(np.max(np.abs(forward - folded)))


def paired_totals(rates):
    """Compare each grid's paired 0.1–0.5 MeV totals with grid 16."""
    if "16" not in rates or len(rates) == 1:
        return None
    baseline = rates["16"].reshape(-1, len(VIEWS), len(MEASURED_BINS_MEV)).sum(axis=2)
    pairs = {}
    for grid, values in rates.items():
        if grid == "16":
            continue
        totals = values.reshape(-1, len(VIEWS), len(MEASURED_BINS_MEV)).sum(axis=2)
        differences = totals - baseline
        series = dict(zip(VIEWS, differences.T), both_views=differences.sum(axis=1))
        pairs[grid] = {
            view: dict(mean_difference_counts_per_s=float(series_values.mean()),
                       standard_error_counts_per_s=(
                           float(series_values.std(ddof=1) / np.sqrt(len(series_values)))
                           if len(series_values) > 1 else None))
            for view, series_values in series.items()
        }
    return pairs


def compare(master, *, grids=GRIDS, sets=4, ray_count=4096, seed=D039C["FIRST_SEED"]):
    start = perf_counter()
    validate_master(master)
    if sets < 1 or ray_count < 1 or not 0 <= seed <= D039C["SEED_MASK"]:
        raise ValueError("sets and ray_count must be positive and seed must be an unsigned 64-bit integer")
    system, base = runpy.run_path(str(HERE / "03_random_ray_camera.py"))["camera"]()
    seeds = [(seed + i) & D039C["SEED_MASK"] for i in range(sets)]
    source_group = int(np.searchsorted(-np.asarray(NEUTRON_EDGES), -D039C["DT_ENERGY"], side="left") - 1)
    rows, rates, grid_reports = [], {}, {}
    for grid in grids:
        grid_start = perf_counter()
        data = coarsen_photons(master, grid)
        config = camera_config(base, data, ray_count)
        grid_rows = []
        max_error = 0.0
        for sample_seed in seeds:
            seed_rows, error = solve_seed(system, config, sample_seed, grid, source_group)
            grid_rows.extend(seed_rows)
            max_error = max(max_error, error)
        rows.extend(grid_rows)
        rates[grid] = np.asarray([row["forward_counts_per_s"] for row in grid_rows]).reshape(sets, len(CHANNELS))
        grid_reports[grid] = dict(photon_edges_mev=data["photon_edges_mev"],
                                  elapsed_seconds=perf_counter() - grid_start,
                                  max_abs_reciprocity_error_counts_per_s=max_error)

    volumes = base["detectors"][0]["volumes"]
    half_emissions = D039C["EMISSION"] * volumes[:2] / volumes.sum()
    performance = dict(elapsed_seconds=perf_counter() - start)
    if sys.platform in ("linux", "darwin"):
        import resource

        peak_rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        performance["peak_rss_bytes"] = peak_rss * (1024 if sys.platform == "linux" else 1)
    return rows, dict(
        grids=grid_reports, seeds=seeds, neutron_edges_mev=list(NEUTRON_EDGES),
        measured_bins_mev=MEASURED_BINS_MEV, direct_counts_per_s=0.0,
        source=dict(energy_mev=D039C["DT_ENERGY"], group_index=source_group,
                    emission_per_s=D039C["EMISSION"], region_volumes_cm3=dict(zip(("lower", "upper"), volumes[:2])),
                    region_emission_per_s=dict(zip(("lower", "upper"), half_emissions))),
        options=dict(base["options"], seed=seed, ray_count=ray_count, tolerance=1e-13, max_iterations=100),
        mode="combined", cosine_bins=16, direction_azimuths=32, focus=base["focus"], libalea=pyalea.version(),
        reciprocity=dict(relative_tolerance=D039C["RECIPROCITY_RTOL"],
                         absolute_tolerance_counts_per_s=D039C["RECIPROCITY_ATOL"]),
        paired_difference="grid minus 16", paired_totals_vs_16=paired_totals(rates), performance=performance,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("master", type=Path, help="D039c.2 master P1 material package")
    parser.add_argument("directory", type=Path, help="output directory")
    parser.add_argument("--sets", type=D039C["positive_int"], default=4, help="paired chord sets")
    parser.add_argument("--ray-count", type=D039C["positive_int"], default=4096, help="chords per set")
    parser.add_argument("--seed", type=int, default=D039C["FIRST_SEED"], help="first of the consecutive seeds")
    parser.add_argument("--grid", choices=GRIDS, help="run a single photon grid (default: all five)")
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
        grids = (args.grid,) if args.grid else GRIDS
        rows, summary = compare(master, grids=grids, sets=args.sets, ray_count=args.ray_count, seed=args.seed)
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
    print(f"Checked {len(grids)} photon grid(s) on {args.sets} chord set(s). Saved results to {args.directory}")


if __name__ == "__main__":
    main()
