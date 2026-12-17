#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Compare the D039c fine camera with and without the 0.3 MeV photon edge."""

import argparse
import csv
import hashlib
import json
import runpy
from copy import deepcopy
from pathlib import Path

import numpy as np
import pyalea


HERE = Path(__file__).resolve().parent
D039C = runpy.run_path(str(HERE / "07_material_camera.py"))
VIEWS = ("upper", "lower")
DETECTOR_BOUNDS_MEV = (0.1, 0.5)
RATE_FIELDS = ("seed", "view", "merged_counts_per_s", "split_counts_per_s",
               "difference_counts_per_s")


def merge_low_photons(data):
    """Return a new fine package with the last two photon groups merged at P1."""
    if not isinstance(data, dict) or D039C["spectral_grid"](data) != "fine":
        raise ValueError("expected the D039c fine neutron and photon grids")
    if type(data.get("order")) is not int or data["order"] != 1:
        raise ValueError("the fine package must use order 1 (P1)")
    metadata = data.get("metadata")
    if not isinstance(metadata, dict):
        raise ValueError("metadata must be an object")
    spectra = metadata.get("spectra", D039C["COLLAPSE_SPECTRA"])
    if not isinstance(spectra, dict) or any(
            spectra.get(species) != weight for species, weight in D039C["COLLAPSE_SPECTRA"].items()):
        raise ValueError("metadata.spectra must describe flat neutron and photon weighting")
    if metadata.get("coefficient_units", "cm^-1") != "cm^-1":
        raise ValueError("metadata.coefficient_units must be cm^-1")
    for key, order in (("material_order", D039C["MATERIAL_ORDER"]),
                       ("group_order", D039C["GROUP_ORDER"])):
        if metadata.get(key, list(order)) != list(order):
            raise ValueError(f"metadata.{key} must list {' then '.join(order)}")
    if "materials" in metadata:
        compositions = metadata["materials"]
        if (not isinstance(compositions, list) or not all(isinstance(item, dict) for item in compositions)
                or [item.get("name") for item in compositions] != list(D039C["MATERIAL_ORDER"])):
            raise ValueError("metadata.materials must describe panel then collimator")
    json.dumps(metadata, allow_nan=False)

    photon_edges = data["photon_edges_mev"]
    n, p = len(data["neutron_edges_mev"]) - 1, len(photon_edges) - 1
    shapes = dict(
        neutron_total=(n,), neutron_excess=(n,), neutron_transfer=(2, n, n),
        photon_total=(p,), photon_excess=(p,), photon_transfer=(2, p, p),
        prompt_production=(n,), prompt_transfer=(2, n, p),
    )
    materials = data.get("materials")
    if not isinstance(materials, list) or len(materials) != 2:
        raise ValueError("materials must contain two dictionaries in panel, collimator order")
    merged = deepcopy(data)
    merged["photon_edges_mev"].pop(-2)
    merged["metadata"]["photon_group_merge"] = dict(
        original_photon_edges_mev=list(photon_edges), removed_edge_mev=photon_edges[-2],
        incoming_weighting="energy interval width", outgoing_aggregation="sum",
    )
    weights = -np.diff(photon_edges[-3:])
    weights /= weights.sum()
    for name, material in zip(D039C["MATERIAL_ORDER"], merged["materials"]):
        if not isinstance(material, dict):
            raise ValueError(f"{name} material must be an object")
        for key, shape in shapes.items():
            try:
                values = np.asarray(material.get(key))
                valid = (values.shape == shape and values.dtype.kind in "iuf"
                         and np.isfinite(values).all())
            except ValueError:
                valid = False
            if not valid:
                raise ValueError(f"{name}.{key} must be a finite numeric array of shape {shape}")
        for key in ("photon_total", "photon_excess"):
            values = np.asarray(material[key], dtype=float)
            material[key] = [*material[key][:-2], float(values[-2:] @ weights)]
        for key in ("prompt_transfer", "photon_transfer"):
            values = np.asarray(material[key], dtype=float)
            # Outgoing coefficients already integrate over their energy intervals.
            with np.errstate(over="ignore"):
                outgoing = np.concatenate((values[..., :-2], values[..., -2:].sum(axis=-1, keepdims=True)),
                                          axis=-1)
            if key == "photon_transfer":
                incoming = (outgoing[:, -2:, :] * weights[None, :, None]).sum(axis=1, keepdims=True)
                outgoing = np.concatenate((outgoing[:, :-2, :], incoming), axis=1)
            if not np.isfinite(outgoing).all():
                raise ValueError(f"{name}.{key} overflowed while merging photon groups")
            material[key] = outgoing.tolist()
    return merged


def camera_config(base, data, ray_count):
    neutron_edges = data["neutron_edges_mev"]
    photon_edges = data["photon_edges_mev"]
    n, p = len(neutron_edges) - 1, len(photon_edges) - 1
    low, high = DETECTOR_BOUNDS_MEV
    response = [0]*n + [int(a <= high and b >= low) for a, b in zip(photon_edges, photon_edges[1:])]
    detectors = [dict(detector, response=response, cosine_bins=16, direction_azimuths=32)
                 for detector in base["detectors"][1::2]]
    volumes = detectors[0]["volumes"]
    group = int(np.searchsorted(-np.asarray(neutron_edges), -D039C["DT_ENERGY"], side="left") - 1)
    source = np.zeros((len(volumes), n + p))
    source[volumes > 0, group] = D039C["EMISSION"] / volumes.sum()
    options = dict(base["options"], ray_count=ray_count, tolerance=1e-13, max_iterations=100)
    return dict(base, detectors=detectors, neutron_groups=n, photon_groups=p,
                materials=data["materials"], order=data["order"], source=source,
                options=options, mode="combined")


def checked_rates(system, config, seed, case):
    context = f"{case}, seed {seed}"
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
    for i, view in enumerate(VIEWS):
        for direction in ("forward", "adjoint"):
            report = result["reports"][i].get(direction)
            if (not report or not report["converged"] or report["iterations"] < 1
                    or not np.isfinite(list(report.values())).all()):
                raise RuntimeError(f"{context}, {view}: invalid {direction} report")
        if direct[i] != 0:
            raise RuntimeError(f"{context}, {view}: expected zero direct counts/s, got {direct[i]:.16g}")
        if not np.isclose(forward[i], folded[i], rtol=D039C["RECIPROCITY_RTOL"],
                          atol=D039C["RECIPROCITY_ATOL"]):
            raise RuntimeError(f"{context}, {view}: forward {forward[i]:.16g} and "
                               f"folded {folded[i]:.16g} counts/s differ")
    return forward, np.abs(forward - folded)


def compare(split, merged, *, sets=4, ray_count=4096, seed=D039C["FIRST_SEED"]):
    """Solve both packages on each chord seed and summarize the paired rates."""
    if sets < 1 or ray_count < 1 or not 0 <= seed <= D039C["SEED_MASK"]:
        raise ValueError("sets and ray_count must be positive and seed must be an unsigned 64-bit integer")
    camera = runpy.run_path(str(HERE / "03_random_ray_camera.py"))
    system, base = camera["camera"]()
    split_config = camera_config(base, split, ray_count)
    merged_config = camera_config(base, merged, ray_count)
    seeds = [(seed + i) & D039C["SEED_MASK"] for i in range(sets)]
    rows = []
    max_error = 0.0
    for sample_seed in seeds:
        merged_rates, merged_error = checked_rates(system, merged_config, sample_seed, "merged")
        split_rates, split_error = checked_rates(system, split_config, sample_seed, "split")
        max_error = max(max_error, float(merged_error.max()), float(split_error.max()))
        for view, merged_rate, split_rate in zip(VIEWS, merged_rates, split_rates):
            rows.append(dict(seed=sample_seed, view=view, merged_counts_per_s=float(merged_rate),
                             split_counts_per_s=float(split_rate),
                             difference_counts_per_s=float(split_rate - merged_rate)))

    summary = {}
    for view in VIEWS:
        view_rows = [row for row in rows if row["view"] == view]
        differences = [row["difference_counts_per_s"] for row in view_rows]
        summary[view] = dict(
            merged_mean_counts_per_s=float(np.mean([row["merged_counts_per_s"] for row in view_rows])),
            split_mean_counts_per_s=float(np.mean([row["split_counts_per_s"] for row in view_rows])),
            difference_mean_counts_per_s=float(np.mean(differences)),
            difference_standard_error_counts_per_s=(
                float(np.std(differences, ddof=1) / np.sqrt(sets)) if sets > 1 else None),
        )
    return rows, dict(
        difference="split minus merged", views=summary, seeds=seeds,
        detector_bounds_mev=list(DETECTOR_BOUNDS_MEV), cosine_bins=16, direction_azimuths=32,
        split_photon_edges_mev=split["photon_edges_mev"], merged_photon_edges_mev=merged["photon_edges_mev"],
        source_energy_mev=D039C["DT_ENERGY"], source_emission_per_s=D039C["EMISSION"],
        options=dict(split_config["options"], seed=seed), focus=base["focus"], libalea=pyalea.version(),
        reciprocity=dict(relative_tolerance=D039C["RECIPROCITY_RTOL"],
                         absolute_tolerance_counts_per_s=D039C["RECIPROCITY_ATOL"],
                         max_abs_error_counts_per_s=max_error),
        direct_counts_per_s=0.0,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("materials", type=Path, help="D039c fine P1 material package")
    parser.add_argument("directory", type=Path, help="output directory")
    parser.add_argument("--sets", type=D039C["positive_int"], default=4, help="paired chord sets")
    parser.add_argument("--ray-count", type=D039C["positive_int"], default=4096, help="chords per set")
    parser.add_argument("--seed", type=int, default=D039C["FIRST_SEED"], help="first of the consecutive seeds")
    args = parser.parse_args()
    if not 0 <= args.seed <= D039C["SEED_MASK"]:
        parser.error("--seed must be an unsigned 64-bit integer")
    try:
        outputs = [args.directory / name for name in ("merged.json", "rates.csv", "summary.json")]
        if any(path.resolve() == args.materials.resolve() for path in outputs):
            raise ValueError("an output path would overwrite the input material package")
        raw = args.materials.read_bytes()
        split = json.loads(raw)
        merged = merge_low_photons(split)
        merged_text = json.dumps(merged, allow_nan=False) + "\n"
        rows, summary = compare(split, merged, sets=args.sets, ray_count=args.ray_count, seed=args.seed)
        summary.update(material_file=args.materials.name, material_sha256=hashlib.sha256(raw).hexdigest(),
                       merged_sha256=hashlib.sha256(merged_text.encode("utf-8")).hexdigest())
        summary_text = json.dumps(summary, indent=2, allow_nan=False) + "\n"
        args.directory.mkdir(parents=True, exist_ok=True)
        outputs[0].write_text(merged_text, encoding="utf-8", newline="\n")
        with outputs[1].open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=RATE_FIELDS)
            writer.writeheader()
            writer.writerows(rows)
        outputs[2].write_text(summary_text, encoding="utf-8")
    except (OSError, ValueError, RuntimeError, OverflowError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    print(f"Checked {args.sets} paired chord set(s). Saved results to {args.directory}")


if __name__ == "__main__":
    main()
