#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Run the coupled tokamak camera with a JSON file of macroscopic group data.

Run python 07_material_camera.py materials.json output to write camera.grn,
rates.csv and report.json. The material list contains the panel first and
the collimator second, with coefficients in cm⁻¹. Transfer axes are Legendre
degree, incident group and outgoing group. Neutrons precede photons.
Use --spectral to score the common D038 energy bins on any D039c grid.
"""

import argparse
import csv
import hashlib
import json
import runpy
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import pyalea


NEUTRON_EDGES = (14.2, 14, 10, 5, 1, 0.1)
PHOTON_EDGES = (20, 10, 5, 2, 1, 0.5, 0.1)
SPECTRAL_GRIDS = {
    "coarse": (NEUTRON_EDGES, PHOTON_EDGES),
    "intermediate": (
        (14.2, 14.15, 14.05, 14, 12, 10, 7.5, 5, 3, 1, 0.5, 0.25, 0.1),
        (20, 10, 7.5, 5, 3, 2, 1, 0.5, 0.1),
    ),
    "fine": (
        (14.2, 14.175, 14.15, 14.125, 14.075, 14.05, 14.025, 14, 13, 12, 11,
         10, 8.75, 7.5, 6.25, 5, 4, 3, 2, 1, 0.75, 0.5, 0.375, 0.25, 0.1),
        (20, 15, 10, 8.75, 7.5, 6.25, 5, 4, 3, 2.5, 2, 1.5, 1, 0.75, 0.5, 0.3, 0.1),
    ),
}
GROUP_ORDER = ("neutron", "photon")
GRID_KEYS = ("neutron_edges_mev", "photon_edges_mev")
COLLAPSE_SPECTRA = dict.fromkeys(GROUP_ORDER, "flat in energy")
MATERIAL_ORDER = ("panel", "collimator")
DT_ENERGY = 14.1  # MeV
EMISSION = 1e6  # neutrons/s
FIRST_SEED = 9401
SEED_MASK = (1 << 64) - 1
RECIPROCITY_RTOL = 1e-10
RECIPROCITY_ATOL = 1e-12  # counts/s


def spectral_grid(data):
    pair = []
    for i, key in enumerate(GRID_KEYS):
        edges = data.get(key)
        if (not isinstance(edges, list) or not all(type(edge) in (int, float) for edge in edges)
                or not any(edges == list(grid[i]) for grid in SPECTRAL_GRIDS.values())):
            raise ValueError(f"{key} must match a D039c descending grid")
        pair.append(tuple(edges))
    for name, grid in SPECTRAL_GRIDS.items():
        if tuple(pair) == grid:
            return name
    raise ValueError("neutron_edges_mev and photon_edges_mev must form a D039c grid pair")


def load_materials(path, *, spectral=False):
    raw = path.read_bytes()
    data = json.loads(raw)
    if not isinstance(data, dict):
        raise ValueError("material JSON must be an object")
    if spectral:
        spectral_grid(data)
    else:
        for key, edges in zip(GRID_KEYS, SPECTRAL_GRIDS["coarse"]):
            if data.get(key) != list(edges):
                raise ValueError(f"{key} must be the descending grid {list(edges)}")
    order = data.get("order")
    if type(order) is not int or not 0 <= order <= 32:
        raise ValueError("order must be an integer from 0 to 32")
    if spectral and order != 1:
        raise ValueError("order must be 1 (P1) in spectral mode")
    metadata = data.get("metadata")
    if not isinstance(metadata, dict):
        raise ValueError("metadata must be an object")
    if spectral and "spectra" in metadata:
        spectra = metadata["spectra"]
        if not isinstance(spectra, dict) or any(
                spectra.get(species) != weight for species, weight in COLLAPSE_SPECTRA.items()):
            raise ValueError("metadata.spectra must describe flat neutron and photon weighting")
    if "group_order" in metadata and metadata["group_order"] != list(GROUP_ORDER):
        raise ValueError("metadata.group_order must list neutron then photon")
    if "material_order" in metadata and metadata["material_order"] != list(MATERIAL_ORDER):
        raise ValueError("metadata.material_order must list panel then collimator")
    if "materials" in metadata:
        compositions = metadata["materials"]
        if (not isinstance(compositions, list)
                or not all(isinstance(entry, dict) for entry in compositions)
                or [entry.get("name") for entry in compositions] != list(MATERIAL_ORDER)):
            raise ValueError("metadata.materials must describe panel then collimator")
    json.dumps(metadata, allow_nan=False)

    materials = data.get("materials")
    if not isinstance(materials, list) or len(materials) != 2:
        raise ValueError("materials must contain two dictionaries in panel, collimator order")
    n, p = (len(data[key]) - 1 for key in GRID_KEYS)
    shapes = dict(
        neutron_total=(n,), neutron_excess=(n,), neutron_transfer=(order + 1, n, n),
        photon_total=(p,), photon_excess=(p,), photon_transfer=(order + 1, p, p),
        prompt_production=(n,), prompt_transfer=(order + 1, n, p),
    )
    for name, material in zip(MATERIAL_ORDER, materials):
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
    return data, hashlib.sha256(raw).hexdigest()


def spectral_detectors(channels, detectors, neutron_edges, photon_edges):
    """Repeat each aperture with a unit response for each group in a D038 bin."""
    transport_grids = (neutron_edges, photon_edges)
    counts = [len(edges) - 1 for edges in transport_grids]
    rows = []
    bins = []
    for i, (channel, detector) in enumerate(zip(channels, detectors)):
        species_index = i % 2
        edges = transport_grids[species_index]
        coarse = SPECTRAL_GRIDS["coarse"][species_index]
        offset = sum(counts[:species_index])
        for high, low in zip(coarse, coarse[1:]):
            start = offset + edges.index(high)
            stop = offset + edges.index(low)
            response = [0]*start + [1]*(stop - start) + [0]*(sum(counts) - stop)
            rows.append(dict(detector, response=response))
            bins.append(dict(channel=f"{channel} {low:g}–{high:g} MeV",
                             view=channel.split()[0], species=GROUP_ORDER[species_index],
                             energy_bounds_mev=[low, high]))
    return rows, bins


def solve(path, *, ray_count=8192, sets=2, seed=FIRST_SEED,
          cosine_bins=48, direction_azimuths=64, spectral=False):
    start = perf_counter()
    data, digest = load_materials(path, spectral=spectral)
    camera = runpy.run_path(str(Path(__file__).with_name("03_random_ray_camera.py")))
    system, config = camera["camera"]()
    channels = camera["CHANNELS"]
    neutron_edges, photon_edges = (data[key] for key in GRID_KEYS)
    n, p = len(neutron_edges) - 1, len(photon_edges) - 1
    for index, detector in enumerate(config["detectors"]):
        detector.update(response=([1]*n + [0]*p) if index % 2 == 0 else ([0]*n + [1]*p),
                        cosine_bins=cosine_bins, direction_azimuths=direction_azimuths)
    if spectral:
        config["detectors"], bins = spectral_detectors(
            channels, config["detectors"], neutron_edges, photon_edges)
        channels = [bin_info["channel"] for bin_info in bins]
    volumes = np.stack([detector["volumes"] for detector in config["detectors"]])
    plasma_volumes = volumes[0]
    dt_group = int(np.searchsorted(-np.asarray(neutron_edges), -DT_ENERGY, side="left") - 1)
    source = np.zeros((len(plasma_volumes), n + p))
    source[plasma_volumes > 0, dt_group] = EMISSION / plasma_volumes.sum()
    options = dict(config["options"], ray_count=ray_count, seed=seed, max_iterations=100)
    if spectral:
        # A weak spectral bin can resolve residuals hidden in the species total.
        options["tolerance"] = 1e-13
    config.update(neutron_groups=n, photon_groups=p, order=data["order"],
                  materials=data["materials"], source=source, mode="combined")
    provenance = dict(
        model="material_tokamak_camera_v1", geometry="03_random_ray_camera.py",
        libalea=pyalea.version(), material_file=path.name, material_sha256=digest,
        material_metadata=data["metadata"], material_order=MATERIAL_ORDER,
        material_units="cm^-1", neutron_edges_mev=data["neutron_edges_mev"],
        photon_edges_mev=data["photon_edges_mev"], order=data["order"],
        group_order=GROUP_ORDER, length_unit="cm",
        regions=["lower plasma", "upper plasma", "remaining passive"],
        cell_material=config["cell_material"], meshes=config["meshes"],
        detectors=[dict(channel=name, **{k: v for k, v in detector.items() if k != "volumes"})
                   for name, detector in zip(channels, config["detectors"])],
        source=dict(species="neutron", energy_mev=DT_ENERGY, group_index=dt_group,
                    emission_per_s=EMISSION, spatial="uniform torus", angular="isotropic",
                    density_per_cm3_s=source[plasma_volumes > 0, dt_group][0]),
        options=options, focus=config["focus"], sets=sets, mode=config["mode"],
        scattered="Collided response, including neutron-induced prompt photons.",
    )
    if spectral:
        provenance["spectral_grid"] = spectral_grid(data)
        provenance["collapse_spectra"] = COLLAPSE_SPECTRA.copy()
        for detector, bin_info in zip(provenance["detectors"], bins):
            detector.update(bin_info)
        provenance["source"].update(
            energy_bounds_mev=[neutron_edges[dt_group + 1], neutron_edges[dt_group]],
            spectrum="monoenergetic",
        )

    scattered = []
    scattered_rates = []
    samples = []
    emission = volumes[:, :, None] * source
    for index in range(sets):
        sample_seed = (seed + index) & SEED_MASK
        try:
            result = pyalea.detector_response(system, dict(
                config, options=dict(options, seed=sample_seed)))
        except (ValueError, RuntimeError) as exc:
            raise RuntimeError(f"seed {sample_seed}: {exc}") from exc
        for key in ("rates", "direct", "scattered", "multiplication"):
            if not np.isfinite(result[key]).all():
                raise RuntimeError(f"seed {sample_seed}: nonfinite {key}")
        if index == 0:
            direct = result["direct"]
            direct_rates = (direct * emission).sum(axis=(1, 2))
        elif not np.array_equal(direct, result["direct"]):
            raise RuntimeError(f"seed {sample_seed}: the deterministic direct row changed")
        scattered.append(result["scattered"])
        scattered_rates.append((result["scattered"] * emission).sum(axis=(1, 2)))
        folded = direct_rates + scattered_rates[-1]
        checks = {}
        for i, (name, reports) in enumerate(zip(channels, result["reports"])):
            for direction, report in reports.items():
                if (not report or not report["converged"] or report["iterations"] < 1
                        or not np.isfinite(list(report.values())).all()):
                    raise RuntimeError(f"seed {sample_seed}, {name}: invalid {direction} report")
            forward = result["rates"][i]
            if not np.isfinite(folded[i]) or not np.isclose(
                    forward, folded[i], rtol=RECIPROCITY_RTOL, atol=RECIPROCITY_ATOL):
                raise RuntimeError(
                    f"seed {sample_seed}, {name}: forward {forward:.16g} and "
                    f"folded {folded[i]:.16g} counts/s differ")
            checks[name] = dict(forward_counts_per_s=forward, folded_counts_per_s=folded[i],
                                difference_counts_per_s=forward - folded[i], **reports)
        samples.append(dict(seed=sample_seed, multiplication_per_s=result["multiplication"],
                            channels=checks))

    matrix = dict(neutron_groups=n, photon_groups=p, first_seed=seed,
                  metadata=json.dumps(provenance, allow_nan=False), volumes=volumes,
                  direct=direct, scattered=np.stack(scattered))
    scattered_mean = np.mean(scattered_rates, axis=0)
    # Fold each complete chord set before estimating the error to retain
    # correlations between source regions and groups. Direct is deterministic.
    error = np.std(scattered_rates, axis=0, ddof=1) / np.sqrt(sets) if sets > 1 else [None]*len(channels)
    rates = [
        dict(detector=name, component=component, counts_per_s=mean, standard_error_per_s=se)
        for i, name in enumerate(channels)
        for component, mean, se in (
            ("direct", direct_rates[i], 0.0),
            ("scattered", scattered_mean[i], error[i]),
            ("total", direct_rates[i] + scattered_mean[i], error[i]),
        )
    ]
    report = dict(provenance=provenance, rates=rates, samples=samples,
                  reciprocity=dict(relative_tolerance=RECIPROCITY_RTOL,
                                   absolute_tolerance_counts_per_s=RECIPROCITY_ATOL),
                  uncertainty="One standard error of the mean from independent chord sets.")
    if spectral:
        report["performance"] = dict(elapsed_seconds=perf_counter() - start)
        if sys.platform in ("linux", "darwin"):
            import resource

            peak_rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            report["performance"]["peak_rss_bytes"] = peak_rss * (1024 if sys.platform == "linux" else 1)
    return matrix, report


def positive_int(value):
    count = int(value)
    if count < 1:
        raise argparse.ArgumentTypeError("must be positive")
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("materials", type=Path, help="multigroup material JSON file")
    parser.add_argument("directory", type=Path, help="output directory")
    parser.add_argument("--ray-count", type=positive_int, default=8192, help="chords per set")
    parser.add_argument("--sets", type=positive_int, default=2, help="independent chord sets")
    parser.add_argument("--seed", type=int, default=FIRST_SEED, help="first of the consecutive seeds")
    parser.add_argument("--cosine-bins", type=positive_int, default=48, help="angular cosine bins")
    parser.add_argument("--direction-azimuths", type=positive_int, default=64, help="angular azimuth bins")
    parser.add_argument("--spectral", action="store_true", help="score D038 energy bins on a D039c grid")
    args = parser.parse_args()
    if not 0 <= args.seed <= SEED_MASK:
        parser.error("--seed must be an unsigned 64-bit integer")
    try:
        matrix, report = solve(args.materials, ray_count=args.ray_count, sets=args.sets, seed=args.seed,
                               cosine_bins=args.cosine_bins, direction_azimuths=args.direction_azimuths,
                               spectral=args.spectral)
        report_text = json.dumps(report, indent=2, allow_nan=False)
        args.directory.mkdir(parents=True, exist_ok=True)
        pyalea.green_matrix_write(args.directory / "camera.grn", matrix)
        with (args.directory / "rates.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(report["rates"][0]))
            writer.writeheader()
            writer.writerows(report["rates"])
        (args.directory / "report.json").write_text(report_text + "\n", encoding="utf-8")
    except (OSError, ValueError, RuntimeError, OverflowError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    print(f"Checked forward–adjoint agreement for {args.sets} chord set(s). Saved results to {args.directory}")


if __name__ == "__main__":
    main()
