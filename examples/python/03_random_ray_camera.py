#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Synthetic neutron and photon camera with a toroidal fast neutron source.

Run python 03_random_ray_camera.py output to solve and save the matrix.
Run python 03_random_ray_camera.py output --reuse --emission 1e14 to
rescale and fold 101 profiles without constructing geometry or tracing rays.
Requires pyalea and NumPy. All lengths are in cm.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
import pyalea

CHANNELS = ["upper n", "upper gamma", "lower n", "lower gamma"]
GROUPS = ["fast", "slow", "photon"]
X = [4.5, 4.75, 5, 5.375, 5.75, 6.125, 6.5]
Z_CUTS = [-.85, -.45, 0, .45, .85]
PLASMA_MAJOR_RADIUS = 3
PLASMA_MINOR_RADIUS = 1


def material(total, slow, gamma):
    """P0 macroscopic coefficients in 1/cm, incoming group before outgoing."""
    return dict(neutron_total=total[:2], photon_total=total[2:],
                neutron_transfer=[[[0, slow], [0, 0]]], photon_transfer=[[[0]]],
                prompt_production=[gamma, 0], prompt_transfer=[[[gamma], [0]]])


def camera(plasma_grid=None):
    """Build the camera with the C regression's plasma or an R–Z source grid."""
    system = pyalea.System()
    intersect = system.create_intersection
    _, _, plasma = system.torus_z_surface(1, 0, 0, 0, PLASMA_MAJOR_RADIUS, PLASMA_MINOR_RADIUS)
    _, above, _ = system.cylinder_x_surface(2, 0, .45, .29)
    _, below, _ = system.cylinder_x_surface(3, 0, -.45, .29)
    _, _, sphere = system.sphere_surface(4, 0, 0, 0, 8)
    _, outer, inner = system.box_surface(30, X[0], X[-1], -.42, .42, -1.5, 1.5)
    _, _, block = system.box_surface(6, X[0], X[-1], -1.2, 1.2, -1.5, 1.5)
    outside_bores = intersect(above, below)
    occupied = system.create_union(plasma, intersect(block, outside_bores))
    if plasma_grid is None:
        system.add_cell(1, plasma)
        meshes = [dict(kind="z", cuts=[0])]
        plasma_volumes = np.full(2, 3*np.pi**2)
    else:
        r_edges, z_edges, grid_volumes = plasma_grid
        cuts = [system.plane_surface(100+i, 0, 0, 1, -z)
                for i, z in enumerate(z_edges[1:-1])]
        meshes = []
        for iz, row in enumerate(grid_volumes):
            slab = plasma
            if iz:
                slab = intersect(slab, cuts[iz-1][1])
            if iz < len(cuts):
                slab = intersect(slab, cuts[iz][2])
            system.add_cell(100+iz, slab)
            active = np.flatnonzero(row > 0)
            meshes.append(dict(kind="cylinder_z", cuts=r_edges[active[0]+1:active[-1]+1]))
        plasma_volumes = grid_volumes[grid_volumes > 0]
    system.add_cell(2, intersect(sphere, system.create_complement(occupied)))
    meshes.append(None)
    cell_material = [-1] * len(meshes)  # Transport materials in cell index order, -1 for void.
    ids = [system.add_material(1), system.add_material(2)]
    for i, (left, right) in enumerate(zip(X, X[1:])):
        _, _, slab = system.box_surface(10+i, left, right, -1.2, 1.2, -1.5, 1.5)
        metal = intersect(slab, outside_bores)
        m = int(left >= 5)
        for strip in (inner, outer):
            system.add_cell(10+len(meshes), intersect(metal, strip), ids[m], -1)
            cell_material.append(m)
            meshes.append(dict(kind="z", cuts=Z_CUTS))

    # Plasma regions precede the passive regions, which carry radiation but
    # are excluded as possible emission sites.
    volumes = np.zeros(len(plasma_volumes) + 1 + 12*(len(Z_CUTS)+1))
    volumes[:len(plasma_volumes)] = plasma_volumes
    detectors = [
        dict(center=[6.7, 0, height], normal=[-1, 0, 0], radius=.13, mu_min=.965,
             radial_bins=2, disk_azimuths=4, cosine_bins=8, direction_azimuths=12,
             max_distance=11, response=response, volumes=volumes)
        for height in (.45, -.45) for response in ([1, 1, 0], [0, 0, 1])
    ]
    config = dict(neutron_groups=2, photon_groups=1, cell_material=cell_material,
                  materials=[material([.8, .65, .38], .35, .6),
                             material([1.35, .95, .6], .48, .85)],
                  meshes=meshes, detectors=detectors,
                  focus=dict(center=[5.3, 0, 0], radius=1.6, fraction=.8),
                  options=dict(radius=7, seed=9401, ray_count=8192,
                               max_iterations=8, tolerance=1e-11))
    return system, config


def profiles(volumes, upper, emission):
    density = np.zeros((len(upper), len(volumes), len(GROUPS)))
    density[:, 0, 0] = emission*(1-upper)/volumes[0]
    density[:, 1, 0] = emission*upper/volumes[1]
    return density


def green_matrix(config, volumes, direct, scattered):
    """Assemble camera Green rows with the provenance used by the CLI."""
    options = config["options"]
    metadata = dict(model="tokamak_camera_v1", data="synthetic cam_data v1",
                    libalea=pyalea.version(), detectors=CHANNELS, groups=GROUPS,
                    regions=["lower plasma", "upper plasma", "remaining passive"],
                    source="particles/cm3/s", focus=config["focus"], options=options,
                    quadrature=[2, 4, 8, 12], flight_cm=11)
    return dict(neutron_groups=config["neutron_groups"], photon_groups=config["photon_groups"],
                first_seed=options["seed"], metadata=json.dumps(metadata),
                volumes=volumes, direct=direct, scattered=scattered)


def check_absorption(system, config, source, result):
    """Perturb fast neutron absorption in the collimator at fixed transfer."""
    # Expand the cell-to-material mapping in source-region order.
    counts = [1 + len(mesh["cuts"]) if mesh else 1 for mesh in config["meshes"]]
    collimator = np.repeat(config["cell_material"], counts) == 1
    predicted = -result["contribution"][:, collimator, 0].sum(axis=1)
    panel, block = config["materials"]
    fast, slow = block["neutron_total"]

    def rates(delta):
        changed = dict(block, neutron_total=[fast+delta, slow])
        run = dict(config, materials=[panel, changed], mode="forward", source=source)
        return pyalea.detector_response(system, run)["rates"]

    step = 1e-5  # 1/cm
    measured = (rates(step) - rates(-step)) / (2*step)
    np.testing.assert_allclose(predicted, measured, rtol=1e-6)
    print("First-order rate change for +0.01/cm fast absorption in the collimator")
    for name, slope in zip(CHANNELS, predicted/result["rates"]):
        print(f"  {name:12s} {0.01*slope:8.3%}")


def solve(path):
    system, config = camera()
    options = config["options"]
    volumes = np.stack([d["volumes"] for d in config["detectors"]])
    # Compute the detector rows before choosing the source. Save the two
    # scattered samples separately to retain covariance between columns.
    runs = []
    for k in range(2):
        sample = dict(options, seed=options["seed"]+k)
        runs.append(pyalea.detector_response(system, dict(config, mode="adjoint", options=sample)))
    matrix = green_matrix(config, volumes, runs[0]["direct"],
                          np.stack([r["scattered"] for r in runs]))
    pyalea.green_matrix_write(path, matrix)

    # Check the net current through a complete cut and its upper bore patch.
    source = profiles(volumes[0], np.array([1.]), 1.)[0]
    planes = [dict(center=[5, 0, 0], normal=[1, 0, 0]),
              dict(center=[5, 0, .45], normal=[1, 0, 0], radius=.29)]
    result = pyalea.detector_response(system, dict(config, source=source, mode="combined",
                                                  contribution=True, planes=planes))
    positive, negative = np.moveaxis(result["crossings"], -1, 0)
    net = (positive-negative).sum(axis=-1)
    np.testing.assert_allclose(net[:, 0], result["rates"], rtol=1e-10)
    np.testing.assert_allclose(result["rates"],
                               ((matrix["direct"]+matrix["scattered"][0])*source
                                * volumes[:, :, None]).sum(axis=(1, 2)), rtol=1e-10)
    print("Upper bore net fraction for one ray set, unit emission above z=0")
    for name, fraction in zip(CHANNELS, net[:, 1]/result["rates"]):
        print(f"  {name:12s} {fraction:8.3%}")
    check_absorption(system, config, source, result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--reuse", action="store_true", help="read the saved camera matrix only")
    parser.add_argument("--emission", type=float, default=1., help="total fast neutrons/s")
    args = parser.parse_args()
    if not np.isfinite(args.emission) or args.emission < 0:
        parser.error("emission must be finite and nonnegative")
    args.directory.mkdir(parents=True, exist_ok=True)
    path = args.directory / "camera.grn"
    if not args.reuse:
        solve(path)
    matrix = pyalea.green_matrix_read(path)
    info = json.loads(matrix["metadata"])
    if (info["model"] != "tokamak_camera_v1" or info["groups"] != GROUPS
            or info["detectors"] != CHANNELS or matrix["direct"].shape != (4, 75, 3)):
        raise ValueError("Expected the two-channel camera matrix")
    upper = np.linspace(0, 1, 101)
    density = profiles(matrix["volumes"][0], upper, args.emission)
    rates = pyalea.green_matrix_fold(matrix, density)
    output = args.directory / "profiles.csv"
    with output.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["upper_fraction", "detector", "counts_per_s", "standard_error_per_s"])
        for i, fraction in enumerate(upper):
            for j, name in enumerate(CHANNELS):
                writer.writerow([fraction, name, rates["mean"][i, j], rates["standard_error"][i, j]])
    print(f"Saved {output} for {args.emission:g} fast neutrons/s")


if __name__ == "__main__":
    main()
