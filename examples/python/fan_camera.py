# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Build the synthetic tokamak fan camera for a plasma reconstruction study."""

import json
from pathlib import Path

import numpy as np
import pyalea

from camera_study import plasma_measures


_MAJOR_RADIUS = 30.
_MINOR_RADIUS = 10.
_DETECTOR_X = 57.
_BLOCK_MIN_X, _BLOCK_MAX_X = 44., 56.
_MATERIAL_PATH = Path(__file__).resolve().parents[2] / "plan/tokamak_camera_materials.json"


def build(*, half_width=.33, seed=9401, ray_count=8192):
    """Return the system, combined transport config and clipped 8×8 [z, r] grid.

    Lengths are in cm. Bore half-width is measured perpendicular to each
    bore axis. Detector rows are ordered by species, then increasing aim
    height. Set config['source'] with density() before a combined solve.
    """
    targets = np.linspace(-9., 9., 11)
    heights = .55 * targets
    slopes = (heights - targets) / (_DETECTOR_X - _MAJOR_RADIUS)
    intercepts = targets - slopes * _MAJOR_RADIUS
    half_width = float(half_width)
    z_half_widths = half_width * np.hypot(1., slopes)
    last_centers = intercepts + _BLOCK_MAX_X * slopes
    adjacent_widths = z_half_widths[:-1] + z_half_widths[1:]
    if not (half_width > 0 and np.all(adjacent_widths < np.diff(last_centers))):
        raise ValueError("half_width must be positive and keep adjacent bores separate")

    areas, volumes = plasma_measures(8)
    areas *= 100
    volumes *= 1000
    grid = dict(r_edges=np.linspace(20., 40., 9), z_edges=np.linspace(-10., 10., 9),
                volumes=volumes, areas=areas, targets=targets)

    system = pyalea.System()
    intersect = system.create_intersection
    union = system.create_union
    complement = system.create_complement
    _, _, plasma = system.torus_z_surface(1, 0, 0, 0, _MAJOR_RADIUS, _MINOR_RADIUS)
    _, _, sphere = system.sphere_surface(2, 0, 0, 0, 66.)
    _, _, port = system.box_surface(3, _MAJOR_RADIUS, _BLOCK_MIN_X, -2., 2., -11.5, 11.5)
    _, _, block = system.box_surface(4, _BLOCK_MIN_X, _BLOCK_MAX_X, -2., 2., -8., 8.)

    # As in 03_random_ray_camera.py, CSG slabs select z before radial mesh cuts.
    z_cuts = [system.plane_surface(100 + i, 0, 0, 1, -z)
              for i, z in enumerate(grid["z_edges"][1:-1])]
    meshes = []
    for iz, row in enumerate(volumes):
        slab = plasma
        if iz:
            slab = intersect(slab, z_cuts[iz - 1][1])
        if iz < len(z_cuts):
            slab = intersect(slab, z_cuts[iz][2])
        system.add_cell(100 + iz, slab)
        active = np.flatnonzero(row > 0)
        meshes.append(dict(kind="cylinder_z", cuts=grid["r_edges"][active[0]+1:active[-1]+1]))
    cell_material = [-1] * len(meshes)

    steel = system.add_material(1)
    tungsten = system.add_material(2)
    occupied = plasma
    for i, (inner, outer) in enumerate(((10.5, 11.5), (12., 13.))):
        _, outside_inner, _ = system.torus_z_surface(10 + 2*i, 0, 0, 0, _MAJOR_RADIUS, inner)
        _, _, inside_outer = system.torus_z_surface(11 + 2*i, 0, 0, 0, _MAJOR_RADIUS, outer)
        shell = intersect(intersect(outside_inner, inside_outer), complement(port))
        system.add_cell(200 + i, shell, steel, -1)
        occupied = union(occupied, shell)
        cell_material.append(0)
        meshes.append(dict(kind="z", cuts=[-5., 0., 5.]))

    _, y_lower, _ = system.plane_surface(20, 0, 1, 0, half_width)
    _, _, y_upper = system.plane_surface(21, 0, 1, 0, -half_width)
    channels = None
    for i, (slope, intercept, width) in enumerate(zip(slopes, intercepts, z_half_widths)):
        # A bore is bounded by planes at z - slope*x = intercept ± width.
        _, lower, _ = system.plane_surface(30 + 2*i, -slope, 0, 1, -intercept + width)
        _, _, upper = system.plane_surface(31 + 2*i, -slope, 0, 1, -intercept - width)
        channel = intersect(lower, upper)
        channels = channel if channels is None else union(channels, channel)
    bores = intersect(intersect(y_lower, y_upper), channels)
    collimator = intersect(block, complement(bores))

    # Resolve changes in the scattering source along the collimator and fan.
    _, after_48, before_48 = system.plane_surface(60, 1, 0, 0, -48.)
    _, after_52, before_52 = system.plane_surface(61, 1, 0, 0, -52.)
    for i, zone in enumerate((before_48, intersect(after_48, before_52), after_52)):
        system.add_cell(300 + i, intersect(collimator, zone), tungsten, -1)
        cell_material.append(1)
        meshes.append(dict(kind="z", cuts=[-4.5, -1.5, 1.5, 4.5]))

    system.add_cell(400, intersect(sphere, complement(union(occupied, collimator))))
    cell_material.append(-1)
    meshes.append(None)

    region_count = sum(1 + len(mesh["cuts"]) if mesh else 1 for mesh in meshes)
    plasma_volumes = volumes[volumes > 0]
    response_volumes = np.zeros(region_count)
    response_volumes[:plasma_volumes.size] = plasma_volumes

    data = json.loads(_MATERIAL_PATH.read_text(encoding="utf-8"))
    n = len(data["neutron_edges_mev"]) - 1
    p = len(data["photon_edges_mev"]) - 1
    detectors = []
    for response in ([1] * n + [0] * p, [0] * n + [1] * p):
        for height, slope in zip(heights, slopes):
            normal = np.array([-1., 0., -slope]) / np.hypot(1., slope)
            detectors.append(dict(center=[_DETECTOR_X, 0., height], normal=normal.tolist(),
                                  radius=.18, mu_min=np.cos(.04), radial_bins=2,
                                  disk_azimuths=4, cosine_bins=12, direction_azimuths=20,
                                  max_distance=108., response=response.copy(), volumes=response_volumes))

    config = dict(mode="combined", neutron_groups=n, photon_groups=p, order=data["order"],
                  materials=data["materials"], cell_material=cell_material, meshes=meshes,
                  detectors=detectors, focus=dict(center=[50., 0., 0.], radius=9., fraction=.55),
                  options=dict(radius=64., seed=seed, ray_count=ray_count, max_iterations=120,
                               tolerance=1e-12, solver="auto"))
    return system, config, grid


def density(config, grid, emission):
    """Convert total 14.1 MeV neutrons/s per [z, r] bin to particles/(cm³ s).

    Outside-plasma bins must have zero emission.
    """
    volumes = grid["volumes"]
    emission = np.asarray(emission, dtype=float)
    if emission.shape != volumes.shape:
        raise ValueError(f"emission must have [z, r] shape {volumes.shape}")
    if not np.all(np.isfinite(emission) & (emission >= 0)):
        raise ValueError("emission must be finite and nonnegative")
    active = volumes > 0
    if np.any(emission[~active]):
        raise ValueError("emission must be zero outside the plasma")

    groups = config["neutron_groups"] + config["photon_groups"]
    source = np.zeros((len(config["detectors"][0]["volumes"]), groups))
    source[:np.count_nonzero(active), 0] = emission[active] / volumes[active]
    return source
