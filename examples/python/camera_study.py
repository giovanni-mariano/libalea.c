# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
#
# SPDX-License-Identifier: MPL-2.0
"""Reusable response and sensitivity calculations for the D034 camera."""

import operator
import runpy
from pathlib import Path

import numpy as np
import pyalea


_example = runpy.run_path(str(Path(__file__).with_name("03_random_ray_camera.py")))
X = _example["X"]
Z_CUTS = _example["Z_CUTS"]


def _plasma_grid_measures(n):
    n = operator.index(n)
    if n < 1:
        raise ValueError("n must be positive")
    major = _example["PLASMA_MAJOR_RADIUS"]
    minor = _example["PLASMA_MINOR_RADIUS"]
    offsets = np.linspace(-minor, minor, n+1)
    r_edges = major + offsets
    z_edges = offsets.copy()
    z = z_edges[:, None]

    # Each clipped radial edge is constant between -crossing and crossing
    # and follows the corresponding torus boundary outside that interval.
    crossing = np.sqrt(minor**2 - offsets**2)
    constant_z = np.clip(z, -crossing, crossing)
    sides = np.sign(offsets)

    def twice_circle_integral(height):
        return height * np.sqrt(minor**2 - height**2) + minor**2 * np.arcsin(height / minor)

    arc = twice_circle_integral(z)
    constant_arc = twice_circle_integral(constant_z)
    # Use the centered radial coordinate for area. The common major*z term
    # cancels when differencing successive radial edges.
    area_integral = offsets * constant_z + sides * (arc - constant_arc) / 2
    areas = np.diff(np.diff(area_integral, axis=0), axis=1)

    def squared_boundary_integral(height, arc):
        return (major**2 + minor**2) * height - height**3 / 3 + major * sides * arc

    volume_integral = (r_edges**2 * constant_z + squared_boundary_integral(z, arc)
                       - squared_boundary_integral(constant_z, constant_arc))
    volumes = np.pi * np.diff(np.diff(volume_integral, axis=0), axis=1)

    # A rectangle intersects the torus interior if its nearest point to the
    # minor-circle center is inside. Exclude tangencies within roundoff.
    nearest = np.maximum(0, np.maximum(offsets[:-1], -offsets[1:]))
    active = (nearest[:, None]**2 + nearest**2) < minor**2 * (1 - 8*np.finfo(float).eps)
    return r_edges, z_edges, np.where(active, areas, 0.), np.where(active, volumes, 0.)


def _plasma_volume_grid(n=10):
    r_edges, z_edges, _, volumes = _plasma_grid_measures(n)
    return r_edges, z_edges, volumes


def plasma_measures(n=10):
    """Return clipped poloidal areas (cm²) and toroidal volumes (cm³) as [z, r] grids."""
    _, _, areas, volumes = _plasma_grid_measures(n)
    return areas, volumes


def poloidal_kernel(values, n=10):
    """Convert Green coefficients [..., z, r] to kernels for integration over area.

    Multiply by volume per poloidal area in cm. Integrating the result against
    volumetric emission density over the clipped areas gives the detector rate.
    """
    values = np.asarray(values)
    areas, volumes = plasma_measures(n)
    if values.shape[-2:] != areas.shape:
        raise ValueError(f"values must end in [z, r] axes of shape {areas.shape}")
    active = areas > 0
    volume_per_area = np.divide(volumes, areas, out=np.zeros_like(volumes), where=active)
    kernel = np.zeros_like(values, dtype=np.result_type(values, volume_per_area))
    return np.multiply(values, volume_per_area, out=kernel, where=active)


def _plasma_camera(*, n=10, ray_count=32768, cosine_bins=8, direction_azimuths=12):
    grid = _plasma_volume_grid(n)
    system, config = _example["camera"](grid)
    config["options"]["ray_count"] = ray_count
    for detector in config["detectors"]:
        detector.update(cosine_bins=cosine_bins, direction_azimuths=direction_azimuths)
    return system, config, grid


def plasma_green(*, samples=2, ray_count=32768, cosine_bins=8, direction_azimuths=12):
    """Solve the camera Green rows on a 10×10 R–Z plasma grid in cm.

    Return clipped areas in cm² and volumes in cm³ as [z, r] grids,
    plus coefficients [tally, z, r, group]
    in counts per emitted particle. Average scattered coefficients over samples
    consecutive ray seeds. The angular bin counts control aperture quadrature.
    """
    samples = operator.index(samples)
    if samples < 1:
        raise ValueError("samples must be positive")
    system, config, (r_edges, z_edges, volumes) = _plasma_camera(
        ray_count=ray_count, cosine_bins=cosine_bins, direction_azimuths=direction_azimuths)
    options = config["options"]
    active = volumes > 0
    count = np.count_nonzero(active)
    tallies = len(config["detectors"])
    groups = config["neutron_groups"] + config["photon_groups"]
    direct = np.zeros((tallies, *volumes.shape, groups))
    scattered = np.zeros_like(direct)
    for sample in range(samples):
        run = dict(config, mode="adjoint", options=dict(options, seed=options["seed"] + sample))
        result = pyalea.detector_response(system, run)
        if sample == 0:
            direct[:, active, :] = result["direct"][:, :count, :]
        scattered[:, active, :] += result["scattered"][:, :count, :]
    scattered /= samples
    areas, _ = plasma_measures(volumes.shape[0])
    return dict(r_edges=r_edges, z_edges=z_edges, areas=areas, volumes=volumes,
                direct=direct, scattered=scattered)


def _validate_profile(upper, emission, delta):
    upper, emission, delta = float(upper), float(emission), float(delta)
    if not 0 <= upper <= 1:
        raise ValueError("upper must be between 0 and 1")
    if not np.isfinite(emission) or emission <= 0:
        raise ValueError("emission must be finite and positive")
    if not np.isfinite(delta) or delta < 0:
        raise ValueError("delta must be finite and nonnegative")
    return upper, emission, delta


class CameraStudy:
    """Precompute unit lower and upper fast-neutron responses for each ray seed."""

    def __init__(self, samples=2):
        samples = operator.index(samples)
        if samples < 1:
            raise ValueError("samples must be positive")
        self.system, self.config = _example["camera"]()
        options = self.config["options"]
        volumes = np.stack([detector["volumes"] for detector in self.config["detectors"]])
        groups = self.config["neutron_groups"] + self.config["photon_groups"]
        tallies, regions = volumes.shape
        scattered = np.empty((samples, tallies, regions, groups))
        contributions = np.zeros((2, tallies, regions, groups))
        net = np.zeros((2, tallies, 3, groups))
        self._options = [dict(options, seed=options["seed"] + s) for s in range(samples)]
        counts = [1 + len(mesh["cuts"]) if mesh else 1 for mesh in self.config["meshes"]]
        self._collimator = np.repeat(self.config["cell_material"], counts) == 1

        planes = [
            dict(center=[5, 0, 0], normal=[1, 0, 0]),
            dict(center=[5, 0, .45], normal=[1, 0, 0], radius=.29),
            dict(center=[5, 0, -.45], normal=[1, 0, 0], radius=.29),
        ]
        sources = _example["profiles"](volumes[0], np.array([0., 1.]), 1.)
        for sample, sample_options in enumerate(self._options):
            run = dict(self.config, mode="combined", options=sample_options,
                       contribution=True, planes=planes)
            for basis, source in enumerate(sources):
                result = pyalea.detector_response(self.system, dict(run, source=source))
                if basis == 0:
                    scattered[sample] = result["scattered"]
                    if sample == 0:
                        direct = result["direct"]
                contributions[basis] += result["contribution"]
                crossings = result["crossings"]
                net[basis] += crossings[..., 0] - crossings[..., 1]

        self._contributions = contributions / samples
        self._net = net / samples
        self.matrix = _example["green_matrix"](self.config, volumes, direct, scattered)

    def evaluate(self, upper=1., emission=1., delta=0.):
        """Fold the baseline rates and estimate their change for delta in 1/cm.

        Contribution is volume integrated in counts cm/s. Net crossings are
        in counts/s for the full plane, upper bore and lower bore, in that order.
        """
        upper, emission, delta = _validate_profile(upper, emission, delta)
        density = _example["profiles"](self.matrix["volumes"][0], np.array([upper]), emission)
        folded = pyalea.green_matrix_fold(self.matrix, density)
        rates = folded["mean"][0]
        lower_weight, upper_weight = emission * (1 - upper), emission * upper
        contribution = lower_weight * self._contributions[0] + upper_weight * self._contributions[1]
        net = lower_weight * self._net[0] + upper_weight * self._net[1]
        slope = -contribution[:, self._collimator, 0].sum(axis=1)
        return dict(rates=rates, standard_error=folded["standard_error"][0],
                    contribution=contribution, net=net, slope=slope,
                    predicted=rates + delta * slope)

    def forward(self, upper=1., emission=1., delta=0.):
        """Recompute the mean rate at the given fast absorption increment in 1/cm."""
        upper, emission, delta = _validate_profile(upper, emission, delta)
        source = _example["profiles"](self.matrix["volumes"][0], np.array([upper]), emission)[0]
        panel, collimator = self.config["materials"]
        fast, slow = collimator["neutron_total"]
        changed = dict(collimator, neutron_total=[fast + delta, slow])
        run = dict(self.config, mode="forward", source=source, materials=[panel, changed])
        rates = [
            pyalea.detector_response(self.system, dict(run, options=options))["rates"]
            for options in self._options
        ]
        return np.mean(rates, axis=0)
