# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

"""D041b upper camera rate for uncollided 14.1 MeV neutrons, using only NumPy.

Sample uniformly in the torus cross-section and in azimuth. The volume
element R dR dz dphi gives the weight R/3, since the proposal mean R is 3 cm.
For isotropic emission the disk contributes dOmega/(4 pi), with projected
solid angle dOmega = mu dA / distance**2. Uniform disk area sampling gives
radius**2 * mu**3 / (4 * dx**2), since distance = dx/mu.

Use the default CLI for the verified 31.001357431985095 +/- 0.01005488276334
counts/s (one standard error).
"""

import argparse

import numpy as np

DEFAULT_SAMPLES, DEFAULT_SEED, BATCH_SIZE = 50_000_000, 411, 200_000
DISK_X, DISK_Z, DISK_RADIUS = 6.7, 0.45, 0.13
MU_MIN = 0.965
BORE_RADIUS = 0.29
# Pointwise macroscopic totals in cm^-1 from package number densities and
# independent ACE total cross sections at 14.1 MeV (steel panel and W-184).
SIGMA_PANEL = 0.21975302365495872
SIGMA_COLLIMATOR = 0.33944719741730117


def metal_length(lo, hi, yd, zd, dy, dz):
    """Metal length in cm over lo <= s <= hi, where s = DISK_X - x.

    At s the transverse coordinates are (yd + s*dy, zd + s*dz).
    An accepted ray has transverse slope <= sqrt(MU_MIN**-2 - 1).
    Through both slabs s <= 2.2, so the transverse offset from the upper
    disk center is bounded by 0.13 + 2.2*sqrt(MU_MIN**-2 - 1) < 0.73 cm.
    Thus |y| < 0.73 and |z| < 1.18, inside the outer bounds 1.2 and 1.5 cm.
    Subtract the clipped vacuum intervals of both disjoint cylindrical bores.
    """
    slope_sq = dy**2 + dz**2
    mu = 1 / np.sqrt(1 + slope_sq)
    axial = slope_sq == 0
    denominator = np.where(axial, 1, slope_sq)
    length = hi - lo
    for center in (DISK_Z, -DISK_Z):
        linear = dy*yd + dz*(zd - center)
        constant = yd**2 + (zd - center)**2 - BORE_RADIUS**2
        root = np.sqrt(np.maximum(0, linear*linear - slope_sq*constant))
        entry = (-linear - root) / denominator
        exit = (-linear + root) / denominator
        bore = np.maximum(0, np.minimum(hi, exit) - np.maximum(lo, entry))
        length = length - np.where(axial & (constant <= 0), hi - lo, bore)
    return length / mu


def _ray_weights(radius, x, y, z, yd, zd):
    dx = DISK_X - x
    dy, dz = (y - yd) / dx, (z - zd) / dx
    slope_sq = dy**2 + dz**2
    mu = 1 / np.sqrt(1 + slope_sq)
    weight = 1e6 * radius / 3 * DISK_RADIUS**2 / 4 * mu**3 / dx**2 * (mu >= MU_MIN)
    panel = metal_length(1.7, 2.2, yd, zd, dy, dz)
    collimator = metal_length(0.2, 1.7, yd, zd, dy, dz)
    return weight * np.exp(-SIGMA_PANEL*panel - SIGMA_COLLIMATOR*collimator)


def _sample_weights(rng, size):
    # Keep the five draws in this order within each batch for fixed-seed replay.
    a, b, p, q, t = rng.random((5, size))
    radius = 3 + np.sqrt(a)*np.cos(b*2*np.pi)
    z = np.sqrt(a)*np.sin(b*2*np.pi)
    x, y = radius*np.cos(p*2*np.pi), radius*np.sin(p*2*np.pi)
    yd = DISK_RADIUS*np.sqrt(q)*np.cos(t*2*np.pi)
    zd = DISK_Z + DISK_RADIUS*np.sqrt(q)*np.sin(t*2*np.pi)
    return _ray_weights(radius, x, y, z, yd, zd)


def estimate(samples=DEFAULT_SAMPLES, seed=DEFAULT_SEED):
    """Return the mean and its standard error in counts/s for >= 2 samples."""
    if samples < 2:
        raise ValueError("samples must be at least 2")
    rng = np.random.default_rng(seed)
    if samples <= BATCH_SIZE:
        weights = _sample_weights(rng, samples)
        return weights.mean(), weights.std(ddof=1) / np.sqrt(samples)

    sizes = np.minimum(BATCH_SIZE, samples - np.arange(0, samples, BATCH_SIZE))
    means = np.array([_sample_weights(rng, size).mean() for size in sizes])
    if sizes[-1] == BATCH_SIZE:
        return means.mean(), means.std(ddof=1) / np.sqrt(means.size)
    # Batch means have variance proportional to 1/size. Weight the shorter
    # final batch by its size in both the mean and the variance estimate.
    mean = np.average(means, weights=sizes)
    error = np.sqrt(np.dot(sizes, (means - mean)**2) / ((means.size - 1)*samples))
    return mean, error


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--samples", type=int, default=DEFAULT_SAMPLES,
                        help="sample count (default: %(default)s)")
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED,
                        help="NumPy RNG seed (default: %(default)s)")
    args = parser.parse_args()
    try:
        rate, error = estimate(args.samples, args.seed)
    except ValueError as exc:
        parser.error(str(exc))
    print(f"{rate} ± {error} counts/s")


if __name__ == "__main__":
    main()
