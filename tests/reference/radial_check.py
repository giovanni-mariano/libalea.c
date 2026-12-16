# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0

"""Optional NumPy cross-check for the homogeneous P0 case in test_mg_reference.c.

Integrate the attenuated source along all flight lengths and direction
cosines. Spherical symmetry reduces the photon scattering equation to a
one-dimensional integral equation in radius. No libalea inputs or outputs
are needed. Distances are in cm, fluxes in particles/cm²/s and rates in counts/s.
"""

import numpy as np
from numpy.polynomial.legendre import leggauss


def rule(n, low, high):
    x, w = leggauss(n)
    return low + (high - low) * (x + 1) / 2, w * (high - low) / 2


def solve(n):
    radius, disk, cutoff, acceptance = 2.0, 0.85, 1.1, 0.15
    # More radial points near the vacuum boundary, where the flux drops fastest.
    grid = radius * (1 - np.linspace(1, 0, 4 * n + 1) ** 2)
    r = grid[:, None]
    mu, weight = rule(n, -1, 1)
    length = np.sqrt(radius**2 - r**2 * (1 - mu**2)) - r * mu
    neutron = (-np.expm1(-0.9 * length) / 0.9) @ (weight / 2)

    # Accumulate a dense operator H on linear interpolation basis functions.
    # A photon emitted at distance s is attenuated by exp(-0.6*s).
    operator = np.zeros((grid.size, grid.size))
    rows = np.arange(grid.size)[:, None]
    for fraction, w in zip(*rule(n, 0, 1)):
        s = fraction * length
        position = np.sqrt(r**2 + s**2 + 2 * r * s * mu)
        j = np.clip(np.searchsorted(grid, position), 1, grid.size - 1)
        t = (position - grid[j - 1]) / (grid[j] - grid[j - 1])
        factor = w * length * np.exp(-0.6 * s) * weight / 2
        np.add.at(operator, (rows, j - 1), factor * (1 - t))
        np.add.at(operator, (rows, j), factor * t)

    photon = np.linalg.solve(np.eye(grid.size) - 0.24 * operator, operator @ (1.08 * neutron))
    emission = 1.08 * neutron + 0.24 * photon

    # Integrate the one-sided disk current. Only the relative azimuth matters.
    area, wa = rule(n, 0, disk**2)
    cosine, wc = rule(n, acceptance, 1)
    azimuth, wz = rule(n, 0, np.pi)
    s, ws = rule(n, 0, cutoff)
    radial = np.sqrt(area)[:, None, None] * np.sqrt(1 - cosine**2)[:, None] * np.cos(azimuth)
    current = wa[:, None, None] * (cosine * wc)[:, None] * wz / 2
    gamma = 0.0
    for distance, w in zip(s, ws):
        rho = np.sqrt(area[:, None, None] + distance**2 + 2 * distance * radial)
        gamma += w * np.exp(-0.6 * distance) * np.sum(current * np.interp(rho, grid, emission))
    direct = np.sum(current) * (-np.expm1(-0.9 * cutoff)) / 0.9
    x, wx = rule(4 * n, 0, radius)
    averages = [np.sum(3 * x**2 * wx * np.interp(x, grid, field)) / radius**3
                for field in (neutron, photon)]
    return (*averages, direct, gamma, direct + gamma)


if __name__ == "__main__":
    print("order  neutron flux  photon flux    direct       gamma        total")
    for order in (16, 32, 64):
        print(f"{order:5d}", *(f"{value:12.7f}" for value in solve(order)))
