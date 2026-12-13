// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#ifndef ALEA_RANDOM_RAY_BASIS_H
#define ALEA_RANDOM_RAY_BASIS_H

#include <math.h>
#include <stddef.h>

/* Evaluate the real spherical harmonics orthonormal under dOmega/(4*pi).
 * direction is a unit vector, order is in [0, 32], and basis has
 * (order + 1)^2 entries. Index l*(l + 1) + m uses increasing signed m
 * within a degree. Negative m uses sin(|m|*phi), positive m uses cos(m*phi),
 * and m = 0 is zonal. The associated Legendre functions omit the
 * Condon-Shortley phase, so the first-degree block is sqrt(3)*(y, z, x). */
static inline void alea_rr_basis(const double direction[3], size_t order, double* basis) {
    const double x = direction[0];
    const double y = direction[1];
    const double z = direction[2];
    basis[0] = 1.0;

    /* Form the normalized l = m seeds with powers of x + i*y. This
     * retains the transverse components even when z rounds to +/-1.
     * The m = 1 step introduces sqrt(2) for the real azimuthal modes. */
    double cosine = 1.0;
    double sine = 0.0;
    for (size_t m = 1; m <= order; ++m) {
        const double scale = sqrt((2.0 * m + 1.0) / (m == 1 ? 1.0 : 2.0 * m));
        const double next_cosine = scale * (x * cosine - y * sine);
        sine = scale * (y * cosine + x * sine);
        cosine = next_cosine;
        const size_t center = m * (m + 1);
        basis[center - m] = sine;
        basis[center + m] = cosine;
    }

    /* At fixed |m|, advance in degree with the normalized associated
     * Legendre recurrence. Both azimuthal components use the same factors. */
    for (size_t m = 0; m < order; ++m) {
        size_t prev2 = m * (m + 1);
        size_t prev = (m + 1) * (m + 2);
        const double first = sqrt(2.0 * m + 3.0) * z;
        basis[prev + m] = first * basis[prev2 + m];
        if (m != 0)
            basis[prev - m] = first * basis[prev2 - m];

        for (size_t l = m + 2; l <= order; ++l) {
            const size_t center = l * (l + 1);
            const double denom = (l - m) * (l + m);
            const double a = sqrt((4.0 * l * l - 1.0) / denom) * z;
            const double b = sqrt((2.0 * l + 1.0) * (l - m - 1) * (l + m - 1) /
                                  ((2.0 * l - 3.0) * denom));
            basis[center + m] = a * basis[prev + m] - b * basis[prev2 + m];
            if (m != 0)
                basis[center - m] = a * basis[prev - m] - b * basis[prev2 - m];
            prev2 = prev;
            prev = center;
        }
    }
}

/* Reconstruct a directional source from one region and group. */
static inline double alea_rr_directional(const double* source, const double* basis,
                                         size_t moments) {
    double value = 0;
    for (size_t m = 0; m < moments; ++m)
        value += basis[m] * source[m];
    return value;
}

#endif
