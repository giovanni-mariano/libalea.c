// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0
#ifndef ALEA_RANDOM_RAY_H
#define ALEA_RANDOM_RAY_H

#include "alea.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    double source;  /* isotropic emission integrated over angle, particles/(cm^3 s) */
    double total;   /* macroscopic total, 1/cm */
    double scatter; /* isotropic scattering, 0 <= scatter <= total */
} alea_random_ray_region_t;

typedef struct {
    double center[3], radius; /* spherical vacuum boundary, cm */
    uint64_t seed;
    size_t ray_count, max_iterations;
    double tolerance; /* relative infinity norm of scalar flux change */
} alea_random_ray_options_t;

typedef struct {
    size_t iterations;
    double residual;
    double emission, absorption, leakage; /* rates in particles/s on sampled tracks */
    int converged;
} alea_random_ray_result_t;

/** Monoenergetic forward transport using one fixed random chord set per solve.
 * The sphere must be tiled by nonoverlapping cells, including explicit void.
 * Use flat geometry, all surfaces transmissive and one constant region per
 * cell. The sphere clips the tracks and supplies zero incoming angular flux.
 * Regions and scalar flux (particles/(cm^2 s)) use ALEA cell index order.
 * All cells must be sampled. Missing coverage fails the run. Arrays are borrowed
 * and must be disjoint. On failure valid output buffers are zeroed.
 * ALEA_OK with converged == 0 reports the last iterate at the iteration limit.
 * The residual measures change from the previous iterate, initially zero.
 * Without scattering one sweep is final even when this change is nonzero.
 * Leakage uses the source from the start of the final iteration.
 * Repeat with independent seeds to assess sampling error separately.
 */
alea_error_t alea_random_ray_forward(alea_system_t* sys,
    const alea_random_ray_region_t* regions, size_t region_count,
    const alea_random_ray_options_t* options, double* flux,
    alea_random_ray_result_t* result);

#ifdef __cplusplus
}
#endif
#endif
