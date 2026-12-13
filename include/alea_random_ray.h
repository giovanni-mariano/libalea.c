// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0
#ifndef ALEA_RANDOM_RAY_H
#define ALEA_RANDOM_RAY_H

#include "alea.h"
#include "alea_multigroup.h"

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

#define ALEA_RANDOM_RAY_MAX_ORDER 32

typedef struct {
    size_t region_count, n_groups, order;
    /* One material per region. Extend transfer to [order+1][incoming][outgoing]
     * in degree-major order. Each entry is the integral against P_l(mu)
     * in 1/cm, excluding the reconstruction factor (2l+1). The degree-zero
     * block follows alea_mg_material_t. Both pointers NULL denote vacuum. */
    const alea_mg_material_t* materials;
    const double* source; /* [region][group], isotropic, group integrated */
    int adjoint;          /* 0 forward, 1 adjoint */
} alea_random_ray_problem_t;

/** Fixed-chord transport with the same geometry and iteration limits as below.
 * Forward source is emission density, output flux is scalar flux. Adjoint
 * source is an isotropic response coefficient, output is mean importance over
 * angle. Supply forward materials for both modes. Transfer must conserve or
 * remove particles at degree zero. Higher moments can be signed.
 *
 * Required outputs are flux[region_count*n_groups] and sampled volumes in
 * cm^3 [region_count]. Dot either solution with the opposite source weighted
 * by these volumes, using identical options. No group-width or 4pi factor
 * is needed. Residual includes every angular moment. Rate fields describe
 * forward transport only and are zero in adjoint mode. Finite angular sampling
 * can leave a balance defect for anisotropic scattering.
 * All arrays are borrowed and disjoint. On error discard the outputs.
 */
alea_error_t alea_random_ray_multigroup(alea_system_t* sys,
    const alea_random_ray_problem_t* problem, const alea_random_ray_options_t* options,
    double* flux, double* volumes, alea_random_ray_result_t* result);

/** Multigroup transport with multiplicity-weighted forward transfer moments.
 * Required excess[region][incoming] is sum(sigma * max(yield - 1, 0)) before
 * the outgoing energy cutoff, in 1/cm. Entries must be finite and nonnegative.
 * Excess and all outgoing transfer must be zero for zero incoming total.
 * The P0 row sum may reach total + excess (within roundoff).
 *
 * Attenuation uses total. Forward absorption, including cutoff losses, uses
 * total + excess minus the P0 row sum, clamped to zero for roundoff. The
 * required scalar multiplication output is the volume integral of excess
 * times forward scalar flux, summed over groups, in particles/s. All rates
 * are zero in adjoint mode. Both modes use the same forward transfer moments.
 * The other multigroup conventions and array requirements apply.
 */
alea_error_t alea_random_ray_multigroup_production(alea_system_t* sys,
    const alea_random_ray_problem_t* problem, const alea_random_ray_options_t* options,
    double* flux, double* volumes, alea_random_ray_result_t* result,
    const double* excess, double* multiplication);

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
