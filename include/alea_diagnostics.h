// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0
#ifndef ALEA_DIAGNOSTICS_H
#define ALEA_DIAGNOSTICS_H

#include "alea.h"
#include "alea_multigroup.h"
#include "alea_random_ray.h"

#ifdef __cplusplus
extern "C" {
#endif

/** Circular aperture in cm. The normal points from the detector into the scene.
 * mu_min is the cosine of the acceptance half-angle, in [0,1).
 * Positive bin counts define a product midpoint quadrature in squared radius,
 * disk azimuth, direction cosine and direction azimuth. */
typedef struct {
    double center[3], normal[3], radius, mu_min;
    size_t radial_bins, disk_azimuths, cosine_bins, direction_azimuths;
} alea_aperture_t;

typedef struct {
    alea_aperture_t aperture;
    double max_distance; /* cm traced from each aperture point */
    size_t region_count, n_groups;
    const alea_mg_material_t* materials; /* cell index order, total[G] in 1/cm,
                                           NULL total for void, transfer unused */
    const double* volumes; /* full source region volumes (cm^3), 0 skips scoring */
    const double* response; /* expected counts per incident particle by group */
} alea_direct_problem_t;

/** Compute one uncollided Green matrix row for one detector channel and bin.
 * row[cell_index*n_groups + g] is counts per particle emitted uniformly and
 * isotropically in that cell and energy group. Fold with total emission rates.
 * The current factor is included. Only emission within max_distance contributes.
 * Use flat, nonoverlapping CSG cells with transmissive surfaces and explicit
 * void throughout the traced distance. Supply the actual source volumes,
 * including parts outside the field of view. Skipped cells still attenuate.
 * All inputs are borrowed. Provide region_count*n_groups disjoint output
 * doubles. Discard output on error. Keep geometry fixed during the call.
 */
alea_error_t alea_direct_green_row(alea_system_t* sys,
    const alea_direct_problem_t* problem, double* row);

typedef struct {
    alea_random_ray_result_t forward, adjoint;
    double rate; /* counts/s from the forward aperture sweep */
} alea_detector_result_t;

/** Compute a detector row and the integrated angular flux-importance product.
 * Supply the forward transfer blocks described in alea_random_ray_problem_t.
 * The aperture and all traced aperture segments must lie inside the Random
 * Ray sphere. max_distance limits the final free flight to the aperture.
 *
 * Arrays use [cell index][group]. source is isotropic emission density
 * (particles/cm^3/s), zero in cells with zero scoring volume. direct and
 * scattered are counts per emitted particle. Multiply each by source and
 * the supplied cell volume and sum to recover rate at convergence.
 * contribution is integrated over the cell, in counts cm/s. A local increase
 * in absorption by delta cm^-1 changes rate by -contribution * delta to
 * first order at fixed scattering. This includes non-emitting cells.
 *
 * All arrays are required, borrowed and disjoint. Check both convergence
 * flags before using results. On an iteration limit the call returns ALEA_OK
 * with the incomplete solve flagged and output arrays cleared.
 */
alea_error_t alea_detector_response(alea_system_t* sys,
    const alea_direct_problem_t* detector, size_t order, const double* source,
    const alea_random_ray_options_t* options, double* direct, double* scattered,
    double* contribution, alea_detector_result_t* result);

/** Detector response with multiplicity-weighted forward transfer moments.
 * The scattered row includes transport of particles produced by collisions.
 * The required excess array and scalar multiplication output follow
 * alea_random_ray_multigroup_production. Multiplication is scored on the
 * forward Random Ray tracks, in particles/s. On an iteration limit the
 * multiplication output is cleared along with the detector outputs.
 */
alea_error_t alea_detector_response_production(alea_system_t* sys,
    const alea_direct_problem_t* detector, size_t order, const double* source,
    const alea_random_ray_options_t* options, double* direct, double* scattered,
    double* contribution, alea_detector_result_t* result,
    const double* excess, double* multiplication);

/** Detector geometry, physical region volumes and counts per incident
 * particle as in alea_direct_problem_t. For a meshed model supply one
 * clipped volume per source region. response[N+P] lists neutrons first.
 */
typedef struct {
    alea_aperture_t aperture;
    double max_distance;
    const double* volumes;
    const double* response;
} alea_coupled_detector_t;

/** Compute deterministic uncollided Green rows for a coupled, optionally
 * meshed model. Output is [detector][region][N+P] in counts per emitted
 * particle. Supply the actual clipped region volumes in cm^3, or zero to
 * skip scoring a region. The aperture, geometry and output conventions of
 * alea_direct_green_row apply. No Random Ray tracks, sampled volumes or
 * source densities are needed. */
alea_error_t alea_direct_green_many(alea_system_t* sys,
    const alea_mg_coupled_t* model, const alea_coupled_detector_t* detectors,
    size_t detector_count, double* direct);

/** Coupled forward aperture rate, adjoint Green row and contribution map.
 * Uses the array conventions of alea_detector_response_production, with
 * [region][N+P] layout and neutron groups first. The scattered row includes
 * prompt photon production. As in alea_random_ray_coupled, the iteration
 * limit applies per species. When either solve fails to converge, rate,
 * multiplication and all three output arrays are cleared.
 */
alea_error_t alea_detector_response_coupled(alea_system_t* sys,
    const alea_mg_coupled_t* model, const alea_coupled_detector_t* detector,
    const double* source, const alea_random_ray_options_t* options, double* direct,
    double* scattered, double* contribution, alea_detector_result_t* result,
    double* multiplication);

typedef enum { ALEA_RR_FORWARD, ALEA_RR_ADJOINT, ALEA_RR_COMBINED } alea_rr_mode_t;

/** Evaluate one or more detectors on a shared set of coupled Random Ray tracks.
 * The Green rows and contribution use [detector][region][N+P], in the units
 * of alea_detector_response_coupled. Supply results[detector_count].
 *
 * ALEA_RR_FORWARD requires source and produces rates only. Pass NULL for
 * direct, scattered and contribution. Detector volumes may be NULL.
 * ALEA_RR_ADJOINT requires direct, scattered and detector volumes. It ignores
 * source, requires contribution to be NULL and leaves rates zero.
 * ALEA_RR_COMBINED requires source, direct, scattered and detector volumes.
 * Pass NULL for contribution to omit the flux-importance product.
 *
 * The optional multiplication scalar describes the shared forward solve and
 * is zero in adjoint mode. Output buffers must be disjoint from one another
 * and from inputs used by the solve. On runtime failure or an iteration
 * limit all rates, rows, maps and multiplication are cleared. Reports from
 * attempted solves are retained. An iteration limit returns ALEA_OK.
 */
alea_error_t alea_detector_response_many(alea_system_t* sys,
    const alea_mg_coupled_t* model, alea_rr_mode_t mode,
    const alea_coupled_detector_t* detectors, size_t detector_count,
    const double* source, const alea_random_ray_options_t* options, double* direct,
    double* scattered, double* contribution, alea_detector_result_t* results,
    double* multiplication);

typedef struct { double positive, negative; } alea_contributon_crossing_t;

typedef struct {
    double* current; /* [detector][region][N+P][3], volume-integrated counts cm/s */
    size_t surface_count;
    const signed char* sides; /* [surface][region], -1, 0 or +1 */
    alea_contributon_crossing_t* crossings; /* [detector][surface][N+P], counts/s */
} alea_contributon_tallies_t;

/** Combined detector solve with at least one contributon tally. If
 * surface_count is zero, pass NULL for sides and crossings. Otherwise
 * provide both arrays and at least one region on either side of each
 * surface. Only internal transitions between -1 and +1 regions score.
 * The positive bin records -1 to +1 travel, and the negative bin records
 * +1 to -1 travel. Both retain the sign of the paired fields. Net current
 * is positive minus negative. The vector uses physical forward direction.
 *
 * Scores include the global tracks and the aperture paths. The combined
 * mode's output, aliasing and convergence conventions apply, including
 * clearing numeric outputs on runtime failure or an iteration limit.
 * The scalar contribution is optional. */
alea_error_t alea_detector_response_currents(alea_system_t* sys,
    const alea_mg_coupled_t* model, const alea_coupled_detector_t* detectors,
    size_t detector_count, const double* source, const alea_random_ray_options_t* options,
    double* direct, double* scattered, double* contribution, alea_detector_result_t* results,
    double* multiplication, const alea_contributon_tallies_t* tallies);

typedef struct { double center[3], normal[3], radius; } alea_contributon_plane_t;

/** Combined detector solve with geometric crossing tallies. Specify at
 * least one plane with a finite center in global cm and a finite nonzero
 * normal. A zero radius selects the infinite plane. A positive radius in
 * cm selects the closed disk centered at center.
 *
 * crossings[detector][plane][N+P] is in counts/s. Positive travel follows
 * normal, negative travel opposes it. Both bins retain the sign of the
 * paired fields. Global tracks and aperture paths score at the hit point,
 * including hits within a transport region. Path endpoints and coplanar
 * tracks are excluded. A cut through a scattering region may show local
 * imbalance because the solver averages collision sources over that
 * region. The scalar contribution is optional. The combined mode's
 * output, aliasing and convergence conventions apply. */
alea_error_t alea_detector_response_planes(alea_system_t* sys,
    const alea_mg_coupled_t* model, const alea_coupled_detector_t* detectors,
    size_t detector_count, const double* source, const alea_random_ray_options_t* options,
    double* direct, double* scattered, double* contribution, alea_detector_result_t* results,
    double* multiplication, const alea_contributon_plane_t* planes, size_t plane_count,
    alea_contributon_crossing_t* crossings);

/** Sample mean and standard error of the mean across independent chord sets.
 * The error measures chord sampling only. It excludes spatial discretization,
 * group collapse, aperture quadrature and iteration bias. */
typedef struct {
    double mean;
    double standard_error;
} alea_rr_estimate_t;

/** A coupled Green matrix for independent chord sets. The neutron groups
 * precede the photon groups. volumes[detector][region] are physical cm^3.
 * direct[detector][region][group] is deterministic, and
 * scattered[sample][detector][region][group] uses seed first_seed + sample
 * modulo 2^64. Both rows are counts per emitted particle. */
typedef struct {
    size_t detector_count, region_count, neutron_groups, photon_groups, sample_count;
    uint64_t first_seed;
    const char* metadata;
    const double *volumes, *direct, *scattered;
} alea_green_matrix_t;

/** Write an ALEAGRN1 matrix. Supply nonempty, NUL-terminated UTF-8 JSON
 * metadata. The metadata is stored as opaque bytes without the terminator.
 * The destination is atomically replaced after the complete file is written
 * and closed successfully. */
alea_error_t alea_green_matrix_write(const char* path, const alea_green_matrix_t* matrix);

/** Read an ALEAGRN1 matrix. max_bytes limits the entire file, with zero
 * selecting 2 GiB. On failure *out is NULL. Destroy a returned matrix with
 * alea_green_matrix_destroy. */
alea_error_t alea_green_matrix_read(const char* path, size_t max_bytes, alea_green_matrix_t** out);

/** Release a read-owned matrix. A NULL argument is safe. */
void alea_green_matrix_destroy(alea_green_matrix_t* matrix);

/** Fold density[profile][region][group] in particles/(cm^3 s) to
 * rates[profile][detector] in counts/s. Densities must be finite and
 * nonnegative. Every tally's zero-volume regions must have zero emission
 * in all groups. The output must be disjoint from the inputs used for
 * folding. Metadata is ignored. A single sample has NAN standard error.
 * Each profile is folded separately for every sample before estimating its
 * uncertainty. Discard rates on error. */
alea_error_t alea_green_matrix_fold(const alea_green_matrix_t* matrix, const double* density,
    size_t profile_count, alea_rr_estimate_t* rates);

/** Optional additional emissivity profiles. Supply count positive and
 * density[count][region][N+P] in particles/cm^3/s and space for count rate
 * estimates in counts/s. These profiles reuse the same Green row. */
typedef struct {
    size_t count;
    const double* density;
    alea_rr_estimate_t* rates;
} alea_detector_profiles_t;

typedef struct {
    size_t completed;
    alea_detector_result_t last; /* last attempted single solve */
    alea_rr_estimate_t rate; /* forward aperture count rate, counts/s */
    alea_rr_estimate_t multiplication; /* forward production, particles/s */
} alea_detector_replicates_t;

/** Repeat alea_detector_response_coupled with at least two chord sets.
 * Replicate i uses options->seed+i modulo 2^64, starting at i=0. All other
 * settings and the material data stay fixed. Inputs and outputs are disjoint.
 * The three output arrays use [region][N+P] in coupled model order.
 * Direct coefficients are deterministic for the fixed aperture quadrature.
 * Their chord sampling error is zero, so the scattered error also applies
 * to the sum of direct and scattered coefficients. Contribution estimates
 * use the primary source only. Pass NULL for profiles if none are needed.
 *
 * Fold each additional profile before estimating its error to include
 * correlations across the Green row. A failed or unconverged solve stops
 * the series. Nonconvergence returns ALEA_ERR_INVALID_STATE. On any failure
 * discard all estimates. Inspect completed and last to diagnose the run.
 */
alea_error_t alea_detector_response_replicates(alea_system_t* sys,
    const alea_mg_coupled_t* model, const alea_coupled_detector_t* detector,
    const double* source, const alea_random_ray_options_t* options, size_t replicates,
    double* direct, alea_rr_estimate_t* scattered, alea_rr_estimate_t* contribution,
    const alea_detector_profiles_t* profiles, alea_detector_replicates_t* result);

#ifdef __cplusplus
}
#endif
#endif
