// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0
#ifndef ALEA_DIAGNOSTICS_H
#define ALEA_DIAGNOSTICS_H

#include "alea.h"
#include "alea_multigroup.h"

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

#ifdef __cplusplus
}
#endif
#endif
