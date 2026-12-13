// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0
#ifndef ALEA_RANDOM_RAY_INTERNAL_H
#define ALEA_RANDOM_RAY_INTERNAL_H

#include "alea_random_ray.h"

typedef struct {
    size_t ray_count;
    const uint64_t* offsets;
    const size_t* region_indices;
    const double* lengths;
    double weight; /* projected area per ray, cm^2 */
} alea_rr_tracks_t;

alea_error_t alea_rr_iterate(const alea_rr_tracks_t* tracks,
    const alea_random_ray_region_t* regions, size_t region_count,
    size_t max_iterations, double tolerance, double* flux,
    alea_random_ray_result_t* result);

#endif
