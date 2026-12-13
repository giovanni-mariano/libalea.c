// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_diagnostics.h"
#include "alea_raycast.h"
#include "aperture_quadrature.h"
#include "characteristic.h"
#include "characteristic_geometry.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static alea_error_t validate_problem(alea_system_t* sys, const alea_direct_problem_t* p) {
    if (!p->materials || !p->volumes || !p->response) return ALEA_ERR_NULL_ARG;
    if (!p->n_groups || !p->region_count || p->region_count != alea_cell_count(sys) ||
        !isfinite(p->max_distance) || p->max_distance <= 0)
        return ALEA_ERR_INVALID_ARG;
    if (p->region_count > SIZE_MAX / sizeof(double) / p->n_groups)
        return ALEA_ERR_OVERFLOW;
    for (size_t g = 0; g < p->n_groups; ++g)
        if (!isfinite(p->response[g]) || p->response[g] < 0)
            return ALEA_ERR_INVALID_ARG;
    for (size_t r = 0; r < p->region_count; ++r) {
        if (!isfinite(p->volumes[r]) || p->volumes[r] < 0)
            return ALEA_ERR_INVALID_ARG;
        const double* total = p->materials[r].total;
        if (!total) continue;
        for (size_t g = 0; g < p->n_groups; ++g)
            if (!isfinite(total[g]) || total[g] < 0) return ALEA_ERR_INVALID_ARG;
    }
    return alea_characteristic_validate_geometry(sys);
}

static alea_error_t score_batch(alea_system_t* sys, const alea_direct_problem_t* p,
    const alea_raycast_batch_result_t* batch, const double* weights,
    double* intensity, double* row) {
    const uint64_t* offsets = alea_raycast_batch_ray_offsets(batch);
    const int32_t* ids = alea_raycast_batch_cell_ids(batch);
    const double* enter = alea_raycast_batch_t_enter(batch);
    const double* exit_t = alea_raycast_batch_t_exit(batch);
    const double epsilon = 1e-10 * p->max_distance;
    for (size_t ray = 0; ray < alea_raycast_batch_ray_count(batch); ++ray) {
        for (size_t g = 0; g < p->n_groups; ++g)
            intensity[g] = weights[ray] * p->response[g];
        double position = 0;
        for (size_t j = offsets[ray]; j < offsets[ray+1]; ++j) {
            if (fabs(enter[j] - position) > epsilon) return ALEA_ERR_INVALID_STATE;
            if (position == 0 && ids[j] < 0 && exit_t[j] <= epsilon) continue;
            int region = alea_cell_find(sys, ids[j]);
            if (region < 0 || (size_t)region >= p->region_count ||
                !(exit_t[j] > position)) return ALEA_ERR_INVALID_STATE;

            const double* total = p->materials[region].total;
            for (size_t g = 0; g < p->n_groups; ++g) {
                alea_characteristic_result_t segment = alea_characteristic_integrate(
                    intensity[g], 0, total ? total[g] : 0, exit_t[j] - position);
                intensity[g] = segment.outgoing;
                if (p->volumes[region] > 0)
                    row[region*p->n_groups + g] += segment.integral;
            }
            position = exit_t[j];
            if (p->max_distance - position <= epsilon) break;
        }
        if (fabs(position - p->max_distance) > epsilon) return ALEA_ERR_INVALID_STATE;
    }
    return ALEA_OK;
}

alea_error_t alea_direct_green_row(alea_system_t* sys,
    const alea_direct_problem_t* p, double* row) {
    if (!sys || !p || !row) return ALEA_ERR_NULL_ARG;
    alea_error_t error = validate_problem(sys, p);
    if (error != ALEA_OK) return error;
    alea_aperture_rule_t rule;
    error = alea_aperture_rule_init(&p->aperture, &rule);
    if (error != ALEA_OK) return error;

    /* Bound trace storage independently of the angular and disk resolution. */
    const size_t capacity = rule.ray_count < 1024 ? rule.ray_count : 1024;
    double* origins = malloc(7 * capacity * sizeof(double));
    double* intensity = malloc(p->n_groups * sizeof(double));
    alea_raycast_batch_result_t* batch = alea_raycast_batch_result_create();
    if (!origins || !intensity || !batch) {
        error = ALEA_ERR_OUT_OF_MEMORY;
        goto done;
    }
    double* directions = origins + 3*capacity;
    double* weights = directions + 3*capacity;
    const alea_raycast_batch_options_t request = {
        .struct_size = sizeof(request), .projected_depth = -1
    };
    memset(row, 0, p->region_count * p->n_groups * sizeof(double));
    for (size_t start = 0; start < rule.ray_count;) {
        if (alea_interrupted()) {
            error = ALEA_ERR_INTERRUPTED;
            goto done;
        }
        size_t count = rule.ray_count - start;
        if (count > capacity) count = capacity;
        for (size_t i = 0; i < count; ++i)
            weights[i] = alea_aperture_ray(&rule, start+i, origins+3*i, directions+3*i);
        if (alea_raycast_hier_batch(sys, origins, directions, count,
                p->max_distance, &request, batch) != 0) {
            error = (alea_error_t)alea_error_code();
            if (error == ALEA_OK) error = ALEA_ERR_INVALID_STATE;
            goto done;
        }
        error = score_batch(sys, p, batch, weights, intensity, row);
        if (error != ALEA_OK) goto done;
        start += count;
    }

    for (size_t r = 0; r < p->region_count; ++r) {
        if (p->volumes[r] == 0) continue;
        for (size_t g = 0; g < p->n_groups; ++g) {
            size_t index = r*p->n_groups + g;
            row[index] /= p->volumes[r];
            if (!isfinite(row[index])) {
                error = ALEA_ERR_OVERFLOW;
                goto done;
            }
        }
    }
done:
    if (error != ALEA_OK) memset(row, 0, p->region_count * p->n_groups * sizeof(double));
    alea_raycast_batch_result_destroy(batch);
    free(intensity);
    free(origins);
    return error;
}
