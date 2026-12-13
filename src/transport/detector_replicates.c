// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "replicate_stats.h"
#include "coupled_internal.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static alea_error_t validate_profiles(const alea_detector_profiles_t* profiles,
    size_t entries, size_t groups, const double* volumes) {
    if (!profiles) return ALEA_OK;
    if (!profiles->density || !profiles->rates || !volumes) return ALEA_ERR_NULL_ARG;
    if (!profiles->count) return ALEA_ERR_INVALID_ARG;
    if (profiles->count > SIZE_MAX / sizeof(double) / entries ||
        profiles->count > SIZE_MAX / sizeof(*profiles->rates)) return ALEA_ERR_OVERFLOW;
    for (size_t p = 0; p < profiles->count; ++p) {
        const double* density = profiles->density + p*entries;
        for (size_t j = 0; j < entries; ++j)
            if (!isfinite(density[j]) || density[j] < 0 ||
                (density[j] != 0 && volumes[j/groups] == 0)) return ALEA_ERR_INVALID_ARG;
    }
    return ALEA_OK;
}

alea_error_t alea_detector_response_replicates(alea_system_t* sys,
    const alea_mg_coupled_t* model, const alea_coupled_detector_t* detector,
    const double* source, const alea_random_ray_options_t* options, size_t replicates,
    double* direct, alea_rr_estimate_t* scattered, alea_rr_estimate_t* contribution,
    const alea_detector_profiles_t* profiles, alea_detector_replicates_t* result) {
    if (result) *result = (alea_detector_replicates_t){0};
    if (!sys || !model || !detector || !source || !options || !direct ||
        !scattered || !contribution || !result) return ALEA_ERR_NULL_ARG;
    if (replicates < 2 || model->cell_count != alea_cell_count(sys))
        return ALEA_ERR_INVALID_ARG;
    const size_t groups = model->neutron_groups + model->photon_groups;
    const size_t entries = model->region_count * groups;
    if (entries > SIZE_MAX / sizeof(*scattered) || entries > SIZE_MAX / sizeof(double) / 2)
        return ALEA_ERR_OVERFLOW;
    alea_error_t error = validate_profiles(profiles, entries, groups, detector->volumes);
    if (error != ALEA_OK) return error;

    /* Only the current solve and running estimates are retained. The direct
     * row depends on geometry, response and quadrature but not on the seed. */
    double* row = malloc(2 * entries * sizeof(*row));
    if (!row) return ALEA_ERR_OUT_OF_MEMORY;
    double* product = row + entries;
    alea_random_ray_options_t run = *options;
    for (size_t i = 0; i < replicates; ++i) {
        if (alea_interrupted()) {
            error = ALEA_ERR_INTERRUPTED;
            break;
        }
        run.seed = options->seed + (uint64_t)i;
        double multiplication;
        error = alea_detector_response_coupled(sys, model, detector, source, &run,
            direct, row, product, &result->last, &multiplication);
        if (error != ALEA_OK) break;
        if (!result->last.forward.converged || !result->last.adjoint.converged) {
            error = ALEA_ERR_INVALID_STATE;
            break;
        }
        size_t n = i + 1;
        error = alea_rr_update_estimate(&result->rate, n, result->last.rate);
        if (error != ALEA_OK) break;
        error = alea_rr_update_estimate(&result->multiplication, n, multiplication);
        if (error != ALEA_OK) break;
        for (size_t j = 0; j < entries; ++j) {
            error = alea_rr_update_estimate(&scattered[j], n, row[j]);
            if (error != ALEA_OK) break;
            error = alea_rr_update_estimate(&contribution[j], n, product[j]);
            if (error != ALEA_OK) break;
        }
        if (error != ALEA_OK) break;
        if (profiles) {
            for (size_t p = 0; p < profiles->count; ++p) {
                double rate;
                error = alea_rr_fold_profile(model->region_count, groups, detector->volumes,
                    profiles->density + p*entries, direct, row, &rate);
                if (error != ALEA_OK) break;
                error = alea_rr_update_estimate(&profiles->rates[p], n, rate);
                if (error != ALEA_OK) break;
            }
        }
        if (error != ALEA_OK) break;
        result->completed = n;
    }
    free(row);
    if (error != ALEA_OK) {
        /* Do not publish estimates conditional on successful chord sets. */
        memset(direct, 0, entries * sizeof(*direct));
        memset(scattered, 0, entries * sizeof(*scattered));
        memset(contribution, 0, entries * sizeof(*contribution));
        if (profiles) memset(profiles->rates, 0, profiles->count * sizeof(*profiles->rates));
        result->rate = result->multiplication = (alea_rr_estimate_t){0};
    }
    return error;
}
