// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "random_ray_internal.h"
#include "characteristic.h"

#include <math.h>
#include <stdlib.h>

typedef struct {
    double length;
    double integral;
    double source;
} rr_region_sweep_t;

alea_error_t alea_rr_iterate(const alea_rr_tracks_t* tracks,
                            const alea_random_ray_region_t* regions,
                            size_t region_count, size_t max_iterations,
                            double tolerance, double* flux,
                            alea_random_ray_result_t* result) {
    if (region_count > SIZE_MAX / sizeof(rr_region_sweep_t))
        return ALEA_ERR_OVERFLOW;
    rr_region_sweep_t* sweep = calloc(region_count, sizeof(*sweep));
    if (!sweep) return ALEA_ERR_OUT_OF_MEMORY;

    for (uint64_t i = 0; i < tracks->offsets[tracks->ray_count]; ++i)
        sweep[tracks->region_indices[i]].length += tracks->lengths[i];

    alea_error_t error = ALEA_ERR_OVERFLOW;
    alea_random_ray_result_t report = {0};
    int has_scattering = 0;
    for (size_t r = 0; r < region_count; ++r) {
        if (!isfinite(sweep[r].length)) goto done;
        if (sweep[r].length <= 0.0) {
            error = ALEA_ERR_INVALID_STATE;
            goto done;
        }
        const double volume = tracks->weight * sweep[r].length;
        report.emission += regions[r].source * volume;
        has_scattering |= regions[r].scatter > 0.0;
        flux[r] = 0.0;
    }
    if (!isfinite(report.emission)) goto done;

    double outgoing_sum = 0.0;
    for (size_t i = 0; i < max_iterations; ++i) {
        for (size_t r = 0; r < region_count; ++r) {
            sweep[r].source = regions[r].source + regions[r].scatter * flux[r];
            if (!isfinite(sweep[r].source)) goto done;
            sweep[r].integral = 0.0;
        }

        outgoing_sum = 0.0;
        for (size_t ray = 0; ray < tracks->ray_count; ++ray) {
            /* The characteristic evolves 4pi times angular flux. */
            double incoming = 0.0;
            for (uint64_t j = tracks->offsets[ray]; j < tracks->offsets[ray + 1]; ++j) {
                const size_t r = tracks->region_indices[j];
                const alea_characteristic_result_t segment =
                    alea_characteristic_integrate(incoming, sweep[r].source,
                                                  regions[r].total, tracks->lengths[j]);
                if (!isfinite(segment.outgoing) || !isfinite(segment.integral))
                    goto done;
                incoming = segment.outgoing;
                sweep[r].integral += segment.integral;
            }
            outgoing_sum += incoming;
        }
        if (!isfinite(outgoing_sum)) goto done;

        double max_change = 0.0;
        double max_flux = 0.0;
        for (size_t r = 0; r < region_count; ++r) {
            /* Equal ray weights cancel in the track-length average. */
            const double next = sweep[r].integral / sweep[r].length;
            if (!isfinite(next)) goto done;
            max_change = fmax(max_change, fabs(next - flux[r]));
            max_flux = fmax(max_flux, next);
            flux[r] = next;
        }
        report.iterations = i + 1;
        report.residual = max_flux > 0.0 ? max_change / max_flux : 0.0;
        if (!isfinite(report.residual)) goto done;
        if (!has_scattering || report.residual <= tolerance) {
            report.converged = 1;
            break;
        }
    }

    /* Leakage belongs to the last sweep, which used the previous iterate
     * for scattering. Its balance with the returned flux closes at convergence. */
    for (size_t r = 0; r < region_count; ++r) {
        const double volume = tracks->weight * sweep[r].length;
        const double absorption = regions[r].total - regions[r].scatter;
        report.absorption += (absorption * flux[r]) * volume;
    }
    report.leakage = tracks->weight * outgoing_sum;
    if (!isfinite(report.absorption) || !isfinite(report.leakage)) goto done;

    *result = report;
    error = ALEA_OK;

done:
    free(sweep);
    return error;
}
