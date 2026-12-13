// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "random_ray_internal.h"
#include "characteristic.h"
#include "random_ray_basis.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* For each angular degree, apply the same energy transfer to all 2l+1
 * components. The real basis includes the Legendre reconstruction factor. */
static void build_source(const alea_random_ray_problem_t* problem, size_t moments,
                         const double* field, const double* detector, double* source) {
    const size_t groups = problem->n_groups;
    for (size_t r = 0; r < problem->region_count; ++r) {
        const double* transfer = problem->materials[r].transfer;
        for (size_t g = 0; g < groups; ++g) {
            double* out = source + (r*groups + g)*moments;
            memset(out, 0, moments * sizeof(double));
            if (!detector) out[0] = problem->source[r*groups + g];
            if (!transfer) continue;
            for (size_t h = 0; h < groups; ++h) {
                size_t entry = problem->adjoint ? g*groups + h : h*groups + g;
                size_t base = (r*groups + h)*moments;
                for (size_t l = 0; l <= problem->order; ++l) {
                    double coefficient = transfer[l*groups*groups + entry];
                    if (coefficient == 0) continue;
                    for (size_t m = l*l; m < (l+1)*(l+1); ++m) {
                        double value = field[base + m];
                        if (detector) value += detector[base + m];
                        out[m] += coefficient * value;
                    }
                }
            }
        }
    }
}

static double sweep(const alea_rr_tracks_t* tracks, const alea_random_ray_problem_t* problem,
                    size_t moments, const double* source, double* integrals) {
    double basis[(ALEA_RANDOM_RAY_MAX_ORDER+1)*(ALEA_RANDOM_RAY_MAX_ORDER+1)];
    basis[0] = 1;
    double outgoing = 0;
    for (size_t ray = 0; ray < tracks->ray_count; ++ray) {
        /* Reverse streaming retains the physical forward direction. Negating
         * it here would change the sign of odd angular moments. */
        if (problem->order)
            alea_rr_basis(tracks->directions + 3*ray, problem->order, basis);
        size_t begin = tracks->offsets[ray], end = tracks->offsets[ray+1];
        for (size_t g = 0; g < problem->n_groups; ++g) {
            double incoming = 0;
            for (size_t k = 0; k < end - begin; ++k) {
                size_t j = problem->adjoint ? end - 1 - k : begin + k;
                size_t r = tracks->region_indices[j];
                size_t base = (r*problem->n_groups + g)*moments;
                const double* total = problem->materials[r].total;
                double directional = alea_rr_directional(source + base, basis, moments);
                alea_characteristic_result_t segment = alea_characteristic_integrate(
                    incoming, directional, total ? total[g] : 0, tracks->lengths[j]);
                if (!isfinite(segment.outgoing) || !isfinite(segment.integral)) return NAN;
                incoming = segment.outgoing;
                for (size_t m = 0; m < moments; ++m)
                    integrals[base + m] += basis[m] * segment.integral;
            }
            outgoing += incoming;
        }
    }
    return outgoing;
}

alea_error_t alea_rr_iterate_production(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, size_t max_iterations,
    double tolerance, double* flux, double* volumes, alea_random_ray_result_t* result,
    const double* detector, double* final_source, const double* excess, double* multiplication) {
    const size_t groups = problem->n_groups;
    const size_t regions = problem->region_count;
    const size_t moments = (problem->order+1)*(problem->order+1);
    if (regions > SIZE_MAX / sizeof(double) / 3 / moments / groups)
        return ALEA_ERR_OVERFLOW;
    size_t entries = regions * groups * moments;
    double* field = calloc(3 * entries, sizeof(double));
    if (!field) return ALEA_ERR_OUT_OF_MEMORY;
    double* source = field + entries;
    double* integrals = source + entries;
    alea_error_t error = ALEA_ERR_OVERFLOW;
    alea_random_ray_result_t report = {0};

    /* Keep raw lengths until the final sweep. Equal ray weights cancel in
     * the projection from angular tracks to region-average moments. */
    memset(volumes, 0, regions * sizeof(double));
    for (size_t j = 0; j < tracks->offsets[tracks->ray_count]; ++j)
        volumes[tracks->region_indices[j]] += tracks->lengths[j];
    int scattering = 0;
    for (size_t r = 0; r < regions; ++r) {
        if (!isfinite(volumes[r])) goto done;
        if (volumes[r] <= 0) {
            error = ALEA_ERR_INVALID_STATE;
            goto done;
        }
        const double* transfer = problem->materials[r].transfer;
        if (transfer) {
            for (size_t i = 0; i < groups*groups; ++i)
                scattering |= transfer[i] > 0;
        }
    }

    for (size_t i = 0; i < max_iterations; ++i) {
        if (alea_interrupted()) {
            error = ALEA_ERR_INTERRUPTED;
            goto done;
        }
        build_source(problem, moments, field, detector, source);
        memset(integrals, 0, entries * sizeof(double));
        double outgoing = sweep(tracks, problem, moments, source, integrals);
        if (!isfinite(outgoing)) goto done;
        if (!problem->adjoint) report.leakage = tracks->weight * outgoing;
        double change = 0, scale = 0;
        for (size_t j = 0; j < entries; ++j) {
            double next = integrals[j] / volumes[j / (groups*moments)];
            if (!isfinite(next)) goto done;
            change = fmax(change, fabs(next - field[j]));
            scale = fmax(scale, fabs(next));
            field[j] = next;
        }
        report.iterations = i + 1;
        report.residual = scale > 0 ? change / scale : 0;
        if (!isfinite(report.residual)) goto done;
        if (!scattering || report.residual <= tolerance) {
            report.converged = 1;
            break;
        }
    }

    double multiplication_rate = 0;
    for (size_t r = 0; r < regions; ++r) {
        volumes[r] *= tracks->weight;
        if (!isfinite(volumes[r]) || volumes[r] <= 0) goto done;
        const alea_mg_material_t* material = &problem->materials[r];
        for (size_t g = 0; g < groups; ++g) {
            size_t index = r*groups + g;
            flux[index] = field[index*moments];
            if (problem->adjoint) continue;
            report.emission += problem->source[index] * volumes[r];
            if (!material->total) continue;
            double scatter = 0;
            for (size_t h = 0; h < groups; ++h)
                scatter += material->transfer[g*groups + h];
            double total = material->total[g];
            double extra = excess ? excess[index] : 0;
            /* Subtract from the larger term first to avoid overflowing
             * total + extra or losing the smaller term near balance. */
            double absorption = (fmax(total, extra) - scatter) + fmin(total, extra);
            report.absorption += fmax(0, absorption) * flux[index] * volumes[r];
            multiplication_rate += extra * flux[index] * volumes[r];
        }
    }
    if (!isfinite(report.emission) || !isfinite(report.absorption) ||
        !isfinite(report.leakage) || !isfinite(multiplication_rate)) goto done;
    if (final_source && report.converged)
        build_source(problem, moments, field, detector, final_source);
    *result = report;
    if (multiplication) *multiplication = multiplication_rate;
    error = ALEA_OK;
done:
    free(field);
    return error;
}

alea_error_t alea_rr_iterate(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, size_t max_iterations,
    double tolerance, double* flux, double* volumes, alea_random_ray_result_t* result,
    const double* detector, double* final_source) {
    return alea_rr_iterate_production(tracks, problem, max_iterations, tolerance,
        flux, volumes, result, detector, final_source, NULL, NULL);
}
