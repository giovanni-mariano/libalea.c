// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "random_ray_internal.h"
#include "characteristic.h"
#include "random_ray_basis.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    size_t begin, end;
} group_range_t;

typedef struct {
    size_t moments;
    double* field;
    double* source;
    double* integrals;
} iteration_fields_t;

/* For each angular degree, apply the same energy transfer to all 2l+1
 * components. The real basis includes the Legendre reconstruction factor. */
static void build_source(const alea_random_ray_problem_t* problem, size_t moments,
                         group_range_t active, group_range_t inputs,
                         const double* field, const double* detector, double* source) {
    const size_t groups = problem->n_groups;
    for (size_t r = 0; r < problem->region_count; ++r) {
        const double* transfer = problem->materials[r].transfer;
        for (size_t g = active.begin; g < active.end; ++g) {
            double* out = source + (r*groups + g)*moments;
            memset(out, 0, moments * sizeof(double));
            if (!detector) out[0] = problem->source[r*groups + g];
            if (!transfer) continue;
            for (size_t h = inputs.begin; h < inputs.end; ++h) {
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
                    size_t moments, group_range_t active,
                    const double* source, double* integrals) {
    double basis[(ALEA_RANDOM_RAY_MAX_ORDER+1)*(ALEA_RANDOM_RAY_MAX_ORDER+1)];
    basis[0] = 1;
    double outgoing = 0;
    for (size_t ray = 0; ray < tracks->ray_count; ++ray) {
        const double multiplier = alea_rr_ray_multiplier(tracks, ray);
        /* Reverse streaming retains the physical forward direction. Negating
         * it here would change the sign of odd angular moments. */
        if (problem->order)
            alea_rr_basis(tracks->directions + 3*ray, problem->order, basis);
        size_t begin = tracks->offsets[ray], end = tracks->offsets[ray+1];
        for (size_t g = active.begin; g < active.end; ++g) {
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
                const double integral = multiplier * segment.integral;
                for (size_t m = 0; m < moments; ++m)
                    integrals[base + m] += basis[m] * integral;
            }
            outgoing += multiplier * incoming;
        }
    }
    return outgoing;
}

static int has_scattering(const alea_random_ray_problem_t* problem, group_range_t active) {
    for (size_t r = 0; r < problem->region_count; ++r) {
        const double* transfer = problem->materials[r].transfer;
        if (!transfer) continue;
        for (size_t g = active.begin; g < active.end; ++g) {
            for (size_t h = active.begin; h < active.end; ++h) {
                if (transfer[g*problem->n_groups + h] > 0) return 1;
            }
        }
    }
    return 0;
}

static alea_error_t iterate_stage(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, size_t max_iterations, double tolerance,
    group_range_t active, group_range_t inputs, const double* detector,
    const double* volumes, const iteration_fields_t* work, alea_random_ray_result_t* report) {
    const size_t moments = work->moments;
    const size_t stride = problem->n_groups * moments;
    const size_t first = active.begin * moments;
    const size_t count = (active.end - active.begin) * moments;
    const int scattering = has_scattering(problem, active);
    for (size_t i = 0; i < max_iterations; ++i) {
        if (alea_interrupted()) return ALEA_ERR_INTERRUPTED;
        build_source(problem, moments, active, inputs, work->field, detector, work->source);
        for (size_t r = 0; r < problem->region_count; ++r)
            memset(work->integrals + r*stride + first, 0, count * sizeof(double));
        double outgoing = sweep(tracks, problem, moments, active, work->source, work->integrals);
        if (!isfinite(outgoing)) return ALEA_ERR_OVERFLOW;
        if (!problem->adjoint) report->leakage = tracks->weight * outgoing;

        double change = 0, scale = 0;
        for (size_t r = 0; r < problem->region_count; ++r) {
            size_t base = r*stride + first;
            for (size_t j = base; j < base + count; ++j) {
                double next = work->integrals[j] / volumes[r];
                if (!isfinite(next)) return ALEA_ERR_OVERFLOW;
                change = fmax(change, fabs(next - work->field[j]));
                scale = fmax(scale, fabs(next));
                work->field[j] = next;
            }
        }
        report->iterations = i + 1;
        report->residual = scale > 0 ? change / scale : 0;
        if (!isfinite(report->residual)) return ALEA_ERR_OVERFLOW;
        if (!scattering || report->residual <= tolerance) {
            report->converged = 1;
            break;
        }
    }
    return ALEA_OK;
}

alea_error_t alea_rr_sampled_volumes(const alea_rr_tracks_t* tracks, size_t regions,
    bool physical, double* volumes) {
    /* The common projected area cancels in the moment projection, so keep
     * only the relative ray multipliers in the volume denominator here. */
    memset(volumes, 0, regions * sizeof(double));
    if (tracks->multipliers) {
        for (size_t ray = 0; ray < tracks->ray_count; ++ray) {
            const double multiplier = tracks->multipliers[ray];
            if (!(multiplier > 0) || !isfinite(multiplier)) return ALEA_ERR_INVALID_ARG;
            for (size_t j = tracks->offsets[ray]; j < tracks->offsets[ray+1]; ++j)
                volumes[tracks->region_indices[j]] += multiplier * tracks->lengths[j];
        }
    } else {
        for (size_t j = 0; j < tracks->offsets[tracks->ray_count]; ++j)
            volumes[tracks->region_indices[j]] += tracks->lengths[j];
    }
    for (size_t r = 0; r < regions; ++r) {
        if (!isfinite(volumes[r])) return ALEA_ERR_OVERFLOW;
        if (volumes[r] <= 0) return ALEA_ERR_INVALID_STATE;
        if (physical) {
            volumes[r] *= tracks->weight;
            if (!isfinite(volumes[r]) || volumes[r] <= 0) return ALEA_ERR_OVERFLOW;
        }
    }
    return ALEA_OK;
}

alea_error_t alea_rr_iterate_coupled(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, size_t max_iterations,
    double tolerance, double* flux, double* volumes, alea_random_ray_result_t* result,
    const double* detector, double* final_source, const double* excess,
    double* multiplication, size_t neutron_groups) {
    const size_t groups = problem->n_groups;
    const size_t regions = problem->region_count;
    const size_t moments = (problem->order+1)*(problem->order+1);
    if (neutron_groups && neutron_groups >= groups) return ALEA_ERR_INVALID_ARG;
    if (regions > SIZE_MAX / sizeof(double) / 3 / moments / groups)
        return ALEA_ERR_OVERFLOW;
    size_t entries = regions * groups * moments;
    double* field = calloc(3 * entries, sizeof(double));
    if (!field) return ALEA_ERR_OUT_OF_MEMORY;
    const iteration_fields_t work = {
        .moments = moments, .field = field, .source = field + entries,
        .integrals = field + 2*entries
    };
    alea_error_t error = alea_rr_sampled_volumes(tracks, regions, false, volumes);
    if (error != ALEA_OK) goto done;
    alea_random_ray_result_t report = {0};

    const group_range_t all = {0, groups};
    group_range_t stages[2] = {all};
    const size_t stage_count = neutron_groups ? 2 : 1;
    if (neutron_groups) {
        const size_t neutron_stage = problem->adjoint != 0;
        stages[neutron_stage] = (group_range_t){0, neutron_groups};
        stages[1 - neutron_stage] = (group_range_t){neutron_groups, groups};
    }
    for (size_t i = 0; i < stage_count; ++i) {
        /* The first block has no upstream production. Keep all of its
         * converged moments fixed in the packed field for the second block. */
        group_range_t inputs = i == 0 ? stages[i] : all;
        alea_random_ray_result_t stage = {0};
        error = iterate_stage(tracks, problem, max_iterations, tolerance, stages[i], inputs,
                              detector, volumes, &work, &stage);
        if (error != ALEA_OK) goto done;
        error = ALEA_ERR_OVERFLOW;
        if (stage.iterations > SIZE_MAX - report.iterations) goto done;
        report.iterations += stage.iterations;
        report.residual = fmax(report.residual, stage.residual);
        report.leakage += stage.leakage;
        report.converged = stage.converged;
        if (!stage.converged) break;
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
        build_source(problem, moments, all, all, field, detector, final_source);
    *result = report;
    if (multiplication) *multiplication = multiplication_rate;
    error = ALEA_OK;
done:
    free(field);
    return error;
}

alea_error_t alea_rr_iterate_production(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, size_t max_iterations,
    double tolerance, double* flux, double* volumes, alea_random_ray_result_t* result,
    const double* detector, double* final_source, const double* excess, double* multiplication) {
    return alea_rr_iterate_coupled(tracks, problem, max_iterations, tolerance,
        flux, volumes, result, detector, final_source, excess, multiplication, 0);
}

alea_error_t alea_rr_iterate(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, size_t max_iterations,
    double tolerance, double* flux, double* volumes, alea_random_ray_result_t* result,
    const double* detector, double* final_source) {
    return alea_rr_iterate_production(tracks, problem, max_iterations, tolerance,
        flux, volumes, result, detector, final_source, NULL, NULL);
}
