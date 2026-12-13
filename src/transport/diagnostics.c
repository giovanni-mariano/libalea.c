// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_diagnostics.h"
#include "alea_raycast.h"
#include "aperture_quadrature.h"
#include "characteristic.h"
#include "characteristic_product.h"
#include "random_ray_internal.h"
#include "coupled_internal.h"
#include "random_ray_basis.h"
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

typedef struct {
    alea_system_t* sys;
    const alea_direct_problem_t* detector;
    const alea_random_ray_options_t* sphere;
    size_t order;
    double* direct;
    double* scattered;
    double* contribution;
    alea_detector_result_t* result;
    const double* excess;
    double* multiplication;
    size_t neutron_groups;
} detector_run_t;

typedef struct {
    size_t region;
    double length;
    double adjoint_in;
} aperture_segment_t;

/* The uncollided importance is an additive moment field in the adjoint
 * equation. Accumulate it in every cell, including passive scatterers. */
static alea_error_t score_ray(const detector_run_t* run, const double* direction,
    double weight, aperture_segment_t* segments, size_t count,
    const double* forward_source, double* detector_moments) {
    const alea_direct_problem_t* p = run->detector;
    const size_t moments = (run->order+1)*(run->order+1);
    double basis[(ALEA_RANDOM_RAY_MAX_ORDER+1)*(ALEA_RANDOM_RAY_MAX_ORDER+1)];
    /* Aperture rays travel opposite to the incident particle. */
    const double physical[] = {-direction[0], -direction[1], -direction[2]};
    alea_rr_basis(physical, run->order, basis);
    for (size_t g = 0; g < p->n_groups; ++g) {
        double incident = weight * p->response[g];
        double importance = incident;
        for (size_t j = 0; j < count; ++j) {
            size_t r = segments[j].region;
            size_t index = r*p->n_groups + g;
            const double* total = p->materials[r].total;
            segments[j].adjoint_in = importance;
            alea_characteristic_result_t segment = alea_characteristic_integrate(
                importance, 0, total ? total[g] : 0, segments[j].length);
            importance = segment.outgoing;
            if (p->volumes[r] > 0) run->direct[index] += segment.integral;
            if (detector_moments) {
                for (size_t m = 0; m < moments; ++m)
                    detector_moments[index*moments + m] += segment.integral * basis[m];
            }
        }
        if (!forward_source) continue;

        /* Integrate toward the aperture with the converged emission plus
         * scattering source. This also scores absorption on the last flight. */
        double flux = 0;
        for (size_t j = count; j-- > 0;) {
            size_t r = segments[j].region;
            size_t index = r*p->n_groups + g;
            const double* total = p->materials[r].total;
            double sigma = total ? total[g] : 0;
            double source = alea_rr_directional(forward_source + index*moments,
                                                basis, moments);
            run->contribution[index] += alea_characteristic_product(flux, source,
                segments[j].adjoint_in, 0, sigma, segments[j].length);
            flux = alea_characteristic_integrate(flux, source, sigma, segments[j].length).outgoing;
        }
        run->result->rate += incident * flux;
        if (!isfinite(run->result->rate)) return ALEA_ERR_OVERFLOW;
    }
    return ALEA_OK;
}

static alea_error_t score_batch(const detector_run_t* run,
    const alea_raycast_batch_result_t* batch, const double* directions,
    const double* weights, const double* forward_source, double* detector_moments) {
    const alea_direct_problem_t* p = run->detector;
    const uint64_t* offsets = alea_raycast_batch_ray_offsets(batch);
    const int32_t* ids = alea_raycast_batch_cell_ids(batch);
    const double* enter = alea_raycast_batch_t_enter(batch);
    const double* exit_t = alea_raycast_batch_t_exit(batch);
    const double epsilon = 1e-10 * p->max_distance;
    size_t rays = alea_raycast_batch_ray_count(batch);
    size_t capacity = 0;
    for (size_t i = 0; i < rays; ++i) {
        size_t length = offsets[i+1] - offsets[i];
        if (length > capacity) capacity = length;
    }
    if (!capacity) return ALEA_ERR_INVALID_STATE;
    if (capacity > SIZE_MAX / sizeof(aperture_segment_t)) return ALEA_ERR_OVERFLOW;
    aperture_segment_t* segments = malloc(capacity * sizeof(*segments));
    if (!segments) return ALEA_ERR_OUT_OF_MEMORY;
    alea_error_t error = ALEA_OK;
    for (size_t ray = 0; ray < rays; ++ray) {
        double position = 0;
        size_t count = 0;
        error = ALEA_ERR_INVALID_STATE;
        for (size_t j = offsets[ray]; j < offsets[ray+1]; ++j) {
            if (fabs(enter[j] - position) > epsilon) goto done;
            if (position == 0 && ids[j] < 0 && exit_t[j] <= epsilon) continue;
            int region = alea_cell_find(run->sys, ids[j]);
            if (region < 0 || (size_t)region >= p->region_count ||
                !(exit_t[j] > position)) goto done;
            segments[count++] = (aperture_segment_t){
                .region = (size_t)region, .length = exit_t[j] - position
            };
            position = exit_t[j];
            if (p->max_distance - position <= epsilon) break;
        }
        if (fabs(position - p->max_distance) > epsilon) goto done;
        error = score_ray(run, directions + 3*ray, weights[ray], segments, count,
                          forward_source, detector_moments);
        if (error != ALEA_OK) goto done;
    }
done:
    free(segments);
    return error;
}

static int inside_sphere(const alea_random_ray_options_t* sphere,
    const double* start, const double* direction, double distance) {
    double offset[3];
    for (int k = 0; k < 3; ++k)
        offset[k] = (start[k] - sphere->center[k]) + distance * direction[k];
    return hypot(hypot(offset[0], offset[1]), offset[2]) <= sphere->radius * (1 + 1e-13);
}

static alea_error_t trace_aperture(const detector_run_t* run,
    const double* forward_source, double* detector_moments) {
    const alea_direct_problem_t* p = run->detector;
    double* row = run->direct;
    alea_error_t error;
    alea_aperture_rule_t rule;
    error = alea_aperture_rule_init(&p->aperture, &rule);
    if (error != ALEA_OK) return error;

    /* Bound trace storage independently of the angular and disk resolution. */
    const size_t capacity = rule.ray_count < 1024 ? rule.ray_count : 1024;
    double* origins = malloc(7 * capacity * sizeof(double));
    alea_raycast_batch_result_t* batch = alea_raycast_batch_result_create();
    if (!origins || !batch) {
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
        for (size_t i = 0; i < count; ++i) {
            weights[i] = alea_aperture_ray(&rule, start+i, origins+3*i, directions+3*i);
            if (run->sphere &&
                (!inside_sphere(run->sphere, origins+3*i, directions+3*i, 0) ||
                 !inside_sphere(run->sphere, origins+3*i, directions+3*i, p->max_distance))) {
                error = ALEA_ERR_INVALID_ARG;
                goto done;
            }
        }
        if (alea_raycast_hier_batch(run->sys, origins, directions, count,
                p->max_distance, &request, batch) != 0) {
            error = (alea_error_t)alea_error_code();
            if (error == ALEA_OK) error = ALEA_ERR_INVALID_STATE;
            goto done;
        }
        error = score_batch(run, batch, directions, weights, forward_source, detector_moments);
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
    free(origins);
    return error;
}

alea_error_t alea_direct_green_row(alea_system_t* sys,
    const alea_direct_problem_t* p, double* row) {
    if (!sys || !p || !row) return ALEA_ERR_NULL_ARG;
    alea_error_t error = validate_problem(sys, p);
    if (error != ALEA_OK) return error;
    const detector_run_t run = {.sys = sys, .detector = p, .direct = row};
    return trace_aperture(&run, NULL, NULL);
}

static alea_error_t solve_detector(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, const alea_random_ray_options_t* options,
    void* context) {
    detector_run_t* run = context;
    const alea_direct_problem_t* p = run->detector;
    const size_t moments = (problem->order+1)*(problem->order+1);
    const size_t count = p->region_count * p->n_groups;
    if (count > SIZE_MAX / sizeof(double) / moments / 3) return ALEA_ERR_OVERFLOW;
    size_t entries = count * moments;
    double* fields = calloc(3 * entries, sizeof(double));
    double* volumes = malloc(p->region_count * sizeof(double));
    double* flux = malloc(count * sizeof(double));
    alea_error_t error = ALEA_ERR_OUT_OF_MEMORY;
    if (!fields || !volumes || !flux) goto done;
    double* forward = fields;
    double* detector = fields + entries;
    double* adjoint = fields + 2*entries;
    error = alea_rr_iterate_coupled(tracks, problem, options->max_iterations,
        options->tolerance, flux, volumes, &run->result->forward, NULL, forward,
        run->excess, run->multiplication, run->neutron_groups);
    if (error != ALEA_OK || !run->result->forward.converged) goto done;
    error = trace_aperture(run, forward, detector);
    if (error != ALEA_OK) goto done;

    /* With H the track sweep and K the scattering operator, the collided
     * importance z solves z = H^dagger K^dagger (detector + z). Use the
     * same sampled volume inner product as the forward projection. */
    for (size_t j = 0; j < entries; ++j)
        detector[j] /= volumes[j / (p->n_groups * moments)];
    alea_random_ray_problem_t reverse = *problem;
    reverse.adjoint = 1;
    error = alea_rr_iterate_coupled(tracks, &reverse, options->max_iterations,
        options->tolerance, flux, volumes, &run->result->adjoint, detector, adjoint,
        NULL, NULL, run->neutron_groups);
    if (error != ALEA_OK || !run->result->adjoint.converged) goto done;
    for (size_t i = 0; i < count; ++i) {
        size_t r = i / p->n_groups;
        if (p->volumes[r] > 0) run->scattered[i] = flux[i] * volumes[r] / p->volumes[r];
        if (!isfinite(run->scattered[i]) || !isfinite(run->contribution[i])) {
            error = ALEA_ERR_OVERFLOW;
            goto done;
        }
    }
    error = alea_rr_pair(tracks, problem, forward, adjoint, run->contribution);
done:
    free(flux);
    free(volumes);
    free(fields);
    return error;
}

static alea_error_t detector_response(alea_system_t* sys,
    const alea_direct_problem_t* detector, size_t order, const double* source,
    const alea_random_ray_options_t* options, double* direct, double* scattered,
    double* contribution, alea_detector_result_t* result,
    const double* excess, double* multiplication, size_t neutron_groups) {
    if (result) *result = (alea_detector_result_t){0};
    if (!sys || !detector || !options || !source || !direct || !scattered ||
        !contribution || !result) return ALEA_ERR_NULL_ARG;
    alea_error_t error = validate_problem(sys, detector);
    if (error != ALEA_OK) return error;
    size_t count = detector->region_count * detector->n_groups;
    for (size_t i = 0; i < count; ++i)
        if (detector->volumes[i / detector->n_groups] == 0 && source[i] != 0)
            return ALEA_ERR_INVALID_ARG;
    const alea_random_ray_problem_t problem = {
        .region_count = detector->region_count, .n_groups = detector->n_groups,
        .order = order, .materials = detector->materials, .source = source
    };
    detector_run_t run = {
        .sys = sys, .detector = detector, .sphere = options, .order = order,
        .direct = direct, .scattered = scattered, .contribution = contribution,
        .result = result, .excess = excess, .multiplication = multiplication,
        .neutron_groups = neutron_groups
    };
    memset(scattered, 0, count * sizeof(double));
    memset(contribution, 0, count * sizeof(double));
    error = alea_rr_with_tracks(sys, &problem, options, excess,
        neutron_groups != 0, solve_detector, &run);
    if (error != ALEA_OK || !result->forward.converged || !result->adjoint.converged) {
        memset(direct, 0, count * sizeof(double));
        memset(scattered, 0, count * sizeof(double));
        memset(contribution, 0, count * sizeof(double));
        result->rate = 0;
        if (multiplication) *multiplication = 0;
    }
    return error;
}

alea_error_t alea_detector_response(alea_system_t* sys,
    const alea_direct_problem_t* detector, size_t order, const double* source,
    const alea_random_ray_options_t* options, double* direct, double* scattered,
    double* contribution, alea_detector_result_t* result) {
    return detector_response(sys, detector, order, source, options, direct, scattered,
        contribution, result, NULL, NULL, 0);
}

alea_error_t alea_detector_response_production(alea_system_t* sys,
    const alea_direct_problem_t* detector, size_t order, const double* source,
    const alea_random_ray_options_t* options, double* direct, double* scattered,
    double* contribution, alea_detector_result_t* result,
    const double* excess, double* multiplication) {
    if (multiplication) *multiplication = 0;
    if (!excess || !multiplication) {
        if (result) *result = (alea_detector_result_t){0};
        return ALEA_ERR_NULL_ARG;
    }
    return detector_response(sys, detector, order, source, options, direct, scattered,
        contribution, result, excess, multiplication, 0);
}

alea_error_t alea_detector_response_coupled(alea_system_t* sys,
    const alea_mg_coupled_t* model, const alea_coupled_detector_t* detector,
    const double* source, const alea_random_ray_options_t* options, double* direct,
    double* scattered, double* contribution, alea_detector_result_t* result,
    double* multiplication) {
    if (result) *result = (alea_detector_result_t){0};
    if (multiplication) *multiplication = 0;
    if (!model || !detector || !multiplication) return ALEA_ERR_NULL_ARG;
    const alea_direct_problem_t problem = {
        .region_count = model->region_count, .materials = model->regions,
        .n_groups = model->neutron_groups + model->photon_groups,
        .aperture = detector->aperture, .max_distance = detector->max_distance,
        .volumes = detector->volumes, .response = detector->response
    };
    return detector_response(sys, &problem, model->order, source, options, direct,
        scattered, contribution, result, model->excess, multiplication, model->neutron_groups);
}
