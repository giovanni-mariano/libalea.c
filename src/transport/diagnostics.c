// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_diagnostics.h"
#include "alea_raycast.h"
#include "aperture_quadrature.h"
#include "characteristic.h"
#include "characteristic_product.h"
#include "paired_sweep.h"
#include "coupled_internal.h"
#include "random_ray_basis.h"
#include "characteristic_geometry.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static alea_error_t validate_detector(alea_system_t* sys, const alea_direct_problem_t* p,
    const alea_mg_coupled_t* model, bool require_volumes) {
    if (!p->materials || !p->response || (require_volumes && !p->volumes)) return ALEA_ERR_NULL_ARG;
    if (!p->n_groups || !p->region_count ||
        (model ? model->cell_count : p->region_count) != alea_cell_count(sys) ||
        !isfinite(p->max_distance) || p->max_distance <= 0)
        return ALEA_ERR_INVALID_ARG;
    if (p->region_count > SIZE_MAX / sizeof(double) / p->n_groups)
        return ALEA_ERR_OVERFLOW;
    for (size_t g = 0; g < p->n_groups; ++g)
        if (!isfinite(p->response[g]) || p->response[g] < 0)
            return ALEA_ERR_INVALID_ARG;
    for (size_t r = 0; p->volumes && r < p->region_count; ++r)
        if (!isfinite(p->volumes[r]) || p->volumes[r] < 0)
            return ALEA_ERR_INVALID_ARG;
    return ALEA_OK;
}

static alea_error_t validate_problem(alea_system_t* sys, const alea_direct_problem_t* p,
    const alea_mg_coupled_t* model) {
    alea_error_t error = validate_detector(sys, p, model, true);
    if (error != ALEA_OK) return error;
    for (size_t r = 0; r < p->region_count; ++r) {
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
    alea_rr_layout_t layout;
    double* direct;
    alea_contributon_scores_t scores;
    alea_detector_result_t* result;
    const alea_mg_coupled_t* model;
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
    const double* forward_source, double* detector_moments, const alea_plane_replay_t* plane_replay) {
    const alea_direct_problem_t* p = run->detector;
    double basis[(ALEA_RANDOM_RAY_MAX_ORDER+1)*(ALEA_RANDOM_RAY_MAX_ORDER+1)];
    /* Aperture rays travel opposite to the incident particle. */
    const double physical[] = {-direction[0], -direction[1], -direction[2]};
    const bool angular = forward_source || detector_moments;
    if (angular) alea_rr_basis(physical, run->order, basis);
    const alea_contributon_scores_t* scores = &run->scores;
    const bool volume_score = scores->scalar || scores->tallies.current;
    const bool paired = volume_score || scores->tallies.surface_count || scores->plane_count;
    const bool importance_needed = run->direct || detector_moments || paired;
    for (size_t g = 0; g < p->n_groups; ++g) {
        const size_t moments = angular ? alea_rr_moments(&run->layout, g) : 0;
        const size_t offset = angular ? alea_rr_offset(&run->layout, g) : 0;
        double incident = weight * p->response[g];
        if (importance_needed) {
            double importance = incident;
            for (size_t j = 0; j < count; ++j) {
                size_t r = segments[j].region;
                size_t index = r*p->n_groups + g;
                const double* total = p->materials[r].total;
                if (paired) segments[j].adjoint_in = importance;
                alea_characteristic_result_t segment = alea_characteristic_integrate(
                    importance, 0, total ? total[g] : 0, segments[j].length);
                importance = segment.outgoing;
                if (run->direct && p->volumes[r] > 0) run->direct[index] += segment.integral;
                if (detector_moments) {
                    double* coefficients = detector_moments + r*run->layout.stride + offset;
                    for (size_t m = 0; m < moments; ++m)
                        coefficients[m] += segment.integral * basis[m];
                }
            }
        }
        if (!forward_source) continue;

        /* Integrate toward the aperture with the converged emission plus
         * scattering source. This also scores absorption on the last flight. */
        double flux = 0;
        alea_plane_replay_t replay = *plane_replay;
        for (size_t j = count; j-- > 0;) {
            size_t r = segments[j].region;
            size_t index = r*p->n_groups + g;
            const double* total = p->materials[r].total;
            double sigma = total ? total[g] : 0;
            const double* coefficients = forward_source + r*run->layout.stride + offset;
            double source = alea_rr_directional(coefficients, basis, moments);
            if (volume_score) {
                const double product = alea_characteristic_product(flux, source,
                    segments[j].adjoint_in, 0, sigma, segments[j].length);
                const alea_error_t error = alea_score_contributon_segment(scores, index, physical, product);
                if (error != ALEA_OK) return error;
            }
            if (replay.remaining) {
                const double length = segments[j].length;
                const long double start = replay.end - length;
                const alea_plane_hit_t* hit;
                while ((hit = alea_plane_segment_hit(&replay, start)) != NULL) {
                    /* Aperture geometry is ordered opposite to forward flux. */
                    const double f = alea_characteristic_integrate(flux, source, sigma,
                        alea_plane_leg(replay.end - hit->distance, length)).outgoing;
                    const double a = alea_characteristic_integrate(segments[j].adjoint_in, 0, sigma,
                        alea_plane_leg(hit->distance - start, length)).outgoing;
                    const alea_error_t error = alea_score_contributon_bin(
                        scores->plane_crossings + hit->plane*scores->groups + g,
                        hit->positive, f, a, 1, 1);
                    if (error != ALEA_OK) return error;
                }
                replay.end = start;
            }
            flux = alea_characteristic_integrate(flux, source, sigma, segments[j].length).outgoing;
            if (scores->tallies.surface_count && j > 0) {
                const alea_error_t error = alea_score_contributon_crossing(scores, g,
                    r, segments[j-1].region, flux, segments[j].adjoint_in, 1, 1);
                if (error != ALEA_OK) return error;
            }
        }
        run->result->rate += incident * flux;
        if (!isfinite(run->result->rate)) return ALEA_ERR_OVERFLOW;
    }
    return ALEA_OK;
}

typedef struct {
    aperture_segment_t* data;
    size_t count, capacity;
} aperture_path_t;

static alea_error_t append_aperture(void* context, size_t region, double length) {
    aperture_path_t* path = context;
    if (path->count == path->capacity) {
        if (path->capacity > SIZE_MAX / 2 / sizeof(*path->data)) return ALEA_ERR_OVERFLOW;
        size_t capacity = path->capacity ? 2*path->capacity : 16;
        aperture_segment_t* data = realloc(path->data, capacity*sizeof(*data));
        if (!data) return ALEA_ERR_OUT_OF_MEMORY;
        path->data = data;
        path->capacity = capacity;
    }
    path->data[path->count++] = (aperture_segment_t){.region = region, .length = length};
    return ALEA_OK;
}

static alea_error_t score_batch(const detector_run_t* run,
    const alea_raycast_batch_result_t* batch, const double* origins,
    const double* directions, const double* weights, const double* forward_source,
    double* detector_moments) {
    const double limit = run->detector->max_distance;
    size_t rays = alea_raycast_batch_ray_count(batch);
    aperture_path_t path = {0};
    const size_t plane_count = run->scores.plane_count;
    alea_plane_hit_t* hits = plane_count ? malloc(plane_count*sizeof(*hits)) : NULL;
    if (plane_count && !hits) return ALEA_ERR_OUT_OF_MEMORY;
    alea_error_t error = ALEA_ERR_INVALID_STATE;
    for (size_t ray = 0; ray < rays; ++ray) {
        path.count = 0;
        error = alea_rr_trace_row(run->sys, run->model, batch, ray, origins+3*ray,
            directions+3*ray, limit, 1e-10*limit, append_aperture, &path);
        if (error != ALEA_OK) break;
        alea_plane_replay_t replay = {0};
        if (hits) {
            long double length = 0;
            for (size_t j = 0; j < path.count; ++j) length += path.data[j].length;
            replay = alea_contributon_plane_hits(run->scores.planes, plane_count,
                origins+3*ray, directions+3*ray, length, true, hits);
        }
        error = score_ray(run, directions + 3*ray, weights[ray], path.data, path.count,
                          forward_source, detector_moments, &replay);
        if (error != ALEA_OK) break;
    }
    free(hits);
    free(path.data);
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
    if (row) memset(row, 0, p->region_count * p->n_groups * sizeof(double));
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
        error = score_batch(run, batch, origins, directions, weights, forward_source, detector_moments);
        if (error != ALEA_OK) goto done;
        start += count;
    }

    for (size_t r = 0; row && r < p->region_count; ++r) {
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
    if (error != ALEA_OK && row) memset(row, 0, p->region_count * p->n_groups * sizeof(double));
    alea_raycast_batch_result_destroy(batch);
    free(origins);
    return error;
}

alea_error_t alea_direct_green_row(alea_system_t* sys,
    const alea_direct_problem_t* p, double* row) {
    if (!sys || !p || !row) return ALEA_ERR_NULL_ARG;
    alea_error_t error = validate_problem(sys, p, NULL);
    if (error != ALEA_OK) return error;
    const detector_run_t run = {.sys = sys, .detector = p, .direct = row};
    return trace_aperture(&run, NULL, NULL);
}

typedef struct {
    alea_system_t* sys;
    const alea_mg_coupled_t* model;
    const alea_direct_problem_t* single;
    const alea_coupled_detector_t* detectors;
    size_t count, completed;
    alea_rr_mode_t mode;
    double *direct, *scattered, *contribution, *multiplication;
    alea_detector_result_t* results;
    const double* excess;
    const alea_contributon_tallies_t* tallies;
    const alea_contributon_plane_t* planes;
    size_t plane_count;
    alea_contributon_crossing_t* plane_crossings;
} detector_set_t;

static alea_direct_problem_t coupled_detector_problem(const alea_mg_coupled_t* model,
    const alea_coupled_detector_t* detector) {
    return (alea_direct_problem_t){
        .region_count = model->region_count, .materials = model->regions,
        .n_groups = model->neutron_groups + model->photon_groups,
        .aperture = detector->aperture, .max_distance = detector->max_distance,
        .volumes = detector->volumes, .response = detector->response
    };
}

static alea_error_t solve_detector_set(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, const alea_random_ray_options_t* options,
    void* context) {
    detector_set_t* set = context;
    const bool with_forward = set->mode != ALEA_RR_ADJOINT;
    const bool with_adjoint = set->mode != ALEA_RR_FORWARD;
    const bool paired = set->contribution || set->tallies || set->plane_count;
    const size_t field_count = (size_t)with_forward + with_adjoint + paired;
    const size_t groups = problem->n_groups, regions = problem->region_count;
    const alea_rr_layout_t layout = alea_rr_layout(problem, set->model);
    if (!layout.stride || regions > SIZE_MAX / sizeof(double) / layout.stride / field_count)
        return ALEA_ERR_OVERFLOW;
    const size_t count = regions * groups;
    const size_t entries = regions * layout.stride;
    double* fields = malloc(field_count * entries * sizeof(double));
    double* volumes = malloc(regions * sizeof(double));
    double* flux = malloc(count * sizeof(double));
    alea_prepared_plane_t* planes = set->plane_count ? malloc(set->plane_count*sizeof(*planes)) : NULL;
    alea_error_t error = ALEA_ERR_OUT_OF_MEMORY;
    if (!fields || !volumes || !flux || (set->plane_count && !planes)) goto done;
    for (size_t i = 0; i < set->plane_count; ++i) {
        if (!alea_prepare_contributon_plane(&set->planes[i], &planes[i])) {
            error = ALEA_ERR_INVALID_ARG;
            goto done;
        }
    }
    double* forward = with_forward ? fields : NULL;
    double* detector = with_adjoint ? fields + (with_forward ? entries : 0) : NULL;
    double* adjoint = paired ? detector + entries : NULL;
    if (with_forward) {
        alea_random_ray_result_t report = {0};
        error = alea_rr_iterate_model(tracks, problem, options->max_iterations,
            options->tolerance, flux, volumes, &report, NULL, forward,
            set->excess, set->multiplication, set->model);
        for (size_t i = 0; i < set->count; ++i) set->results[i].forward = report;
        if (error != ALEA_OK || !report.converged) goto done;
    } else {
        error = alea_rr_sampled_volumes(tracks, regions, true, volumes);
        if (error != ALEA_OK) goto done;
    }

    alea_random_ray_problem_t reverse = *problem;
    reverse.adjoint = 1;
    for (size_t i = 0; i < set->count; ++i) {
        const alea_direct_problem_t p = set->single ? *set->single
            : coupled_detector_problem(set->model, &set->detectors[i]);
        const size_t offset = with_adjoint ? i*count : 0;
        alea_contributon_scores_t scores = {
            .scalar = set->contribution ? set->contribution + offset : NULL,
            .regions = regions, .groups = groups
        };
        if (set->tallies) {
            scores.tallies = *set->tallies;
            if (scores.tallies.current) {
                scores.tallies.current += 3*offset;
                memset(scores.tallies.current, 0, 3*count*sizeof(double));
            }
            if (scores.tallies.crossings) {
                const size_t crossings = scores.tallies.surface_count * groups;
                scores.tallies.crossings += i*crossings;
                memset(scores.tallies.crossings, 0, crossings*sizeof(*scores.tallies.crossings));
            }
        }
        if (set->plane_count) {
            const size_t crossings = set->plane_count * groups;
            scores.planes = planes;
            scores.plane_count = set->plane_count;
            scores.plane_crossings = set->plane_crossings + i*crossings;
            memset(scores.plane_crossings, 0, crossings*sizeof(*scores.plane_crossings));
        }
        const detector_run_t run = {
            .sys = set->sys, .model = set->model, .sphere = options, .order = problem->order,
            .detector = &p, .result = &set->results[i], .layout = layout,
            .direct = with_adjoint ? set->direct + offset : NULL,
            .scores = scores
        };
        if (detector) memset(detector, 0, entries * sizeof(double));
        if (scores.scalar) memset(scores.scalar, 0, count * sizeof(double));
        error = trace_aperture(&run, forward, detector);
        if (error != ALEA_OK) goto done;
        if (with_adjoint) {
            /* With H the track sweep and K the scattering operator, the
             * collided importance z solves z = H^dagger K^dagger (detector + z).
             * Use the same sampled volume inner product as the forward projection. */
            for (size_t r = 0; r < regions; ++r) {
                double* coefficients = detector + r*layout.stride;
                for (size_t m = 0; m < layout.stride; ++m) {
                    coefficients[m] /= volumes[r];
                    if (!isfinite(coefficients[m])) {
                        error = ALEA_ERR_OVERFLOW;
                        goto done;
                    }
                }
            }
            error = alea_rr_iterate_model(tracks, &reverse, options->max_iterations,
                options->tolerance, flux, volumes, &run.result->adjoint, detector, adjoint,
                NULL, NULL, set->model);
            if (error != ALEA_OK || !run.result->adjoint.converged) goto done;
            for (size_t j = 0; j < count; ++j) {
                const size_t r = j / groups;
                const double value = p.volumes[r] > 0 ? flux[j] * volumes[r] / p.volumes[r] : 0;
                if (!isfinite(value)) {
                    error = ALEA_ERR_OVERFLOW;
                    goto done;
                }
                set->scattered[offset+j] = value;
            }
        }
        if (paired)
            error = alea_rr_pair_scores_layout(tracks, problem, &layout, forward, adjoint, &scores);
        if (error != ALEA_OK) goto done;
        ++set->completed;
    }
done:
    free(planes);
    free(flux);
    free(volumes);
    free(fields);
    return error;
}

static alea_error_t run_detector_set(detector_set_t* set, size_t groups, size_t regions,
    size_t order, const alea_mg_material_t* materials, const double* source,
    const alea_random_ray_options_t* options) {
    const size_t values = groups * regions;
    const size_t bytes = set->mode == ALEA_RR_FORWARD ? 0 : set->count * values * sizeof(double);
    for (size_t i = 0; i < set->count; ++i) set->results[i] = (alea_detector_result_t){0};
    if (set->multiplication) *set->multiplication = 0;

    /* The chord builder validates the source array. The adjoint iteration
     * takes its source from the aperture moments instead. */
    double* zeros = set->mode == ALEA_RR_ADJOINT ? calloc(values, sizeof(double)) : NULL;
    const alea_random_ray_problem_t problem = {
        .region_count = regions, .n_groups = groups, .order = order,
        .materials = materials, .source = set->mode == ALEA_RR_ADJOINT ? zeros : source
    };
    alea_error_t error = ALEA_ERR_OUT_OF_MEMORY;
    if (problem.source)
        error = alea_rr_with_tracks(set->sys, &problem, options, set->excess,
                                    set->model, solve_detector_set, set);
    free(zeros);
    if (error != ALEA_OK || set->completed != set->count) {
        if (set->direct) memset(set->direct, 0, bytes);
        if (set->scattered) memset(set->scattered, 0, bytes);
        if (set->contribution) memset(set->contribution, 0, bytes);
        if (set->tallies) {
            if (set->tallies->current) memset(set->tallies->current, 0, 3*bytes);
            if (set->tallies->crossings)
                memset(set->tallies->crossings, 0,
                    set->count * set->tallies->surface_count * groups * sizeof(*set->tallies->crossings));
        }
        if (set->plane_count)
            memset(set->plane_crossings, 0,
                set->count * set->plane_count * groups * sizeof(*set->plane_crossings));
        for (size_t i = 0; i < set->count; ++i) set->results[i].rate = 0;
        if (set->multiplication) *set->multiplication = 0;
    }
    return error;
}

static alea_error_t detector_response(alea_system_t* sys,
    const alea_direct_problem_t* detector, size_t order, const double* source,
    const alea_random_ray_options_t* options, double* direct, double* scattered,
    double* contribution, alea_detector_result_t* result,
    const double* excess, double* multiplication, const alea_mg_coupled_t* model) {
    if (result) *result = (alea_detector_result_t){0};
    if (!sys || !detector || !options || !source || !direct || !scattered ||
        !contribution || !result) return ALEA_ERR_NULL_ARG;
    alea_error_t error = validate_problem(sys, detector, model);
    if (error != ALEA_OK) return error;
    size_t count = detector->region_count * detector->n_groups;
    for (size_t i = 0; i < count; ++i)
        if (detector->volumes[i / detector->n_groups] == 0 && source[i] != 0)
            return ALEA_ERR_INVALID_ARG;
    detector_set_t set = {
        .sys = sys, .model = model, .single = detector, .count = 1, .mode = ALEA_RR_COMBINED,
        .direct = direct, .scattered = scattered, .contribution = contribution,
        .results = result, .excess = excess, .multiplication = multiplication
    };
    return run_detector_set(&set, detector->n_groups, detector->region_count, order,
                            detector->materials, source, options);
}

alea_error_t alea_detector_response(alea_system_t* sys,
    const alea_direct_problem_t* detector, size_t order, const double* source,
    const alea_random_ray_options_t* options, double* direct, double* scattered,
    double* contribution, alea_detector_result_t* result) {
    return detector_response(sys, detector, order, source, options, direct, scattered,
        contribution, result, NULL, NULL, NULL);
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
        contribution, result, excess, multiplication, NULL);
}

alea_error_t alea_detector_response_coupled(alea_system_t* sys,
    const alea_mg_coupled_t* model, const alea_coupled_detector_t* detector,
    const double* source, const alea_random_ray_options_t* options, double* direct,
    double* scattered, double* contribution, alea_detector_result_t* result,
    double* multiplication) {
    if (result) *result = (alea_detector_result_t){0};
    if (multiplication) *multiplication = 0;
    if (!model || !detector || !multiplication) return ALEA_ERR_NULL_ARG;
    const alea_direct_problem_t problem = coupled_detector_problem(model, detector);
    return detector_response(sys, &problem, model->order, source, options, direct,
        scattered, contribution, result, model->excess, multiplication, model);
}

typedef struct {
    const void* data;
    size_t bytes;
} detector_buffer_t;

static bool buffers_overlap(detector_buffer_t a, detector_buffer_t b) {
    if (!a.data || !b.data) return false;
    const uintptr_t start_a = (uintptr_t)a.data, start_b = (uintptr_t)b.data;
    return start_a <= start_b ? start_b - start_a < a.bytes : start_a - start_b < b.bytes;
}

static bool overlaps_outputs(const detector_buffer_t* outputs, size_t count,
    const void* data, size_t bytes) {
    const detector_buffer_t input = {data, bytes};
    for (size_t i = 0; i < count; ++i)
        if (buffers_overlap(input, outputs[i])) return true;
    return false;
}

alea_error_t alea_direct_green_many(alea_system_t* sys,
    const alea_mg_coupled_t* model, const alea_coupled_detector_t* detectors,
    size_t detector_count, double* direct) {
    if (!sys || !model || !detectors || !direct) return ALEA_ERR_NULL_ARG;
    if (!detector_count) return ALEA_ERR_INVALID_ARG;
    const size_t regions = model->region_count;
    const size_t groups = model->neutron_groups + model->photon_groups;
    if (detector_count > SIZE_MAX / sizeof(*detectors) ||
        detector_count > SIZE_MAX / sizeof(*direct) / regions / groups)
        return ALEA_ERR_OVERFLOW;
    const size_t row_size = regions * groups;
    const detector_buffer_t output = {direct, detector_count * row_size * sizeof(*direct)};
    if (buffers_overlap(output, (detector_buffer_t){detectors, detector_count * sizeof(*detectors)}))
        return ALEA_ERR_INVALID_ARG;
    alea_error_t error = alea_characteristic_validate_geometry(sys);
    if (error != ALEA_OK) return error;

    for (size_t i = 0; i < detector_count; ++i) {
        const alea_direct_problem_t p = coupled_detector_problem(model, &detectors[i]);
        if (buffers_overlap(output, (detector_buffer_t){p.volumes, regions * sizeof(*p.volumes)}) ||
            buffers_overlap(output, (detector_buffer_t){p.response, groups * sizeof(*p.response)}))
            return ALEA_ERR_INVALID_ARG;
        error = validate_detector(sys, &p, model, true);
        if (error != ALEA_OK) return error;
    }

    for (size_t i = 0; i < detector_count; ++i) {
        const alea_direct_problem_t p = coupled_detector_problem(model, &detectors[i]);
        const detector_run_t run = {
            .sys = sys, .model = model, .detector = &p, .direct = direct + i * row_size
        };
        error = trace_aperture(&run, NULL, NULL);
        if (error != ALEA_OK) return error;
    }
    return ALEA_OK;
}

static alea_error_t detector_response_batch(alea_system_t* sys,
    const alea_mg_coupled_t* model, alea_rr_mode_t mode,
    const alea_coupled_detector_t* detectors, size_t detector_count,
    const double* source, const alea_random_ray_options_t* options, double* direct,
    double* scattered, double* contribution, alea_detector_result_t* results,
    double* multiplication, const alea_contributon_tallies_t* tallies,
    const alea_contributon_plane_t* planes, size_t plane_count, alea_contributon_crossing_t* plane_crossings) {
    if (!sys || !model || !detectors || !options || !results) return ALEA_ERR_NULL_ARG;
    if (!detector_count ||
        (mode != ALEA_RR_FORWARD && mode != ALEA_RR_ADJOINT && mode != ALEA_RR_COMBINED))
        return ALEA_ERR_INVALID_ARG;
    if ((mode != ALEA_RR_ADJOINT && !source) ||
        (mode != ALEA_RR_FORWARD && (!direct || !scattered))) return ALEA_ERR_NULL_ARG;
    if ((mode == ALEA_RR_FORWARD && (direct || scattered)) ||
        (mode != ALEA_RR_COMBINED && contribution)) return ALEA_ERR_INVALID_ARG;

    const size_t groups = model->neutron_groups + model->photon_groups;
    const size_t regions = model->region_count, values = groups * regions;
    const bool green = mode != ALEA_RR_FORWARD;
    if (detector_count > SIZE_MAX / sizeof(*detectors) ||
        detector_count > SIZE_MAX / sizeof(*results) ||
        (green && detector_count > SIZE_MAX / sizeof(double) / values) ||
        plane_count > SIZE_MAX / sizeof(*planes) || plane_count > SIZE_MAX / sizeof(alea_prepared_plane_t) ||
        plane_count > SIZE_MAX / sizeof(alea_plane_hit_t) ||
        plane_count > SIZE_MAX / sizeof(*plane_crossings) / groups / detector_count)
        return ALEA_ERR_OVERFLOW;
    const size_t bytes = green ? detector_count * values * sizeof(double) : 0;
    size_t current_bytes = 0, crossing_bytes = 0, sides_bytes = 0;
    if (tallies) {
        const size_t surfaces = tallies->surface_count;
        if (!surfaces && (!tallies->current || tallies->sides || tallies->crossings))
            return ALEA_ERR_INVALID_ARG;
        if (surfaces && (!tallies->sides || !tallies->crossings)) return ALEA_ERR_NULL_ARG;
        if ((tallies->current && bytes > SIZE_MAX / 3) || surfaces > SIZE_MAX / regions ||
            surfaces > SIZE_MAX / sizeof(*tallies->crossings) / groups / detector_count)
            return ALEA_ERR_OVERFLOW;
        current_bytes = tallies->current ? 3*bytes : 0;
        crossing_bytes = detector_count * surfaces * groups * sizeof(*tallies->crossings);
        sides_bytes = surfaces * regions;
    }
    const detector_buffer_t outputs[] = {
        {direct, bytes}, {scattered, bytes}, {contribution, bytes},
        {results, detector_count * sizeof(*results)}, {multiplication, sizeof(*multiplication)},
        {tallies ? tallies->current : NULL, current_bytes},
        {tallies ? tallies->crossings : NULL, crossing_bytes},
        {plane_crossings, detector_count * plane_count * groups * sizeof(*plane_crossings)}
    };
    const size_t output_count = sizeof(outputs)/sizeof(*outputs);
    for (size_t i = 0; i < output_count; ++i)
        for (size_t j = 0; j < i; ++j)
            if (buffers_overlap(outputs[i], outputs[j])) return ALEA_ERR_INVALID_ARG;
    if (overlaps_outputs(outputs, output_count, detectors, detector_count * sizeof(*detectors)) ||
        overlaps_outputs(outputs, output_count, options, sizeof(*options)) ||
        overlaps_outputs(outputs, output_count, planes, plane_count*sizeof(*planes)) ||
        (mode != ALEA_RR_ADJOINT && overlaps_outputs(outputs, output_count, source, values * sizeof(*source))))
        return ALEA_ERR_INVALID_ARG;
    if (tallies) {
        if (overlaps_outputs(outputs, output_count, tallies, sizeof(*tallies)) ||
            overlaps_outputs(outputs, output_count, tallies->sides, sides_bytes))
            return ALEA_ERR_INVALID_ARG;
        for (size_t s = 0; s < tallies->surface_count; ++s) {
            bool negative = false, positive = false;
            const signed char* sides = tallies->sides + s*regions;
            for (size_t r = 0; r < regions; ++r) {
                if (sides[r] < -1 || sides[r] > 1) return ALEA_ERR_INVALID_ARG;
                negative |= sides[r] == -1;
                positive |= sides[r] == 1;
            }
            if (!negative || !positive) return ALEA_ERR_INVALID_ARG;
        }
    }

    for (size_t i = 0; i < plane_count; ++i) {
        alea_prepared_plane_t prepared;
        if (!alea_prepare_contributon_plane(&planes[i], &prepared)) return ALEA_ERR_INVALID_ARG;
    }

    for (size_t i = 0; i < detector_count; ++i) {
        const alea_direct_problem_t p = coupled_detector_problem(model, &detectors[i]);
        if (overlaps_outputs(outputs, output_count, p.volumes, regions * sizeof(*p.volumes)) ||
            overlaps_outputs(outputs, output_count, p.response, groups * sizeof(*p.response)))
            return ALEA_ERR_INVALID_ARG;
        alea_error_t error = validate_detector(sys, &p, model, green);
        if (error != ALEA_OK) return error;
        alea_aperture_rule_t rule;
        error = alea_aperture_rule_init(&p.aperture, &rule);
        if (error != ALEA_OK) return error;
        if (mode == ALEA_RR_COMBINED) {
            for (size_t r = 0; r < regions; ++r) {
                if (p.volumes[r] != 0) continue;
                for (size_t g = 0; g < groups; ++g)
                    if (source[r*groups+g] != 0) return ALEA_ERR_INVALID_ARG;
            }
        }
    }

    detector_set_t set = {
        .sys = sys, .model = model, .detectors = detectors, .count = detector_count, .mode = mode,
        .direct = direct, .scattered = scattered, .contribution = contribution,
        .results = results, .excess = model->excess, .multiplication = multiplication, .tallies = tallies,
        .planes = planes, .plane_count = plane_count, .plane_crossings = plane_crossings
    };
    return run_detector_set(&set, groups, regions, model->order, model->regions, source, options);
}

alea_error_t alea_detector_response_many(alea_system_t* sys,
    const alea_mg_coupled_t* model, alea_rr_mode_t mode,
    const alea_coupled_detector_t* detectors, size_t detector_count,
    const double* source, const alea_random_ray_options_t* options, double* direct,
    double* scattered, double* contribution, alea_detector_result_t* results,
    double* multiplication) {
    return detector_response_batch(sys, model, mode, detectors, detector_count, source, options,
        direct, scattered, contribution, results, multiplication, NULL, NULL, 0, NULL);
}

alea_error_t alea_detector_response_currents(alea_system_t* sys,
    const alea_mg_coupled_t* model, const alea_coupled_detector_t* detectors,
    size_t detector_count, const double* source, const alea_random_ray_options_t* options,
    double* direct, double* scattered, double* contribution, alea_detector_result_t* results,
    double* multiplication, const alea_contributon_tallies_t* tallies) {
    if (!tallies) return ALEA_ERR_NULL_ARG;
    return detector_response_batch(sys, model, ALEA_RR_COMBINED, detectors, detector_count,
        source, options, direct, scattered, contribution, results, multiplication, tallies, NULL, 0, NULL);
}

alea_error_t alea_detector_response_planes(alea_system_t* sys,
    const alea_mg_coupled_t* model, const alea_coupled_detector_t* detectors,
    size_t detector_count, const double* source, const alea_random_ray_options_t* options,
    double* direct, double* scattered, double* contribution, alea_detector_result_t* results,
    double* multiplication, const alea_contributon_plane_t* planes, size_t plane_count,
    alea_contributon_crossing_t* crossings) {
    if (!planes || !crossings) return ALEA_ERR_NULL_ARG;
    if (!plane_count) return ALEA_ERR_INVALID_ARG;
    return detector_response_batch(sys, model, ALEA_RR_COMBINED, detectors, detector_count,
        source, options, direct, scattered, contribution, results, multiplication, NULL,
        planes, plane_count, crossings);
}
