// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "random_ray_internal.h"
#include "coupled_internal.h"
#include "characteristic_geometry.h"
#include "raycast/raycast.h"
#include "rng/alea_rng.h"
#include "util/alea_parallel.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static const double pi = 3.14159265358979323846;
enum { chord_grain = 1024 };

static alea_error_t validate_model(alea_system_t* sys,
    const alea_random_ray_problem_t* problem, const double* excess, int materials_validated) {
    size_t groups = problem->n_groups;
    for (size_t i = 0; i < problem->region_count; ++i) {
        const alea_mg_material_t* material = &problem->materials[i];
        if ((material->total == NULL) != (material->transfer == NULL))
            return ALEA_ERR_INVALID_ARG;
        for (size_t g = 0; g < groups; ++g) {
            size_t index = i*groups + g;
            double q = problem->source[index];
            if (!isfinite(q) || q < 0) return ALEA_ERR_INVALID_ARG;
            /* The immutable coupled model already passed separate production
             * budgets. Rechecking their rounded sum can reject valid rows. */
            if (materials_validated) continue;
            double total = material->total ? material->total[g] : 0;
            if (!isfinite(total) || total < 0) return ALEA_ERR_INVALID_ARG;
            double extra = excess ? excess[index] : 0;
            if (!isfinite(extra) || extra < 0 || (total == 0 && extra != 0))
                return ALEA_ERR_INVALID_ARG;
            if (!material->transfer) continue;
            double scattering = 0;
            for (size_t h = 0; h < groups; ++h) {
                size_t entry = g*groups + h;
                double zeroth = material->transfer[entry];
                if (!isfinite(zeroth) || zeroth < 0) return ALEA_ERR_INVALID_ARG;
                scattering += zeroth;
                for (size_t l = 1; l <= problem->order; ++l) {
                    double moment = material->transfer[l*groups*groups + entry];
                    if (!isfinite(moment) || fabs(moment) > zeroth)
                        return ALEA_ERR_INVALID_ARG;
                }
            }
            if (!isfinite(scattering) || scattering > (total + extra) * (1 + 1e-13))
                return ALEA_ERR_INVALID_ARG;
        }
    }
    return alea_characteristic_validate_geometry(sys);
}

typedef struct {
    size_t uniform_count;
    double center[3], radius; /* relative to the outer center, in outer radii */
    double hit_multiplier, miss_multiplier;
} chord_focus_t;

typedef struct {
    const alea_random_ray_options_t* options;
    double *origins, *directions, *lengths;
    const chord_focus_t* focus;
    double* multipliers;
} chord_samples_t;

static alea_error_t prepare_chord_focus(const alea_mg_ray_focus_t* model_focus,
    const alea_random_ray_options_t* options, chord_focus_t* focus) {
    const size_t count = options->ray_count;
    const double radius = options->radius;
    long double center[3];
    for (size_t axis = 0; axis < 3; ++axis)
        center[axis] = (long double)model_focus->center[axis] - options->center[axis];
    const long double distance = hypotl(hypotl(center[0], center[1]), center[2]);
    if (count < 2 || !(distance <= (long double)radius - model_focus->radius))
        return ALEA_ERR_INVALID_ARG;

    const double relative_radius = model_focus->radius / radius;
    const double area_ratio = relative_radius * relative_radius;
    if (!(area_ratio > 0)) return ALEA_ERR_INVALID_ARG;
    if (!(pi * radius * radius / count > 0)) return ALEA_ERR_OVERFLOW;

    size_t targeted = (size_t)(count * model_focus->fraction);
    if (targeted == 0) targeted = 1;
    if (targeted >= count) targeted = count - 1;
    const size_t uniform = count - targeted;
    const double uniform_share = (double)uniform / count, target_share = (double)targeted / count;
    *focus = (chord_focus_t){
        .uniform_count = uniform,
        .center = {center[0]/radius, center[1]/radius, center[2]/radius},
        .radius = relative_radius,
        /* Algebraically 1 / (uniform_share + target_share / area_ratio)
         * without forming the potentially unrepresentable reciprocal. */
        .hit_multiplier = area_ratio / (uniform_share * area_ratio + target_share),
        .miss_multiplier = 1 / uniform_share
    };
    if (!(focus->hit_multiplier > 0) || !isfinite(focus->hit_multiplier) ||
        !isfinite(focus->miss_multiplier))
        return ALEA_ERR_OVERFLOW;
    return ALEA_OK;
}

/* Find the perpendicular displacement from the origin to an oriented line.
 * The division accounts for rounding in the normalized direction. */
static double chord_impact(const double point[3], const double direction[3], double offset[3]) {
    const double squared_norm = direction[0]*direction[0] +
                                direction[1]*direction[1] + direction[2]*direction[2];
    const double along = (point[0]*direction[0] + point[1]*direction[1] +
                          point[2]*direction[2]) / squared_norm;
    for (size_t axis = 0; axis < 3; ++axis)
        offset[axis] = fma(-along, direction[axis], point[axis]);
    return hypot(hypot(offset[0], offset[1]), offset[2]);
}

static int focus_chord(const chord_samples_t* samples, size_t ray, double points[2][3]) {
    const chord_focus_t* focus = samples->focus;
    const double* direction = samples->directions + 3*ray;
    double point[3], offset[3];
    if (ray < focus->uniform_count) {
        for (size_t axis = 0; axis < 3; ++axis) point[axis] = points[0][axis] - focus->center[axis];
        const double impact = chord_impact(point, direction, offset);
        samples->multipliers[ray] = impact <= focus->radius
            ? focus->hit_multiplier : focus->miss_multiplier;
        return 0;
    }

    /* Work in outer radii around the outer center. The sampled midpoint is
     * on the focus chord, and the intersections are symmetric about the
     * point of closest approach to the outer center. */
    for (size_t axis = 0; axis < 3; ++axis) {
        const double midpoint = (points[0][axis] + points[1][axis]) * 0.5;
        point[axis] = fma(focus->radius, midpoint, focus->center[axis]);
    }
    const double impact = chord_impact(point, direction, offset);
    if (!(impact < 1)) return -1;
    const double half = sqrt((1 - impact) * (1 + impact));
    const alea_random_ray_options_t* options = samples->options;
    double* origin = samples->origins + 3*ray;
    for (size_t axis = 0; axis < 3; ++axis) {
        const double entry = fma(-half, direction[axis], offset[axis]);
        origin[axis] = fma(options->radius, entry, options->center[axis]);
        if (!isfinite(origin[axis])) return -1;
    }
    samples->lengths[ray] = 2 * options->radius * half;
    samples->multipliers[ray] = focus->hit_multiplier;
    return 0;
}

/* Two independent uniform points on a sphere generate the cosine incidence
 * law: mu^2 = (1 - dot(n_start, n_end))/2 is uniform. */
static int sample_chords(void* opaque, size_t worker, size_t begin, size_t end) {
    (void)worker;
    const chord_samples_t* samples = opaque;
    const alea_random_ray_options_t* options = samples->options;
    for (size_t i = begin; i < end; ++i) {
        double points[2][3];
        for (size_t endpoint = 0; endpoint < 2; ++endpoint) {
            double u, v;
            if (alea_rng_uniform53_at(ALEA_RNG_PHILOX4X32_10, options->seed,
                    ALEA_RNG_DOMAIN_TRANSPORT_SOURCE_POSITION, i, 2*endpoint, &u) ||
                alea_rng_uniform53_at(ALEA_RNG_PHILOX4X32_10, options->seed,
                    ALEA_RNG_DOMAIN_TRANSPORT_SOURCE_POSITION, i, 2*endpoint+1, &v))
                return -1;
            double z = 2*u - 1;
            double radial = sqrt(1 - z*z);
            points[endpoint][0] = radial * cos(2*pi*v);
            points[endpoint][1] = radial * sin(2*pi*v);
            points[endpoint][2] = z;
        }
        double* direction = samples->directions + 3*i;
        for (int k = 0; k < 3; ++k) {
            samples->origins[3*i+k] = options->center[k] + options->radius * points[0][k];
            direction[k] = points[1][k] - points[0][k];
        }
        double norm = hypot(hypot(direction[0], direction[1]), direction[2]);
        if (!(norm > 0)) return -1;
        samples->lengths[i] = options->radius * norm;
        for (int k = 0; k < 3; ++k) direction[k] /= norm;
        if (samples->focus && focus_chord(samples, i, points) != 0) return -1;
    }
    return 0;
}

static alea_error_t chord_parallel_error(alea_parallel_status_t status) {
    if (status == ALEA_PARALLEL_OK) return ALEA_OK;
    if (status == ALEA_PARALLEL_ALLOCATION_FAILED) return ALEA_ERR_OUT_OF_MEMORY;
    return ALEA_ERR_INVALID_STATE;
}

/* Both sampled chords and aperture rays use the same cell-to-region map.
 * Split only the portion inside the requested flight distance. */
alea_error_t alea_rr_trace_row(alea_system_t* sys, const alea_mg_coupled_t* model,
    const alea_raycast_batch_result_t* batch, size_t ray, const double* origin,
    const double* direction, double limit, double epsilon, alea_mg_emit_fn emit, void* context) {
    const uint64_t* rows = alea_raycast_batch_ray_offsets(batch);
    const double* enter = alea_raycast_batch_t_enter(batch);
    const double* exit_t = alea_raycast_batch_t_exit(batch);
    const int32_t* ids = alea_raycast_batch_cell_ids(batch);
    double position = 0;
    for (size_t j = rows[ray]; j < rows[ray+1] && position < limit; ++j) {
        if (fabs(enter[j] - position) > epsilon) return ALEA_ERR_INVALID_STATE;
        /* A rounded launch point can lie just outside a coincident surface. */
        if (position == 0 && ids[j] < 0 && exit_t[j] <= epsilon) continue;
        int cell = alea_cell_find(sys, ids[j]);
        if (cell < 0 || (size_t)cell >= alea_cell_count(sys)) return ALEA_ERR_INVALID_STATE;
        double end = fmin(exit_t[j], limit);
        if (!(end > position)) return ALEA_ERR_INVALID_STATE;
        alea_error_t error;
        const alea_mg_refinement_box_t* box = model && model->boxes ? &model->boxes[cell] : NULL;
        if (box && box->lo[0] < box->hi[0])
            error = alea_mg_split_box(box, model->first_region[cell],
                                      origin, direction, position, end, emit, context);
        else if (model && model->meshes)
            error = alea_mg_split(&model->meshes[cell], model->first_region[cell],
                                  origin, direction, position, end, emit, context);
        else
            error = emit(context, (size_t)cell, end - position);
        if (error != ALEA_OK) return error;
        position = end;
        if (limit - position <= epsilon) break;
    }
    return position > 0 && limit - position <= epsilon ? ALEA_OK : ALEA_ERR_INVALID_STATE;
}

typedef struct {
    size_t* indices;
    double* lengths;
    size_t count, capacity;
} chord_segments_t;

static int chord_capacity_valid(size_t capacity) {
    return capacity <= SIZE_MAX / sizeof(double) && capacity <= SIZE_MAX / sizeof(size_t);
}

static alea_error_t reserve_chord_segments(chord_segments_t* segments, size_t capacity) {
    if (!chord_capacity_valid(capacity)) return ALEA_ERR_OVERFLOW;
    if (!capacity) return ALEA_OK;
    size_t* indices = realloc(segments->indices, capacity*sizeof(*indices));
    if (!indices) return ALEA_ERR_OUT_OF_MEMORY;
    segments->indices = indices;
    double* lengths = realloc(segments->lengths, capacity*sizeof(*lengths));
    if (!lengths) return ALEA_ERR_OUT_OF_MEMORY;
    segments->lengths = lengths;
    segments->capacity = capacity;
    return ALEA_OK;
}

static void free_chord_segments(chord_segments_t* segments) {
    free(segments->lengths);
    free(segments->indices);
    *segments = (chord_segments_t){0};
}

static alea_error_t append_chord(void* context, size_t region, double length) {
    chord_segments_t* segments = context;
    if (segments->count == segments->capacity) {
        if (segments->capacity > SIZE_MAX / 2) return ALEA_ERR_OVERFLOW;
        const size_t capacity = segments->capacity ? 2*segments->capacity : 1;
        const alea_error_t error = reserve_chord_segments(segments, capacity);
        if (error != ALEA_OK) return error;
    }
    segments->indices[segments->count] = region;
    segments->lengths[segments->count++] = length;
    return ALEA_OK;
}

typedef struct {
    chord_segments_t segments;
    size_t begin, end;
    alea_error_t error;
} chord_chunk_t;

typedef struct {
    alea_system_t* sys;
    const alea_mg_coupled_t* model;
    const alea_raycast_batch_result_t* batch;
    const chord_samples_t* samples;
    uint64_t* offsets;
    chord_chunk_t* chunks;
    double epsilon;
} chord_mapping_t;

static int map_chords(void* opaque, size_t worker, size_t begin, size_t end) {
    const chord_mapping_t* mapping = opaque;
    const chord_samples_t* samples = mapping->samples;
    const uint64_t* rows = alea_raycast_batch_ray_offsets(mapping->batch);
    chord_chunk_t chunk = {.begin = begin, .end = end};
    chunk.error = reserve_chord_segments(&chunk.segments, (size_t)(rows[end] - rows[begin]));
    for (size_t i = begin; i < end && chunk.error == ALEA_OK; ++i) {
        chunk.error = alea_rr_trace_row(mapping->sys, mapping->model, mapping->batch, i,
            samples->origins+3*i, samples->directions+3*i, samples->lengths[i],
            mapping->epsilon, append_chord, &chunk.segments);
        mapping->offsets[i+1] = chunk.segments.count;
    }
    mapping->chunks[worker] = chunk;
    /* A failed range stops locally so the caller can report the first
     * failing range in ray order regardless of worker scheduling. */
    return 0;
}

static alea_error_t merge_chords(chord_chunk_t* chunks, size_t count,
    uint64_t* offsets, chord_segments_t* segments) {
    size_t total = 0;
    for (size_t i = 0; i < count; ++i) {
        if (chunks[i].error != ALEA_OK) return chunks[i].error;
        if (chunks[i].segments.count > SIZE_MAX - total) return ALEA_ERR_OVERFLOW;
        total += chunks[i].segments.count;
    }
    if (count == 1) {
        *segments = chunks[0].segments;
        chunks[0].segments = (chord_segments_t){0};
        return ALEA_OK;
    }
    alea_error_t error = reserve_chord_segments(segments, total);
    if (error != ALEA_OK) return error;
    for (size_t i = 0; i < count; ++i) {
        chord_chunk_t* chunk = &chunks[i];
        const size_t dst = segments->count, length = chunk->segments.count;
        if (!length) continue;
        memcpy(segments->indices + dst, chunk->segments.indices, length*sizeof(*segments->indices));
        memcpy(segments->lengths + dst, chunk->segments.lengths, length*sizeof(*segments->lengths));
        for (size_t ray = chunk->begin; ray < chunk->end; ++ray) offsets[ray+1] += dst;
        segments->count += length;
        free_chord_segments(&chunk->segments);
    }
    return ALEA_OK;
}

/* Own the raycast batch and release it before allocating the compact tracks. */
static alea_error_t solve_tracks(alea_system_t* sys, alea_raycast_batch_result_t* batch,
    const chord_samples_t* samples, size_t workers, const alea_random_ray_problem_t* problem,
    const alea_mg_coupled_t* model, alea_rr_solve_fn solve, void* context) {
    const alea_random_ray_options_t* options = samples->options;
    const size_t n = alea_raycast_batch_segment_count(batch);
    alea_error_t error = !n ? ALEA_ERR_INVALID_STATE : ALEA_OK;
    if (!chord_capacity_valid(n) || workers > SIZE_MAX / sizeof(chord_chunk_t))
        error = ALEA_ERR_OVERFLOW;

    uint64_t* offsets = NULL;
    chord_chunk_t serial = {0}, *chunks = &serial;
    if (error == ALEA_OK) {
        offsets = malloc((options->ray_count + 1) * sizeof(*offsets));
        if (workers > 1) chunks = calloc(workers, sizeof(*chunks));
        if (!offsets || !chunks) error = ALEA_ERR_OUT_OF_MEMORY;
    }
    if (error == ALEA_OK) {
        offsets[0] = 0;
        chord_mapping_t mapping = {sys, model, batch, samples, offsets, chunks, 1e-10 * options->radius};
        if (workers == 1) map_chords(&mapping, 0, 0, options->ray_count);
        else error = chord_parallel_error(alea_parallel_for(options->ray_count, chord_grain,
            workers, ALEA_PARALLEL_STATIC_BLOCK, map_chords, &mapping, NULL));
    }
    alea_raycast_batch_result_destroy(batch);

    chord_segments_t segments = {0};
    if (error == ALEA_OK) error = merge_chords(chunks, workers, offsets, &segments);
    if (chunks && chunks != &serial) {
        for (size_t i = 0; i < workers; ++i) free_chord_segments(&chunks[i].segments);
        free(chunks);
    } else {
        free_chord_segments(&serial.segments);
    }
    /* With 4pi-scaled angular flux, the boundary measure per ray is
     * surface area times pi / (4pi N), i.e. projected area / N. */
    const alea_rr_tracks_t tracks = {
        .ray_count = options->ray_count, .offsets = offsets, .directions = samples->directions,
        .region_indices = segments.indices, .lengths = segments.lengths,
        .weight = pi * options->radius * options->radius / options->ray_count,
        .multipliers = samples->multipliers, .origins = samples->origins
    };
    if (error == ALEA_OK) error = solve(&tracks, problem, options, context);
    free_chord_segments(&segments);
    free(offsets);
    return error;
}

alea_error_t alea_rr_with_tracks(alea_system_t* sys,
    const alea_random_ray_problem_t* problem, const alea_random_ray_options_t* options,
    const double* excess, const alea_mg_coupled_t* model, alea_rr_solve_fn solve, void* context) {
    size_t groups = problem->n_groups;
    if (!problem->materials || !problem->source) return ALEA_ERR_NULL_ARG;
    if (problem->order > ALEA_RANDOM_RAY_MAX_ORDER ||
        (problem->adjoint != 0 && problem->adjoint != 1)) return ALEA_ERR_INVALID_ARG;
    if (groups > SIZE_MAX / sizeof(double) / groups / (problem->order + 1))
        return ALEA_ERR_OVERFLOW;
    size_t rays = options->ray_count;
    if (!rays || !options->max_iterations ||
        !isfinite(options->tolerance) || options->tolerance <= 0 ||
        options->tolerance >= 1 || !(options->radius > 0) ||
        !isfinite(pi * options->radius * options->radius))
        return ALEA_ERR_INVALID_ARG;
    for (int k = 0; k < 3; ++k)
        if (!isfinite(options->center[k])) return ALEA_ERR_INVALID_ARG;
    const bool focused = model && model->ray_focus.radius > 0;
    const size_t values_per_ray = focused ? 8 : 7;
    if (rays > SIZE_MAX / (values_per_ray * sizeof(double)) || rays >= SIZE_MAX / sizeof(uint64_t))
        return ALEA_ERR_OVERFLOW;
    chord_focus_t focus;
    if (focused) {
        alea_error_t error = prepare_chord_focus(&model->ray_focus, options, &focus);
        if (error != ALEA_OK) return error;
    }
    alea_error_t error = validate_model(sys, problem, excess, model != NULL);
    if (error != ALEA_OK) return error;

    double* origins = malloc(values_per_ray * rays * sizeof(double));
    if (!origins) return ALEA_ERR_OUT_OF_MEMORY;
    chord_samples_t samples = {
        .options = options, .origins = origins, .directions = origins + 3*rays, .lengths = origins + 6*rays,
        .focus = focused ? &focus : NULL, .multipliers = focused ? origins + 7*rays : NULL
    };
    alea_raycast_batch_result_t* batch = alea_raycast_batch_result_create();
    const size_t workers = alea_parallel_effective_workers(rays, chord_grain, 0);
    if (!batch) error = ALEA_ERR_OUT_OF_MEMORY;
    else if (workers == 1) {
        if (sample_chords(&samples, 0, 0, rays) != 0) error = ALEA_ERR_INVALID_STATE;
    } else {
        error = chord_parallel_error(alea_parallel_for(rays, chord_grain, workers,
            ALEA_PARALLEL_STATIC_BLOCK, sample_chords, &samples, NULL));
    }
    const alea_raycast_batch_options_t request = {
        .struct_size = sizeof(request), .projected_depth = -1
    };
    const alea_ray_batch_query_t query = {.kind = ALEA_RAY_QUERY_SEGMENTS, .t_maxs = samples.lengths};
    if (error == ALEA_OK && alea_raycast_hier_batch_query_nocache(sys, origins, samples.directions,
            rays, &query, &request, batch) != 0)
        error = ALEA_ERR_INVALID_STATE;
    if (error == ALEA_OK)
        error = solve_tracks(sys, batch, &samples, workers, problem, model, solve, context);
    else
        alea_raycast_batch_result_destroy(batch);
    free(origins);
    return error;
}

typedef struct {
    double* flux;
    double* volumes;
    alea_random_ray_result_t* result;
    const double* excess;
    double* multiplication;
    size_t neutron_groups;
} rr_outputs_t;

static alea_error_t solve_flux(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, const alea_random_ray_options_t* options,
    void* context) {
    rr_outputs_t* out = context;
    return alea_rr_iterate_coupled(tracks, problem, options->max_iterations,
        options->tolerance, out->flux, out->volumes, out->result, NULL, NULL,
        out->excess, out->multiplication, out->neutron_groups);
}

static alea_error_t solve_multigroup(alea_system_t* sys,
    const alea_random_ray_problem_t* problem, const alea_random_ray_options_t* options,
    double* flux, double* volumes, alea_random_ray_result_t* result,
    const double* excess, double* multiplication, const alea_mg_coupled_t* model) {
    if (result) *result = (alea_random_ray_result_t){0};
    if (!sys || !problem || !options || !flux || !volumes || !result)
        return ALEA_ERR_NULL_ARG;
    size_t count = problem->region_count;
    size_t groups = problem->n_groups;
    if (!groups || !count || (model ? model->cell_count : count) != alea_cell_count(sys)) return ALEA_ERR_INVALID_ARG;
    if (count > SIZE_MAX / sizeof(double) / groups ||
        groups > SIZE_MAX / sizeof(double) / groups) return ALEA_ERR_OVERFLOW;
    memset(flux, 0, count * groups * sizeof(*flux));
    memset(volumes, 0, count * sizeof(*volumes));
    rr_outputs_t outputs = {flux, volumes, result, excess, multiplication,
                            model ? model->neutron_groups : 0};
    alea_error_t error = alea_rr_with_tracks(sys, problem, options, excess,
        model, solve_flux, &outputs);
    if (error != ALEA_OK) {
        memset(flux, 0, count * groups * sizeof(*flux));
        memset(volumes, 0, count * sizeof(*volumes));
        *result = (alea_random_ray_result_t){0};
    }
    return error;
}

alea_error_t alea_random_ray_multigroup(alea_system_t* sys,
    const alea_random_ray_problem_t* problem, const alea_random_ray_options_t* options,
    double* flux, double* volumes, alea_random_ray_result_t* result) {
    return solve_multigroup(sys, problem, options, flux, volumes, result, NULL, NULL, NULL);
}

alea_error_t alea_random_ray_multigroup_production(alea_system_t* sys,
    const alea_random_ray_problem_t* problem, const alea_random_ray_options_t* options,
    double* flux, double* volumes, alea_random_ray_result_t* result,
    const double* excess, double* multiplication) {
    if (multiplication) *multiplication = 0;
    if (!excess || !multiplication) {
        if (result) *result = (alea_random_ray_result_t){0};
        return ALEA_ERR_NULL_ARG;
    }
    return solve_multigroup(sys, problem, options, flux, volumes, result, excess, multiplication, NULL);
}

alea_error_t alea_random_ray_coupled(alea_system_t* sys, const alea_mg_coupled_t* model,
    const double* source, int adjoint, const alea_random_ray_options_t* options,
    double* flux, double* volumes, alea_random_ray_result_t* result,
    double* multiplication) {
    if (result) *result = (alea_random_ray_result_t){0};
    if (multiplication) *multiplication = 0;
    if (!model || !multiplication) return ALEA_ERR_NULL_ARG;
    const alea_random_ray_problem_t problem = {
        .region_count = model->region_count, .materials = model->regions,
        .n_groups = model->neutron_groups + model->photon_groups,
        .order = model->order, .source = source, .adjoint = adjoint
    };
    return solve_multigroup(sys, &problem, options, flux, volumes, result,
        model->excess, multiplication, model);
}

alea_error_t alea_random_ray_forward(alea_system_t* sys,
    const alea_random_ray_region_t* regions, size_t count,
    const alea_random_ray_options_t* options, double* flux,
    alea_random_ray_result_t* result) {
    if (result) *result = (alea_random_ray_result_t){0};
    if (count > SIZE_MAX / sizeof(*flux)) return ALEA_ERR_OVERFLOW;
    if (flux) memset(flux, 0, count * sizeof(*flux));
    if (!sys || !regions || !options || !flux || !result) return ALEA_ERR_NULL_ARG;
    if (!count || count != alea_cell_count(sys)) return ALEA_ERR_INVALID_ARG;
    if (count > SIZE_MAX / sizeof(alea_mg_material_t)) return ALEA_ERR_OVERFLOW;
    for (size_t i = 0; i < count; ++i)
        if (regions[i].scatter > regions[i].total) return ALEA_ERR_INVALID_ARG;
    alea_mg_material_t* materials = malloc(count * sizeof(*materials));
    double* source = malloc(count * sizeof(*source));
    double* volumes = malloc(count * sizeof(*volumes));
    alea_error_t error = ALEA_ERR_OUT_OF_MEMORY;
    if (materials && source && volumes) {
        for (size_t i = 0; i < count; ++i) {
            materials[i].total = &regions[i].total;
            materials[i].transfer = &regions[i].scatter;
            source[i] = regions[i].source;
        }
        const alea_random_ray_problem_t problem = {
            .region_count = count, .n_groups = 1, .materials = materials, .source = source
        };
        error = alea_random_ray_multigroup(sys, &problem, options, flux, volumes, result);
    }
    free(volumes);
    free(source);
    free(materials);
    return error;
}
