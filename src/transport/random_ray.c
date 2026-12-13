// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "random_ray_internal.h"
#include "coupled_internal.h"
#include "characteristic_geometry.h"
#include "alea_raycast.h"
#include "rng/alea_rng.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static const double pi = 3.14159265358979323846;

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

/* Two independent uniform points on a sphere generate the cosine incidence
 * law: mu^2 = (1 - dot(n_start, n_end))/2 is uniform. */
static alea_error_t sample_chords(const alea_random_ray_options_t* options,
    double* origins, double* directions, double* lengths) {
    for (size_t i = 0; i < options->ray_count; ++i) {
        double points[2][3];
        for (size_t end = 0; end < 2; ++end) {
            double u, v;
            if (alea_rng_uniform53_at(ALEA_RNG_PHILOX4X32_10, options->seed,
                    ALEA_RNG_DOMAIN_TRANSPORT_SOURCE_POSITION, i, 2*end, &u) ||
                alea_rng_uniform53_at(ALEA_RNG_PHILOX4X32_10, options->seed,
                    ALEA_RNG_DOMAIN_TRANSPORT_SOURCE_POSITION, i, 2*end+1, &v))
                return ALEA_ERR_INVALID_STATE;
            double z = 2*u - 1;
            double radial = sqrt(1 - z*z);
            points[end][0] = radial * cos(2*pi*v);
            points[end][1] = radial * sin(2*pi*v);
            points[end][2] = z;
        }
        double* direction = directions + 3*i;
        for (int k = 0; k < 3; ++k) {
            origins[3*i+k] = options->center[k] + options->radius * points[0][k];
            direction[k] = points[1][k] - points[0][k];
        }
        double norm = hypot(hypot(direction[0], direction[1]), direction[2]);
        if (!(norm > 0)) return ALEA_ERR_INVALID_STATE;
        lengths[i] = options->radius * norm;
        for (int k = 0; k < 3; ++k) direction[k] /= norm;
    }
    return ALEA_OK;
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
        if (model && model->meshes)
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

static alea_error_t append_chord(void* context, size_t region, double length) {
    chord_segments_t* segments = context;
    if (segments->count == segments->capacity) {
        if (segments->capacity > SIZE_MAX / 2 / sizeof(double) ||
            segments->capacity > SIZE_MAX / 2 / sizeof(size_t)) return ALEA_ERR_OVERFLOW;
        size_t capacity = 2*segments->capacity;
        size_t* indices = realloc(segments->indices, capacity*sizeof(*indices));
        if (!indices) return ALEA_ERR_OUT_OF_MEMORY;
        segments->indices = indices;
        double* lengths = realloc(segments->lengths, capacity*sizeof(*lengths));
        if (!lengths) return ALEA_ERR_OUT_OF_MEMORY;
        segments->lengths = lengths;
        segments->capacity = capacity;
    }
    segments->indices[segments->count] = region;
    segments->lengths[segments->count++] = length;
    return ALEA_OK;
}

static alea_error_t solve_tracks(alea_system_t* sys, const alea_raycast_batch_result_t* batch,
    const double* origins, const double* chords, const double* directions,
    const alea_random_ray_options_t* options, const alea_random_ray_problem_t* problem,
    const alea_mg_coupled_t* model, alea_rr_solve_fn solve, void* context) {
    size_t n = alea_raycast_batch_segment_count(batch);
    if (!n) return ALEA_ERR_INVALID_STATE;
    if (n > SIZE_MAX / sizeof(double) || n > SIZE_MAX / sizeof(size_t))
        return ALEA_ERR_OVERFLOW;
    uint64_t* offsets = malloc((options->ray_count + 1) * sizeof(*offsets));
    chord_segments_t segments = {
        .indices = malloc(n * sizeof(size_t)), .lengths = malloc(n * sizeof(double)),
        .capacity = n
    };
    alea_error_t error = ALEA_ERR_OUT_OF_MEMORY;
    if (!offsets || !segments.indices || !segments.lengths) goto done;
    offsets[0] = 0;
    for (size_t i = 0; i < options->ray_count; ++i) {
        error = alea_rr_trace_row(sys, model, batch, i, origins+3*i, directions+3*i,
            chords[i], 1e-10 * options->radius, append_chord, &segments);
        if (error != ALEA_OK) goto done;
        offsets[i+1] = segments.count;
    }
    /* With 4pi-scaled angular flux, the boundary measure per ray is
     * surface area times pi / (4pi N), i.e. projected area / N. */
    const alea_rr_tracks_t tracks = {
        .ray_count = options->ray_count, .offsets = offsets, .directions = directions,
        .region_indices = segments.indices, .lengths = segments.lengths,
        .weight = pi * options->radius * options->radius / options->ray_count
    };
    error = solve(&tracks, problem, options, context);
done:
    free(segments.lengths);
    free(segments.indices);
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
    if (rays > SIZE_MAX / (7 * sizeof(double))) return ALEA_ERR_OVERFLOW;
    alea_error_t error = validate_model(sys, problem, excess, model != NULL);
    if (error != ALEA_OK) return error;

    double* origins = malloc(7 * rays * sizeof(double));
    if (!origins) return ALEA_ERR_OUT_OF_MEMORY;
    double* directions = origins + 3*rays;
    double* chords = directions + 3*rays;
    alea_raycast_batch_result_t* batch = alea_raycast_batch_result_create();
    error = batch ? sample_chords(options, origins, directions, chords) :
                    ALEA_ERR_OUT_OF_MEMORY;
    const alea_raycast_batch_options_t request = {
        .struct_size = sizeof(request), .projected_depth = -1
    };
    if (error == ALEA_OK && alea_raycast_hier_batch(sys, origins, directions,
            rays, 2*options->radius, &request, batch) != 0)
        error = ALEA_ERR_INVALID_STATE;
    if (error == ALEA_OK)
        error = solve_tracks(sys, batch, origins, chords, directions, options, problem, model,
                             solve, context);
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
