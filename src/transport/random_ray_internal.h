// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0
#ifndef ALEA_RANDOM_RAY_INTERNAL_H
#define ALEA_RANDOM_RAY_INTERNAL_H

#include "alea_random_ray.h"
#include "alea_raycast.h"
#include "coupled_internal.h"
#include "contributon_internal.h"

alea_error_t alea_rr_trace_row(alea_system_t* sys, const alea_mg_coupled_t* model,
    const alea_raycast_batch_result_t* batch, size_t ray, const double* origin,
    const double* direction, double limit, double epsilon, alea_mg_emit_fn emit, void* context);

typedef struct {
    size_t ray_count;
    const uint64_t* offsets;
    const size_t* region_indices;
    const double* lengths;
    double weight; /* projected area per ray, cm^2 */
    const double* directions; /* physical forward directions, packed XYZ */
    const double* multipliers; /* optional dimensionless importance factor per ray */
    const double* origins; /* launch points in cm, packed XYZ */
} alea_rr_tracks_t;

static inline double alea_rr_ray_multiplier(const alea_rr_tracks_t* tracks, size_t ray) {
    return tracks->multipliers ? tracks->multipliers[ray] : 1.0;
}

typedef struct {
    size_t stride;
    size_t neutron_groups, neutron_moments, photon_moments, photon_offset;
} alea_rr_layout_t;

/* A zero stride indicates invalid or overflowing dimensions. Before allocating,
 * callers also check the region count and the number and size of their fields. */
static inline alea_rr_layout_t alea_rr_layout(const alea_random_ray_problem_t* problem,
    const alea_mg_coupled_t* model) {
    const alea_rr_layout_t invalid = {0};
    if (!problem->n_groups || problem->order > ALEA_RANDOM_RAY_MAX_ORDER) return invalid;
    const size_t moments = (problem->order + 1)*(problem->order + 1);
    if (model && model->solver == ALEA_MG_SOLVER_COMPACT) {
        const size_t n = model->neutron_groups, p = model->photon_groups;
        const size_t nm = model->neutron_moments, pm = model->photon_moments;
        if (!n || n >= problem->n_groups || p != problem->n_groups - n ||
            !nm || nm > moments || !pm || pm > moments || n > SIZE_MAX/nm) return invalid;
        const size_t photon_offset = n*nm;
        if (p > (SIZE_MAX - photon_offset)/pm) return invalid;
        const alea_rr_layout_t layout = {photon_offset + p*pm, n, nm, pm, photon_offset};
        return layout;
    }
    if (problem->n_groups > SIZE_MAX/moments) return invalid;
    const alea_rr_layout_t layout = {problem->n_groups*moments, 0, moments, moments, 0};
    return layout;
}

static inline size_t alea_rr_moments(const alea_rr_layout_t* layout, size_t group) {
    return group < layout->neutron_groups ? layout->neutron_moments : layout->photon_moments;
}

/* group may equal n_groups to obtain the one-past-end offset. */
static inline size_t alea_rr_offset(const alea_rr_layout_t* layout, size_t group) {
    return group < layout->neutron_groups ? group*layout->neutron_moments :
        layout->photon_offset + (group - layout->neutron_groups)*layout->photon_moments;
}

typedef alea_error_t (*alea_rr_solve_fn)(const alea_rr_tracks_t*,
    const alea_random_ray_problem_t*, const alea_random_ray_options_t*, void*);

alea_error_t alea_rr_with_tracks(alea_system_t* sys,
    const alea_random_ray_problem_t* problem, const alea_random_ray_options_t* options,
    const double* excess, const alea_mg_coupled_t* model, alea_rr_solve_fn solve, void* context);

alea_error_t alea_rr_pair(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, const double* forward_source,
    const double* adjoint_source, double* contribution);

alea_error_t alea_rr_pair_scores(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, const double* forward_source,
    const double* adjoint_source, const alea_contributon_scores_t* scores);

/* With physical=false, omit the common projected area for moment projection. */
alea_error_t alea_rr_sampled_volumes(const alea_rr_tracks_t* tracks, size_t regions,
    bool physical, double* volumes);

/* Optional detector moments are uncollided importance per sampled volume.
 * Optional final_source receives all directional source coefficients. */
alea_error_t alea_rr_iterate(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, size_t max_iterations,
    double tolerance, double* flux, double* volumes, alea_random_ray_result_t* result,
    const double* detector, double* final_source);

/* Optional production balance terms. Excess is validated before tracing. */
alea_error_t alea_rr_iterate_production(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, size_t max_iterations,
    double tolerance, double* flux, double* volumes, alea_random_ray_result_t* result,
    const double* detector, double* final_source, const double* excess, double* multiplication);

/* Split zero retains the single-species solve. Otherwise use the first
 * neutron_groups entries for neutrons and all remaining entries for photons. */
alea_error_t alea_rr_iterate_coupled(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, size_t max_iterations,
    double tolerance, double* flux, double* volumes, alea_random_ray_result_t* result,
    const double* detector, double* final_source, const double* excess,
    double* multiplication, size_t neutron_groups);

/* NULL retains the single-species solve. Detector and final_source use
 * alea_rr_layout(problem, model) for their per-region angular coefficients. */
alea_error_t alea_rr_iterate_model(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, size_t max_iterations,
    double tolerance, double* flux, double* volumes, alea_random_ray_result_t* result,
    const double* detector, double* final_source, const double* excess,
    double* multiplication, const alea_mg_coupled_t* model);

#endif
