// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0
#ifndef ALEA_COUPLED_INTERNAL_H
#define ALEA_COUPLED_INTERNAL_H

#include "alea_multigroup.h"

#include <stdbool.h>
#include <stdint.h>

typedef struct {
    double center[3], radius, fraction;
} alea_mg_ray_focus_t;

struct alea_mg_coupled {
    size_t neutron_groups, photon_groups, order, region_count;
    alea_mg_material_t* regions;
    double* excess;
    double* storage;
    size_t cell_count;
    alea_mg_source_mesh_t* meshes;
    size_t* first_region;
    double* cuts;
    alea_mg_refinement_box_t* boxes;
    alea_mg_ray_focus_t ray_focus;
    alea_mg_solver_t solver;
    /* Stored harmonic coefficients per group of each species. */
    size_t neutron_moments, photon_moments;
};

/* Both the model layout and the splitter use x/y/z row-major indexing. */
static inline bool alea_mg_box_region_count(const alea_mg_refinement_box_t* box,
                                            size_t* count) {
    size_t bins = 1;
    for (size_t axis = 0; axis < 3; ++axis) {
        if (box->cut_count[axis] >= SIZE_MAX / bins) return false;
        bins *= box->cut_count[axis] + 1;
    }
    const size_t remainder = box->remainder == 1;
    if (bins > SIZE_MAX - remainder) return false;
    *count = bins + remainder;
    return true;
}

typedef alea_error_t (*alea_mg_emit_fn)(void* context, size_t region, double length);
alea_error_t alea_mg_split(const alea_mg_source_mesh_t* mesh, size_t first,
    const double origin[3], const double direction[3], double start, double end,
    alea_mg_emit_fn emit, void* context);
alea_error_t alea_mg_split_box(const alea_mg_refinement_box_t* box, size_t first,
    const double origin[3], const double direction[3], double start, double end,
    alea_mg_emit_fn emit, void* context);

#endif
