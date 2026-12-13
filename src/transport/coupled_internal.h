// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0
#ifndef ALEA_COUPLED_INTERNAL_H
#define ALEA_COUPLED_INTERNAL_H

#include "alea_multigroup.h"

struct alea_mg_coupled {
    size_t neutron_groups, photon_groups, order, region_count;
    alea_mg_material_t* regions;
    double* excess;
    double* storage;
    size_t cell_count;
    alea_mg_source_mesh_t* meshes;
    size_t* first_region;
    double* cuts;
};

typedef alea_error_t (*alea_mg_emit_fn)(void* context, size_t region, double length);
alea_error_t alea_mg_split(const alea_mg_source_mesh_t* mesh, size_t first,
    const double origin[3], const double direction[3], double start, double end,
    alea_mg_emit_fn emit, void* context);

#endif
