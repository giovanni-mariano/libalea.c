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
};

#endif
