// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0
#ifndef ALEA_CHARACTERISTIC_GEOMETRY_H
#define ALEA_CHARACTERISTIC_GEOMETRY_H

#include "alea.h"

/* Straight characteristics assume that a cell ID resolves to a single
 * source region and no crossing changes direction or kills the track. */
static inline alea_error_t alea_characteristic_validate_geometry(alea_system_t* sys) {
    for (size_t i = 0; i < alea_cell_count(sys); ++i) {
        alea_cell_info_t cell;
        if (alea_cell_get_info(sys, i, &cell) != 0) return ALEA_ERR_INVALID_STATE;
        if (cell.universe_id != 0 || cell.fill_universe > 0 || cell.lat_type)
            return ALEA_ERR_UNSUPPORTED;
    }
    for (size_t i = 0; i < alea_surface_count(sys); ++i) {
        alea_boundary_type_t boundary;
        if (alea_surface_get(sys, i, NULL, NULL, NULL, NULL, &boundary) != 0)
            return ALEA_ERR_INVALID_STATE;
        if (boundary != ALEA_BOUNDARY_TRANSMISSIVE) return ALEA_ERR_UNSUPPORTED;
    }
    return ALEA_OK;
}

#endif
