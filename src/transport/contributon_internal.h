// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#ifndef ALEA_CONTRIBUTON_INTERNAL_H
#define ALEA_CONTRIBUTON_INTERNAL_H

#include "alea_diagnostics.h"
#include "contributon_planes.h"
#include <float.h>
#include <math.h>

/* Buffer slices for one detector. The side labels are shared by all detectors. */
typedef struct {
    double* scalar;
    alea_contributon_tallies_t tallies;
    size_t regions, groups;
    const alea_prepared_plane_t* planes;
    size_t plane_count;
    alea_contributon_crossing_t* plane_crossings;
} alea_contributon_scores_t;

static inline alea_error_t alea_score_contributon_segment(const alea_contributon_scores_t* scores,
    size_t index, const double direction[3], double product) {
    if (scores->scalar) {
        const double updated = scores->scalar[index] + product;
        if (!isfinite(updated)) return ALEA_ERR_OVERFLOW;
        scores->scalar[index] = updated;
    }
    if (scores->tallies.current) {
        double* current = scores->tallies.current + 3*index;
        for (size_t axis = 0; axis < 3; ++axis) {
            const double updated = current[axis] + direction[axis] * product;
            if (!isfinite(updated)) return ALEA_ERR_OVERFLOW;
            current[axis] = updated;
        }
    }
    return ALEA_OK;
}

static inline long double alea_contributon_interface_product(double forward, double adjoint,
    double weight, double multiplier) {
#if LDBL_MAX_EXP > 4 * DBL_MAX_EXP && LDBL_MIN_EXP < 4 * (DBL_MIN_EXP - DBL_MANT_DIG)
    return (long double)forward * adjoint * multiplier * weight;
#else
    /* A narrow long double can overflow the unweighted product even when
     * a small projected area or focus multiplier brings it into range. */
    int ef, ea, ew, em;
    const double f = frexp(forward, &ef), a = frexp(adjoint, &ea);
    const double w = frexp(weight, &ew), m = frexp(multiplier, &em);
    return scalbnl((long double)f * a * m * w, ef + ea + em + ew);
#endif
}

static inline alea_error_t alea_score_contributon_bin(alea_contributon_crossing_t* crossing,
    bool positive, double forward, double adjoint, double weight, double multiplier) {
    if (!isfinite(forward) || !isfinite(adjoint) || !isfinite(weight) || !isfinite(multiplier))
        return ALEA_ERR_OVERFLOW;
    double* bin = positive ? &crossing->positive : &crossing->negative;
    const long double updated = *bin + alea_contributon_interface_product(forward, adjoint, weight, multiplier);
    if (!isfinite(updated) || fabsl(updated) > DBL_MAX) return ALEA_ERR_OVERFLOW;
    *bin = (double)updated;
    return ALEA_OK;
}

static inline alea_error_t alea_score_contributon_crossing(const alea_contributon_scores_t* scores,
    size_t group, size_t from, size_t to, double forward, double adjoint, double weight, double multiplier) {
    if (from == to) return ALEA_OK;
    for (size_t surface = 0; surface < scores->tallies.surface_count; ++surface) {
        const signed char* sides = scores->tallies.sides + surface*scores->regions;
        const int before = sides[from], after = sides[to];
        if (before == 0 || before != -after) continue;
        alea_contributon_crossing_t* crossing = scores->tallies.crossings + surface*scores->groups + group;
        const alea_error_t error = alea_score_contributon_bin(crossing, after > 0,
            forward, adjoint, weight, multiplier);
        if (error != ALEA_OK) return error;
    }
    return ALEA_OK;
}

#endif
