// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0
#ifndef TEST_MG_SPHERE_H
#define TEST_MG_SPHERE_H

#include "alea_diagnostics.h"

typedef struct {
    size_t shells, groups, order;
    const double* radii; /* outer radii in cm, increasing from the innermost shell */
    const alea_mg_material_t* materials; /* per shell, packed P0 or P0 and P1 */
    const double* source; /* [shell][group], particles/cm^3/s */
    alea_aperture_t aperture; /* bin counts ignored */
    double max_distance; /* last flight limit in cm */
    const double* response; /* counts per particle by group */
    uint64_t seed;
    size_t histories, max_collisions;
} mg_sphere_problem_t;

typedef struct { double mean, stderr_mean; } mg_estimate_t;
typedef struct { mg_estimate_t direct, collided, total; } mg_rates_t;

/* Supply flux[shells*groups] in particles/cm^2/s and rates in counts/s.
 * Discard both on error. Each history includes all weighted descendants. */
alea_error_t mg_sphere_run(const mg_sphere_problem_t* problem,
                           mg_estimate_t* flux, mg_rates_t* rates);
#endif
