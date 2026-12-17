// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0
#ifndef ALEA_PAIRED_SWEEP_H
#define ALEA_PAIRED_SWEEP_H

#include "random_ray_internal.h"

/* Both sources use the same per-region angular layout. */
alea_error_t alea_rr_pair_scores_layout(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, const alea_rr_layout_t* layout,
    const double* forward_source, const double* adjoint_source,
    const alea_contributon_scores_t* scores);

#endif
