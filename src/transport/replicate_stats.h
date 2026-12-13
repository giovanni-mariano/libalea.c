// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0
#ifndef ALEA_REPLICATE_STATS_H
#define ALEA_REPLICATE_STATS_H

#include "alea_diagnostics.h"

/* n is the sample count including this observation. n=1 initializes
 * the accumulator, with an internal zero error until the second sample. */
alea_error_t alea_rr_update_estimate(alea_rr_estimate_t* estimate, size_t n, double sample);
alea_error_t alea_rr_fold_profile(size_t regions, size_t groups, const double* volumes,
    const double* density, const double* direct, const double* scattered, double* rate);

#endif
