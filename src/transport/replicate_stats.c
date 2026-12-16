// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "replicate_stats.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>

alea_error_t alea_rr_update_estimate(alea_rr_estimate_t* estimate, size_t n, double sample) {
    if (!estimate) return ALEA_ERR_NULL_ARG;
    if (!n) return ALEA_ERR_INVALID_ARG;
    if (!isfinite(sample)) return ALEA_ERR_OVERFLOW;
    if (n == 1) {
        *estimate = (alea_rr_estimate_t){sample, 0.0};
        return ALEA_OK;
    }

    if (!isfinite(estimate->mean) || !isfinite(estimate->standard_error))
        return ALEA_ERR_OVERFLOW;
    if (estimate->standard_error < 0.0) return ALEA_ERR_INVALID_ARG;

    /* Scale the mean update independently so a large prior standard error
     * cannot cause the change in a subnormal mean to round prematurely. */
    const long double scale = fmax(fabs(estimate->mean), fabs(sample)) <= 1.0
        ? 0x1p128L : 1.0L;
    long double mean = estimate->mean * scale;
    const long double value = sample * scale;

    const long double count = n;
    long double change;
    if ((mean < 0.0L) != (value < 0.0L) &&
        fmaxl(fabsl(mean), fabsl(value)) > DBL_MAX / 2.0L) {
        /* Divide by two before differencing opposite-sign extremes. */
        change = (value * 0.5L - mean * 0.5L) / (count * 0.5L);
    } else {
        change = (value - mean) / count;
    }
    mean = (mean + change) / scale;

    /* Combine small terms before converting back to sample units. Normalize
     * the norm before squaring so both large and tiny errors stay in range. */
    const long double error_scale = estimate->standard_error <= 1.0 ? scale : 1.0L;
    const long double previous = sqrtl((long double)(n - 2) / count) *
        (estimate->standard_error * error_scale);
    const long double increment = fabsl(change) * (error_scale / scale);
    const long double larger = fmaxl(previous, increment);
    const long double ratio = larger > 0.0L ? fminl(previous, increment) / larger : 0.0L;
    const long double error = (larger * sqrtl(1.0L + ratio * ratio)) / error_scale;
    if (!isfinite(mean) || fabsl(mean) > DBL_MAX ||
        !isfinite(error) || error > DBL_MAX) return ALEA_ERR_OVERFLOW;

    *estimate = (alea_rr_estimate_t){(double)mean, (double)error};
    return ALEA_OK;
}

typedef struct {
    long double sum;
    long double correction;
} compensated_sum_t;

static void add_compensated(compensated_sum_t* accumulator, long double term) {
    const long double sum = accumulator->sum;
    const long double next = sum + term;
    if (fabsl(sum) >= fabsl(term))
        accumulator->correction += (sum - next) + term;
    else
        accumulator->correction += (term - next) + sum;
    accumulator->sum = next;
}

/* A product of three doubles can exceed the range of a narrow long double.
 * Keep nearby exponents in the same compensated sum, at that band's scale. */
enum {
    FOLD_MIN_EXPONENT = 3 * (DBL_MIN_EXP - DBL_MANT_DIG + 1),
    FOLD_BAND_WIDTH = 64,
    FOLD_BAND_COUNT = (3 * DBL_MAX_EXP - FOLD_MIN_EXPONENT) / FOLD_BAND_WIDTH + 1
};

static void add_fold_term(compensated_sum_t* bands, long double weight_fraction,
                          int weight_exponent, double row) {
    if (row == 0.0) return;
    int row_exponent;
    const double row_fraction = frexp(row, &row_exponent);
    const int offset = weight_exponent + row_exponent - FOLD_MIN_EXPONENT;
    const int band = offset / FOLD_BAND_WIDTH;
    const int shift = offset % FOLD_BAND_WIDTH;
    add_compensated(&bands[band], scalbnl(weight_fraction * row_fraction, shift));
}

static alea_error_t finish_fold(const compensated_sum_t* bands, double* rate) {
    compensated_sum_t total = {0};
    /* Once the carry exceeds this threshold, all lower bands combined are
     * below the precision of the running sum. Their bound uses at most two
     * terms per entry and at most SIZE_MAX entries. */
    const long double limit = scalbnl(1.0L, (int)(sizeof(size_t) * CHAR_BIT) + LDBL_MANT_DIG + 4);
    int band = FOLD_BAND_COUNT - 1;
    for (; band >= 0; --band) {
        total.sum = scalbnl(total.sum, FOLD_BAND_WIDTH);
        total.correction = scalbnl(total.correction, FOLD_BAND_WIDTH);
        add_compensated(&total, bands[band].sum);
        add_compensated(&total, bands[band].correction);

        const long double correction = total.correction;
        total.correction = 0.0L;
        add_compensated(&total, correction);
        if (fabsl(total.sum) >= limit || band == 0) break;
    }

    int sum_exponent;
    const long double fraction = frexpl(total.sum, &sum_exponent);
    const int exponent = sum_exponent + FOLD_MIN_EXPONENT + band * FOLD_BAND_WIDTH;
    if (exponent > DBL_MAX_EXP ||
        (exponent == DBL_MAX_EXP && fabsl(fraction) > scalbn(DBL_MAX, -DBL_MAX_EXP)))
        return ALEA_ERR_OVERFLOW;

    *rate = (double)scalbnl(fraction, exponent);
    return ALEA_OK;
}

alea_error_t alea_rr_fold_profile(size_t regions, size_t groups, const double* volumes,
    const double* density, const double* direct, const double* scattered, double* rate) {
    if (!volumes || !density || !direct || !scattered || !rate) return ALEA_ERR_NULL_ARG;
    if (!regions || !groups || regions > SIZE_MAX / sizeof(double) / groups)
        return ALEA_ERR_INVALID_ARG;

    compensated_sum_t bands[FOLD_BAND_COUNT] = {{0}};
    for (size_t r = 0; r < regions; ++r) {
        const double volume = volumes[r];
        if (!isfinite(volume) || volume < 0.0) return ALEA_ERR_INVALID_ARG;
        int volume_exponent;
        const double volume_fraction = frexp(volume, &volume_exponent);

        for (size_t g = 0; g < groups; ++g) {
            const size_t i = r * groups + g;
            const double emission = density[i];
            const double a = direct[i];
            const double b = scattered[i];
            if (!isfinite(emission) || emission < 0.0 || (volume == 0.0 && emission != 0.0))
                return ALEA_ERR_INVALID_ARG;
            if (!isfinite(a) || !isfinite(b)) return ALEA_ERR_OVERFLOW;
            if (emission == 0.0) continue;

            int density_exponent;
            const double density_fraction = frexp(emission, &density_exponent);
            const long double fraction = (long double)volume_fraction * density_fraction;
            const int exponent = volume_exponent + density_exponent;
            if ((a < 0.0) != (b < 0.0) && fabs(a) * 0.5 <= fabs(b) && fabs(b) * 0.5 <= fabs(a)) {
                /* Nearby opposite-sign coefficients cancel exactly before weighting. */
                add_fold_term(bands, fraction, exponent, a + b);
            } else {
                add_fold_term(bands, fraction, exponent, a);
                add_fold_term(bands, fraction, exponent, b);
            }
        }
    }
    return finish_fold(bands, rate);
}
