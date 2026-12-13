// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#ifndef ALEA_CHARACTERISTIC_PRODUCT_H
#define ALEA_CHARACTERISTIC_PRODUCT_H

#include <math.h>

/* Integrate psi_f(s) * psi_a(length - s) over a homogeneous segment.
 * Incomings are at opposite ends. As in characteristic.h, inputs are finite,
 * sigma is nonnegative (1/cm), length is nonnegative (cm), and each constant
 * signed source has units of its angular field per cm. The result has units
 * of the product of the two angular fields times cm. */
static inline double alea_characteristic_product(
    double forward_in, double forward_source, double adjoint_in,
    double adjoint_source, double sigma, double length) {
    if (length == 0.0) return 0.0;

    const long double tau = (long double)sigma * length;
    /* Scale the incomings before multiplying so the integral can retain an
     * incoming contribution even when the full exponential underflows. */
    const long double half_attenuation = expl(-0.5L * tau);
    const long double incoming_product =
        (forward_in * half_attenuation) * (adjoint_in * half_attenuation);
    long double mixed, sourced, forward_amplitude, adjoint_amplitude;

    if (tau < 0.5L) {
        /* With sources scaled by length, the mixed coefficient has terms
         * (-tau)^n / (n! (n+2)). The two-source coefficient has an extra
         * divisor of n+3, from integrating the two source build-up factors
         * in opposite directions. Evaluate both series by Horner's rule. */
        mixed = 0.0L;
        sourced = 0.0L;
        for (int n = 15; n >= 0; --n) {
            const long double coefficient = 1.0L / (n + 2);
            const long double step = tau / (n + 1);
            mixed = coefficient - step * mixed;
            sourced = coefficient / (n + 3) - step * sourced;
        }
        forward_amplitude = (long double)forward_source * length;
        adjoint_amplitude = (long double)adjoint_source * length;
    } else {
        /* With sources scaled by 1/sigma, the mean exponential is the
         * segment average of either end's attenuation. The product of
         * both exponentials is constant along the segment. */
        const long double attenuation = half_attenuation * half_attenuation;
        const long double mean_attenuation = (1.0L - attenuation) / tau;
        mixed = mean_attenuation - attenuation;
        sourced = attenuation + (1.0L - 2.0L * mean_attenuation);
        forward_amplitude = (long double)forward_source / sigma;
        adjoint_amplitude = (long double)adjoint_source / sigma;
    }

    return length * (incoming_product
                     + mixed * (forward_in * adjoint_amplitude
                                + adjoint_in * forward_amplitude)
                     + sourced * (forward_amplitude * adjoint_amplitude));
}

#endif
