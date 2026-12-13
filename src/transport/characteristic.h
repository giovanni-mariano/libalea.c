// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#ifndef ALEA_CHARACTERISTIC_H
#define ALEA_CHARACTERISTIC_H

#include <math.h>

typedef struct {
    double outgoing;
    double integral;
} alea_characteristic_result_t;

/* Solve dpsi/ds = source - sigma*psi over a homogeneous segment. Inputs
 * are finite, with nonnegative sigma (1/cm) and length (cm). Source is
 * angular flux per cm, and integral is angular flux times cm. */
static inline alea_characteristic_result_t alea_characteristic_integrate(
    double incoming, double source, double sigma, double length) {
    /* Use extended precision for optical depth and dimensional factors
     * where the platform provides it. */
    const long double tau = (long double)sigma * length;
    long double attenuated_incoming, path, source_integral_factor;

    if (tau < 0.125L) {
        /* phi2 = (tau + exp(-tau) - 1) / tau^2. The series avoids
         * cancellation and includes the vacuum value of 1/2. */
        long double phi2 = 1.0L / 479001600.0L;
        phi2 = 1.0L / 39916800.0L - tau * phi2;
        phi2 = 1.0L / 3628800.0L - tau * phi2;
        phi2 = 1.0L / 362880.0L - tau * phi2;
        phi2 = 1.0L / 40320.0L - tau * phi2;
        phi2 = 1.0L / 5040.0L - tau * phi2;
        phi2 = 1.0L / 720.0L - tau * phi2;
        phi2 = 1.0L / 120.0L - tau * phi2;
        phi2 = 1.0L / 24.0L - tau * phi2;
        phi2 = 1.0L / 6.0L - tau * phi2;
        phi2 = 0.5L - tau * phi2;

        const long double phi1 = 1.0L - tau * phi2;
        attenuated_incoming = incoming * (1.0L - tau * phi1);
        path = length * phi1;
        source_integral_factor = length * (length * phi2);
    } else {
        long double removed;
        if (tau < 1.0L) {
            removed = -expm1l(-tau);
            attenuated_incoming = incoming * (1.0L - removed);
        } else {
            /* Scale incoming before applying the second half of the decay.
             * The full exponential can underflow on its own. */
            const long double half_attenuation = expl(-0.5L * tau);
            attenuated_incoming = (incoming * half_attenuation) * half_attenuation;
            removed = 1.0L - half_attenuation * half_attenuation;
        }
        path = removed / sigma;
        source_integral_factor = (length - path) / sigma;
    }

    return (alea_characteristic_result_t){
        .outgoing = attenuated_incoming + source * path,
        .integral = incoming * path + source * source_integral_factor,
    };
}

#endif
