// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "transport/characteristic.h"

#include <float.h>
#include <math.h>

TEST(characteristic_zero_length) {
    const alea_characteristic_result_t result =
        alea_characteristic_integrate(3.0, 7.0, 2.0, 0.0);
    ASSERT(result.outgoing == 3.0);
    ASSERT(result.integral == 0.0);
}

TEST(characteristic_vacuum) {
    const alea_characteristic_result_t result =
        alea_characteristic_integrate(2.0, 3.0, 0.0, 4.0);
    ASSERT(result.outgoing == 14.0);
    ASSERT(result.integral == 32.0);
}

TEST(characteristic_absorber) {
    const double attenuation = exp(-2.0);
    const alea_characteristic_result_t result =
        alea_characteristic_integrate(3.0, 0.0, 0.5, 4.0);
    ASSERT_NEAR(result.outgoing, 3.0 * attenuation, 1e-15);
    ASSERT_NEAR(result.integral, 6.0 * (1.0 - attenuation), 1e-15);
}

TEST(characteristic_thick_segment) {
    /* The scaled flux is representable even when exp(-800) underflows. */
    const alea_characteristic_result_t absorber =
        alea_characteristic_integrate(1e100, 0.0, 2.0, 400.0);
    const double expected = 3.6678745841776872e-248;
    ASSERT(isfinite(absorber.outgoing));
    ASSERT_NEAR(absorber.outgoing / expected, 1.0, 2e-15);
    ASSERT(absorber.integral == 5e99);

    const alea_characteristic_result_t with_source =
        alea_characteristic_integrate(3.0, 4.0, 2.0, 400.0);
    ASSERT(with_source.outgoing == 2.0);
    ASSERT(with_source.integral == 800.5);
}

TEST(characteristic_pure_source) {
    const alea_characteristic_result_t result =
        alea_characteristic_integrate(0.0, 3.0, 0.5, 4.0);
    const double expected = 6.0 * (1.0 - exp(-2.0));
    ASSERT_NEAR(result.outgoing, expected, 1e-15);
    ASSERT_NEAR(result.integral, 24.0 - 2.0 * expected, 3e-15);
}

TEST(characteristic_tiny_optical_depth) {
    const alea_characteristic_result_t pure_source =
        alea_characteristic_integrate(0.0, 0.75, 2.5e-9, 4.0);
    /* Keep the first absorption correction at tau = 1e-8. */
    ASSERT_NEAR(pure_source.outgoing, 3.0 * (1.0 - 0.5e-8), 1e-15);
    ASSERT_NEAR(pure_source.integral, 6.0 * (1.0 - 1e-8 / 3.0), 2e-15);

    const alea_characteristic_result_t near_vacuum =
        alea_characteristic_integrate(2.0, 3.0, DBL_MIN, 0.125);
    ASSERT(near_vacuum.outgoing == 2.375);
    ASSERT(near_vacuum.integral == 0.2734375);
}

TEST(characteristic_small_optical_depth_transition) {
    const double tau[] = {
        nextafter(0.125, 0.0), 0.125, nextafter(0.125, 1.0),
    };
    for (size_t i = 0; i < sizeof(tau) / sizeof(tau[0]); ++i) {
        const alea_characteristic_result_t result =
            alea_characteristic_integrate(0.0, 1.0, tau[i], 1.0);
        /* Analytic values at tau = 1/8, rounded to double. */
        ASSERT(isfinite(result.outgoing) && isfinite(result.integral));
        ASSERT_NEAR(result.outgoing, 0.940024779323236777, 8e-16);
        ASSERT_NEAR(result.integral, 0.479801765414105783, 8e-16);
    }
}

TEST(characteristic_split_segment) {
    const double sigma[] = {0.0, 1e-12, 0.0625, 0.5, 256.0};
    for (size_t i = 0; i < sizeof(sigma) / sizeof(sigma[0]); ++i) {
        const alea_characteristic_result_t whole =
            alea_characteristic_integrate(3.0, 0.75, sigma[i], 4.0);
        const alea_characteristic_result_t first =
            alea_characteristic_integrate(3.0, 0.75, sigma[i], 1.0);
        const alea_characteristic_result_t second =
            alea_characteristic_integrate(first.outgoing, 0.75, sigma[i], 3.0);
        ASSERT_NEAR(second.outgoing, whole.outgoing, 8.0 * DBL_EPSILON * whole.outgoing);
        ASSERT_NEAR(first.integral + second.integral, whole.integral,
                    8.0 * DBL_EPSILON * whole.integral);
    }
}

TEST_MAIN()
