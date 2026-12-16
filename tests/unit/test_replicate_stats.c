// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "transport/replicate_stats.h"

#include <float.h>
#include <math.h>
#include <stdint.h>

TEST(replicate_estimate_matches_two_pass) {
    const double samples[] = {128.5, 126.0, 130.0, 127.25, 135.0, 124.5, 122.0};
    alea_rr_estimate_t estimate = {NAN, INFINITY};
    for (size_t n = 1; n <= sizeof(samples) / sizeof(samples[0]); ++n) {
        ASSERT_EQ(alea_rr_update_estimate(&estimate, n, samples[n - 1]), ALEA_OK);
        long double mean = 0.0L;
        for (size_t i = 0; i < n; ++i) mean += samples[i];
        mean /= n;
        long double sum_squared = 0.0L;
        for (size_t i = 0; i < n; ++i) {
            const long double difference = samples[i] - mean;
            sum_squared += difference * difference;
        }
        const long double error = n == 1 ? 0.0L : sqrtl(sum_squared / n / (n - 1));
        ASSERT_NEAR(estimate.mean, mean, 4e-14L);
        ASSERT_NEAR(estimate.standard_error, error, 1e-14L);
    }
}

TEST(replicate_estimate_tiny_and_extreme) {
    const double smallest = nextafter(0.0, 1.0);
    const double magnitudes[] = {smallest, 1e-300, DBL_MAX};
    alea_rr_estimate_t estimate;
    for (size_t i = 0; i < sizeof(magnitudes) / sizeof(magnitudes[0]); ++i) {
        const double magnitude = magnitudes[i];
        ASSERT_EQ(alea_rr_update_estimate(&estimate, 1, -magnitude), ALEA_OK);
        ASSERT(estimate.mean == -magnitude && estimate.standard_error == 0.0);
        ASSERT_EQ(alea_rr_update_estimate(&estimate, 2, magnitude), ALEA_OK);
        ASSERT(estimate.mean == 0.0 && estimate.standard_error == magnitude);
    }

    ASSERT_EQ(alea_rr_update_estimate(&estimate, 3, DBL_MAX), ALEA_OK);
    ASSERT_NEAR(estimate.mean / DBL_MAX, 1.0 / 3.0, DBL_EPSILON);
    ASSERT_NEAR(estimate.standard_error / DBL_MAX, 2.0 / 3.0, DBL_EPSILON);

    ASSERT_EQ(alea_rr_update_estimate(&estimate, 1, DBL_MAX), ALEA_OK);
    ASSERT_EQ(alea_rr_update_estimate(&estimate, 2, DBL_MAX), ALEA_OK);
    ASSERT(estimate.mean == DBL_MAX && estimate.standard_error == 0.0);

    ASSERT_EQ(alea_rr_update_estimate(&estimate, 1, -2.0 * smallest), ALEA_OK);
    ASSERT_EQ(alea_rr_update_estimate(&estimate, 2, 2.0 * smallest), ALEA_OK);
    ASSERT_EQ(alea_rr_update_estimate(&estimate, 3, 4.0 * smallest), ALEA_OK);
    ASSERT(estimate.mean == smallest && estimate.standard_error == 2.0 * smallest);
}

TEST(replicate_estimate_norm_across_binary64_range) {
    const int exponents[] = {-1000, -700, -664, -650, -644, 600, 1000};
    for (size_t i = 0; i < sizeof(exponents) / sizeof(exponents[0]); ++i) {
        const double magnitude = ldexp(1.0, exponents[i]);
        alea_rr_estimate_t estimate;
        ASSERT_EQ(alea_rr_update_estimate(&estimate, 1, -magnitude), ALEA_OK);
        ASSERT_EQ(alea_rr_update_estimate(&estimate, 2, magnitude), ALEA_OK);
        ASSERT_EQ(alea_rr_update_estimate(&estimate, 3, magnitude), ALEA_OK);
        ASSERT_NEAR(estimate.mean / magnitude, 1.0 / 3.0, DBL_EPSILON);
        ASSERT_NEAR(estimate.standard_error / magnitude, 2.0 / 3.0, DBL_EPSILON);
    }
}

TEST(replicate_estimate_subnormal_mean_with_large_standard_error) {
    const double smallest = nextafter(0.0, 1.0);
    alea_rr_estimate_t estimate = {3.0 * smallest, DBL_MAX};
    ASSERT_EQ(alea_rr_update_estimate(&estimate, 4, smallest), ALEA_OK);
    /* The mean is 2.5 units of the smallest subnormal and rounds to even. */
    ASSERT(estimate.mean == 2.0 * smallest);
    ASSERT_NEAR(estimate.standard_error / DBL_MAX, sqrt(0.5), DBL_EPSILON);
}

TEST(replicate_estimate_rejects_invalid_input) {
    alea_rr_estimate_t estimate = {4.0, 2.0};
    ASSERT_EQ(alea_rr_update_estimate(NULL, 1, 0.0), ALEA_ERR_NULL_ARG);
    ASSERT_EQ(alea_rr_update_estimate(&estimate, 0, 8.0), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_rr_update_estimate(&estimate, 1, NAN), ALEA_ERR_OVERFLOW);
    ASSERT_EQ(alea_rr_update_estimate(&estimate, 3, INFINITY), ALEA_ERR_OVERFLOW);
    ASSERT(estimate.mean == 4.0 && estimate.standard_error == 2.0);
}

TEST(replicate_estimate_rejects_corrupted_state_atomically) {
    const struct {
        alea_rr_estimate_t initial;
        alea_error_t expected;
    } cases[] = {
        {{INFINITY, 2.0}, ALEA_ERR_OVERFLOW},
        {{4.0, INFINITY}, ALEA_ERR_OVERFLOW},
        {{4.0, -2.0}, ALEA_ERR_INVALID_ARG},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        alea_rr_estimate_t estimate = cases[i].initial;
        ASSERT_EQ(alea_rr_update_estimate(&estimate, 3, 8.0), cases[i].expected);
        ASSERT(estimate.mean == cases[i].initial.mean);
        ASSERT(estimate.standard_error == cases[i].initial.standard_error);
    }
}

TEST(replicate_profile_preserves_correlations) {
    const double volumes[] = {2.0, 3.0, 0.0};
    const double density[] = {1.0, 2.0, 4.0, 0.5, 0.0, 0.0};
    alea_rr_estimate_t estimate;
    for (size_t n = 1; n <= 3; ++n) {
        const double shift = (double)n - 2.0;
        const double direct[] = {1.0 + shift, 3.0 - 0.5 * shift, 0.25, 2.0, 1.0, 1.0};
        const double scattered[] = {0.5, 0.25, -0.125, 4.0 + 2.0 * shift, 1.0, 1.0};
        double rate;
        /* The first two coefficients vary in opposite directions and their
         * weighted shifts cancel. Only the fourth coefficient varies the rate. */
        ASSERT_EQ(alea_rr_fold_profile(3, 2, volumes, density, direct, scattered, &rate), ALEA_OK);
        ASSERT(rate == 26.5 + 3.0 * shift);
        ASSERT_EQ(alea_rr_update_estimate(&estimate, n, rate), ALEA_OK);
    }
    ASSERT(estimate.mean == 26.5);
    ASSERT_NEAR(estimate.standard_error, sqrt(3.0), 2.0 * DBL_EPSILON);
}

TEST(replicate_profile_preserves_products_across_range) {
    const double zero[] = {0.0, 0.0};
    const double large[] = {0x1p800};
    const double small[] = {0x1p-600};
    const double reduced[] = {0x1p-900};
    const double increased[] = {0x1p700};
    double rate;
    ASSERT_EQ(alea_rr_fold_profile(1, 1, large, large, reduced, zero, &rate), ALEA_OK);
    ASSERT(rate == 0x1p700);
    ASSERT_EQ(alea_rr_fold_profile(1, 1, small, small, increased, zero, &rate), ALEA_OK);
    ASSERT(rate == 0x1p-500);

    const double quarter[] = {0.25};
    const double one[] = {1.0, 1.0};
    const double maximum[] = {DBL_MAX};
    ASSERT_EQ(alea_rr_fold_profile(1, 1, quarter, one, maximum, maximum, &rate), ALEA_OK);
    ASSERT(rate == DBL_MAX / 2.0);

    const double half[] = {0.5};
    const double smallest = nextafter(0.0, 1.0);
    const double subnormal[] = {smallest, smallest};
    ASSERT_EQ(alea_rr_fold_profile(1, 2, half, subnormal, one, zero, &rate), ALEA_OK);
    ASSERT(rate == smallest);
}

TEST(replicate_profile_retains_signed_cancellation_residual) {
    const double volumes[] = {DBL_MAX, 1.0};
    const double density[] = {DBL_MAX, DBL_MAX, 1.0, 1.0};
    const double direct[] = {DBL_MAX, -DBL_MAX, 0x1p100, -0x1p100};
    const double scattered[] = {0.0, 0.0, 1.0, 0.0};
    double rate;
    ASSERT_EQ(alea_rr_fold_profile(2, 2, volumes, density, direct, scattered, &rate), ALEA_OK);
    ASSERT(rate == 1.0);

    const double adjacent[] = {nextafter(DBL_MAX, 0.0)};
    const double negative_maximum[] = {-DBL_MAX};
    ASSERT_EQ(alea_rr_fold_profile(1, 1, volumes + 1, density + 2,
                                   adjacent, negative_maximum, &rate), ALEA_OK);
    ASSERT(rate == adjacent[0] - DBL_MAX);

    /* Two smaller contributions cancel a term in the next exponent band. */
    const double unit_density[] = {1.0, 1.0, 1.0};
    const double opposing[] = {-0x1p42, 0x1p41, 0x1p41};
    const double residual[] = {nextafter(0.0, 1.0), 0.0, 0.0};
    ASSERT_EQ(alea_rr_fold_profile(1, 3, volumes + 1, unit_density, opposing, residual, &rate), ALEA_OK);
    ASSERT(rate == residual[0]);
}

TEST(replicate_profile_rejects_missing_or_invalid_inputs) {
    const double one[] = {1.0};
    const double zero[] = {0.0};
    const double invalid[] = {-1.0, NAN, INFINITY};
    double rate = -42.0;
    ASSERT_EQ(alea_rr_fold_profile(1, 1, NULL, one, one, zero, &rate), ALEA_ERR_NULL_ARG);
    ASSERT_EQ(alea_rr_fold_profile(1, 1, one, NULL, one, zero, &rate), ALEA_ERR_NULL_ARG);
    ASSERT_EQ(alea_rr_fold_profile(1, 1, one, one, NULL, zero, &rate), ALEA_ERR_NULL_ARG);
    ASSERT_EQ(alea_rr_fold_profile(1, 1, one, one, one, NULL, &rate), ALEA_ERR_NULL_ARG);
    ASSERT_EQ(alea_rr_fold_profile(1, 1, one, one, one, zero, NULL), ALEA_ERR_NULL_ARG);
    ASSERT_EQ(alea_rr_fold_profile(0, 1, one, one, one, zero, &rate), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_rr_fold_profile(1, 0, one, one, one, zero, &rate), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_rr_fold_profile(SIZE_MAX, 2, one, one, one, zero, &rate), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_rr_fold_profile(SIZE_MAX / sizeof(double) + 1, 1, one, one, one, zero, &rate),
              ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_rr_fold_profile(1, 1, zero, one, one, zero, &rate), ALEA_ERR_INVALID_ARG);
    for (size_t i = 0; i < sizeof(invalid) / sizeof(invalid[0]); ++i) {
        ASSERT_EQ(alea_rr_fold_profile(1, 1, invalid + i, one, one, zero, &rate), ALEA_ERR_INVALID_ARG);
        ASSERT_EQ(alea_rr_fold_profile(1, 1, one, invalid + i, one, zero, &rate), ALEA_ERR_INVALID_ARG);
    }
    ASSERT_EQ(alea_rr_fold_profile(1, 1, one, one, invalid + 1, zero, &rate), ALEA_ERR_OVERFLOW);
    ASSERT_EQ(alea_rr_fold_profile(1, 1, zero, zero, one, invalid + 2, &rate), ALEA_ERR_OVERFLOW);
    const double maximum[] = {DBL_MAX};
    ASSERT_EQ(alea_rr_fold_profile(1, 1, maximum, one, one, one, &rate), ALEA_ERR_OVERFLOW);
    ASSERT(rate == -42.0);
}

TEST_MAIN()
