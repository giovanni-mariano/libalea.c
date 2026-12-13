// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "transport/random_ray_basis.h"

#include <math.h>

enum { MAX_ORDER = 32, BASIS_SIZE = (MAX_ORDER + 1) * (MAX_ORDER + 1) };

TEST(random_ray_basis_order_zero) {
    const double direction[3] = {0.0, 0.0, -1.0};
    double basis[2] = {0.0, 42.0};
    alea_rr_basis(direction, 0, basis);
    ASSERT(basis[0] == 1.0);
    ASSERT(basis[1] == 42.0);
}

TEST(random_ray_basis_p1_reversal) {
    const double direction[3] = {2.0 / 7.0, -3.0 / 7.0, 6.0 / 7.0};
    const double reversed[3] = {-direction[0], -direction[1], -direction[2]};
    const double expected[3] = {sqrt(3.0) * direction[1],
                                sqrt(3.0) * direction[2],
                                sqrt(3.0) * direction[0]};
    double forward[4], backward[4];
    alea_rr_basis(direction, 1, forward);
    alea_rr_basis(reversed, 1, backward);
    ASSERT(forward[0] == 1.0 && backward[0] == 1.0);
    for (size_t i = 0; i < 3; ++i) {
        ASSERT(fabs(forward[i + 1] - expected[i]) <= 1e-15);
        ASSERT(fabs(backward[i + 1] + expected[i]) <= 1e-15);
    }
}

TEST(random_ray_basis_near_poles) {
    for (int pole = -1; pole <= 1; pole += 2) {
        /* The unit direction's z component rounds to the pole. */
        const double direction[3] = {3e-12, -4e-12, pole};
        double basis[BASIS_SIZE];
        alea_rr_basis(direction, MAX_ORDER, basis);
        for (size_t l = 1; l <= MAX_ORDER; ++l) {
            /* The m = 1 coefficient uses P'_l at the pole. The next
             * term is quadratic in the transverse radius relative to it. */
            const double sign = (pole < 0 && l % 2 == 0) ? -1.0 : 1.0;
            const double scale = sign * sqrt((2.0 * l + 1.0) * l * (l + 1) / 2.0);
            const size_t center = l * (l + 1);
            const double sine = scale * direction[1];
            const double cosine = scale * direction[0];
            ASSERT(fabs(basis[center - 1] - sine) <= 2e-13 * fabs(sine));
            ASSERT(fabs(basis[center + 1] - cosine) <= 2e-13 * fabs(cosine));
        }
    }
}

TEST(random_ray_basis_addition_theorem) {
    const double directions[][3] = {
        {0.0, 0.0, 1.0},
        {0.0, 0.0, -1.0},
        {3e-12, -4e-12, 1.0},
        {-4e-9, 3e-9, -1.0},
        {1.0, 0.0, 0.0},
        {0.0, -1.0, 0.0},
        {2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0},
        {-2.0 / 7.0, -3.0 / 7.0, -6.0 / 7.0},
        {-3.0 / 7.0, 6.0 / 7.0, 2.0 / 7.0},
    };
    enum { DIRECTION_COUNT = sizeof(directions) / sizeof(directions[0]) };
    double basis[DIRECTION_COUNT][BASIS_SIZE];
    for (size_t i = 0; i < DIRECTION_COUNT; ++i)
        alea_rr_basis(directions[i], MAX_ORDER, basis[i]);

    for (size_t i = 0; i < DIRECTION_COUNT; ++i) {
        for (size_t j = i; j < DIRECTION_COUNT; ++j) {
            long double dot = 0.0L;
            for (size_t axis = 0; axis < 3; ++axis)
                dot += (long double)directions[i][axis] * directions[j][axis];

            long double legendre = 1.0L;
            long double previous = 0.0L;
            for (size_t l = 0; l <= MAX_ORDER; ++l) {
                long double sum = 0.0L;
                for (size_t k = l * l; k < (l + 1) * (l + 1); ++k)
                    sum += (long double)basis[i][k] * basis[j][k];

                const long double scale = 2.0L * l + 1.0L;
                ASSERT(isfinite(sum));
                ASSERT_NEAR(sum, scale * legendre, 2e-13L * scale);

                const long double next = (scale * dot * legendre - l * previous) / (l + 1);
                previous = legendre;
                legendre = next;
            }
        }
    }
}

TEST_MAIN()
