// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "transport/characteristic.h"
#include "transport/characteristic_product.h"

#include <float.h>
#include <math.h>

static long double angular_flux(long double incoming, long double source,
                                long double sigma, long double distance) {
    if (sigma == 0.0L) return incoming + source * distance;

    const long double depth = sigma * distance;
    return incoming * expl(-depth) - source * expm1l(-depth) / sigma;
}

static double reference_product(double forward_in, double forward_source,
                                double adjoint_in, double adjoint_source,
                                double sigma, double length) {
    /* Composite eight-point Gauss-Legendre on the pointwise angular fluxes.
     * The panels resolve the end layers of the thick test segment. */
    static const long double nodes[] = {
        0.18343464249564980494L, 0.52553240991632898582L,
        0.79666647741362673959L, 0.96028985649753623168L,
    };
    static const long double weights[] = {
        0.36268378337836198297L, 0.31370664587788728734L,
        0.22238103445337447054L, 0.10122853629037625915L,
    };
    const int panels = 512;
    const long double half_width = (long double)length / (2 * panels);
    long double integral = 0.0L;
    for (int panel = 0; panel < panels; ++panel) {
        const long double midpoint = (2 * panel + 1) * half_width;
        for (size_t i = 0; i < sizeof(nodes) / sizeof(nodes[0]); ++i) {
            const long double left = midpoint - nodes[i] * half_width;
            const long double right = midpoint + nodes[i] * half_width;
            integral += weights[i] * (
                angular_flux(forward_in, forward_source, sigma, left)
                * angular_flux(adjoint_in, adjoint_source, sigma, length - left)
                + angular_flux(forward_in, forward_source, sigma, right)
                * angular_flux(adjoint_in, adjoint_source, sigma, length - right));
        }
    }
    return half_width * integral;
}

TEST(characteristic_product_zero_length) {
    ASSERT(alea_characteristic_product(DBL_MAX, -1.0, DBL_MAX, 2.0, 0.5, 0.0) == 0.0);
}

TEST(characteristic_product_vacuum) {
    /* The product of (2 + 3s) and (5 - 0.75(4 - s)) is quadratic. */
    const double actual = alea_characteristic_product(2.0, 3.0, 5.0, -0.75, 0.0, 4.0);
    ASSERT(actual == 124.0);
    ASSERT_NEAR(actual, reference_product(2.0, 3.0, 5.0, -0.75, 0.0, 4.0), 1e-12);
}

TEST(characteristic_product_tiny_depth) {
    const double actual = alea_characteristic_product(0.0, 0.75, 0.0, -2.0, 2.5e-9, 4.0);
    const double expected = reference_product(0.0, 0.75, 0.0, -2.0, 2.5e-9, 4.0);
    /* Opposite signs and a first-order absorption correction to -16. */
    ASSERT(isfinite(actual) && isfinite(expected));
    ASSERT_NEAR(actual, expected, 1e-13);
    ASSERT_NEAR(actual, -16.0 * (1.0 - 0.5e-8), 1e-13);
    ASSERT(alea_characteristic_product(2.0, 3.0, 5.0, -0.75, DBL_MIN, 4.0) == 124.0);
}

TEST(characteristic_product_intermediate_depth) {
    const double sigma[] = {nextafter(0.125, 0.0), 0.125, nextafter(0.125, 1.0), 0.7, 2.0};
    for (size_t i = 0; i < sizeof(sigma) / sizeof(sigma[0]); ++i) {
        const double actual = alea_characteristic_product(2.0, 1.5, 1.25, -0.4, sigma[i], 4.0);
        const double expected = reference_product(2.0, 1.5, 1.25, -0.4, sigma[i], 4.0);
        ASSERT(isfinite(actual) && isfinite(expected));
        ASSERT_NEAR(actual, expected, 2e-14 * fabs(expected));
    }
}

TEST(characteristic_product_thick_segment) {
    const double actual = alea_characteristic_product(3.0, -4.0, 1.0, 6.0, 2.0, 400.0);
    const double expected = reference_product(3.0, -4.0, 1.0, 6.0, 2.0, 400.0);
    ASSERT(isfinite(actual) && isfinite(expected));
    ASSERT_NEAR(actual, expected, 5e-11);

    /* The scaled incoming product is representable at tau = 800. The
     * reference is 400 * (1e100) * (-1e100) * exp(-800) at high precision. */
    const double absorber = alea_characteristic_product(1e100, 0.0, -1e100, 0.0, 2.0, 400.0);
    ASSERT(isfinite(absorber));
    ASSERT_NEAR(absorber / -1.4671498336710749e-145, 1.0, 2e-15);
}

TEST(characteristic_product_split_segment) {
    const double sigma[] = {0.0, 2.5e-9, 0.45, 200.0};
    for (size_t i = 0; i < sizeof(sigma) / sizeof(sigma[0]); ++i) {
        const double forward_mid = alea_characteristic_integrate(2.0, -0.75, sigma[i], 1.0).outgoing;
        const double adjoint_mid = alea_characteristic_integrate(3.0, 0.25, sigma[i], 3.0).outgoing;
        const double first = alea_characteristic_product(2.0, -0.75, adjoint_mid, 0.25, sigma[i], 1.0);
        const double second = alea_characteristic_product(forward_mid, -0.75, 3.0, 0.25, sigma[i], 3.0);
        const double whole = alea_characteristic_product(2.0, -0.75, 3.0, 0.25, sigma[i], 4.0);
        const double expected = reference_product(2.0, -0.75, 3.0, 0.25, sigma[i], 4.0);
        const double tolerance = 2e-14 * fabs(expected);
        ASSERT(isfinite(first + second) && isfinite(whole) && isfinite(expected));
        ASSERT_NEAR(first + second, expected, tolerance);
        ASSERT_NEAR(whole, expected, tolerance);
    }
}

TEST(characteristic_product_reciprocity) {
    const double sigma[] = {0.0, 2.5e-9, 0.45, 200.0};
    for (size_t i = 0; i < sizeof(sigma) / sizeof(sigma[0]); ++i) {
        const double expected = reference_product(1.25, -1.0, 0.5, 1.5, sigma[i], 4.0);
        const double actual = alea_characteristic_product(1.25, -1.0, 0.5, 1.5, sigma[i], 4.0);
        const double reversed = alea_characteristic_product(0.5, 1.5, 1.25, -1.0, sigma[i], 4.0);
        const double tolerance = 2e-14 * fabs(expected);
        ASSERT(isfinite(actual) && isfinite(reversed) && isfinite(expected));
        ASSERT_NEAR(actual, expected, tolerance);
        ASSERT_NEAR(reversed, expected, tolerance);
        ASSERT_NEAR(actual, reversed, tolerance);
    }
}

TEST_MAIN()
