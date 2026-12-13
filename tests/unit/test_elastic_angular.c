// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "nucdata/nuclear_internal.h"

TEST(isotropic_hydrogen_group_moments) {
    const double bounds[] = {4.0, 1.0, 0.25, 0.0};
    const double weight = 2.5;
    double row[4 * 3];
    for (size_t i = 0; i < 4 * 3; i++) row[i] = 0.125;
    ASSERT_EQ(alea_nuc_elastic_project(NULL, 1.0, 4.0, bounds, 3, 3,
                                       weight, row), ALEA_OK);
    for (size_t g = 0; g < 3; g++) {
        double a = sqrt(bounds[g + 1] / 4.0);
        double b = sqrt(bounds[g] / 4.0);
        double second = b * b - a * a;
        double third = pow(b, 3) - pow(a, 3);
        double fourth = pow(b, 4) - pow(a, 4);
        double fifth = pow(b, 5) - pow(a, 5);
        /* Isotropic in CM means density 2 mu_lab on [0, 1] for H. */
        ASSERT_NEAR(row[g], 0.125 + weight * second, 2e-15);
        ASSERT_NEAR(row[3 + g], 0.125 + weight * (2.0 / 3.0) * third, 2e-15);
        ASSERT_NEAR(row[6 + g], 0.125 + weight * (0.75 * fourth - 0.5 * second), 2e-15);
        ASSERT_NEAR(row[9 + g], 0.125 + weight * (fifth - third), 2e-15);
    }
    ASSERT_NEAR(row[0] + row[1] + row[2] - 3.0 * 0.125, weight, 2e-15);
}

TEST(hydrogen_and_neighboring_masses_through_order_32) {
    const double bounds[] = {1.0, 0.0};
    const double masses[] = {nextafter(1.0, 0.0), 1.0, nextafter(1.0, 2.0)};
    alea_nuc_angular_point_t isotropic = {.type = ALEA_NUC_ANG_ISOTROPIC};
    for (size_t i = 0; i < 3; i++) {
        double row[33] = {0.0};
        ASSERT_EQ(alea_nuc_elastic_project(&isotropic, masses[i], 1.0, bounds,
                                           1, 32, 1.0, row), ALEA_OK);
        for (size_t l = 0; l <= 32; l++) ASSERT(isfinite(row[l]));
        ASSERT_NEAR(row[0], 1.0, 2e-15);
        ASSERT_NEAR(row[1], 2.0 / 3.0, 2e-15);
        /* Higher odd terms vanish by orthogonality with P1 on [-1, 1]. */
        for (size_t l = 3; l <= 31; l += 2) ASSERT_NEAR(row[l], 0.0, 2e-15);
        /* Integral of 2 mu P32(mu) on [0, 1]. */
        ASSERT_NEAR(row[32], -570285.0 / 2147483648.0, 2e-15);
    }
}

TEST(isotropic_heavier_target_signed_first_moment) {
    const double awr = 1.25;
    const double energy = 324.0;
    const double bounds[] = {324.0, 81.0, 9.0, 0.0};
    const double speeds[] = {1.0, 0.5, 1.0 / 6.0, 1.0 / 9.0};
    const double span = 4.0 * awr / pow(awr + 1.0, 2);
    double row[2 * 3] = {0.0};
    ASSERT_EQ(alea_nuc_elastic_project(NULL, awr, energy, bounds, 3, 1,
                                       1.0, row), ALEA_OK);
    for (size_t g = 0; g < 3; g++) {
        double a = speeds[g + 1], b = speeds[g];
        ASSERT_NEAR(row[g], (b * b - a * a) / span, 2e-15);
        double first = ((1.0 + awr) * (b * b * b - a * a * a) / 3.0 +
                        (1.0 - awr) * (b - a)) / span;
        ASSERT_NEAR(row[3 + g], first, 2e-15);
    }
    ASSERT(row[5] < 0.0);
    ASSERT_NEAR(row[0] + row[1] + row[2], 1.0, 2e-15);
}

TEST(near_hydrogen_backward_bin_through_order_32) {
    double cosine[] = {-1.0, -1.0 + 0x1p-48};
    double pdf[] = {0x1p48, 0x1p48};
    double cdf[] = {0.0, 1.0};
    alea_nuc_angular_point_t point = {
        .type = ALEA_NUC_ANG_TABULAR, .interpolation = 1, .n_cosines = 2,
        .cosine = cosine, .pdf = pdf, .cdf = cdf,
    };
    const double bounds[] = {1.0, 0.0};
    double row[33] = {0.0};
    ASSERT_EQ(alea_nuc_elastic_project(&point, 1.0 + 0x1p-25, 1.0, bounds,
                                       1, 32, 1.0, row), ALEA_OK);
    ASSERT_NEAR(row[0], 1.0, 2e-15);
    /* Reference averages of P_l(((A + 1)s + (1 - A)/s)/2) in energy. */
    ASSERT(isfinite(row[1]) && isfinite(row[32]));
    ASSERT_NEAR(row[1], -0.49999997019767725, 2e-15);
    ASSERT_NEAR(row[32], 0.026284712254457215, 2e-14);
}

TEST(equiprobable_intervals_and_atoms_at_edges) {
    double cosine[33];
    for (size_t i = 0; i < 33; i++) cosine[i] = i < 9 ? -1.0 : (i < 18 ? 0.0 : 1.0);
    alea_nuc_angular_point_t point = {
        .type = ALEA_NUC_ANG_EQUIPROBABLE, .n_cosines = 33, .cosine = cosine,
    };
    const double bounds[] = {4.0, 2.0, 1.0, 0.0};
    double row[2 * 3] = {0.0};
    ASSERT_EQ(alea_nuc_elastic_project(&point, 1.0, 4.0, bounds, 3, 1,
                                       1.0, row), ALEA_OK);
    ASSERT_NEAR(row[0], 23.0 / 32.0, 2e-15);
    ASSERT_NEAR(row[1], 0.5 / 32.0, 2e-15);
    ASSERT_NEAR(row[2], 8.5 / 32.0, 2e-15);
    double first = 14.0 + 8.0 * sqrt(0.5) + (4.0 / 3.0) * (1.0 - pow(0.5, 1.5));
    ASSERT_NEAR(row[3], first / 32.0, 2e-15);
    ASSERT_NEAR(row[5], (8.0 + (4.0 / 3.0) * pow(0.25, 1.5)) / 32.0, 2e-15);

    double cutoff_row[2] = {0.0};
    ASSERT_EQ(alea_nuc_elastic_project(&point, 1.0, 4.0, bounds, 2, 0,
                                       1.0, cutoff_row), ALEA_OK);
    ASSERT_NEAR(cutoff_row[0] + cutoff_row[1], 23.5 / 32.0, 2e-15);
}

TEST(histogram_angular_law_spans_outgoing_groups) {
    double cosine[] = {-1.0, 0.0, 1.0};
    double pdf[] = {0.25, 0.75, 0.75};
    double cdf[] = {0.0, 0.25, 1.0};
    alea_nuc_angular_point_t point = {
        .type = ALEA_NUC_ANG_TABULAR, .interpolation = 1, .n_cosines = 3,
        .cosine = cosine, .pdf = pdf, .cdf = cdf,
    };
    const double bounds[] = {4.0, 3.0, 1.0, 0.0};
    double row[2 * 3] = {0.0};
    ASSERT_EQ(alea_nuc_elastic_project(&point, 1.0, 4.0, bounds, 3, 1,
                                       1.0, row), ALEA_OK);
    ASSERT_NEAR(row[0], 0.375, 2e-15);
    ASSERT_NEAR(row[1], 0.5, 2e-15);
    ASSERT_NEAR(row[2], 0.125, 2e-15);
    /* With x = E'/E, the two PDF pieces have density 0.5 and 1.5. */
    ASSERT_NEAR(row[3], 1.0 - pow(0.75, 1.5), 2e-15);
    ASSERT_NEAR(row[4], (pow(0.5, 1.5) - pow(0.25, 1.5)) / 3.0 +
                        pow(0.75, 1.5) - pow(0.5, 1.5), 2e-15);
    ASSERT_NEAR(row[5], pow(0.25, 1.5) / 3.0, 2e-15);
}

TEST(linear_angular_law_with_cutoff) {
    double cosine[] = {-1.0, 1.0};
    double pdf[] = {0.0, 1.0};
    double cdf[] = {0.0, 1.0};
    alea_nuc_angular_point_t point = {
        .type = ALEA_NUC_ANG_TABULAR, .interpolation = 2, .n_cosines = 2,
        .cosine = cosine, .pdf = pdf, .cdf = cdf,
    };
    const double bounds[] = {4.0, 2.0, 1.0};
    double row[3 * 2] = {0.0};
    ASSERT_EQ(alea_nuc_elastic_project(&point, 1.0, 4.0, bounds, 2, 2,
                                       1.0, row), ALEA_OK);
    for (size_t g = 0; g < 2; g++) {
        double a = bounds[g + 1] / 4.0, b = bounds[g] / 4.0;
        double mass = b * b - a * a;
        /* The rising CM PDF becomes 2 x in x = E'/E. */
        ASSERT_NEAR(row[g], mass, 2e-15);
        ASSERT_NEAR(row[2 + g], 0.8 * (pow(b, 2.5) - pow(a, 2.5)), 2e-15);
        ASSERT_NEAR(row[4 + g], b * b * b - a * a * a - 0.5 * mass, 2e-15);
    }
    ASSERT_NEAR(row[0] + row[1], 15.0 / 16.0, 2e-15);
}

TEST_MAIN()
