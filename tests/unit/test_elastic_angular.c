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

TEST(level_cm_isotropic_group_moments) {
    const double bounds[] = {8.0, 4.0, 0.0};
    double row[2 * 2] = {0.0};
    ASSERT_EQ(alea_nuc_level_project(NULL, 2.0, 1.0, bounds, 2, 1,
                                    1.0, row), ALEA_OK);
    for (size_t g = 0; g < 2; g++) {
        double a = fmax(1.0, bounds[g + 1]), b = bounds[g];
        /* Isotropy gives dE/8 on [1, 9] with mu_lab = (E + 3)/(4 sqrt(E)). */
        ASSERT_NEAR(row[g], (b - a) / 8.0, 2e-15);
        ASSERT_NEAR(row[2 + g], ((2.0 / 3.0) * (b * sqrt(b) - a * sqrt(a)) +
                                6.0 * (sqrt(b) - sqrt(a))) / 32.0, 2e-15);
    }
}

TEST(level_lab_linear_angular_law_at_edge) {
    double cosine[] = {-1.0, 1.0};
    double pdf[] = {0.0, 1.0};
    double cdf[] = {0.0, 1.0};
    alea_nuc_angular_point_t point = {
        .type = ALEA_NUC_ANG_TABULAR, .interpolation = 2, .n_cosines = 2,
        .cosine = cosine, .pdf = pdf, .cdf = cdf,
    };
    const double bounds[] = {9.0, 4.0, 1.0};
    double row[33 * 2] = {0.0};
    row[0] = 0.125;
    ASSERT_EQ(alea_nuc_level_project(&point, 0.0, 2.0, bounds, 2, 32,
                                    3.0, row), ALEA_OK);
    ASSERT_EQ(row[0], 3.125);
    ASSERT_NEAR(row[2], 1.0, 2e-15);
    /* The angular density is (P0 + P1)/2. */
    for (size_t l = 2; l <= 32; l++) ASSERT_NEAR(row[2 * l], 0.0, 2e-15);
    for (size_t l = 0; l <= 32; l++) ASSERT_EQ(row[2 * l + 1], 0.0);

    /* This speed squares to just above the highest edge, even though
     * rounding the energy to double would put it on the edge. */
    const double near_bounds[] = {1.0 + 0x1p-51, 1.0};
    double outside = 0.0;
    ASSERT_EQ(alea_nuc_level_project(&point, 0.0, 1.0 + 0x1p-52, near_bounds, 1, 0,
                                    1.0, &outside), ALEA_OK);
    ASSERT_EQ(outside, 0.0);
}

TEST(level_zero_outgoing_speed) {
    const double bounds[] = {9.0, 4.0, 0.0};
    double row[3 * 2] = {0.0};
    ASSERT_EQ(alea_nuc_level_project(NULL, 2.0, 0.0, bounds, 2, 2,
                                    2.5, row), ALEA_OK);
    ASSERT_EQ(alea_nuc_level_project(NULL, 0.0, 0.0, bounds, 2, 2,
                                    1.5, row), ALEA_OK);
    for (size_t l = 0; l <= 2; l++) ASSERT_EQ(row[2 * l], 2.5);
    ASSERT_EQ(row[1], 1.5);
    ASSERT_NEAR(row[3], 0.0, 2e-15);
    ASSERT_NEAR(row[5], 0.0, 2e-15);

    double outside = 0.0;
    ASSERT_EQ(alea_nuc_level_project(NULL, 1.0, 0.0, bounds, 1, 0,
                                    1.0, &outside), ALEA_OK);
    ASSERT_EQ(outside, 0.0);
}

TEST(level_cm_atoms_at_group_edges) {
    double cosine[33];
    alea_nuc_angular_point_t point = {
        .type = ALEA_NUC_ANG_EQUIPROBABLE, .n_cosines = 33, .cosine = cosine,
    };
    const double bounds[] = {9.0, 5.0, 1.0, 0.0};
    const size_t expected_group[] = {1, 0, 0};
    const double expected_mu[] = {1.0, 2.0 / sqrt(5.0), 1.0};
    for (size_t j = 0; j < 3; j++) {
        for (size_t i = 0; i < 33; i++) cosine[i] = (double)j - 1.0;
        double row[2 * 3] = {0.0};
        ASSERT_EQ(alea_nuc_level_project(&point, 2.0, 1.0, bounds, 3, 1,
                                        1.0, row), ALEA_OK);
        for (size_t g = 0; g < 3; g++) {
            ASSERT_EQ(row[g], g == expected_group[j] ? 1.0 : 0.0);
            ASSERT_NEAR(row[3 + g], g == expected_group[j] ? expected_mu[j] : 0.0, 2e-15);
        }
    }

    /* The backward atom stops when the two speeds are equal. */
    for (size_t i = 0; i < 33; i++) cosine[i] = -1.0;
    double stopped[2] = {0.0};
    ASSERT_EQ(alea_nuc_level_project(&point, 1.0, 1.0, bounds + 2, 1, 1,
                                    1.0, stopped), ALEA_OK);
    ASSERT_EQ(stopped[0], 1.0);
    ASSERT_EQ(stopped[1], 1.0);
}

TEST(level_cm_atoms_resolve_a_small_boost_at_an_edge) {
    double cosine[33];
    for (size_t i = 0; i < 33; i++) cosine[i] = i < 17 ? -1.0 : 1.0;
    alea_nuc_angular_point_t point = {
        .type = ALEA_NUC_ANG_EQUIPROBABLE, .n_cosines = 33, .cosine = cosine,
    };
    const double bounds[] = {2.0, 1.0, 0.0};
    double row[2 * 2] = {0.0};
    ASSERT_EQ(alea_nuc_level_project(&point, 0x1p-70, 1.0, bounds, 2, 1,
                                    1.0, row), ALEA_OK);
    /* The continuous bin is split equally to double precision. */
    ASSERT_EQ(row[0], 15.5 / 32.0);
    ASSERT_EQ(row[1], 16.5 / 32.0);
    ASSERT_NEAR(row[2], 15.25 / 32.0, 2e-15);
    ASSERT_NEAR(row[3], -16.25 / 32.0, 2e-15);

    double clipped = 0.0;
    ASSERT_EQ(alea_nuc_level_project(&point, 0x1p-70, 1.0, bounds + 1, 1, 0,
                                    1.0, &clipped), ALEA_OK);
    ASSERT_EQ(clipped, 16.5 / 32.0);
}

TEST(level_cm_atom_just_below_transverse_edge) {
    double cosine[33];
    for (size_t i = 0; i < 33; i++) cosine[i] = -0x1p-70;
    alea_nuc_angular_point_t point = {
        .type = ALEA_NUC_ANG_EQUIPROBABLE, .n_cosines = 33, .cosine = cosine,
    };
    const double bounds[] = {4.0, 2.0, 0.0};
    double row[2] = {0.0};
    /* With equal unit speeds the energy is 2 + 2 mu. */
    ASSERT_EQ(alea_nuc_level_project(&point, 1.0, 1.0, bounds, 2, 0,
                                    1.0, row), ALEA_OK);
    ASSERT_EQ(row[0], 0.0);
    ASSERT_EQ(row[1], 1.0);
}

TEST(level_cm_atom_with_energy_within_roundoff_of_an_edge) {
    /* Exact arithmetic on the binary inputs puts the first atom above
     * its edge and the second below. */
    const struct {
        double translation, outgoing, mu, edge;
        size_t group;
    } cases[] = {
        {0x1.d67e5da2ef7b3p-9, 0x1.3c387154d8974p-7, 0x1.27253768ffbe8p-2,
         0x1.0833f1e87d760p-13, 0},
        {0x1.43e7368423beap+7, 0x1.37cc916c614dep+8, -0x1.0cd6bf609e138p-1,
         0x1.1312269b1fdd6p+16, 1},
    };
    double cosine[33];
    alea_nuc_angular_point_t point = {
        .type = ALEA_NUC_ANG_EQUIPROBABLE, .n_cosines = 33, .cosine = cosine,
    };
    for (size_t j = 0; j < sizeof(cases) / sizeof(cases[0]); j++) {
        for (size_t i = 0; i < 33; i++) cosine[i] = cases[j].mu;
        const double bounds[] = {4.0 * cases[j].edge, cases[j].edge, 0.0};
        double row[2] = {0.0};
        ASSERT_EQ(alea_nuc_level_project(&point, cases[j].translation, cases[j].outgoing,
                                        bounds, 2, 0, 1.0, row), ALEA_OK);
        ASSERT_EQ(row[cases[j].group], 1.0);
        ASSERT_EQ(row[1 - cases[j].group], 0.0);
    }
}

TEST(level_cm_atom_group_membership_at_extreme_scales) {
    const struct {
        double translation, outgoing, mu, edge;
        int side;
    } cases[] = {
        /* The backward speed is exactly 2^-11, so this is a tie. */
        {0x1.f3ed3e569da76p+41, 0x1.f3ed3e569da75p+41, -1.0, 0x1p-22, 0},
        /* The near-backward energy is just below the normal edge. */
        {0x1.020280cc08873p-484, 0x1.020280cc08873p-484, -0x1.fffffffffffffp-1,
         0x1.04090ba1852d5p-1020, -1},
        /* The large square cancels the edge, leaving only tiny terms. */
        {1.0, 0x1p-1074, 0.0, 1.0, 1},
        {1.0, 0x1p-1074, -1.0, 1.0, -1},
        {0x1p-537, 0x1p-1074, 0.0, 0x1p-1074, 1},
        /* Both individual squares overflow binary64, but the atom stops. */
        {0x1p+1023, 0x1p+1023, -1.0, 0x1p-1074, -1},
    };
    double cosine[33];
    alea_nuc_angular_point_t point = {
        .type = ALEA_NUC_ANG_EQUIPROBABLE, .n_cosines = 33, .cosine = cosine,
    };
    for (size_t j = 0; j < sizeof(cases) / sizeof(cases[0]); j++) {
        for (size_t i = 0; i < 33; i++) cosine[i] = cases[j].mu;
        const double bounds[] = {4.0 * cases[j].edge, cases[j].edge, 0.0};
        const size_t group = cases[j].side < 0 ? 1 : 0;
        double row[2] = {0.0};
        ASSERT_EQ(alea_nuc_level_project(&point, cases[j].translation, cases[j].outgoing,
                                        bounds, 2, 0, 1.0, row), ALEA_OK);
        ASSERT(row[group] == 1.0 && row[1 - group] == 0.0);

        /* The same edge, when used as the upper cutoff, includes a tie. */
        double clipped = 0.0;
        ASSERT_EQ(alea_nuc_level_project(&point, cases[j].translation, cases[j].outgoing,
                                        bounds + 1, 1, 0, 1.0, &clipped), ALEA_OK);
        ASSERT(clipped == (cases[j].side <= 0 ? 1.0 : 0.0));
    }
}

TEST_MAIN()
