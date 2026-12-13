// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "nucdata/nuclear_internal.h"

TEST(production_yield_uses_signed_tyr_and_region_interpolation) {
    /* DLW begins at word 2, TYR 102 points one word beyond it. */
    double data[] = {99, 99, 2, 2, 3, 1, 5, 3, 1, 2, 8, 3, 0.5, 2};
    alea_nuc_reaction_t reaction = {.mt = 5, .ty = -102};
    alea_nuc_nuclide_t nuc = {.reactions = &reaction, .n_reactions = 1};
    nuc.raw.xss = data;
    nuc.raw.xss_length = sizeof(data)/sizeof(data[0]);
    nuc.raw.jxs[10] = 2;
    const double cases[][3] = {
        {0.5, 3, 1}, {1.5, 3, 2}, {2, 0.5, 4}, {3, 0.75, 4},
        {4, 1, 8}, {6, 1.5, 8}, {8, 2, INFINITY}, {9, 2, INFINITY}
    };
    for (size_t i = 0; i < sizeof(cases)/sizeof(cases[0]); ++i) {
        double y, next;
        ASSERT_EQ(alea_nuc_mg_yield(&nuc, &reaction, cases[i][0], &y, &next), ALEA_OK);
        ASSERT_NEAR(y, cases[i][1], 1e-14);
        ASSERT_NEAR(y, alea_nuc_reaction_yield(&nuc, 5, cases[i][0]), 1e-14);
        if (isfinite(cases[i][2])) ASSERT_NEAR(next, cases[i][2], 1e-14);
        else ASSERT(next == INFINITY);
    }
    reaction.ty = -4;
    double y, next;
    ASSERT_EQ(alea_nuc_mg_yield(&nuc, &reaction, 1, &y, &next), ALEA_OK);
    ASSERT_EQ(y, 4);
    ASSERT(next == INFINITY);
}

TEST(production_yield_invalid_tables_do_not_fall_back_to_one) {
    double data[] = {1, 2, 2, 2, 1, 2, 1, 3};
    alea_nuc_reaction_t reaction = {.mt = 5, .ty = 101};
    alea_nuc_nuclide_t nuc = {0};
    nuc.raw.xss = data;
    nuc.raw.jxs[10] = 1;
    double y;
    for (int n = 0; n < 8; ++n) {
        nuc.raw.xss_length = n;
        ASSERT(alea_nuc_mg_yield(&nuc, &reaction, 2, &y, NULL) != ALEA_OK);
    }
    nuc.raw.xss_length = 8;
    const double invalid[] = {NAN, 1, 6, 2.5, -1, 1, -0.5, INFINITY};
    for (int i = 0; i < 8; ++i) {
        double original = data[i];
        data[i] = invalid[i];
        ASSERT(alea_nuc_mg_yield(&nuc, &reaction, 2, &y, NULL) != ALEA_OK);
        data[i] = original;
    }
    int codes[] = {INT_MIN, 19, 100, INT_MAX};
    for (int i = 0; i < 4; ++i) {
        reaction.ty = codes[i];
        ASSERT(alea_nuc_mg_yield(&nuc, &reaction, 2, &y, NULL) != ALEA_OK);
    }
    ASSERT_FALSE(nuc.raw.decode_error);
}

static double uniform_weight(double energy, void* context) {
    (void)energy;
    (void)context;
    return 1;
}

TEST(production_integrates_fractional_yield_before_group_averaging) {
    double bounds[] = {4, 0}, energies[] = {0, 4};
    double xs[] = {1, 1}, zero[] = {0, 0};
    double data[] = {0, 2, 0, 4, 0.25, 2.25};
    alea_nuc_energy_dist_t law = {.law = ALEA_NUC_ELAW_LEVEL, .level_Q = 0.5};
    alea_nuc_reaction_t reaction = {.mt = 5, .ty = 101, .n_energies = 2,
        .threshold_index = 1, .xs = xs, .energy = &law};
    alea_nuc_nuclide_t nuc = {.particle = ALEA_NUC_PARTICLE_NEUTRON, .awr = 12,
        .n_reactions = 1, .reactions = &reaction, .n_energies = 2,
        .energy = energies, .sigma_total = xs, .sigma_elastic = zero};
    nuc.raw.xss = data;
    nuc.raw.xss_length = 6;
    nuc.raw.jxs[10] = 1;
    const alea_nuc_nuclide_t* table = &nuc;
    const alea_nuc_multigroup_t grid = {.n_groups = 1, .bounds = bounds,
        .spectrum = uniform_weight};
    double density = 1, total, transfer, excess;
    ASSERT_EQ(alea_nuc_mg_production_material(&grid, &table, &density, 1, 0, 1,
        1, 17, &total, &transfer, &excess), ALEA_OK);
    /* Y(E) = 0.25 + E/2 crosses unity at 1.5 MeV. The excess is the
     * positive triangle of area 2.5 * 1.25 / 2 divided by the fluence. */
    ASSERT_NEAR(total, 1, 1e-14);
    ASSERT_NEAR(transfer, 1.25, 1e-14);
    ASSERT_NEAR(excess, 0.390625, 1e-14);
    ASSERT_NEAR(total + excess - transfer, 0.140625, 1e-14);
}

TEST_MAIN()
