// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "nucdata/nuclear_internal.h"

#include <math.h>
#include <string.h>

static double energy[] = {0, 2, 4, 6};
static double zero_xs[4];
static double one_xs[] = {1, 1, 1, 1};
static double two_xs[] = {2, 2, 2, 2};
static const alea_nuc_nuclide_t hydrogen = {
    .particle = ALEA_NUC_PARTICLE_NEUTRON, .awr = 1,
    .n_energies = 4, .energy = energy, .sigma_total = two_xs, .sigma_elastic = one_xs
};
static const alea_nuc_nuclide_t scatterer = {
    .particle = ALEA_NUC_PARTICLE_NEUTRON, .awr = 3,
    .n_energies = 4, .energy = energy, .sigma_total = two_xs, .sigma_elastic = zero_xs
};

static double rising_spectrum(double incident, void* context) {
    (void)context;
    return incident;
}

TEST(production_material_balance_and_outgoing_cutoff) {
    enum { order = 1, groups = 3, entries = (order + 1) * groups * groups };
    double bounds[] = {6, 4, 2, 0};
    alea_nuc_multigroup_t grid = {.bounds = bounds, .spectrum = rising_spectrum};
    double total_xs[] = {1, 1, 1, 7};
    double two_neutron_xs[] = {0, 2}, three_neutron_xs[] = {0, 4};
    alea_nuc_energy_dist_t lab_level = {.law = ALEA_NUC_ELAW_LEVEL, .level_Q = 0.5};

    /* A sampled CM line at zero outgoing speed gives E_lab = E_in/16
     * and mu_lab = 1 for every draw on the AWR=3 target. */
    double incident[] = {4}, line[] = {0}, probability[] = {1};
    int interpolation[] = {0}, n_discrete[] = {1}, n_out[] = {1};
    double* lines[] = {line}, *pdf[] = {probability}, *cdf[] = {probability};
    alea_nuc_energy_dist_t cm_line = {
        .law = ALEA_NUC_ELAW_CONT_TABULAR,
        .tab = {.n_ein = 1, .ein = incident, .interpolation = interpolation,
                .n_discrete = n_discrete, .n_eout = n_out, .eout = lines,
                .pdf = pdf, .cdf = cdf}
    };
    alea_nuc_reaction_t reactions[] = {
        {.mt = 16, .ty = 2, .threshold_index = 3, .n_energies = 2,
         .xs = two_neutron_xs, .energy = &lab_level},
        {.mt = 17, .ty = -3, .center_of_mass = true, .threshold_index = 3,
         .n_energies = 2, .xs = three_neutron_xs, .energy = &cm_line},
        {.mt = 102, .threshold_index = 1, .n_energies = 4, .xs = one_xs}
    };
    alea_nuc_nuclide_t target = scatterer;
    target.sigma_total = total_xs;
    target.n_reactions = 3;
    target.reactions = reactions;
    const alea_nuc_nuclide_t* tables[] = {&hydrogen, &target};
    const double density[] = {0.125, 0.25};

    /* On [4,6], the fluence is 10 and the cross sections E-4 and
     * 2(E-4) average to 16/15 and 32/15 barns under fluence E. */
    const double two = density[1] * 16 / 15;
    const double three = density[1] * 32 / 15;
    const double absorption = density[0] + density[1];
    const double expected_total[groups] = {density[0] + absorption + two + three,
                                          density[0] + absorption, density[0] + absorption};
    for (int n = groups; n >= groups-1; --n) {
        grid.n_groups = n;
        double elastic_total[groups], elastic[entries];
        double total[groups], transfer[entries], excess[groups];
        ASSERT_EQ(alea_nuc_mg_elastic_material(&grid, tables, density, 2, order,
                      2, elastic_total, elastic), ALEA_OK);
        ASSERT_EQ(alea_nuc_mg_production_material(&grid, tables, density, 2, order,
                      2, 7, 42, total, transfer, excess), ALEA_OK);
        double expected[entries] = {[1] = 2 * two};
        if (n == groups) {
            expected[2] = 3 * three;
            expected[n*n+2] = 3 * three;
        }
        for (int g = 0; g < n; ++g) {
            ASSERT(isfinite(total[g]) && isfinite(excess[g]));
            ASSERT_NEAR(total[g], expected_total[g], 1e-12);
            ASSERT_NEAR(total[g], elastic_total[g], 1e-12);
            ASSERT_NEAR(excess[g], g == 0 ? two + 2 * three : 0, 1e-12);
        }
        for (int i = 0; i < (order+1)*n*n; ++i) {
            ASSERT(isfinite(transfer[i]));
            ASSERT_NEAR(transfer[i], elastic[i] + expected[i], 1e-12);
        }
        double retained = 0, elastic_retained = 0;
        for (int h = 0; h < n; ++h) {
            retained += transfer[h];
            elastic_retained += elastic[h];
        }
        double leakage = density[0] - elastic_retained + (n == groups ? 0 : 3 * three);
        ASSERT_NEAR(retained + leakage + absorption, total[0] + excess[0], 1e-12);
    }
}

TEST(production_material_uses_aggregates_only_without_active_partials) {
    double bounds[] = {6, 0};
    const alea_nuc_multigroup_t grid = {
        .n_groups = 1, .bounds = bounds, .spectrum = rising_spectrum
    };
    alea_nuc_energy_dist_t level = {.law = ALEA_NUC_ELAW_LEVEL, .level_Q = 0.5};
    alea_nuc_reaction_t reactions[] = {
        {.mt = 4, .threshold_index = 1, .n_energies = 4, .xs = one_xs},
        {.mt = 16, .threshold_index = 1, .n_energies = 4, .xs = one_xs},
        {.mt = 51, .ty = 1, .threshold_index = 1, .n_energies = 4,
         .xs = one_xs, .energy = &level},
        {.mt = 891, .ty = 2, .threshold_index = 1, .n_energies = 4,
         .xs = one_xs, .energy = &level},
        {.mt = 201, .ty = 99, .threshold_index = 1, .n_energies = 4, .xs = two_xs},
        {.mt = 18, .ty = 19, .threshold_index = 1, .n_energies = 4, .xs = zero_xs}
    };
    alea_nuc_nuclide_t target = scatterer;
    target.n_reactions = sizeof(reactions) / sizeof(*reactions);
    target.reactions = reactions;
    const alea_nuc_nuclide_t* table = &target;
    const double density = 0.25;
    double total, transfer, excess;

    ASSERT_EQ(alea_nuc_mg_production_material(&grid, &table, &density, 1, 0,
                  1, 1, 42, &total, &transfer, &excess), ALEA_OK);
    ASSERT_NEAR(total, 2 * density, 1e-12);
    ASSERT_NEAR(transfer, 3 * density, 1e-12);
    ASSERT_NEAR(excess, density, 1e-12);

    /* Zero cross sections make the partials inactive, even with no laws. */
    reactions[2].xs = reactions[3].xs = zero_xs;
    reactions[2].energy = reactions[3].energy = NULL;
    reactions[0].energy = reactions[1].energy = &level;
    reactions[0].ty = 1;
    reactions[1].ty = 2;
    ASSERT_EQ(alea_nuc_mg_production_material(&grid, &table, &density, 1, 0,
                  1, 1, 42, &total, &transfer, &excess), ALEA_OK);
    ASSERT_NEAR(total, 2 * density, 1e-12);
    ASSERT_NEAR(transfer, 3 * density, 1e-12);
    ASSERT_NEAR(excess, density, 1e-12);
}

TEST(production_material_rejection_preserves_all_outputs) {
    enum { groups = 2, order = 1, entries = (order + 1) * groups * groups };
    double bounds[] = {6, 4, 0};
    const alea_nuc_multigroup_t grid = {
        .n_groups = groups, .bounds = bounds, .spectrum = rising_spectrum
    };
    alea_nuc_energy_dist_t level = {.law = ALEA_NUC_ELAW_LEVEL, .level_Q = 0.5};
    alea_nuc_energy_dist_t bad_level = level;
    bad_level.level_Q = NAN;
    const struct {
        int mt, ty, threshold;
        alea_nuc_energy_dist_t* distribution;
        alea_error_t expected;
    } cases[] = {
        {18, 19, 1, &level, ALEA_ERR_UNSUPPORTED},
        {38, 0, 1, NULL, ALEA_ERR_UNSUPPORTED},
        {17, 5, 1, &level, ALEA_ERR_UNSUPPORTED},
        {16, 0, 1, NULL, ALEA_ERR_INVALID_ARG},
        {17, 0, 1, NULL, ALEA_ERR_INVALID_ARG},
        {37, 0, 1, NULL, ALEA_ERR_INVALID_ARG},
        {4, 0, 1, NULL, ALEA_ERR_INVALID_ARG},
        {91, 0, 1, NULL, ALEA_ERR_INVALID_ARG},
        {875, 0, 1, NULL, ALEA_ERR_INVALID_ARG},
        {17, 3, 0, &level, ALEA_ERR_INVALID_ARG},
        {17, 3, 1, NULL, ALEA_ERR_UNSUPPORTED},
        {17, 3, 1, &bad_level, ALEA_ERR_INVALID_ARG}
    };
    alea_nuc_reaction_t reaction;
    alea_nuc_nuclide_t target = scatterer;
    target.n_reactions = 1;
    target.reactions = &reaction;
    const alea_nuc_nuclide_t* tables[] = {&hydrogen, &target};
    const double densities[] = {0.125, 0.25};
    const double original_total[groups] = {-1, -2};
    const double original_transfer[entries] = {-3, -4, -5, -6, -7, -8, -9, -10};
    const double original_excess[groups] = {-11, -12};
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        reaction = (alea_nuc_reaction_t) {
            .mt = cases[i].mt, .ty = cases[i].ty, .threshold_index = cases[i].threshold,
            .n_energies = 4, .xs = one_xs, .energy = cases[i].distribution
        };
        double total[groups], transfer[entries], excess[groups];
        memcpy(total, original_total, sizeof(total));
        memcpy(transfer, original_transfer, sizeof(transfer));
        memcpy(excess, original_excess, sizeof(excess));
        ASSERT_EQ(alea_nuc_mg_production_material(&grid, tables, densities, 2, order,
                      2, 1, 42, total, transfer, excess), cases[i].expected);
        ASSERT(memcmp(total, original_total, sizeof(total)) == 0);
        ASSERT(memcmp(transfer, original_transfer, sizeof(transfer)) == 0);
        ASSERT(memcmp(excess, original_excess, sizeof(excess)) == 0);
        ASSERT_EQ(alea_nuc_mg_production_refined(&grid, tables, densities, 2, order,
                      2, 1, 42, 1, 7, total, transfer, excess), cases[i].expected);
        ASSERT(memcmp(total, original_total, sizeof(total)) == 0);
        ASSERT(memcmp(transfer, original_transfer, sizeof(transfer)) == 0);
        ASSERT(memcmp(excess, original_excess, sizeof(excess)) == 0);
        ASSERT_EQ(alea_nuc_mg_production_first_row(&grid, &target, densities[1], order,
                      2, 1, 42, total, transfer, excess), cases[i].expected);
        ASSERT(memcmp(total, original_total, sizeof(total)) == 0);
        ASSERT(memcmp(transfer, original_transfer, sizeof(transfer)) == 0);
        ASSERT(memcmp(excess, original_excess, sizeof(excess)) == 0);
    }
}

TEST(production_first_row_matches_seeded_full_collapse) {
    enum { groups = 3, order = 3, entries = (order + 1) * groups * groups };
    double bounds[] = {6, 4, 2, 0};
    const alea_nuc_multigroup_t grid = {
        .n_groups = groups, .bounds = bounds, .spectrum = rising_spectrum
    };
    double incident[] = {4}, outgoing[] = {0.5, 3.5};
    double pdf[] = {1.0 / 3.0, 1.0 / 3.0}, cdf[] = {0, 1};
    int interpolation[] = {2}, n_discrete[] = {0}, n_out[] = {2};
    double* outgoing_tables[] = {outgoing}, *pdf_tables[] = {pdf}, *cdf_tables[] = {cdf};
    alea_nuc_energy_dist_t continuum = {
        .law = ALEA_NUC_ELAW_CONT_TABULAR,
        .tab = {.n_ein = 1, .ein = incident, .interpolation = interpolation,
                .n_discrete = n_discrete, .n_eout = n_out, .eout = outgoing_tables,
                .pdf = pdf_tables, .cdf = cdf_tables}
    };
    alea_nuc_reaction_t reaction = {
        .mt = 16, .ty = 2, .threshold_index = 1, .n_energies = 4,
        .xs = one_xs, .energy = &continuum
    };
    alea_nuc_nuclide_t target = hydrogen;
    target.n_reactions = 1;
    target.reactions = &reaction;
    const alea_nuc_nuclide_t* table = &target;
    const double density = 0.125;
    const uint64_t seeds[] = {4101, 4109};
    double first_transfer[2][entries];
    for (size_t i = 0; i < sizeof(seeds) / sizeof(*seeds); ++i) {
        double total[groups], transfer[entries], excess[groups];
        double row_total[groups], row_excess[groups];
        double window_total[groups], window_transfer[entries], window_excess[groups];
        ASSERT_EQ(alea_nuc_mg_production_material(&grid, &table, &density, 1, order,
                      2, 7, seeds[i], total, transfer, excess), ALEA_OK);
        ASSERT_EQ(alea_nuc_mg_production_first_row(&grid, table, density, order,
                      2, 7, seeds[i], row_total, first_transfer[i], row_excess), ALEA_OK);
        ASSERT_EQ(alea_nuc_mg_production_window(&grid, bounds[1], bounds[0], table,
                      density, order, 2, 7, seeds[i],
                      window_total, window_transfer, window_excess), ALEA_OK);
        ASSERT(memcmp(window_total, row_total, sizeof(window_total)) == 0);
        ASSERT(memcmp(window_transfer, first_transfer[i], sizeof(window_transfer)) == 0);
        ASSERT(memcmp(window_excess, row_excess, sizeof(window_excess)) == 0);
        ASSERT(row_total[0] == total[0] && row_excess[0] == excess[0] && excess[0] > 0);
        for (size_t g = 1; g < groups; ++g) {
            ASSERT(total[g] > 0);
            ASSERT(row_total[g] == 0 && row_excess[g] == 0);
        }
        for (size_t l = 0; l <= order; ++l) {
            const size_t plane = l * groups * groups;
            ASSERT(memcmp(transfer + plane, first_transfer[i] + plane,
                          groups * sizeof(double)) == 0);
            for (size_t j = groups; j < groups * groups; ++j)
                ASSERT(first_transfer[i][plane + j] == 0);
        }
    }
    ASSERT(memcmp(first_transfer[0], first_transfer[1], sizeof(first_transfer[0])) != 0);
}

TEST(production_window_normalizes_incident_spectrum_and_keeps_outgoing_grid) {
    enum { groups = 3, order = 1, entries = (order + 1) * groups * groups };
    double bounds[] = {6, 4, 2, 0};
    const alea_nuc_multigroup_t grid = {
        .n_groups = groups, .bounds = bounds, .spectrum = rising_spectrum
    };
    double total_xs[] = {1, 1, 1, 3}, reaction_xs[] = {0, 2};
    alea_nuc_energy_dist_t level = {.law = ALEA_NUC_ELAW_LEVEL, .level_Q = 0.8};
    alea_nuc_reaction_t reaction = {
        .mt = 16, .ty = 2, .threshold_index = 3, .n_energies = 2,
        .xs = reaction_xs, .energy = &level
    };
    alea_nuc_nuclide_t target = scatterer;
    target.sigma_total = total_xs;
    target.n_reactions = 1;
    target.reactions = &reaction;
    const double density = 0.25;
    double total[groups], transfer[entries], excess[groups];
    ASSERT_EQ(alea_nuc_mg_production_window(&grid, 4.5, 5.5, &target, density,
                  order, 2, 7, 42, total, transfer, excess), ALEA_OK);

    /* With phi(E) = E and xs(E) = E - 4, the window fluence is 5.
     * The outgoing line 0.8 E crosses 4 MeV at E = 5 MeV. The integrals
     * of phi * xs below and above this split are 43/24 and 79/24. */
    const double expected[entries] = {2 * density * 79 / 120, 2 * density * 43 / 120};
    ASSERT(isfinite(total[0]) && isfinite(excess[0]));
    ASSERT_NEAR(total[0], density * (1 + 61.0 / 60), 1e-12);
    ASSERT_NEAR(excess[0], density * 61 / 60, 1e-12);
    for (size_t g = 1; g < groups; ++g)
        ASSERT(total[g] == 0 && excess[g] == 0);
    for (size_t i = 0; i < entries; ++i) {
        ASSERT(isfinite(transfer[i]));
        ASSERT_NEAR(transfer[i], expected[i], 1e-12);
    }
}

TEST(production_window_rejection_preserves_all_outputs) {
    enum { groups = 2, order = 1, entries = (order + 1) * groups * groups };
    double bounds[] = {6, 4, 0};
    const alea_nuc_multigroup_t grid = {
        .n_groups = groups, .bounds = bounds, .spectrum = rising_spectrum
    };
    const double windows[][2] = {
        {NAN, 5}, {5, NAN}, {-INFINITY, 5}, {5, INFINITY},
        {5, 5}, {5.5, 5}, {3.5, 5}, {5, 6.5}, {2, 4}
    };
    const double original_total[groups] = {-1, -2};
    const double original_transfer[entries] = {-3, -4, -5, -6, -7, -8, -9, -10};
    const double original_excess[groups] = {-11, -12};
    for (size_t i = 0; i < sizeof(windows) / sizeof(windows[0]); ++i) {
        double total[groups], transfer[entries], excess[groups];
        memcpy(total, original_total, sizeof(total));
        memcpy(transfer, original_transfer, sizeof(transfer));
        memcpy(excess, original_excess, sizeof(excess));
        ASSERT_EQ(alea_nuc_mg_production_window(&grid, windows[i][0], windows[i][1],
                      &hydrogen, 0.125, order, 2, 7, 42, total, transfer, excess),
                  ALEA_ERR_INVALID_ARG);
        ASSERT(memcmp(total, original_total, sizeof(total)) == 0);
        ASSERT(memcmp(transfer, original_transfer, sizeof(transfer)) == 0);
        ASSERT(memcmp(excess, original_excess, sizeof(excess)) == 0);
    }
}

TEST(production_refined_matches_seeded_full_runs_by_incident_group) {
    enum { groups = 3, order = 3, entries = (order + 1) * groups * groups };
    double bounds[] = {6, 4, 2, 0};
    const alea_nuc_multigroup_t grid = {
        .n_groups = groups, .bounds = bounds, .spectrum = rising_spectrum
    };
    double incident[] = {4}, outgoing[] = {0.5, 3.5};
    double pdf[] = {0.5, 0.5}, cdf[] = {0.5, 1};
    int interpolation[] = {0}, n_discrete[] = {2}, n_out[] = {2};
    double* outgoing_tables[] = {outgoing}, *pdf_tables[] = {pdf}, *cdf_tables[] = {cdf};
    alea_nuc_energy_dist_t sampled = {
        .law = ALEA_NUC_ELAW_CONT_TABULAR,
        .tab = {.n_ein = 1, .ein = incident, .interpolation = interpolation,
                .n_discrete = n_discrete, .n_eout = n_out, .eout = outgoing_tables,
                .pdf = pdf_tables, .cdf = cdf_tables}
    };
    alea_nuc_reaction_t reactions[] = {
        {.mt = 16, .ty = 2, .threshold_index = 1, .n_energies = 4,
         .xs = one_xs, .energy = &sampled},
        {.mt = 17, .ty = 3, .threshold_index = 1, .n_energies = 4,
         .xs = one_xs, .energy = &sampled}
    };
    alea_nuc_nuclide_t first = hydrogen, second = scatterer;
    first.n_reactions = 1;
    first.reactions = reactions;
    second.n_reactions = 2;
    second.reactions = reactions;
    const alea_nuc_nuclide_t* tables[] = {&first, &second};
    const double densities[] = {0.125, 0.25};
    const size_t base_samples = 1, refined_samples = 7;
    const uint64_t seed = 4101;
    double base_total[groups], base_transfer[entries], base_excess[groups];
    double refined_total[groups], refined_transfer[entries], refined_excess[groups];
    ASSERT_EQ(alea_nuc_mg_production_material(&grid, tables, densities, 2, order, 2,
                  base_samples, seed, base_total, base_transfer, base_excess), ALEA_OK);
    ASSERT_EQ(alea_nuc_mg_production_material(&grid, tables, densities, 2, order, 2,
                  refined_samples, seed, refined_total, refined_transfer, refined_excess), ALEA_OK);

    for (size_t g = 0; g < groups; ++g) {
        double total[groups], transfer[entries], excess[groups];
        ASSERT_EQ(alea_nuc_mg_production_refined(&grid, tables, densities, 2, order, 2,
                      base_samples, seed, g, refined_samples, total, transfer, excess), ALEA_OK);
        ASSERT(memcmp(total, base_total, sizeof(total)) == 0);
        ASSERT(memcmp(total, refined_total, sizeof(total)) == 0);
        ASSERT(memcmp(excess, base_excess, sizeof(excess)) == 0);
        ASSERT(memcmp(excess, refined_excess, sizeof(excess)) == 0);
        ASSERT(memcmp(base_transfer + g * groups, refined_transfer + g * groups,
                      groups * sizeof(double)) != 0);
        for (size_t l = 0; l <= order; ++l) {
            for (size_t j = 0; j < groups; ++j) {
                size_t start = (l * groups + j) * groups;
                const double* expected = j == g ? refined_transfer : base_transfer;
                ASSERT(memcmp(transfer + start, expected + start, groups * sizeof(double)) == 0);
            }
        }
    }
}

TEST(production_refined_rejection_preserves_all_outputs) {
    enum { groups = 2, order = 1, entries = (order + 1) * groups * groups };
    double bounds[] = {6, 4, 0};
    const alea_nuc_multigroup_t grid = {
        .n_groups = groups, .bounds = bounds, .spectrum = rising_spectrum
    };
    const alea_nuc_nuclide_t* table = &hydrogen;
    const double density = 0.125;
    const struct { size_t group, samples; } cases[] = {
        {groups, 7}, {SIZE_MAX, 7}, {0, 0},
#if SIZE_MAX > UINT32_MAX
        {0, (size_t)UINT32_MAX + 1},
#endif
    };
    const double original_total[groups] = {-1, -2};
    const double original_transfer[entries] = {-3, -4, -5, -6, -7, -8, -9, -10};
    const double original_excess[groups] = {-11, -12};
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        double total[groups], transfer[entries], excess[groups];
        memcpy(total, original_total, sizeof(total));
        memcpy(transfer, original_transfer, sizeof(transfer));
        memcpy(excess, original_excess, sizeof(excess));
        ASSERT_EQ(alea_nuc_mg_production_refined(&grid, &table, &density, 1, order, 2,
                      1, 42, cases[i].group, cases[i].samples, total, transfer, excess),
                  ALEA_ERR_INVALID_ARG);
        ASSERT(memcmp(total, original_total, sizeof(total)) == 0);
        ASSERT(memcmp(transfer, original_transfer, sizeof(transfer)) == 0);
        ASSERT(memcmp(excess, original_excess, sizeof(excess)) == 0);
    }
}

TEST_MAIN()
