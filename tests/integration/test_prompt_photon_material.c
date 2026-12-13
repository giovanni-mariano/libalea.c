// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_nucdata.h"

#include <math.h>
#include <string.h>

enum { n_energies = 4, order = 2 };
static const double tolerance = 1e-12;
static double energy[n_energies] = {1, 3, 5, 7};
static double capture_xs[n_energies] = {1, 3, 5, 7};
static double elastic_xs[n_energies] = {1, 1, 1, 1};
static double total_xs[n_energies] = {2, 4, 6, 8};
static alea_nuc_reaction_t capture = {
    .mt = 102, .threshold_index = 1, .n_energies = n_energies, .xs = capture_xs
};
static const alea_nuc_nuclide_t neutron_table = {
    .particle = ALEA_NUC_PARTICLE_NEUTRON, .awr = 3,
    .n_energies = n_energies, .energy = energy, .sigma_total = total_xs,
    .sigma_elastic = elastic_xs, .sigma_abs = capture_xs,
    .n_reactions = 1, .reactions = &capture
};
static double direct_two_barns[n_energies] = {2, 2, 2, 2};
static double forward_cosines[] = {0, 1}, forward_pdf[] = {1, 1}, forward_cdf[] = {0, 1};
static alea_nuc_angular_point_t forward_point = {
    .type = ALEA_NUC_ANG_TABULAR, .interpolation = 1, .n_cosines = 2,
    .cosine = forward_cosines, .pdf = forward_pdf, .cdf = forward_cdf
};
static alea_nuc_angular_dist_t forward_hemisphere = {
    .n_energies = 1, .energy = energy, .data = &forward_point
};

static alea_nuc_energy_dist_t fixed_line(double photon_energy) {
    return (alea_nuc_energy_dist_t) {
        .law = ALEA_NUC_ELAW_DISCRETE_PHOTON, .discrete_photon_primary = 1,
        .discrete_photon_energy = photon_energy, .discrete_photon_awr = 3
    };
}

static alea_nuc_photon_production_t direct_channel(alea_nuc_energy_dist_t* spectrum) {
    return (alea_nuc_photon_production_t) {
        .mt = 102001, .parent_mt = 102, .mf = 13, .production_xs = true,
        .threshold_index = 1, .n_energies = n_energies, .values = direct_two_barns,
        .spectrum = spectrum
    };
}

static double flat_spectrum(double incident, void* context) {
    (void)incident;
    (void)context;
    return 1;
}

static double rising_spectrum(double incident, void* context) {
    (void)context;
    return incident;
}

static double invalid_spectrum(double incident, void* context) {
    (void)context;
    return incident < 3 ? NAN : 1;
}

TEST(prompt_photon_material_mixes_channels_on_unequal_grids) {
    enum { neutrons = 2, photons = 3, entries = (order + 1) * neutrons * photons };
    double neutron_bounds[] = {7, 3, 1}, photon_bounds[] = {4, 3, 2, 1};
    const alea_nuc_multigroup_t neutron_grid = {
        .n_groups = neutrons, .bounds = neutron_bounds, .spectrum = rising_spectrum
    };
    const alea_nuc_multigroup_t photon_grid = {
        .n_groups = photons, .bounds = photon_bounds, .spectrum = invalid_spectrum
    };
    alea_nuc_energy_dist_t top = fixed_line(4), middle = fixed_line(2);
    alea_nuc_energy_dist_t bottom = fixed_line(1), upper = fixed_line(3);
    alea_nuc_energy_dist_t below_cutoff = fixed_line(0.5);
    double threshold_xs[] = {0, 2, 2}, two_neutron_xs[] = {0, 2, 4};
    double combined_total[] = {2, 4, 8, 12};
    double capture_yield[] = {2, 2}, two_neutron_yield[] = {0.5, 3.5};
    double yield_energy[] = {1, 7};
    alea_nuc_energy_dist_t secondary_neutron = {
        .law = ALEA_NUC_ELAW_LEVEL, .level_A = 3, .level_Q = 0.25
    };
    alea_nuc_reaction_t reactions[] = {
        capture,
        {.mt = 16, .ty = 2, .q_value = -2.25, .threshold_index = 2,
         .n_energies = 3, .xs = two_neutron_xs, .energy = &secondary_neutron}
    };
    alea_nuc_photon_production_t first_channels[] = {
        {.mt = 102001, .parent_mt = 102, .mf = 13, .production_xs = true,
         .threshold_index = 2, .n_energies = 3, .values = threshold_xs, .spectrum = &top},
        {.mt = 102002, .parent_mt = 102, .mf = 12, .n_energies = 2,
         .energy = yield_energy, .values = capture_yield, .angular = &forward_hemisphere,
         .spectrum = &middle},
        {.mt = 16001, .parent_mt = 16, .mf = 16, .n_energies = 2,
         .energy = yield_energy, .values = two_neutron_yield, .spectrum = &bottom}
    };
    alea_nuc_photon_production_t second_channels[] = {
        direct_channel(&upper), direct_channel(&below_cutoff)
    };
    second_channels[1].mt = 102002;
    alea_nuc_nuclide_t first = neutron_table, second = neutron_table;
    first.sigma_total = combined_total;
    first.n_reactions = 2;
    first.reactions = reactions;
    first.n_photon_productions = 3;
    first.photon_productions = first_channels;
    second.n_photon_productions = 2;
    second.photon_productions = second_channels;
    const alea_nuc_nuclide_t* tables[] = {&first, &second};
    const double density[] = {0.125, 0.25}; /* atoms/(barn cm) */
    double production[neutrons], transfer[entries];

    ASSERT_EQ(alea_nuc_mg_prompt_photon_material(&neutron_grid, &photon_grid,
                  tables, density, 2, order, 1, 1, 42, production, transfer), ALEA_OK);

    /* Fluence E gives group integrals 20 and 4. In the fast group, the
     * threshold MF13 channel averages 49/30 barns, 2E (MF12) averages
     * 158/15, and E(E-3)/2 (MF16) averages 33/5. In the slow group only
     * MF12 contributes from the first table, with 13/3 barns. The MF12
     * cosine is uniform on [0,1], giving mean P1 = 1/2 and mean P2 = 0. */
    const double retained_second = 2 * density[1];
    const double leakage = 2 * density[1];
    const double fast_capture = density[0] * 158 / 15, slow_capture = density[0] * 13 / 3;
    const double expected[order + 1][neutrons][photons] = {
        [0] = {{density[0] * 49 / 30 + retained_second, fast_capture, density[0] * 33 / 5},
               {retained_second, slow_capture, 0}},
        [1] = {{0, fast_capture / 2, 0}, {0, slow_capture / 2, 0}}
    };
    for (size_t g = 0; g < neutrons; ++g) {
        ASSERT(isfinite(production[g]));
        double retained = 0;
        for (size_t p = 0; p < photons; ++p) {
            retained += expected[0][g][p];
            for (size_t l = 0; l <= order; ++l) {
                double moment = transfer[(l * neutrons + g) * photons + p];
                ASSERT(isfinite(moment));
                ASSERT_NEAR(moment, expected[l][g][p], tolerance);
            }
        }
        ASSERT_NEAR(production[g], retained + leakage, tolerance);
    }
}

TEST(prompt_photon_material_splits_primary_line_at_interior_crossing) {
    enum { photons = 2, entries = (order + 1) * photons };
    double neutron_bounds[] = {7, 3}, photon_bounds[] = {6, 3.875, 1};
    const alea_nuc_multigroup_t neutron_grid = {
        .n_groups = 1, .bounds = neutron_bounds, .spectrum = flat_spectrum
    };
    const alea_nuc_multigroup_t photon_grid = {.n_groups = photons, .bounds = photon_bounds};
    alea_nuc_energy_dist_t primary = fixed_line(0.5);
    primary.discrete_photon_primary = 2;
    double angular_energy[] = {3, 7};
    double backward[] = {-1, -0.5}, forward[] = {0.5, 1};
    double pdf[] = {2, 2}, cdf[] = {0, 1};
    alea_nuc_angular_point_t angular_points[] = {
        {.type = ALEA_NUC_ANG_TABULAR, .interpolation = 1, .n_cosines = 2,
         .cosine = backward, .pdf = pdf, .cdf = cdf},
        {.type = ALEA_NUC_ANG_TABULAR, .interpolation = 1, .n_cosines = 2,
         .cosine = forward, .pdf = pdf, .cdf = cdf}
    };
    alea_nuc_angular_dist_t angular = {
        .n_energies = 2, .energy = angular_energy, .data = angular_points
    };
    alea_nuc_photon_production_t channel = direct_channel(&primary);
    channel.angular = &angular;
    alea_nuc_nuclide_t target = neutron_table;
    target.n_photon_productions = 1;
    target.photon_productions = &channel;
    const alea_nuc_nuclide_t* table = &target;
    const double density = 0.25, rate = 2 * density;

    /* E_gamma = 0.5 + 0.75 E crosses 3.875 MeV at 4.5 MeV, between
     * neutron knots. Uniform cosine on either half-width support gives
     * mean P2 = 3/8. Mean P1 interpolates from -3/4 to +3/4 over [3,7]. */
    const double fast = rate * 5 / 8, slow = rate * 3 / 8;
    const double expected[entries] = {
        fast, slow, fast * 9 / 32, -slow * 15 / 32, fast * 3 / 8, slow * 3 / 8
    };
    const size_t samples[] = {1, 127};
    const uint64_t seeds[] = {42, 1234};
    for (size_t run = 0; run < 2; ++run) {
        double production, transfer[entries];
        ASSERT_EQ(alea_nuc_mg_prompt_photon_material(&neutron_grid, &photon_grid,
                      &table, &density, 1, order, 1, samples[run], seeds[run],
                      &production, transfer), ALEA_OK);
        ASSERT(isfinite(production));
        ASSERT_NEAR(production, rate, tolerance);
        for (size_t i = 0; i < entries; ++i) {
            ASSERT(isfinite(transfer[i]));
            ASSERT_NEAR(transfer[i], expected[i], tolerance);
        }
    }
}

TEST(prompt_photon_material_projects_law4_and_samples_compound_spectrum) {
    enum { photons = 2, entries = (order + 1) * photons, samples = 4096 };
    double neutron_bounds[] = {7, 3}, photon_bounds[] = {2.5, 2, 1};
    const alea_nuc_multigroup_t neutron_grid = {
        .n_groups = 1, .bounds = neutron_bounds, .spectrum = flat_spectrum
    };
    const alea_nuc_multigroup_t photon_grid = {.n_groups = photons, .bounds = photon_bounds};
    double incident[] = {3, 7}, outgoing[] = {0.5, 2.5};
    double pdf[] = {0.5, 0.5}, cdf[] = {0, 1};
    int interpolation[] = {2, 2}, n_discrete[] = {0, 0}, n_out[] = {2, 2};
    double* outgoing_tables[] = {outgoing, outgoing};
    double* pdf_tables[] = {pdf, pdf}, *cdf_tables[] = {cdf, cdf};
    alea_nuc_energy_dist_t continuum = {
        .law = ALEA_NUC_ELAW_CONT_TABULAR,
        .tab = {.n_ein = 2, .ein = incident, .interpolation = interpolation,
                .n_discrete = n_discrete, .n_eout = n_out, .eout = outgoing_tables,
                .pdf = pdf_tables, .cdf = cdf_tables}
    };
    alea_nuc_photon_production_t channel = direct_channel(&continuum);
    channel.angular = &forward_hemisphere;
    alea_nuc_nuclide_t target = neutron_table;
    target.n_photon_productions = 1;
    target.photon_productions = &channel;
    const alea_nuc_nuclide_t* table = &target;
    const double density = 0.25, rate = 2 * density;
    double production, exact[entries];

    /* A uniform continuum puts 1/4 in [2,2.5], 1/2 in [1,2) and 1/4
     * below the cutoff. Independent cosines on [0,1] halve P1 relative
     * to P0 and give zero P2 in every bin. */
    const double expected_exact[entries] = {rate / 4, rate / 2, rate / 8, rate / 4};
    ASSERT_EQ(alea_nuc_mg_prompt_photon_material(&neutron_grid, &photon_grid,
                  &table, &density, 1, order, 1, 1, 42, &production, exact), ALEA_OK);
    ASSERT(isfinite(production));
    ASSERT_NEAR(production, rate, tolerance);
    for (size_t i = 0; i < entries; ++i) {
        ASSERT(isfinite(exact[i]));
        ASSERT_NEAR(exact[i], expected_exact[i], tolerance);
    }

    /* Mixing the continuum equally with a line at 1.5 MeV halves its
     * contribution and puts the entire line in the lower photon group. */
    alea_nuc_energy_dist_t line = fixed_line(1.5);
    double probability[] = {0.5, 0.5};
    continuum.next = &line;
    continuum.n_energies = 2;
    continuum.energy = incident;
    continuum.probability = probability;
    const uint64_t seeds[] = {1234, 1234, 4321};
    const double expected_sampled[entries] = {rate / 8, 3 * rate / 4, rate / 16, 3 * rate / 8};
    double sampled_production[3], transfer[3][entries];
    for (size_t run = 0; run < 3; ++run) {
        ASSERT_EQ(alea_nuc_mg_prompt_photon_material(&neutron_grid, &photon_grid,
                      &table, &density, 1, order, 1, samples, seeds[run],
                      &sampled_production[run], transfer[run]), ALEA_OK);
        ASSERT(isfinite(sampled_production[run]));
        ASSERT_NEAR(sampled_production[run], rate, tolerance);
        for (size_t i = 0; i < entries; ++i) {
            ASSERT(isfinite(transfer[run][i]));
            ASSERT_NEAR(transfer[run][i], expected_sampled[i], 0.025 * rate);
        }
    }
    ASSERT(sampled_production[0] == sampled_production[1]);
    ASSERT(memcmp(transfer[0], transfer[1], sizeof(transfer[0])) == 0);
    ASSERT(memcmp(transfer[0], transfer[2], sizeof(transfer[0])) != 0);
}

TEST(prompt_photon_material_rejection_preserves_both_outputs) {
    enum { neutrons = 2, photons = 1, entries = (order + 1) * neutrons * photons };
    double neutron_bounds[] = {7, 3, 1}, photon_bounds[] = {4, 1}, reversed[] = {1, 4};
    const alea_nuc_multigroup_t neutron_grid = {
        .n_groups = neutrons, .bounds = neutron_bounds, .spectrum = flat_spectrum
    };
    const alea_nuc_multigroup_t photon_grid = {.n_groups = photons, .bounds = photon_bounds};
    alea_nuc_multigroup_t invalid_photon_grid = photon_grid;
    invalid_photon_grid.bounds = reversed;
    alea_nuc_multigroup_t invalid_neutron_grid = neutron_grid;
    invalid_neutron_grid.spectrum = invalid_spectrum;
    alea_nuc_energy_dist_t line = fixed_line(2), invalid_line = fixed_line(NAN);
    alea_nuc_photon_production_t channel = direct_channel(&line);
    alea_nuc_photon_production_t invalid_channel = direct_channel(&invalid_line);
    alea_nuc_nuclide_t valid = neutron_table;
    valid.n_photon_productions = 1;
    valid.photon_productions = &channel;
    alea_nuc_nuclide_t invalid = valid;
    invalid.photon_productions = &invalid_channel;
    alea_nuc_nuclide_t atomic = valid;
    atomic.particle = ALEA_NUC_PARTICLE_PHOTON;
    const struct {
        const char* description;
        const alea_nuc_multigroup_t* neutron_grid;
        const alea_nuc_multigroup_t* photon_grid;
        const alea_nuc_nuclide_t* second_table;
        size_t samples;
    } cases[] = {
        {"zero samples for deterministic line", &neutron_grid, &photon_grid, &valid, 0},
        {"invalid photon bounds", &neutron_grid, &invalid_photon_grid, &valid, 1},
        {"nonfinite line in second table", &neutron_grid, &photon_grid, &invalid, 1},
        {"atomic table in neutron mixture", &neutron_grid, &photon_grid, &atomic, 1},
        {"nonfinite fluence in second group", &invalid_neutron_grid, &photon_grid, &valid, 1}
    };
    const double densities[] = {0.125, 0.25};
    const double original_production[neutrons] = {-1, -2};
    const double original_transfer[entries] = {-3, -4, -5, -6, -7, -8};
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        const alea_nuc_nuclide_t* tables[] = {&valid, cases[i].second_table};
        double production[neutrons], transfer[entries];
        memcpy(production, original_production, sizeof(production));
        memcpy(transfer, original_transfer, sizeof(transfer));
        alea_error_t status = alea_nuc_mg_prompt_photon_material(
            cases[i].neutron_grid, cases[i].photon_grid, tables, densities, 2,
            order, 1, cases[i].samples, 42, production, transfer);
        ASSERT_MSG(status != ALEA_OK, cases[i].description);
        ASSERT_MSG(memcmp(production, original_production, sizeof(production)) == 0,
                   cases[i].description);
        ASSERT_MSG(memcmp(transfer, original_transfer, sizeof(transfer)) == 0,
                   cases[i].description);
    }
}

TEST(prompt_photon_tabulated_lines_cross_edges_in_both_directions) {
    double ng[] = {7, 3}, pg[] = {5, 2, 0}, x[] = {3, 7};
    const alea_nuc_multigroup_t neutrons = {.n_groups = 1, .bounds = ng, .spectrum = flat_spectrum};
    const alea_nuc_multigroup_t photons = {.n_groups = 2, .bounds = pg};
    double low[] = {1}, high[] = {4}, unit[] = {1};
    double* lines[] = {low, high}, *mass[] = {unit, unit};
    int count[] = {1, 1}, interp[] = {0, 0};
    alea_nuc_energy_dist_t law = {.law = ALEA_NUC_ELAW_CONT_TABULAR,
        .tab = {.n_ein = 2, .ein = x, .n_eout = count, .n_discrete = count,
            .interpolation = interp, .eout = lines, .pdf = mass, .cdf = mass}};
    alea_nuc_photon_production_t channel = direct_channel(&law);
    alea_nuc_nuclide_t target = neutron_table;
    target.n_photon_productions = 1;
    target.photon_productions = &channel;
    const alea_nuc_nuclide_t* table = &target;
    double density = 0.5, production, transfer[2];
    for (int reverse = 0; reverse < 2; ++reverse) {
        lines[0] = reverse ? high : low;
        lines[1] = reverse ? low : high;
        ASSERT_EQ(alea_nuc_mg_prompt_photon_material(&neutrons, &photons,
            &table, &density, 1, 0, 1, 1, 23, &production, transfer), ALEA_OK);
        ASSERT_NEAR(production, 1, tolerance);
        ASSERT_NEAR(transfer[0], 2.0/3, tolerance);
        ASSERT_NEAR(transfer[1], 1.0/3, tolerance);
    }
}

TEST_MAIN()
