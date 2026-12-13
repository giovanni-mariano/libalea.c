// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_nucdata.h"

#include <math.h>
#include <string.h>

enum { subdivisions = 4, order = 1 };
static const double xs_tolerance = 1e-10;

static double energy[] = {0, 1, 2, 3, 4, 5};
static double total_xs[] = {6, 6, 6, 6, 6, 6};
static double zero_xs[6];
static double elastic_xs[] = {2, 2, 2, 2, 2, 2};
static const alea_nuc_nuclide_t scatterer = {
    .particle = ALEA_NUC_PARTICLE_NEUTRON, .awr = 3,
    .n_energies = 6, .energy = energy,
    .sigma_total = total_xs, .sigma_elastic = zero_xs
};
static const alea_nuc_nuclide_t hydrogen = {
    .particle = ALEA_NUC_PARTICLE_NEUTRON, .awr = 1,
    .n_energies = 6, .energy = energy,
    .sigma_total = total_xs, .sigma_elastic = elastic_xs
};

static double flat_spectrum(double incident, void* context) {
    (void)incident;
    (void)context;
    return 1;
}

static double rising_spectrum(double incident, void* context) {
    (void)context;
    return incident;
}

TEST(scattering_material_lab_level_adds_to_elastic) {
    enum { groups = 3, entries = (order + 1) * groups * groups };
    double bounds[] = {4, 2, 1, 0};
    const alea_nuc_multigroup_t grid = {
        .n_groups = groups, .bounds = bounds, .spectrum = rising_spectrum
    };
    double level_xs[] = {0, 1, 2, 3};
    alea_nuc_energy_dist_t level = {
        .law = ALEA_NUC_ELAW_LEVEL, .level_A = 1, .level_Q = 0.5
    };
    alea_nuc_reaction_t reactions[] = {
        {.mt = 51, .q_value = -0.75, .ty = 1, .threshold_index = 3, .n_energies = 4,
         .xs = level_xs, .energy = &level},
        {.mt = 4, .q_value = -0.75, .ty = 1, .threshold_index = 3, .n_energies = 4,
         .xs = level_xs, .energy = &level}
    };
    alea_nuc_nuclide_t target = scatterer;
    target.n_reactions = 2;
    target.reactions = reactions;
    const alea_nuc_nuclide_t* tables[] = {&hydrogen, &target};
    const double density[] = {0.125, 0.25}; /* atoms/(barn cm) */
    double elastic_total[groups], elastic[entries];
    double total[groups], transfer[entries];
    ASSERT_EQ(alea_nuc_mg_elastic_material(&grid, tables, density, 2, order,
                  subdivisions, elastic_total, elastic), ALEA_OK);
    ASSERT_EQ(alea_nuc_mg_scattering_material(&grid, tables, density, 2, order,
                  subdivisions, 1, 1234, total, transfer), ALEA_OK);

    /* E_out = (E_in - 1)/2 crosses 1 MeV at E_in = 3 MeV. With flux E
     * and cross section E - 2, the integrals on [2,3] and [3,4], divided
     * by the fast-group fluence 6, give 2/9 and 8/9 barns. MT=4 is the
     * aggregate of MT=51. Isotropy in the lab gives zero P1 in each bin. */
    const double level_transfer[entries] = {
        [1] = density[1] * 8 / 9,
        [2] = density[1] * 2 / 9
    };
    for (size_t g = 0; g < groups; ++g) {
        ASSERT(isfinite(total[g]));
        ASSERT_NEAR(total[g], 2.25, xs_tolerance);
        ASSERT_NEAR(total[g], elastic_total[g], xs_tolerance);
    }
    for (size_t i = 0; i < entries; ++i) {
        ASSERT(isfinite(transfer[i]));
        ASSERT_NEAR(transfer[i], elastic[i] + level_transfer[i], xs_tolerance);
    }
}

TEST(scattering_material_cm_level_has_analytic_lab_moments) {
    enum { groups = 2, entries = (order + 1) * groups * groups };
    double bounds[] = {5, 4, 0};
    const alea_nuc_multigroup_t grid = {
        .n_groups = groups, .bounds = bounds, .spectrum = flat_spectrum
    };
    double level_xs[] = {2, 2};
    alea_nuc_energy_dist_t level = {
        .law = ALEA_NUC_ELAW_LEVEL, .level_A = 2, .level_Q = 9.0 / 16
    };
    alea_nuc_reaction_t reaction = {
        .mt = 90, .q_value = -1.5, .ty = -1, .center_of_mass = true,
        .threshold_index = 5, .n_energies = 2, .xs = level_xs, .energy = &level
    };
    alea_nuc_nuclide_t target = scatterer;
    target.n_reactions = 1;
    target.reactions = &reaction;
    const alea_nuc_nuclide_t* table = &target;
    const double density = 0.25;
    double total[groups], transfer[entries];
    ASSERT_EQ(alea_nuc_mg_scattering_material(&grid, &table, &density, 1, order,
                  subdivisions, 1, 4321, total, transfer), ALEA_OK);

    /* CM translation and outgoing speeds in sqrt(MeV) are a = sqrt(E)/4
     * and b = 3 sqrt(E-2)/4. All lab energies [(b-a)^2,(b+a)^2] lie in
     * the lower group. For b>a, the isotropic mean lab cosine is 2a/(3b).
     * Its flat energy average uses the antiderivative of sqrt(E/(E-2)). */
    const double mean_mu = (2.0 / 9) * (sqrt(15.0) - sqrt(8.0) +
        2 * (asinh(sqrt(1.5)) - asinh(1.0)));
    const double expected[entries] = {0, 0.5, 0, 0, 0, 0.5 * mean_mu, 0, 0};
    for (size_t g = 0; g < groups; ++g) {
        ASSERT(isfinite(total[g]));
        ASSERT_NEAR(total[g], 1.5, xs_tolerance);
    }
    for (size_t i = 0; i < entries; ++i) {
        ASSERT(isfinite(transfer[i]));
        ASSERT_NEAR(transfer[i], expected[i], xs_tolerance);
    }

    double repeated_total[groups], repeated_transfer[entries];
    ASSERT_EQ(alea_nuc_mg_scattering_material(&grid, &table, &density, 1, order,
                  subdivisions, 11, 1234, repeated_total, repeated_transfer), ALEA_OK);
    ASSERT(memcmp(total, repeated_total, sizeof(total)) == 0);
    ASSERT(memcmp(transfer, repeated_transfer, sizeof(transfer)) == 0);
}

static double continuum_xs[] = {0, 4, 4};
static double incident[] = {3, 5};
static int interpolation[] = {2, 2};
static int n_discrete[] = {0, 0};
static int n_out[] = {2, 2};
static double outgoing[] = {0.5, 2.5};
static double pdf[] = {0.5, 0.5};
static double cdf[] = {0, 1};
static double* outgoing_tables[] = {outgoing, outgoing};
static double* pdf_tables[] = {pdf, pdf};
static double* cdf_tables[] = {cdf, cdf};
static alea_nuc_energy_dist_t continuum = {
    .law = ALEA_NUC_ELAW_CONT_TABULAR,
    .tab = {.n_ein = 2, .ein = incident, .interpolation = interpolation,
            .n_discrete = n_discrete, .n_eout = n_out, .eout = outgoing_tables,
            .pdf = pdf_tables, .cdf = cdf_tables}
};
static const alea_nuc_reaction_t continuum_reaction = {
    .mt = 91, .ty = 1, .threshold_index = 4, .n_energies = 3,
    .xs = continuum_xs, .energy = &continuum
};

TEST(scattering_material_seeded_continuum) {
    enum { groups = 2, entries = (order + 1) * groups * groups, samples = 1024 };
    double bounds[] = {4, 2, 1};
    const alea_nuc_multigroup_t grid = {
        .n_groups = groups, .bounds = bounds, .spectrum = flat_spectrum
    };
    alea_nuc_reaction_t reaction = continuum_reaction;
    alea_nuc_nuclide_t target = scatterer;
    target.n_reactions = 1;
    target.reactions = &reaction;
    const alea_nuc_nuclide_t* table = &target;
    const double density = 0.25;
    const uint64_t seeds[] = {1234, 1234, 4321};
    double total[3][groups], transfer[3][entries];
    const double expected[entries] = {density / 4, density / 2, 0, 0, 0, 0, 0, 0};
    const double sample_tolerance = 0.015 * density;

    /* The triangular MT=91 cross section averages to 1 barn on [2,4].
     * Uniform lab energies on [0.5,2.5] put 1/4 in the fast group, 1/2
     * in the slow group and 1/4 below the cutoff. The angle is independent
     * and isotropic, so the expected P1 is zero in both groups. */
    for (size_t run = 0; run < 3; ++run) {
        ASSERT_EQ(alea_nuc_mg_scattering_material(&grid, &table, &density, 1, order,
                      subdivisions, samples, seeds[run], total[run], transfer[run]), ALEA_OK);
        for (size_t g = 0; g < groups; ++g) {
            ASSERT(isfinite(total[run][g]));
            ASSERT_NEAR(total[run][g], 1.5, xs_tolerance);
        }
        for (size_t i = 0; i < entries; ++i) {
            ASSERT(isfinite(transfer[run][i]));
            if (i % (groups * groups) < groups)
                ASSERT_NEAR(transfer[run][i], expected[i], sample_tolerance);
            else
                ASSERT(transfer[run][i] == 0);
        }
    }
    ASSERT(memcmp(total[0], total[1], sizeof(total[0])) == 0);
    ASSERT(memcmp(transfer[0], transfer[1], sizeof(transfer[0])) == 0);
    ASSERT(memcmp(transfer[0], transfer[2], sizeof(transfer[0])) != 0);
}

TEST(scattering_material_rejection_preserves_outputs) {
    enum { groups = 2, entries = (order + 1) * groups * groups };
    double bounds[] = {4, 2, 1};
    const alea_nuc_multigroup_t grid = {
        .n_groups = groups, .bounds = bounds, .spectrum = flat_spectrum
    };
    alea_nuc_nuclide_t target = scatterer;
    alea_nuc_reaction_t reaction;
    target.n_reactions = 1;
    target.reactions = &reaction;
    const alea_nuc_nuclide_t* tables[] = {&hydrogen, &target};
    const double densities[] = {0.125, 0.25};
    const double original_total[groups] = {-1, -2};
    const double original_transfer[entries] = {-3, -4, -5, -6, -7, -8, -9, -10};

    double invalid_cdf[] = {0, 0.5};
    double* invalid_cdf_tables[] = {cdf, invalid_cdf};
    alea_nuc_energy_dist_t bad_continuum = continuum;
    bad_continuum.tab.cdf = invalid_cdf_tables;
    alea_nuc_energy_dist_t level = {
        .law = ALEA_NUC_ELAW_LEVEL, .level_A = 2, .level_Q = 0.5
    };
    alea_nuc_energy_dist_t bad_level = level;
    bad_level.level_Q = NAN;
    const struct {
        const char* description;
        alea_nuc_energy_dist_t* distribution;
        size_t samples;
    } cases[] = {
        {"missing energy distribution", NULL, 4},
        {"nonfinite law 3 mass-ratio factor", &bad_level, 4},
        {"unnormalized law 4 CDF", &bad_continuum, 4},
        {"zero samples for law 4", &continuum, 0},
        {"zero samples for law 3", &level, 0}
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        reaction = continuum_reaction;
        reaction.energy = cases[i].distribution;
        double total[groups], transfer[entries];
        memcpy(total, original_total, sizeof(total));
        memcpy(transfer, original_transfer, sizeof(transfer));
        alea_error_t status = alea_nuc_mg_scattering_material(&grid, tables, densities, 2,
            order, subdivisions, cases[i].samples, 1234, total, transfer);
        ASSERT_MSG(status != ALEA_OK, cases[i].description);
        if (cases[i].samples == 0) ASSERT_EQ(status, ALEA_ERR_INVALID_ARG);
        ASSERT_MSG(memcmp(total, original_total, sizeof(total)) == 0, cases[i].description);
        ASSERT_MSG(memcmp(transfer, original_transfer, sizeof(transfer)) == 0, cases[i].description);
    }
}

TEST_MAIN()
