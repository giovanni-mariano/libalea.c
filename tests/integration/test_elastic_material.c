// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_nucdata.h"
#include "alea_random_ray.h"

#include <math.h>
#include <string.h>

enum { groups = 2, subdivisions = 16, p0_entries = groups * groups,
       p1_entries = 2 * p0_entries };

static const double xs_tolerance = 1e-10;

static double energy[] = {0, 1, 2};
static double flat_total[] = {5, 5, 5};
static double flat_elastic[] = {2, 2, 2};
static double rising_total[] = {3, 5, 7};
static double rising_elastic[] = {1, 2, 3};
static double inelastic_xs[] = {0.25, 0.5};
static alea_nuc_reaction_t inelastic = {
    .mt = 51, .q_value = -0.25, .ty = 1,
    .threshold_index = 2, .n_energies = 2, .xs = inelastic_xs
};

/* A missing elastic angular table represents isotropy in the center of mass. */
static const alea_nuc_nuclide_t flat_hydrogen = {
    .particle = ALEA_NUC_PARTICLE_NEUTRON, .awr = 1,
    .n_energies = 3, .energy = energy,
    .sigma_total = flat_total, .sigma_elastic = flat_elastic
};
static const alea_nuc_nuclide_t rising_hydrogen = {
    .particle = ALEA_NUC_PARTICLE_NEUTRON, .awr = 1,
    .n_energies = 3, .energy = energy,
    .sigma_total = rising_total, .sigma_elastic = rising_elastic,
    .n_reactions = 1, .reactions = &inelastic
};

static double flat_spectrum(double incident, void* ctx) {
    (void)incident;
    (void)ctx;
    return 1;
}

static double rising_spectrum(double incident, void* ctx) {
    return *(const double*)ctx * incident;
}

TEST(elastic_material_hydrogen_full_group) {
    double bounds[] = {2, 0};
    const alea_nuc_multigroup_t grid = {
        .n_groups = 1, .bounds = bounds, .spectrum = flat_spectrum
    };
    const alea_nuc_nuclide_t* tables[] = {&flat_hydrogen, &rising_hydrogen};
    const double density[] = {0.25}; /* atoms/(barn cm) */

    /* Each table averages to 5 barns total and 2 barns elastic on [0,2].
     * For A=1, u = E_out/E_in is uniform on [0,1] and mu_lab = sqrt(u).
     * The full group retains all elastic scattering and its mean mu_lab is 2/3. */
    for (size_t i = 0; i < sizeof(tables) / sizeof(tables[0]); ++i) {
        double total = NAN, transfer[2] = {NAN, NAN};
        ASSERT_EQ(alea_nuc_mg_elastic_material(&grid, &tables[i], density, 1, 1,
                    subdivisions, &total, transfer), ALEA_OK);
        ASSERT(isfinite(total) && isfinite(transfer[0]) && isfinite(transfer[1]));
        ASSERT_NEAR(total, 1.25, xs_tolerance);
        ASSERT_NEAR(transfer[0], 0.5, xs_tolerance);
        ASSERT_NEAR(transfer[1], 1.0 / 3.0, xs_tolerance);
    }
}

TEST(elastic_material_weighted_mixture_feeds_random_ray) {
    double bounds[] = {2, 1, 0};
    double spectrum_scale = 2;
    const alea_nuc_multigroup_t grid = {
        .n_groups = groups, .bounds = bounds,
        .spectrum = rising_spectrum, .spectrum_ctx = &spectrum_scale
    };
    const alea_nuc_nuclide_t* tables[] = {&flat_hydrogen, &rising_hydrogen};
    const double densities[] = {0.2, 0.3};
    double total[groups] = {NAN, NAN};
    double transfer[p1_entries] = {NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN};
    ASSERT_EQ(alea_nuc_mg_elastic_material(&grid, tables, densities, 2, 1,
                subdivisions, total, transfer), ALEA_OK);

    /* The mixture has Sigma_t = 1.9 + 0.6 E and Sigma_el = 0.7 + 0.3 E.
     * With weight proportional to E the mean energies are 14/9 and 2/3.
     * For E in [1,2], transfer below 1 MeV integrates over u in [0,1/E].
     * The angular integrals are 1/E for P0 and (2/3) E^(-3/2) for P1. */
    const double fast_to_slow_p1 = (4.0 / 9.0) * (1.8 * sqrt(2.0) - 1.6);
    const double expected[p1_entries] = {
        0.4, 23.0 / 30.0, 0, 0.9,
        7.0 / 9.0 - fast_to_slow_p1, fast_to_slow_p1, 0, 0.6
    };
    ASSERT(isfinite(total[0]) && isfinite(total[1]));
    ASSERT_NEAR(total[0], 17.0 / 6.0, xs_tolerance);
    ASSERT_NEAR(total[1], 2.3, xs_tolerance);
    for (size_t i = 0; i < p1_entries; ++i) {
        ASSERT(isfinite(transfer[i]));
        ASSERT_NEAR(transfer[i], expected[i], xs_tolerance);
    }
    ASSERT(transfer[2] == 0 && transfer[p0_entries + 2] == 0);

    double isotropic_total[groups] = {NAN, NAN};
    double isotropic[p1_entries] = {NAN, NAN, NAN, NAN, -1, -2, -3, -4};
    ASSERT_EQ(alea_nuc_mg_elastic_material(&grid, tables, densities, 2, 0,
                subdivisions, isotropic_total, isotropic), ALEA_OK);
    for (size_t i = 0; i < groups; ++i) {
        ASSERT(isfinite(isotropic_total[i]));
        ASSERT_NEAR(isotropic_total[i], total[i], xs_tolerance);
    }
    for (size_t i = 0; i < p0_entries; ++i) {
        ASSERT(isfinite(isotropic[i]));
        ASSERT_NEAR(isotropic[i], expected[i], xs_tolerance);
    }
    for (size_t i = 0; i < p0_entries; ++i)
        ASSERT(isotropic[p0_entries + i] == -(double)(i + 1));

    alea_system_t* sys = alea_create();
    ASSERT(sys);
    int surface = alea_sphere_surface(sys, 1, 0, 0, 0, 1);
    ASSERT(surface >= 0);
    int material = alea_add_material(sys, 1);
    ASSERT(material >= 0);
    ASSERT_EQ(alea_add_cell(sys, 1, alea_halfspace(sys, surface, -1), material, -1, 0), 0);

    const alea_mg_material_t mg_material = {.total = total, .transfer = transfer};
    const double source[groups] = {1, 0};
    const alea_random_ray_problem_t problem = {
        .region_count = 1, .n_groups = groups, .order = 1,
        .materials = &mg_material, .source = source
    };
    const alea_random_ray_options_t sphere = {
        .radius = 1, .seed = 1234,
        .ray_count = 2048, .max_iterations = 100, .tolerance = 1e-10
    };
    double flux[groups] = {0}, volume = 0;
    alea_random_ray_result_t result = {0};
    alea_error_t status = alea_random_ray_multigroup(sys, &problem, &sphere, flux, &volume, &result);
    alea_destroy(sys);

    ASSERT_EQ(status, ALEA_OK);
    ASSERT(result.converged && result.iterations > 1);
    ASSERT(isfinite(volume) && volume > 0);
    ASSERT(isfinite(flux[0]) && flux[0] > 0);
    ASSERT(isfinite(flux[1]) && flux[1] > 0); /* Populated by downscatter. */
    ASSERT(isfinite(result.absorption) && result.absorption > 0);
    ASSERT(isfinite(result.leakage) && result.leakage > 0);
}

static double invalid_slow_spectrum(double incident, void* ctx) {
    (void)ctx;
    return incident < 1 ? NAN : 1;
}

static void check_failure_preserves_outputs(const alea_nuc_multigroup_t* grid,
    const alea_nuc_nuclide_t* second, double second_density, const char* description) {
    const alea_nuc_nuclide_t* tables[] = {&flat_hydrogen, second};
    const double densities[] = {0.2, second_density};
    const double original_total[groups] = {-1, -2};
    const double original_transfer[p1_entries] = {-3, -4, -5, -6, -7, -8, -9, -10};
    double total[groups], transfer[p1_entries];
    memcpy(total, original_total, sizeof(total));
    memcpy(transfer, original_transfer, sizeof(transfer));

    alea_error_t status = alea_nuc_mg_elastic_material(grid, tables, densities, 2, 1,
        subdivisions, total, transfer);
    ASSERT_MSG(status != ALEA_OK, description);
    ASSERT_MSG(memcmp(total, original_total, sizeof(total)) == 0, description);
    ASSERT_MSG(memcmp(transfer, original_transfer, sizeof(transfer)) == 0, description);
}

TEST(elastic_material_malformed_inputs_preserve_outputs) {
    double bounds[] = {2, 1, 0};
    alea_nuc_multigroup_t grid = {
        .n_groups = groups, .bounds = bounds, .spectrum = flat_spectrum
    };

    alea_nuc_nuclide_t malformed = rising_hydrogen;
    malformed.energy = NULL;
    check_failure_preserves_outputs(&grid, &malformed, 0.3, "missing energy grid");
    malformed = rising_hydrogen;
    malformed.sigma_total = NULL;
    check_failure_preserves_outputs(&grid, &malformed, 0.3, "missing total cross section");
    malformed = rising_hydrogen;
    malformed.sigma_elastic = NULL;
    check_failure_preserves_outputs(&grid, &malformed, 0.3, "missing elastic cross section");
    malformed = rising_hydrogen;
    malformed.awr = 0;
    check_failure_preserves_outputs(&grid, &malformed, 0.3, "nonpositive AWR");
    malformed = rising_hydrogen;
    malformed.particle = ALEA_NUC_PARTICLE_PHOTON;
    check_failure_preserves_outputs(&grid, &malformed, 0.3, "photon table");
    check_failure_preserves_outputs(&grid, &rising_hydrogen, -0.3, "negative density");

    grid.spectrum = invalid_slow_spectrum;
    check_failure_preserves_outputs(&grid, &rising_hydrogen, 0.3, "nonfinite slow-group spectrum");
}

TEST_MAIN()
