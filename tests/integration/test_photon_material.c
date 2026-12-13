// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_nucdata.h"

#include <math.h>
#include <string.h>

enum { knots = 4, order = 2, subdivisions = 4 };
static const double annihilation_energy = 0.51099895069;
static const double tolerance = 1e-12;
static double energy[knots] = {0.01, 0.2, 1.1, 4};
static double momentum[] = {0, 400}, unit_factor[] = {1, 1};
static double coherent_integral[] = {0, 160000};

typedef struct {
    alea_nuc_nuclide_t element;
    alea_nuc_photon_data_t photon;
    double ln_energy[knots], total[knots];
    double xs[4][knots], ln_xs[4][knots];
} photon_fixture_t;

static void init_photon(photon_fixture_t* fixture, int Z, double coherent,
                        double incoherent, const double photoelectric[knots],
                        double pair) {
    fixture->photon = (alea_nuc_photon_data_t) {
        .n_energies = knots, .energy = energy, .ln_energy = fixture->ln_energy,
        .sigma_coherent = fixture->xs[0], .ln_sigma_coherent = fixture->ln_xs[0],
        .sigma_incoherent = fixture->xs[1], .ln_sigma_incoherent = fixture->ln_xs[1],
        .sigma_photoelectric = fixture->xs[2], .ln_sigma_photoelectric = fixture->ln_xs[2],
        .sigma_pair = fixture->xs[3], .ln_sigma_pair = fixture->ln_xs[3],
        .n_coherent_ff = 2, .coherent_momentum = momentum,
        .coherent_ff = unit_factor, .coherent_ff_cumulative = coherent_integral,
        .n_incoherent_ff = 2, .incoherent_momentum = momentum,
        .incoherent_ff = unit_factor
    };
    fixture->element = (alea_nuc_nuclide_t) {
        .Z = Z, .particle = ALEA_NUC_PARTICLE_PHOTON,
        .n_energies = knots, .energy = energy, .sigma_total = fixture->total,
        .photon = &fixture->photon
    };
    for (size_t i = 0; i < knots; ++i) {
        fixture->ln_energy[i] = log(energy[i]);
        fixture->xs[0][i] = coherent;
        fixture->xs[1][i] = incoherent;
        fixture->xs[2][i] = photoelectric[i];
        fixture->xs[3][i] = energy[i] >= 1.1 ? pair : 0;
        fixture->total[i] = 0;
        for (size_t r = 0; r < 4; ++r) {
            double xs = fixture->xs[r][i];
            fixture->ln_xs[r][i] = xs > 0 ? log(xs) : -HUGE_VAL;
            fixture->total[i] += xs;
        }
    }
}

static double rising_spectrum(double incident, void* context) {
    (void)context;
    return incident;
}

TEST(photon_material_mixes_elements_and_bins_exact_pair_line) {
    enum { groups = 3, entries = (order + 1) * groups * groups };
    double bounds[] = {4, 1.1, annihilation_energy, 0.01};
    alea_nuc_multigroup_t grid = {.n_groups = groups, .bounds = bounds};
    double rising_xs[knots];
    for (size_t i = 0; i < knots; ++i) rising_xs[i] = 2 * energy[i];
    photon_fixture_t first, second;
    init_photon(&first, 6, 0, 0, rising_xs, 3);
    init_photon(&second, 8, 0, 0, (const double[]){5, 5, 5, 5}, 5);
    const alea_nuc_nuclide_t* elements[] = {&first.element, &second.element};
    const double density[] = {0.125, 0.25}; /* atoms/(barn cm) */
    const double pair = 3 * density[0] + 5 * density[1];

    /* The shared edge belongs to group 1. Both photons score there in P0.
     * The pair reaction contributes once to attenuation and once to excess. */
    const double expected[entries] = {[1] = 2 * pair};
    for (size_t run = 0; run < 2; ++run) {
        if (run == 1) grid.spectrum = rising_spectrum;
        double total[groups], transfer[entries], excess[groups];
        ASSERT_EQ(alea_nuc_mg_photon_material(&grid, elements, density, 2, order,
                      subdivisions, run == 0 ? 1 : 32, 1234 + run,
                      total, transfer, excess), ALEA_OK);
        for (size_t g = 0; g < groups; ++g) {
            double hi = bounds[g], lo = bounds[g + 1];
            /* The first photoelectric cross section interpolates as 2E.
             * Its mean is hi + lo with flat flux, or 2 int E^2 / int E. */
            double mean_xs = hi + lo;
            if (run == 1) mean_xs = 4 * (hi * hi + hi * lo + lo * lo) / (3 * (hi + lo));
            double reaction = g == 0 ? pair : 0;
            ASSERT(isfinite(total[g]) && isfinite(excess[g]));
            ASSERT_NEAR(total[g], reaction + density[0] * mean_xs + 5 * density[1],
                        tolerance);
            ASSERT_NEAR(excess[g], reaction, tolerance);
        }
        for (size_t i = 0; i < entries; ++i) {
            ASSERT(isfinite(transfer[i]));
            ASSERT_NEAR(transfer[i], expected[i], tolerance);
        }
    }
}

TEST(photon_material_pair_excess_survives_cutoff) {
    enum { groups = 2, entries = (order + 1) * groups * groups };
    double bounds[] = {4, 1.1, annihilation_energy};
    const alea_nuc_multigroup_t grid = {.n_groups = groups, .bounds = bounds};
    photon_fixture_t fixture;
    init_photon(&fixture, 6, 0, 0, (const double[knots]){0}, 4);
    const alea_nuc_nuclide_t* element = &fixture.element;
    const double density = 0.25;

    for (size_t run = 0; run < 2; ++run) {
        if (run == 1) bounds[2] = nextafter(annihilation_energy, INFINITY);
        double total[groups], transfer[entries], excess[groups];
        ASSERT_EQ(alea_nuc_mg_photon_material(&grid, &element, &density, 1, order,
                      subdivisions, 1, 1234, total, transfer, excess), ALEA_OK);
        ASSERT(isfinite(total[0]) && isfinite(excess[0]));
        ASSERT_NEAR(total[0], 1, tolerance);
        ASSERT_NEAR(excess[0], 1, tolerance);
        ASSERT(total[1] == 0 && excess[1] == 0);
        for (size_t i = 0; i < entries; ++i) {
            ASSERT(isfinite(transfer[i]));
            ASSERT_NEAR(transfer[i], run == 0 && i == 1 ? 2 : 0, tolerance);
        }
    }
}

TEST(photon_material_scattering_balance_and_seeded_repeatability) {
    enum { groups = 2, entries = (order + 1) * groups * groups, samples = 256 };
    double bounds[] = {1, 0.5, 0.12};
    const alea_nuc_multigroup_t grid = {.n_groups = groups, .bounds = bounds};
    photon_fixture_t fixture;
    init_photon(&fixture, 6, 2, 3, (const double[]){5, 5, 5, 5}, 0);
    const alea_nuc_nuclide_t* element = &fixture.element;
    const double density = 0.25;
    const uint64_t seeds[] = {1234, 1234, 4321, 1234};
    double total[4][groups], transfer[4][entries], excess[4][groups];

    /* Even a 0.5 MeV backscatter remains above 0.12 MeV. The fast row
     * therefore retains both scattering cross sections at any sample count.
     * The slow row loses Compton photons below the cutoff. */
    const double scatter = (2 + 3) * density;
    for (size_t run = 0; run < 4; ++run) {
        ASSERT_EQ(alea_nuc_mg_photon_material(&grid, &element, &density, 1, order,
                      subdivisions, run == 3 ? 1 : samples, seeds[run],
                      total[run], transfer[run], excess[run]), ALEA_OK);
        for (size_t g = 0; g < groups; ++g) {
            ASSERT(isfinite(total[run][g]));
            ASSERT_NEAR(total[run][g], 10 * density, tolerance);
            ASSERT(excess[run][g] == 0);
        }
        const double* moments = transfer[run];
        for (size_t i = 0; i < entries; ++i) {
            ASSERT(isfinite(moments[i]));
            ASSERT(fabs(moments[i]) <= moments[i % (groups * groups)] + tolerance);
        }
        ASSERT_NEAR(moments[0] + moments[1], scatter, tolerance);
        for (size_t l = 0; l <= order; ++l)
            ASSERT(moments[(l * groups + 1) * groups] == 0);
        if (run < 3) {
            ASSERT(moments[0] > 2 * density && moments[1] > 0);
            ASSERT(moments[3] > 2 * density && moments[3] < scatter);
        }
    }
    ASSERT(memcmp(total[0], total[1], sizeof(total[0])) == 0);
    ASSERT(memcmp(transfer[0], transfer[1], sizeof(transfer[0])) == 0);
    ASSERT(memcmp(excess[0], excess[1], sizeof(excess[0])) == 0);
    ASSERT(memcmp(transfer[0], transfer[2], sizeof(transfer[0])) != 0);
}

TEST(photon_material_photoelectric_excess_counts_each_cascade_before_cutoff) {
    enum { groups = 3, entries = (order + 1) * groups * groups, samples = 512 };
    double bounds[] = {0.4, 0.2, 0.05, 0.02};
    const alea_nuc_multigroup_t grid = {.n_groups = groups, .bounds = bounds};
    photon_fixture_t fixture;
    init_photon(&fixture, 8, 0, 0, (const double[]){0, 4, 4, 4}, 0);
    double absent[knots] = {-HUGE_VAL, -HUGE_VAL, -HUGE_VAL, -HUGE_VAL};
    alea_nuc_atomic_transition_t inner[] = {{2, 0, 0.08, 0.5}, {3, 4, 0.09, 1}};
    alea_nuc_atomic_transition_t middle[] = {{3, 0, 0.015, 1}};
    alea_nuc_atomic_subshell_t shells[] = {
        {1, 2, 0.1, 0.25, 2, inner, fixture.photon.ln_sigma_photoelectric, 2},
        {2, 2, 0.02, 0.5, 1, middle, absent, 1},
        {3, 2, 0.005, 0.75, 0, NULL, absent, 0},
        {4, 2, 0.005, 1, 0, NULL, absent, 0}
    };
    fixture.photon.epr_format = 3;
    fixture.photon.n_subshells = 4;
    fixture.photon.subshells = shells;
    const alea_nuc_nuclide_t* element = &fixture.element;
    const double density = 0.25;
    double total[groups], transfer[entries], excess[groups];
    ASSERT_EQ(alea_nuc_mg_photon_material(&grid, &element, &density, 1, order,
                  subdivisions, samples, 1234, total, transfer, excess), ALEA_OK);

    /* Half the cascades produce two isotropic photons, one retained. The
     * other half produce zero. The mean yield is one and mean excess is 1/2. */
    ASSERT(isfinite(total[0]) && isfinite(excess[0]) && isfinite(transfer[1]));
    ASSERT_NEAR(total[0], 1, tolerance);
    ASSERT_NEAR(excess[0], 0.5, 0.03);
    ASSERT_NEAR(transfer[1], excess[0], tolerance);
    for (size_t g = 1; g < groups; ++g)
        ASSERT(total[g] == 0 && excess[g] == 0);
    for (size_t i = 0; i < entries; ++i)
        if (i != 1) ASSERT(transfer[i] == 0);
}

TEST(photon_material_rejects_cyclic_relaxation) {
    double bounds[] = {1, 0.3}, density = 1;
    const alea_nuc_multigroup_t grid = {.n_groups = 1, .bounds = bounds};
    photon_fixture_t fixture;
    init_photon(&fixture, 8, 0, 0, (const double[]){1, 1, 1, 1}, 0);
    alea_nuc_atomic_transition_t cycle = {1, 0, 0, 1};
    alea_nuc_atomic_subshell_t shell = {
        .designator = 1, .binding_energy = 0.01, .n_transitions = 1,
        .transitions = &cycle, .ln_photoelectric_xs = fixture.photon.ln_sigma_photoelectric
    };
    fixture.photon.n_subshells = 1;
    fixture.photon.subshells = &shell;
    const alea_nuc_nuclide_t* element = &fixture.element;
    double total = -1, transfer = -2, excess = -3;
    ASSERT_EQ(alea_nuc_mg_photon_material(&grid, &element, &density, 1, 0,
        1, 1, 9, &total, &transfer, &excess), ALEA_ERR_INVALID_STATE);
    ASSERT(total == -1 && transfer == -2 && excess == -3);
}

TEST(photon_material_compton_excess_includes_scattered_primary) {
    double bounds[] = {0.12, 0.1};
    const alea_nuc_multigroup_t grid = {.n_groups = 1, .bounds = bounds};
    photon_fixture_t fixture;
    init_photon(&fixture, 2, 0, 4, (const double[knots]){0}, 0);
    /* Suppress small-angle transfers that cannot eject the bound electron. */
    double scatter_momentum[] = {0, 4, 5, 400}, scatter_factor[] = {0, 0, 1, 1};
    double profile_momentum[] = {0, 0.1}, profile_pdf[] = {10, 10}, profile_cdf[] = {0, 1};
    alea_nuc_compton_profile_t profile = {2, 2, profile_momentum, profile_pdf, profile_cdf};
    alea_nuc_compton_shell_t compton_shell = {2, 0.005, 1, 0};
    alea_nuc_atomic_transition_t line = {2, 0, 0.004, 1};
    alea_nuc_atomic_subshell_t shells[] = {
        {1, 1, 0.005, 1, 1, &line, fixture.photon.ln_sigma_photoelectric, 1},
        {2, 1, 0.001, 1, 0, NULL, fixture.photon.ln_sigma_photoelectric, 0}
    };
    fixture.photon.epr_format = 3;
    fixture.photon.n_incoherent_ff = 4;
    fixture.photon.incoherent_momentum = scatter_momentum;
    fixture.photon.incoherent_ff = scatter_factor;
    fixture.photon.n_subshells = 2;
    fixture.photon.subshells = shells;
    fixture.photon.n_compton_shells = 1;
    fixture.photon.compton_shells = &compton_shell;
    fixture.photon.n_compton_profiles = 1;
    fixture.photon.compton_profiles = &profile;
    const alea_nuc_nuclide_t* element = &fixture.element;
    const double density = 0.25;
    double total, transfer, excess;
    ASSERT_EQ(alea_nuc_mg_photon_material(&grid, &element, &density, 1, 0,
                  subdivisions, 128, 1234, &total, &transfer, &excess), ALEA_OK);

    /* Every collision has a scattered primary and a line photon. The line
     * always falls below the floor, along with some scattered primaries. */
    ASSERT(isfinite(total) && isfinite(excess));
    ASSERT_NEAR(total, 1, tolerance);
    ASSERT_NEAR(excess, total, tolerance);
    ASSERT(transfer > 0 && transfer < total);
}

static double invalid_spectrum(double incident, void* context) {
    (void)context;
    return incident < 0.5 ? NAN : 1;
}

TEST(photon_material_rejection_preserves_outputs) {
    enum { groups = 2, entries = (order + 1) * groups * groups };
    double bounds[] = {1, 0.5, 0.12}, zero_floor[] = {1, 0.5, 0};
    double duplicate_edge[] = {1, 0.5, 0.5}, inverted_edge[] = {1, 0.5, 0.6};
    double nonfinite_edge[] = {1, 0.5, NAN};
    photon_fixture_t fixture;
    init_photon(&fixture, 6, 2, 3, (const double[]){5, 5, 5, 5}, 0);
    alea_nuc_photon_data_t missing_log_xs = fixture.photon;
    missing_log_xs.ln_sigma_photoelectric = NULL;
    alea_nuc_nuclide_t broken = fixture.element;
    broken.photon = &missing_log_xs;
    alea_nuc_nuclide_t neutron = {.particle = ALEA_NUC_PARTICLE_NEUTRON};
    const struct {
        const char* description;
        double* bounds;
        const alea_nuc_nuclide_t* second;
        double density;
        size_t samples;
        alea_nuc_spectrum_fn spectrum;
    } cases[] = {
        {"zero outgoing floor", zero_floor, &fixture.element, 0.25, 4, NULL},
        {"duplicate edge", duplicate_edge, &fixture.element, 0.25, 4, NULL},
        {"inverted edge", inverted_edge, &fixture.element, 0.25, 4, NULL},
        {"nonfinite edge", nonfinite_edge, &fixture.element, 0.25, 4, NULL},
        {"negative density", bounds, &fixture.element, -0.25, 4, NULL},
        {"nonfinite density", bounds, &fixture.element, NAN, 4, NULL},
        {"zero samples", bounds, &fixture.element, 0.25, 0, NULL},
        {"neutron element", bounds, &neutron, 0.25, 4, NULL},
        {"missing log cross sections", bounds, &broken, 0.25, 4, NULL},
        {"invalid second group spectrum", bounds, &fixture.element, 0.25, 4, invalid_spectrum}
    };
    const double original_total[groups] = {-1, -2}, original_excess[groups] = {-3, -4};
    const double original_transfer[entries] = {
        -5, -6, -7, -8, -9, -10, -11, -12, -13, -14, -15, -16
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        const alea_nuc_multigroup_t grid = {
            .n_groups = groups, .bounds = cases[i].bounds, .spectrum = cases[i].spectrum
        };
        const alea_nuc_nuclide_t* elements[] = {&fixture.element, cases[i].second};
        const double density[] = {0.125, cases[i].density};
        double total[groups], transfer[entries], excess[groups];
        memcpy(total, original_total, sizeof(total));
        memcpy(transfer, original_transfer, sizeof(transfer));
        memcpy(excess, original_excess, sizeof(excess));
        alea_error_t status = alea_nuc_mg_photon_material(&grid, elements, density, 2,
            order, subdivisions, cases[i].samples, 1234, total, transfer, excess);
        ASSERT_MSG(status != ALEA_OK, cases[i].description);
        if (cases[i].samples == 0) ASSERT_EQ(status, ALEA_ERR_INVALID_ARG);
        ASSERT_MSG(memcmp(total, original_total, sizeof(total)) == 0, cases[i].description);
        ASSERT_MSG(memcmp(transfer, original_transfer, sizeof(transfer)) == 0, cases[i].description);
        ASSERT_MSG(memcmp(excess, original_excess, sizeof(excess)) == 0, cases[i].description);
    }
}

TEST(photon_material_resolves_repeated_absorption_edge) {
    double edges[] = {4, 1}, knots_mev[] = {1, 2, 2, 4};
    double log_grid[] = {0, log(2), log(2), log(4)};
    double jump[] = {0, 0, log(4), log(4)};
    double absent[] = {-INFINITY, -INFINITY, -INFINITY, -INFINITY};
    alea_nuc_photon_data_t ph = {.n_energies = 4, .energy = knots_mev,
        .ln_energy = log_grid, .ln_sigma_photoelectric = jump,
        .ln_sigma_pair = absent, .ln_sigma_coherent = absent,
        .ln_sigma_incoherent = absent};
    alea_nuc_nuclide_t atom = {.particle = ALEA_NUC_PARTICLE_PHOTON, .photon = &ph};
    const alea_nuc_nuclide_t* element = &atom;
    const alea_nuc_multigroup_t grid = {.n_groups = 1, .bounds = edges};
    double density = 0.5, total, transfer, excess;
    ASSERT_EQ(alea_nuc_mg_photon_material(&grid, &element, &density, 1, 0,
        1, 1, 9, &total, &transfer, &excess), ALEA_OK);
    /* 1 barn on [1,2), 4 barns on [2,4] with a flat incident spectrum. */
    ASSERT_NEAR(total, 1.5, tolerance);
    ASSERT_EQ(transfer, 0);
    ASSERT_EQ(excess, 0);
}

TEST(photon_material_free_electron_angular_moments) {
    /* With constant scattering function and a coherent integral linear
     * in q^2, the reference laws are Klein-Nishina and Thomson. */
    photon_fixture_t fixture;
    init_photon(&fixture, 1, 1, 1, (const double[knots]){0}, 0);
    const alea_nuc_nuclide_t* element = &fixture.element;
    double edges[] = {0.52, 0.50, 0.15}, density = 1;
    const alea_nuc_multigroup_t grid = {.n_groups = 2, .bounds = edges};
    double total[2], matrix[12], excess[2];
    ASSERT_EQ(alea_nuc_mg_photon_material(&grid, &element, &density, 1, 2,
        1, 4096, 951, total, matrix, excess), ALEA_OK);
    /* All fast-row scattering stays above 0.15 MeV. The Thomson moments
     * are 1, 0 and 1/10. Integrate the Compton moments independently. */
    double reference[] = {1, 0, 0.1};
    enum { energies = 32, angles = 2048 };
    for (int i = 0; i < energies; ++i) {
        double energy_in = 0.50 + 0.02*(i+0.5)/energies;
        double moments[3] = {0};
        for (int j = 0; j < angles; ++j) {
            double mu = -1 + 2.0*(j+0.5)/angles;
            double r = 1/(1 + energy_in/annihilation_energy*(1-mu));
            double kernel = r*r*(r + 1/r - 1 + mu*mu);
            moments[0] += kernel;
            moments[1] += kernel*mu;
            moments[2] += kernel*(1.5*mu*mu-0.5);
        }
        for (int l = 0; l <= 2; ++l)
            reference[l] += moments[l]/moments[0]/energies;
    }
    ASSERT_NEAR(matrix[0]+matrix[1], reference[0], tolerance);
    for (int l = 1; l <= 2; ++l)
        ASSERT_NEAR(matrix[4*l]+matrix[4*l+1], reference[l], 0.025);
}

TEST_MAIN()
