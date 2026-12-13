// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "nucdata/nuclear_internal.h"
#include <float.h>

static alea_error_t prepare_channel(alea_nuc_nuclide_t* target,
    alea_nuc_photon_production_t* production,
    alea_nuc_prepared_photon_production_t* channel) {
    static double energy[] = {1.0}, yield[] = {1.0};
    *target = (alea_nuc_nuclide_t){
        .particle = ALEA_NUC_PARTICLE_NEUTRON, .n_photon_productions = 1,
        .photon_productions = production
    };
    production->mf = 12;
    production->parent_mt = 102;
    production->n_energies = 1;
    production->energy = energy;
    production->values = yield;
    return alea_nuc_prepare_photon_production(target, production, channel);
}

TEST(primary_line_preserves_edges_and_mixes_angular_tables) {
    double bounds[] = {5.0, 3.0, 1.0};
    const alea_nuc_multigroup_t photons = {.n_groups = 2, .bounds = bounds};
    double energy[] = {2.0, 10.0};
    double cosine[] = {-1.0, 1.0}, cdf[] = {0.0, 1.0};
    double falling[] = {1.0, 0.0}, rising[] = {0.0, 1.0};
    alea_nuc_angular_point_t points[] = {
        {.type = ALEA_NUC_ANG_TABULAR, .interpolation = 2, .n_cosines = 2,
         .cosine = cosine, .pdf = falling, .cdf = cdf},
        {.type = ALEA_NUC_ANG_TABULAR, .interpolation = 2, .n_cosines = 2,
         .cosine = cosine, .pdf = rising, .cdf = cdf}
    };
    alea_nuc_angular_dist_t angular = {.n_energies = 2, .energy = energy, .data = points};
    alea_nuc_energy_dist_t law = {
        .law = ALEA_NUC_ELAW_DISCRETE_PHOTON, .discrete_photon_primary = 2,
        .discrete_photon_energy = 1.0, .discrete_photon_awr = 1.0
    };
    alea_nuc_photon_production_t production = {.angular = &angular, .spectrum = &law};
    alea_nuc_nuclide_t target;
    alea_nuc_prepared_photon_production_t channel;
    ASSERT_EQ(prepare_channel(&target, &production, &channel), ALEA_OK);

    const struct { double energy; int group; double first; } cases[] = {
        {4.0, 0, -0.5}, {8.0, 0, 0.5}, {0.0, 1, -1.0}, {10.0, -1, 0.0}
    };
    enum { order = 32, entries = 2 * (order + 1) };
    for (size_t j = 0; j < sizeof(cases) / sizeof(*cases); ++j) {
        double scratch[entries], row[entries], replay[entries];
        for (size_t i = 0; i < entries; ++i) row[i] = replay[i] = 0.25;
        ASSERT_EQ(alea_nuc_mg_photon_project(&channel, cases[j].energy, &photons,
            order, 1, 7, 0, 3.0, scratch, row), ALEA_OK);
        ASSERT_EQ(alea_nuc_mg_photon_project(&channel, cases[j].energy, &photons,
            order, 41, 12, 4, 3.0, scratch, replay), ALEA_OK);
        ASSERT(memcmp(row, replay, sizeof(row)) == 0);
        for (size_t i = 0; i < entries; ++i) ASSERT(isfinite(row[i]));
        for (int group = 0; group < 2; ++group) {
            ASSERT_NEAR(row[group], 0.25 + (group == cases[j].group ? 3.0 : 0.0), 2e-15);
            ASSERT_NEAR(row[2 + group],
                0.25 + (group == cases[j].group ? cases[j].first : 0.0), 2e-15);
        }
        for (size_t i = 4; i < entries; ++i) ASSERT_NEAR(row[i], 0.25, 2e-15);
    }

    law.discrete_photon_primary = 1;
    production.angular = NULL;
    ASSERT_EQ(prepare_channel(&target, &production, &channel), ALEA_OK);
    double scratch[6], row[6] = {0.0};
    ASSERT_EQ(alea_nuc_mg_photon_project(&channel, 8.0, &photons, 2, 1, 7, 0,
        3.0, scratch, row), ALEA_OK);
    ASSERT_EQ(row[1], 3.0);
    for (size_t i = 0; i < 6; ++i) {
        ASSERT(isfinite(row[i]));
        ASSERT_NEAR(row[i], i == 1 ? 3.0 : 0.0, 2e-15);
    }
}

TEST(tabular_photons_integrate_exact_energy_probabilities_and_angles) {
    double bounds[] = {4.0, 2.0, 1.5};
    const alea_nuc_multigroup_t photons = {.n_groups = 2, .bounds = bounds};
    double incident[] = {1.0}, outgoing[] = {2.0, 1.0, 5.0};
    double pdf[] = {0.0, 0.125, 0.125}, cdf[] = {0.5, 0.5, 1.0};
    double* energies[] = {outgoing}, *densities[] = {pdf}, *cumulative[] = {cdf};
    int interpolation[] = {1}, one_line[] = {1}, counts[] = {3};
    alea_nuc_energy_dist_t law = {
        .law = ALEA_NUC_ELAW_CONT_TABULAR,
        .tab = {.n_ein = 1, .ein = incident, .interpolation = interpolation,
                .n_discrete = one_line, .n_eout = counts, .eout = energies,
                .pdf = densities, .cdf = cumulative}
    };
    double cosine[] = {-1.0, 1.0}, rising[] = {0.0, 1.0}, angular_cdf[] = {0.0, 1.0};
    alea_nuc_angular_point_t point = {
        .type = ALEA_NUC_ANG_TABULAR, .interpolation = 2, .n_cosines = 2,
        .cosine = cosine, .pdf = rising, .cdf = angular_cdf
    };
    alea_nuc_angular_dist_t angular = {.n_energies = 1, .energy = incident, .data = &point};
    alea_nuc_photon_production_t production = {.angular = &angular, .spectrum = &law};
    alea_nuc_nuclide_t target;
    alea_nuc_prepared_photon_production_t channel;
    ASSERT_EQ(prepare_channel(&target, &production, &channel), ALEA_OK);

    enum { order = 32, entries = 2 * (order + 1) };
    double scratch[entries], row[entries];
    for (size_t i = 0; i < entries; ++i) row[i] = 0.25;
    const double mass[] = {0.75, 0.0625};
    ASSERT_EQ(alea_nuc_mg_photon_project(&channel, 1.0, &photons, order, 1, 9, 0,
        3.0, scratch, row), ALEA_OK);
    for (size_t i = 0; i < entries; ++i) ASSERT(isfinite(row[i]));
    for (size_t group = 0; group < 2; ++group) {
        ASSERT_NEAR(row[group], 0.25 + 3.0 * mass[group], 2e-15);
        ASSERT_NEAR(row[2 + group], 0.25 + mass[group], 2e-15);
    }
    for (size_t i = 4; i < entries; ++i) ASSERT_NEAR(row[i], 0.25, 2e-15);
}

TEST(tabular_photons_sample_when_energy_probabilities_are_unsupported) {
    double bounds[] = {4.0, 3.0, 2.0};
    const alea_nuc_multigroup_t photons = {.n_groups = 2, .bounds = bounds};
    double incident[] = {1.0, 2.0}, line[] = {1.0}, continuum[] = {2.0, 4.0};
    double line_pdf[] = {0.0}, line_cdf[] = {1.0};
    double flat[] = {0.5, 0.5}, cdf[] = {0.0, 1.0};
    double* energies[] = {line, continuum}, *densities[] = {line_pdf, flat};
    double* cumulative[] = {line_cdf, cdf};
    int interpolation[] = {0, 1}, lines[] = {1, 0}, counts[] = {1, 2};
    alea_nuc_energy_dist_t law = {
        .law = ALEA_NUC_ELAW_CONT_TABULAR,
        .tab = {.n_ein = 2, .ein = incident, .interpolation = interpolation,
                .n_discrete = lines, .n_eout = counts, .eout = energies,
                .pdf = densities, .cdf = cumulative}
    };
    alea_nuc_photon_production_t production = {.spectrum = &law};
    alea_nuc_nuclide_t target;
    alea_nuc_prepared_photon_production_t channel;
    ASSERT_EQ(prepare_channel(&target, &production, &channel), ALEA_OK);

    /* At the upper incident knot the existing sampler always selects the
     * continuum, although the exact path cannot pair its discrete lines. */
    double scratch[2], row[2] = {0.0};
    ASSERT_EQ(alea_nuc_mg_photon_probabilities(&channel, 2.0, &photons, scratch),
        ALEA_ERR_UNSUPPORTED);
    ASSERT_EQ(alea_nuc_mg_photon_project(&channel, 2.0, &photons, 0, 1, 7, 0,
        2.0, scratch, row), ALEA_OK);
    ASSERT((row[0] == 2.0 && row[1] == 0.0) || (row[0] == 0.0 && row[1] == 2.0));
}

TEST(photon_projection_preserves_sampled_energy_angle_correlation_and_cutoff) {
    double bounds[] = {4.0, 2.0, 1.0};
    const alea_nuc_multigroup_t photons = {.n_groups = 2, .bounds = bounds};
    double incident[] = {1.0}, outgoing[] = {0.5, 1.0, 4.0};
    double pdf[] = {0.0, 0.0, 0.0}, cdf[] = {1.0 / 3.0, 2.0 / 3.0, 1.0};
    double* energies[] = {outgoing}, *densities[] = {pdf}, *cumulative[] = {cdf};
    int interpolation[] = {0}, counts[] = {3};
    double backward[] = {-1.0, 0.0}, forward[] = {0.0, 1.0};
    double angular_pdf[] = {1.0, 1.0}, angular_cdf[] = {0.0, 1.0};
    alea_nuc_angular_point_t points[] = {
        {.type = ALEA_NUC_ANG_ISOTROPIC},
        {.type = ALEA_NUC_ANG_TABULAR, .interpolation = 1, .n_cosines = 2,
         .cosine = backward, .pdf = angular_pdf, .cdf = angular_cdf},
        {.type = ALEA_NUC_ANG_TABULAR, .interpolation = 1, .n_cosines = 2,
         .cosine = forward, .pdf = angular_pdf, .cdf = angular_cdf}
    };
    alea_nuc_angular_point_t* angles[] = {points};
    alea_nuc_energy_dist_t law = {
        .law = ALEA_NUC_ELAW_CORRELATED,
        .tab = {.n_ein = 1, .ein = incident, .interpolation = interpolation,
                .n_discrete = counts, .n_eout = counts, .eout = energies,
                .pdf = densities, .cdf = cumulative, .correlated_mu = angles}
    };
    alea_nuc_photon_production_t production = {.spectrum = &law};
    alea_nuc_nuclide_t target;
    alea_nuc_prepared_photon_production_t channel;
    ASSERT_EQ(prepare_channel(&target, &production, &channel), ALEA_OK);

    enum { samples = 4096 };
    const uint64_t seed = 41, event = UINT64_C(0x700000005);
    double scratch[6], row[6] = {0.0}, replay[6] = {0.0}, other_event[6] = {0.0};
    ASSERT_EQ(alea_nuc_mg_photon_project(&channel, 1.0, &photons, 2, samples,
        seed, event, 3.0, scratch, row), ALEA_OK);
    ASSERT_EQ(alea_nuc_mg_photon_project(&channel, 1.0, &photons, 2, samples,
        seed, event, 3.0, scratch, replay), ALEA_OK);
    ASSERT(memcmp(row, replay, sizeof(row)) == 0);
    ASSERT_EQ(alea_nuc_mg_photon_project(&channel, 1.0, &photons, 2, samples,
        seed, event + (UINT64_C(1) << 32), 3.0, scratch, other_event), ALEA_OK);
    ASSERT(memcmp(row, other_event, sizeof(row)) != 0);

    /* Each retained line has probability 1/3 and cosine uniform over one
     * hemisphere. The remaining 1/3 falls below the outgoing cutoff. */
    const double expected[] = {1.0, 1.0, 0.5, -0.5, 0.0, 0.0};
    for (size_t i = 0; i < 6; ++i) {
        ASSERT(isfinite(row[i]));
        ASSERT_NEAR(row[i], expected[i], 0.07);
    }

    alea_nuc_rng_t rng;
    ASSERT_EQ(alea_nuc_rng_init(&rng, seed, 7, 0, 5, ALEA_NUC_RNG_COLLISION), ALEA_OK);
    const alea_nuc_particle_state_t neutron = {
        .type = ALEA_NUC_PARTICLE_NEUTRON, .energy = 1.0,
        .weight = 1.0, .direction = {0.0, 0.0, 1.0}
    };
    double sums[6] = {0.0};
    for (size_t i = 0; i < samples; ++i) {
        alea_nuc_particle_state_t photon;
        ASSERT_EQ(alea_nuc_sample_prepared_photon_production(&channel, &neutron,
            alea_nuc_rng_uniform, &rng, &photon), ALEA_OK);
        if (photon.energy == 0.5) continue;
        size_t group = photon.energy == 4.0 ? 0 : 1;
        double mu = photon.direction[2];
        sums[group] += 1.0;
        sums[2 + group] += mu;
        sums[4 + group] += (3.0 * mu * mu - 1.0) / 2.0;
    }
    for (size_t i = 0; i < 6; ++i)
        ASSERT_NEAR(row[i], 3.0 * sums[i] / samples, 2e-15);
}

TEST(photon_projection_preserves_row_on_errors) {
    double bounds[] = {2.0, 0.0};
    const alea_nuc_multigroup_t photons = {.n_groups = 1, .bounds = bounds};
    double knots[] = {1.0}, probability[] = {0.5};
    alea_nuc_energy_dist_t negative_level = {
        .law = ALEA_NUC_ELAW_LEVEL, .level_A = 2.0, .level_Q = 1.0
    };
    alea_nuc_energy_dist_t law = {
        .law = ALEA_NUC_ELAW_DISCRETE_PHOTON,
        .discrete_photon_energy = 1.0, .discrete_photon_awr = 1.0,
        .n_energies = 1, .energy = knots, .probability = probability,
        .next = &negative_level
    };
    double forward[33];
    for (size_t i = 0; i < 33; ++i) forward[i] = 1.0;
    alea_nuc_angular_point_t point = {
        .type = ALEA_NUC_ANG_EQUIPROBABLE, .n_cosines = 33, .cosine = forward
    };
    alea_nuc_angular_dist_t angular = {.n_energies = 1, .energy = knots, .data = &point};
    alea_nuc_photon_production_t production = {.spectrum = &law, .angular = &angular};
    alea_nuc_nuclide_t target;
    alea_nuc_prepared_photon_production_t channel;
    ASSERT_EQ(prepare_channel(&target, &production, &channel), ALEA_OK);

    const double initial[] = {-DBL_MAX, DBL_MAX};
    double scratch[2], row[2];
    /* Confirm that the stream produces a retained photon before the error. */
    double first[2] = {0.0};
    ASSERT_EQ(alea_nuc_mg_photon_project(&channel, 1.0, &photons, 1, 1, 41, 0,
        1.0, scratch, first), ALEA_OK);
    ASSERT_EQ(first[0], 1.0);
    memcpy(row, initial, sizeof(row));
    ASSERT_EQ(alea_nuc_mg_photon_project(&channel, 1.0, &photons, 1, 64, 41, 0,
        1.0, scratch, row), ALEA_ERR_INVALID_ARG);
    ASSERT(memcmp(row, initial, sizeof(row)) == 0);

    law.next = NULL;
    ASSERT_EQ(prepare_channel(&target, &production, &channel), ALEA_OK);
    ASSERT_EQ(alea_nuc_mg_photon_project(&channel, 1.0, &photons, 1, 0, 41, 0,
        0.0, scratch, row), ALEA_ERR_INVALID_ARG);
    ASSERT(memcmp(row, initial, sizeof(row)) == 0);
    ASSERT_EQ(alea_nuc_mg_photon_project(&channel, 1.0, &photons, 1, 1, 41, 0,
        DBL_MAX, scratch, row), ALEA_ERR_OVERFLOW);
    ASSERT(memcmp(row, initial, sizeof(row)) == 0);
}

TEST_MAIN()
