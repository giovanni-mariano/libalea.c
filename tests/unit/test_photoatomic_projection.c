// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "nucdata/nuclear_internal.h"

typedef struct {
    alea_nuc_rng_t rng;
    bool select;
} collision_draws_t;

static double draw_for_only_channel(void* context) {
    collision_draws_t* draws = context;
    if (draws->select) {
        draws->select = false;
        return 0.0;
    }
    return alea_nuc_rng_uniform(&draws->rng);
}

TEST(photoatomic_scattering_matches_independent_continuous_energy_streams) {
    double energy[] = {0.01, 1.0};
    double ln_energy[] = {log(0.01), log(1.0)};
    double active[] = {0.0, 0.0}, absent[] = {-INFINITY, -INFINITY};
    double momentum[] = {0.0, 10.0};
    double integral[] = {0.0, 1.0}, scattering_function[] = {1.0, 1.0};
    alea_nuc_photon_data_t photoatomic = {
        .n_energies = 2, .energy = energy, .ln_energy = ln_energy,
        .ln_sigma_photoelectric = absent, .ln_sigma_pair = absent,
        .n_coherent_ff = 2, .coherent_momentum = momentum,
        .coherent_ff_cumulative = integral,
        .n_incoherent_ff = 2, .incoherent_momentum = momentum,
        .incoherent_ff = scattering_function
    };
    const alea_nuc_nuclide_t element = {
        .particle = ALEA_NUC_PARTICLE_PHOTON, .photon = &photoatomic
    };
    double bounds[] = {0.1, 0.09, 0.08, 0.075};
    enum { groups = 3, order = 2, samples = 256, entries = (order + 1) * groups };
    const alea_nuc_multigroup_t grid = {.n_groups = groups, .bounds = bounds};
    const double xs[] = {2.0, 3.0, 0.0, 0.0}, weight = 0.5;
    const uint64_t seed = 41, event = UINT64_C(0x700000005);
    double scratch[entries], row[entries], expected[entries];
    for (size_t i = 0; i < entries; ++i) row[i] = expected[i] = 0.25;
    double excess = 0.5;
    alea_nuc_secondary_buffer_t buffer = {0};
    ASSERT_EQ(alea_nuc_mg_photoatomic_project(&element, 0.1, xs, &grid, order,
        samples, seed, event, weight, scratch, row, &excess, &buffer), ALEA_OK);
    ASSERT_EQ(excess, 0.5);
    ASSERT_EQ(buffer.count, 0);

    const alea_nuc_particle_state_t incident = {
        .type = ALEA_NUC_PARTICLE_PHOTON, .energy = 0.1,
        .direction = {0.0, 0.0, 1.0}, .weight = 1.0
    };
    for (uint32_t channel = 0; channel < 2; ++channel) {
        photoatomic.ln_sigma_coherent = channel == 0 ? active : absent;
        photoatomic.ln_sigma_incoherent = channel == 1 ? active : absent;
        collision_draws_t draws;
        ASSERT_EQ(alea_nuc_rng_init(&draws.rng, seed, 7, channel, 5,
            ALEA_NUC_RNG_COLLISION), ALEA_OK);
        double moments[entries] = {0.0};
        for (size_t i = 0; i < samples; ++i) {
            alea_nuc_collision_result_t result;
            draws.select = true;
            ASSERT_EQ(alea_nuc_sample_photon_collision(&element, &incident,
                draw_for_only_channel, &draws, &result), ALEA_OK);
            ASSERT_EQ(result.mt, channel == 0 ? 502 : 504);
            double outgoing = result.outgoing.energy, mu = result.mu_lab;
            size_t h = 0;
            while (h < groups && outgoing < bounds[h + 1]) ++h;
            if (h == groups) continue;
            moments[h] += 1.0;
            moments[groups + h] += mu;
            moments[2 * groups + h] += 0.5 * (3.0 * mu * mu - 1.0);
        }
        for (size_t i = 0; i < entries; ++i)
            expected[i] += weight * xs[channel] * moments[i] / samples;
    }
    ASSERT(row[0] > 1.25 && row[1] > 0.25 && row[2] > 0.25);
    ASSERT(row[0] + row[1] + row[2] < 3.25);
    for (size_t i = 0; i < entries; ++i) ASSERT_NEAR(row[i], expected[i], 2e-15);
}

TEST(photoelectric_cascade_counts_excess_before_cutoff_and_scores_isotropic_lines) {
    double energy[] = {0.01, 1.0};
    double ln_energy[] = {log(0.01), log(1.0)};
    double active[] = {0.0, 0.0};
    alea_nuc_atomic_transition_t inner[] = {{2, 0, 0.08, 0.5}, {2, 3, 0.07, 1.0}};
    alea_nuc_atomic_transition_t middle[] = {{3, 0, 0.015, 1.0}};
    alea_nuc_atomic_subshell_t shells[] = {
        {.designator = 1, .binding_energy = 0.1, .n_transitions = 2,
         .transitions = inner, .ln_photoelectric_xs = active, .max_relaxation_photons = 2},
        {.designator = 2, .binding_energy = 0.02, .n_transitions = 1,
         .transitions = middle, .max_relaxation_photons = 1},
        {.designator = 3, .binding_energy = 0.005}
    };
    alea_nuc_photon_data_t photoatomic = {.n_energies = 2, .energy = energy,
        .ln_energy = ln_energy, .n_subshells = 3, .subshells = shells};
    const alea_nuc_nuclide_t element = {.particle = ALEA_NUC_PARTICLE_PHOTON,
        .photon = &photoatomic};
    alea_nuc_particle_state_t particles[2];
    alea_nuc_secondary_buffer_t buffer = {.particles = particles, .capacity = 2};
    double bounds[] = {1.0, 0.08, 0.02};
    const alea_nuc_multigroup_t grid = {.n_groups = 2, .bounds = bounds};
    const double xs[] = {0.0, 0.0, 4.0, 0.0};
    double scratch[6], cutoff[6] = {0.0}, full[6] = {0.0};
    double excess = 0.0, full_excess = 0.0;
    ASSERT_EQ(alea_nuc_mg_photoatomic_project(&element, 1.0, xs, &grid, 2,
        2048, 41, 5, 0.5, scratch, cutoff, &excess, &buffer), ALEA_OK);
    bounds[2] = 0.015;
    ASSERT_EQ(alea_nuc_mg_photoatomic_project(&element, 1.0, xs, &grid, 2,
        2048, 41, 5, 0.5, scratch, full, &full_excess, &buffer), ALEA_OK);
    ASSERT_EQ(buffer.count, 0);
    ASSERT_NEAR(excess, 1.0, 0.08);
    ASSERT_EQ(cutoff[0], excess);
    ASSERT_EQ(cutoff[1], 0.0);
    ASSERT_EQ(full[0], cutoff[0]);
    ASSERT_EQ(full[1], 2.0);
    ASSERT_EQ(full_excess, excess);
    for (size_t i = 2; i < 6; ++i) {
        ASSERT_EQ(cutoff[i], 0.0);
        ASSERT_EQ(full[i], 0.0);
    }
}

TEST(bound_compton_counts_the_scattered_primary_and_relaxation_photon) {
    double momentum[] = {0.0, 100.0}, factor[] = {1.0, 1.0};
    double profile_momentum[] = {0.0, 1.0};
    double profile_pdf[] = {1.0, 1.0}, profile_cdf[] = {0.0, 1.0};
    alea_nuc_compton_profile_t profile = {2, 2, profile_momentum, profile_pdf, profile_cdf};
    /* The zero-binding profile remains accessible at forward angles. Only
     * the positive-binding shell can make the relaxation line. */
    alea_nuc_compton_shell_t compton[] = {{1.0, 0.005, 0.5, 0}, {1.0, 0.0, 1.0, 0}};
    alea_nuc_atomic_transition_t transition = {2, 0, 0.003, 1.0};
    alea_nuc_atomic_subshell_t shells[] = {
        {.designator = 1, .binding_energy = 0.005, .compton_vacancy_probability = 0.5,
         .n_transitions = 1, .transitions = &transition, .max_relaxation_photons = 1},
        {.designator = 2, .binding_energy = 0.001, .compton_vacancy_probability = 1.0}
    };
    alea_nuc_photon_data_t photoatomic = {
        .n_incoherent_ff = 2, .incoherent_momentum = momentum, .incoherent_ff = factor,
        .n_compton_profiles = 1, .compton_profiles = &profile,
        .n_compton_shells = 2, .compton_shells = compton,
        .n_subshells = 2, .subshells = shells
    };
    const alea_nuc_nuclide_t element = {.particle = ALEA_NUC_PARTICLE_PHOTON,
        .photon = &photoatomic};
    alea_nuc_particle_state_t particle;
    alea_nuc_secondary_buffer_t buffer = {.particles = &particle, .capacity = 1};
    double bounds[] = {0.2, 0.05, 0.003};
    const alea_nuc_multigroup_t grid = {.n_groups = 2, .bounds = bounds};
    const double xs[] = {0.0, 4.0, 0.0, 0.0};
    double scratch[6], full[6] = {0.0}, cutoff[6] = {0.0};
    double excess = 0.0, cutoff_excess = 0.0;
    ASSERT_EQ(alea_nuc_mg_photoatomic_project(&element, 0.1, xs, &grid, 2,
        512, 41, 5, 0.5, scratch, full, &excess, &buffer), ALEA_OK);
    ASSERT_EQ(full[0], 2.0);
    ASSERT(excess > 0.0 && excess < full[0]);
    ASSERT_EQ(full[1], excess);
    ASSERT_EQ(full[3], 0.0);
    ASSERT_EQ(full[5], 0.0);

    bounds[2] = 0.01;
    ASSERT_EQ(alea_nuc_mg_photoatomic_project(&element, 0.1, xs, &grid, 2,
        512, 41, 5, 0.5, scratch, cutoff, &cutoff_excess, &buffer), ALEA_OK);
    ASSERT_EQ(buffer.count, 0);
    ASSERT_EQ(cutoff_excess, excess);
    for (size_t l = 0; l <= 2; ++l) {
        ASSERT_EQ(cutoff[2*l], full[2*l]);
        ASSERT_EQ(cutoff[2*l + 1], 0.0);
    }

    /* Reject the scattered primary as well and retain the same excess. */
    bounds[1] = 0.15;
    bounds[2] = 0.1;
    memset(cutoff, 0, sizeof(cutoff));
    cutoff_excess = 0.0;
    ASSERT_EQ(alea_nuc_mg_photoatomic_project(&element, 0.1, xs, &grid, 2,
        512, 41, 5, 0.5, scratch, cutoff, &cutoff_excess, &buffer), ALEA_OK);
    ASSERT_EQ(cutoff_excess, excess);
    for (size_t i = 0; i < 6; ++i) ASSERT_EQ(cutoff[i], 0.0);
}

TEST(pair_projection_is_deterministic_at_group_edges_and_beyond_cutoff) {
    const double rest = ALEA_NUC_ELECTRON_REST_MEV;
    double bounds[][3] = {{rest, 0.4, 0.2}, {2.0, rest, 0.2}, {2.0, 1.0, rest},
                          {2.0, 1.0, 0.6}, {0.4, 0.3, 0.2}};
    const size_t group[] = {0, 0, 1, 2, 2};
    alea_nuc_photon_data_t photoatomic = {0};
    const alea_nuc_nuclide_t element = {.particle = ALEA_NUC_PARTICLE_PHOTON,
        .photon = &photoatomic};
    const double xs[] = {0.0, 0.0, 0.0, 3.0};
    alea_nuc_secondary_buffer_t buffer = {0};
    enum { order = 32, entries = (order + 1) * 2 };
    for (size_t i = 0; i < sizeof(group) / sizeof(*group); ++i) {
        const alea_nuc_multigroup_t grid = {.n_groups = 2, .bounds = bounds[i]};
        double scratch[entries], row[entries], replay[entries];
        for (size_t j = 0; j < entries; ++j) row[j] = replay[j] = 0.25;
        double excess = 0.25, replay_excess = 0.25;
        ASSERT_EQ(alea_nuc_mg_photoatomic_project(&element, 2.0, xs, &grid, order,
            1, 7, 0, 0.5, scratch, row, &excess, &buffer), ALEA_OK);
        ASSERT_EQ(alea_nuc_mg_photoatomic_project(&element, 2.0, xs, &grid, order,
            4096, 42, 3, 0.5, scratch, replay, &replay_excess, &buffer), ALEA_OK);
        ASSERT_EQ(excess, 1.75);
        ASSERT_EQ(replay_excess, excess);
        ASSERT(memcmp(row, replay, sizeof(row)) == 0);
        for (size_t j = 0; j < entries; ++j)
            ASSERT_EQ(row[j], 0.25 + (group[i] < 2 && j == group[i] ? 3.0 : 0.0));

        ASSERT_EQ(alea_nuc_mg_photoatomic_project(&element, 2.0, xs, &grid, order,
            0, 7, 0, 0.0, scratch, row, &excess, &buffer), ALEA_ERR_INVALID_ARG);
        ASSERT(memcmp(row, replay, sizeof(row)) == 0);
        ASSERT_EQ(excess, replay_excess);
    }
}

TEST_MAIN()
