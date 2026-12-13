// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

/** @file test_photoatomic_relaxation.c
 *  @brief Pinned validation of decoded photoatomic fluorescence metadata
 */

#include "alea_nucdata.h"
#include "alea_test.h"

#define XSDIR "njoy-test59/xsdir"

TEST(njoy59_decodes_averaged_fluorescence_block) {
    alea_nuc_xsdir_t* xsdir = alea_nuc_xsdir_load(XSDIR);
    if (!xsdir) SKIP("NJOY2016 test 59 data not downloaded");
    alea_nuc_nuclide_t* uranium =
        alea_nuc_xsdir_get_nuclide(xsdir, "92000.31p");
    ASSERT_NOT_NULL(uranium);
    ASSERT_NOT_NULL(uranium->photon);
    const alea_nuc_photon_data_t* photon = uranium->photon;
    ASSERT_EQ(photon->n_fluorescence, 6);

    const double edge[] = {
        0.019962, 0.019962, 0.11561, 0.11561, 0.11561, 0.11561
    };
    const double phi[] = {
        0.25821941822, 1.0, 2.57079117311,
        3.55254965665, 4.10152778392, 4.2424694148
    };
    const double yield[] = {
        0.0, 0.329284393225, 1.82993490556,
        2.76785485095, 3.29231941509, 3.42696756834
    };
    const double energy[] = {
        0.0, 0.014836536586, 0.098928,
        0.095066, 0.111541736024, 0.115012586119
    };
    for (int i = 0; i < 6; i++) {
        ASSERT_NEAR(photon->fluorescence_edge[i], edge[i], 1e-14);
        ASSERT_NEAR(photon->fluorescence_phi[i], phi[i], 1e-13);
        ASSERT_NEAR(photon->fluorescence_yield[i], yield[i], 1e-13);
        ASSERT_NEAR(photon->fluorescence_energy[i], energy[i], 1e-13);
    }
    alea_nuc_xsdir_free(xsdir);
}

/* Illuminate the full top group and a narrow band in each lower group.
 * This keeps the test fast while retaining all scattered 2 MeV photons. */
static double photon_weight(double energy, void* context) {
    (void)context;
    return energy >= 1.998 || (energy >= 0.508 && energy < 0.511);
}

TEST(njoy59_photon_transport_matches_collision_samples) {
    alea_nuc_xsdir_t* xsdir = alea_nuc_xsdir_load(XSDIR);
    if (!xsdir) SKIP("NJOY2016 test 59 data not downloaded");
    const alea_nuc_nuclide_t* element = alea_nuc_xsdir_get_nuclide(xsdir, "92000.31p");
    ASSERT(element && element->photon);
    ASSERT_EQ(element->photon->n_subshells, 0);
    ASSERT_EQ(element->photon->n_compton_profiles, 0);
    enum { groups = 3, degrees = 3, energies = 128, draws = 512 };
    double edges[] = {2.01, 2, 0.51099895069, 0.2};
    const alea_nuc_multigroup_t grid = {.n_groups = groups, .bounds = edges,
        .spectrum = photon_weight};
    const double density = 0.04;
    double total[groups], matrix[degrees*groups*groups], excess[groups];
    ASSERT_EQ(alea_nuc_mg_photon_material(&grid, &element, &density, 1, degrees-1,
        1, 512, 718, total, matrix, excess), ALEA_OK);

    /* Compare stratified group generation with ordinary analog collisions
     * on a separate uniform incident grid. Score both annihilation photons. */
    double reference[degrees][groups] = {{0}};
    double attenuation = 0, pair = 0, photoelectric = 0;
    for (int i = 0; i < energies; ++i) {
        double e = 2 + 0.01*(i+0.5)/energies;
        double absorption = alea_nuc_photon_xs_photoelectric(element, e);
        double conversion = alea_nuc_photon_xs_pair(element, e);
        double xs = absorption + conversion + alea_nuc_photon_xs_coherent(element, e)
                    + alea_nuc_photon_xs_incoherent(element, e);
        attenuation += density*xs/energies;
        pair += density*conversion/energies;
        photoelectric += density*absorption/energies;
        const alea_nuc_particle_state_t in = {.type = ALEA_NUC_PARTICLE_PHOTON,
            .energy = e, .direction = {0, 0, 1}, .weight = 1};
        alea_nuc_rng_t rng;
        ASSERT_EQ(alea_nuc_rng_init(&rng, 189, i, 0, 0, ALEA_NUC_RNG_COLLISION), ALEA_OK);
        for (int j = 0; j < draws; ++j) {
            alea_nuc_particle_state_t particles[3];
            alea_nuc_secondary_buffer_t buffer = {.particles = particles, .capacity = 2};
            alea_nuc_collision_result_t result;
            ASSERT_EQ(alea_nuc_sample_photon_collision_with_secondaries(element, &in,
                alea_nuc_rng_uniform, &rng, &buffer, &result), ALEA_OK);
            if (result.outcome == ALEA_NUC_OUTCOME_SCATTERED)
                particles[buffer.count++] = result.outgoing;
            for (size_t k = 0; k < buffer.count; ++k) {
                int h = 0;
                while (h < groups && particles[k].energy < edges[h+1]) ++h;
                ASSERT(h < groups && particles[k].energy <= edges[0]);
                double mu = particles[k].direction[2];
                double w = density*xs/(energies*draws);
                reference[0][h] += w;
                reference[1][h] += w*mu;
                reference[2][h] += w*(1.5*mu*mu-0.5);
            }
        }
    }
    ASSERT(pair > 0 && photoelectric > 0);
    ASSERT_NEAR(total[0], attenuation, 1e-7*attenuation);
    ASSERT_NEAR(excess[0], pair, 1e-7*attenuation);
    ASSERT_NEAR(matrix[0]+matrix[1]+matrix[2], total[0]+excess[0]-photoelectric,
                1e-7*attenuation);
    for (int l = 0; l < degrees; ++l)
        for (int h = 0; h < groups; ++h)
            ASSERT_NEAR(matrix[l*groups*groups+h], reference[l][h], 0.02*attenuation);
    alea_nuc_xsdir_free(xsdir);
}

TEST_MAIN()
