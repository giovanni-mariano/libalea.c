// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_nucdata.h"
#include "alea_diagnostics.h"
#include "alea_test.h"
#include <math.h>

static double flat_spectrum(double energy, void* context) {
    (void)energy;
    (void)context;
    return 1;
}

TEST(ni61_elastic_transfer_matches_collision_samples) {
    alea_nuc_xsdir_t* xsdir = alea_nuc_xsdir_load("njoy-test08/xsdir");
    if (!xsdir) SKIP("Run make data-njoy-test08 for the pinned Ni-61 ACE table");
    const alea_nuc_nuclide_t* nuc = alea_nuc_xsdir_get_nuclide(xsdir, "28061.00c");
    ASSERT(nuc);
    enum { groups = 3, degrees = 3, energies = 16, samples = 1024 };
    const double edges[] = {14.2, 14, 13.8, 13};
    const double density = 0.08;
    alea_nuc_multigroup_t* grid = alea_nuc_mg_create(groups, edges);
    ASSERT(grid);
    alea_nuc_mg_set_spectrum(grid, flat_spectrum, NULL);
    double total[groups], transfer[degrees*groups*groups];
    ASSERT_EQ(alea_nuc_mg_elastic_material(grid, &nuc, &density, 1, degrees-1,
                                           4, total, transfer), ALEA_OK);

    /* The fixture brackets the incident group with angular tables at 14 and
     * 15 MeV. Stratify the two choices explicitly, then sample each inverse
     * CDF. Derive lab angle from outgoing speed and CM longitudinal velocity. */
    double reference[degrees][groups] = {{0}};
    double elastic = 0;
    for (int i = 0; i < energies; ++i) {
        double energy = 14 + 0.2 * (i+0.5) / energies;
        double xs = density * alea_nuc_xs_elastic(nuc, energy) / energies;
        elastic += xs;
        for (int upper = 0; upper < 2; ++upper) {
            double fraction = upper ? energy-14 : 15-energy;
            for (int j = 0; j < samples; ++j) {
                double xi[] = {upper ? 0 : 0.99, (j+0.5)/samples, 0.5};
                alea_nuc_interaction_t collision;
                ASSERT_EQ(alea_nuc_sample_collision(nuc, 2, energy, xi, &collision), ALEA_OK);
                int h = 0;
                while (h < groups && collision.energy_out < edges[h+1]) ++h;
                ASSERT(h < groups);
                double mu = (1 + nuc->awr*collision.mu) / (1 + nuc->awr)
                            * sqrt(energy / collision.energy_out);
                double weight = xs * fraction / samples;
                reference[0][h] += weight;
                reference[1][h] += weight * mu;
                reference[2][h] += weight * (3*mu*mu - 1)/2;
            }
        }
    }
    ASSERT(elastic > 0 && total[0] > elastic);
    for (int l = 0; l < degrees; ++l) {
        for (int h = 0; h < groups; ++h) {
            double calculated = transfer[l*groups*groups + h];
            ASSERT(isfinite(calculated));
            ASSERT_NEAR(calculated, reference[l][h], 0.002*elastic);
        }
    }
    alea_nuc_mg_destroy(grid);
    alea_nuc_xsdir_free(xsdir);
}

TEST(ni61_elastic_detector_response) {
    alea_nuc_xsdir_t* xsdir = alea_nuc_xsdir_load("njoy-test08/xsdir");
    if (!xsdir) SKIP("Run make data-njoy-test08 for the pinned Ni-61 ACE table");
    const alea_nuc_nuclide_t* nuc = alea_nuc_xsdir_get_nuclide(xsdir, "28061.00c");
    ASSERT(nuc);
    const double edges[] = {14.2, 14, 13.8, 13}, density = 0.08;
    alea_nuc_multigroup_t* grid = alea_nuc_mg_create(3, edges);
    ASSERT(grid);
    alea_nuc_mg_set_spectrum(grid, flat_spectrum, NULL);
    double total[3], transfer[4*3*3];
    ASSERT_EQ(alea_nuc_mg_elastic_material(grid, &nuc, &density, 1, 3, 16,
                                           total, transfer), ALEA_OK);

    /* A unit fast-group emissivity in the right hemisphere illuminates
     * a detector in the left Ni-61 hemisphere. The sphere clips the two
     * half-spaces. Only the scattering source depends on angular order. */
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    int plane = alea_plane_surface(sys, 1, 1, 0, 0, 0);
    int material = alea_add_material(sys, 1);
    ASSERT(plane >= 0 && material >= 0);
    ASSERT_EQ(alea_add_cell(sys, 11, alea_halfspace(sys, plane, -1), material, -1, 0), 0);
    ASSERT_EQ(alea_add_cell(sys, 32, alea_halfspace(sys, plane, 1), ALEA_MATERIAL_VOID, 0, 0), 1);
    const alea_mg_material_t data[] = {{total, transfer}, {0}};
    const double volumes[] = {0, 16*acos(-1.0)/3}, response[] = {1, 1, 1};
    const alea_direct_problem_t detector = {
        .aperture = {{-1, 0, 0}, {1, 0, 0}, 0.1, 0.9, 2, 4, 8, 8},
        .max_distance = 2, .region_count = 2, .n_groups = 3,
        .materials = data, .volumes = volumes, .response = response
    };
    const alea_random_ray_options_t sphere = {
        .radius = 2, .seed = 1234, .ray_count = 4096,
        .max_iterations = 100, .tolerance = 1e-12
    };
    const double source[] = {0, 0, 0, 1, 0, 0};
    double direct[6], scattered[6], contribution[6], scattered_rate[4];
    double reference[6];
    ASSERT_EQ(alea_direct_green_row(sys, &detector, reference), ALEA_OK);
    for (size_t order = 0; order <= 3; ++order) {
        alea_detector_result_t result;
        ASSERT_EQ(alea_detector_response(sys, &detector, order, source, &sphere,
                  direct, scattered, contribution, &result), ALEA_OK);
        ASSERT(result.forward.converged && result.adjoint.converged);
        ASSERT_NEAR(direct[3], reference[3], 1e-15);
        scattered_rate[order] = scattered[3]*volumes[1];
        ASSERT(scattered_rate[order] > 0 && isfinite(result.rate));
        ASSERT_NEAR(result.rate, direct[3]*volumes[1] + scattered_rate[order], 1e-12);
    }
    ASSERT(scattered_rate[3] > scattered_rate[0]);
    alea_destroy(sys);
    alea_nuc_mg_destroy(grid);
    alea_nuc_xsdir_free(xsdir);
}

TEST_MAIN()
