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

/* Keep the full outgoing energy range while illuminating only fast groups. */
static double fast_spectrum(double energy, void* context) {
    (void)context;
    return energy >= 13.8;
}

TEST(ni61_level_and_continuum_transfer_conserve_neutrons) {
    alea_nuc_xsdir_t* xsdir = alea_nuc_xsdir_load("njoy-test08/xsdir");
    if (!xsdir) SKIP("Run make data-njoy-test08 for the pinned Ni-61 ACE table");
    const alea_nuc_nuclide_t* nuc = alea_nuc_xsdir_get_nuclide(xsdir, "28061.00c");
    ASSERT(nuc);
    const double edges[] = {14.2, 14, 1e-11};
    const double density = 0.08;
    alea_nuc_multigroup_t* grid = alea_nuc_mg_create(2, edges);
    ASSERT(grid);
    alea_nuc_mg_set_spectrum(grid, fast_spectrum, NULL);

    /* Trapezoids are exact for the linearly interpolated MT2 + MT4 sum.
     * MT4 here is reconstructed from eight levels and the law 67 continuum. */
    double integral = 0;
    for (int i = 1; i < nuc->n_energies; ++i) {
        double a = fmax(14, nuc->energy[i-1]);
        double b = fmin(14.2, nuc->energy[i]);
        if (b <= a) continue;
        integral += 0.5*(b-a)*(alea_nuc_xs_elastic(nuc, a) + alea_nuc_xs_elastic(nuc, b)
            + alea_nuc_xs_reaction(nuc, 4, a) + alea_nuc_xs_reaction(nuc, 4, b));
    }
    double sums[2][3];
    for (int seed = 0; seed < 2; ++seed) {
        double total[2], matrix[12];
        ASSERT_EQ(alea_nuc_mg_scattering_material(grid, &nuc, &density, 1, 2,
            1, 1024, seed, total, matrix), ALEA_OK);
        for (int l = 0; l <= 2; ++l)
            sums[seed][l] = matrix[4*l] + matrix[4*l+1];
        ASSERT_NEAR(sums[seed][0], density*integral/0.2, 1e-11);
        ASSERT(sums[seed][0] < total[0]);
    }
    for (int l = 1; l <= 2; ++l)
        ASSERT_NEAR(sums[0][l], sums[1][l], 0.015*sums[0][0]);
    alea_nuc_mg_destroy(grid);
    alea_nuc_xsdir_free(xsdir);
}

static void ni61_detector_check(const alea_nuc_nuclide_t* photoatomic) {
    alea_nuc_xsdir_t* xsdir = alea_nuc_xsdir_load("njoy-test08/xsdir");
    if (!xsdir) SKIP("Run make data-njoy-test08 for the pinned Ni-61 ACE table");
    const alea_nuc_nuclide_t* nuc = alea_nuc_xsdir_get_nuclide(xsdir, "28061.00c");
    ASSERT(nuc);
    const double edges[] = {14.2, 14, 1e-11}, density = 0.08;
    alea_nuc_multigroup_t* grid = alea_nuc_mg_create(2, edges);
    ASSERT(grid);
    alea_nuc_mg_set_spectrum(grid, fast_spectrum, NULL);
    double total[2], matrix[12], excess[2];
    ASSERT_EQ(alea_nuc_mg_production_material(grid, &nuc, &density, 1, 2, 1,
        256, 721, total, matrix, excess), ALEA_OK);

    /* Independent trapezoids of the pointwise reaction cross sections.
     * Each (n,2n) collision emits two neutrons, (n,np) emits one. */
    const int mt[] = {1, 2, 4, 16, 28, 102, 103, 107, 111};
    double xs[sizeof(mt)/sizeof(mt[0])] = {0};
    for (int i = 1; i < nuc->n_energies; ++i) {
        double a = fmax(14, nuc->energy[i-1]), b = fmin(14.2, nuc->energy[i]);
        if (b <= a) continue;
        for (size_t j = 0; j < sizeof(mt)/sizeof(mt[0]); ++j)
            xs[j] += density*(b-a)/0.4 * (alea_nuc_xs_reaction(nuc, mt[j], a)
                                        + alea_nuc_xs_reaction(nuc, mt[j], b));
    }
    ASSERT(xs[3] > 0 && xs[4] > 0);
    ASSERT_NEAR(total[0], xs[0], 1e-12);
    ASSERT_NEAR(excess[0], xs[3], 1e-12);
    ASSERT_NEAR(matrix[0]+matrix[1], xs[1]+xs[2]+2*xs[3]+xs[4], 1e-11);
    ASSERT(matrix[0]+matrix[1] > total[0]);
    /* Allow for rounding in the independently tabulated ACE total. */
    ASSERT_NEAR(total[0]+excess[0]-matrix[0]-matrix[1],
                xs[5]+xs[6]+xs[7]+xs[8], 1e-8);

    /* A detector sensitive only to the lower group has no direct signal.
     * The broad low group is used here solely to test transport coupling. */
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    int sphere = alea_sphere_surface(sys, 1, 0, 0, 0, 2);
    int material = alea_add_material(sys, 1);
    ASSERT(sphere >= 0 && material >= 0);
    ASSERT_EQ(alea_add_cell(sys, 1, alea_halfspace(sys, sphere, -1), material, -1, 0), 0);
    const alea_mg_material_t data = {total, matrix};
    const double volume = 32*acos(-1.0)/3, response[] = {0, 1}, source[] = {1, 0};
    const alea_direct_problem_t detector = {
        .aperture = {{0, 0, 0}, {1, 0, 0}, 0.1, 0.9, 2, 4, 8, 8},
        .max_distance = 1.8, .region_count = 1, .n_groups = 2,
        .materials = &data, .volumes = &volume, .response = response
    };
    const alea_random_ray_options_t options = {.radius = 2, .seed = 1234,
        .ray_count = 4096, .max_iterations = 100, .tolerance = 1e-12};
    double direct[2], scattered[2], contribution[2], multiplication;
    alea_detector_result_t result;
    ASSERT_EQ(alea_detector_response_production(sys, &detector, 2, source, &options,
        direct, scattered, contribution, &result, excess, &multiplication), ALEA_OK);
    ASSERT(result.forward.converged && result.adjoint.converged);
    ASSERT(multiplication > 0 && result.rate > 0);
    ASSERT_EQ(direct[0], 0);
    ASSERT_NEAR(result.rate, scattered[0]*volume, 1e-12);

    /* Append three photon groups. Include all photons in
     * the production balance, even photons below the detector cutoff. */
    double photon_edges[] = {30, 6, 2, 0.2};
    const alea_nuc_multigroup_t photons = {.n_groups = 3, .bounds = photon_edges};
    double gamma[3*2*3], births[2];
    ASSERT_EQ(alea_nuc_mg_prompt_photon_material(grid, &photons, &nuc, &density,
        1, 2, 1, 128, 991, births, gamma), ALEA_OK);
    double coupled[3*5*5] = {0};
    for (int l = 0; l <= 2; ++l) {
        for (int g = 0; g < 2; ++g) {
            for (int h = 0; h < 2; ++h)
                coupled[(l*5+g)*5+h] = matrix[(l*2+g)*2+h];
            for (int h = 0; h < 3; ++h)
                coupled[(l*5+g)*5+2+h] = gamma[(l*2+g)*3+h];
        }
    }
    double attenuation[] = {total[0], total[1], 0.1, 0.2, 0.3};
    double extra[] = {excess[0]+births[0], excess[1]+births[1], 0, 0, 0};
    if (photoatomic) {
        double photon_transfer[3*3*3];
        ASSERT_EQ(alea_nuc_mg_photon_material(&photons, &photoatomic, &density,
            1, 2, 1, 8, 177, attenuation+2, photon_transfer, extra+2), ALEA_OK);
        ASSERT(extra[2] > 0 && photon_transfer[1] > 0);
        for (int l = 0; l <= 2; ++l)
            for (int g = 0; g < 3; ++g)
                for (int h = 0; h < 3; ++h)
                    coupled[(l*5+2+g)*5+2+h] = photon_transfer[(l*3+g)*3+h];
    }
    const alea_mg_material_t both = {attenuation, coupled};
    alea_direct_problem_t gamma_detector = detector;
    gamma_detector.n_groups = 5;
    gamma_detector.materials = &both;
    const double gamma_response[] = {0, 0, 0, 1, 0};
    gamma_detector.response = gamma_response;
    const double fast_source[] = {1, 0, 0, 0, 0};
    double uncollided[5], collided[5], product[5];
    ASSERT_EQ(alea_detector_response_production(sys, &gamma_detector, 2,
        fast_source, &options, uncollided, collided, product, &result,
        extra, &multiplication), ALEA_OK);
    ASSERT(result.forward.converged && result.adjoint.converged);
    ASSERT_EQ(uncollided[0], 0);
    ASSERT(result.rate > 0 && product[0] > 0 && product[3] > 0);
    ASSERT_NEAR(result.rate, collided[0]*volume, 1e-12);
    if (photoatomic) {
        /* Hold all production matrices and tracks fixed. Check absorption
         * sensitivities on both sides of the neutron-to-photon coupling. */
        const double step = 1e-5;
        const double sensitivity[] = {product[0], product[3]};
        for (int i = 0; i < 2; ++i) {
            int g = i == 0 ? 0 : 3;
            double original = attenuation[g], rates[2];
            for (int j = 0; j < 2; ++j) {
                attenuation[g] = original + (j ? step : -step);
                ASSERT_EQ(alea_detector_response_production(sys, &gamma_detector, 2,
                    fast_source, &options, uncollided, collided, product, &result,
                    extra, &multiplication), ALEA_OK);
                ASSERT(result.forward.converged && result.adjoint.converged);
                rates[j] = result.rate;
            }
            attenuation[g] = original;
            ASSERT_NEAR(sensitivity[i], (rates[0]-rates[1])/(2*step), 1e-7*sensitivity[i]);
        }
    }
    alea_destroy(sys);
    alea_nuc_mg_destroy(grid);
    alea_nuc_xsdir_free(xsdir);
}

TEST(ni61_production_balance_and_detector_reciprocity) {
    ni61_detector_check(NULL);
}

TEST(ni61_coupled_detector_with_evaluated_photon_transport) {
    alea_nuc_xsdir_t* xsdir = alea_nuc_xsdir_load("eprdata14/xsdir");
    if (!xsdir) SKIP("Run make data-eprdata14 for evaluated nickel photon data");
    const alea_nuc_nuclide_t* element = alea_nuc_xsdir_get_nuclide(xsdir, "28000.14p");
    ASSERT(element && element->photon && element->photon->n_subshells > 0);
    ni61_detector_check(element);
    alea_nuc_xsdir_free(xsdir);
}

TEST_MAIN()
