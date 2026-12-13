// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "transport/random_ray_internal.h"

#include <float.h>
#include <math.h>

/* These fixed-track fixtures exercise the one-group limit. */
static alea_error_t iterate_mono(const alea_rr_tracks_t* tracks,
    const alea_random_ray_region_t* regions, size_t count, size_t limit,
    double tolerance, double* flux, alea_random_ray_result_t* result) {
    alea_mg_material_t materials[2];
    double source[2], volumes[2];
    if (count > 2) return ALEA_ERR_INVALID_ARG;
    for (size_t r = 0; r < count; ++r) {
        materials[r].total = &regions[r].total;
        materials[r].transfer = &regions[r].scatter;
        source[r] = regions[r].source;
    }
    const alea_random_ray_problem_t problem = {
        .region_count = count, .n_groups = 1, .materials = materials, .source = source
    };
    return alea_rr_iterate(tracks, &problem, limit, tolerance, flux, volumes, result, NULL, NULL);
}

TEST(random_ray_opposite_chords_p1_downscatter) {
    /* One source group can scatter only into the second group. For the
     * opposite directions P1 contributes +/-3 times the signed current. */
    const alea_rr_tracks_t tracks = {
        .ray_count = 2, .offsets = (const uint64_t[]){0, 1, 2},
        .region_indices = (const size_t[]){0, 0},
        .lengths = (const double[]){1, 3}, .weight = 0.5,
        .directions = (const double[]){1, 0, 0, -1, 0, 0}
    };
    const alea_mg_material_t material = {
        .total = (const double[]){1, 1},
        .transfer = (const double[]){0, 0.3, 0, 0, 0, 0.08, 0, 0}
    };
    alea_random_ray_problem_t problem = {
        .region_count = 1, .n_groups = 2, .order = 1, .materials = &material,
        .source = (const double[]){1, 0}
    };
    double flux[2], volume;
    alea_random_ray_result_t result;
    double a = exp(-1.0), b = 2 + exp(-3.0);
    double scalar = (a + b)/4, current = (a - b)/4;
    double downscatter = 0.3*scalar*scalar + 3*0.08*current*current;
    for (int adjoint = 0; adjoint <= 1; ++adjoint) {
        problem.adjoint = adjoint;
        if (adjoint) problem.source = (const double[]){0, 1};
        ASSERT_EQ(alea_rr_iterate(&tracks, &problem, 5, 1e-12, flux, &volume, &result, NULL, NULL),
                  ALEA_OK);
        ASSERT(result.converged);
        ASSERT_NEAR(flux[adjoint], scalar, 1e-14);
        ASSERT_NEAR(flux[1-adjoint], downscatter, 1e-14);
    }
}

TEST(random_ray_iteration_scattering_fixed_point) {
    const alea_rr_tracks_t tracks = {
        .ray_count = 2,
        .offsets = (const uint64_t[]){0, 2, 3},
        .region_indices = (const size_t[]){0, 0, 0},
        .lengths = (const double[]){0.25, 0.75, 3.0},
        .weight = 1.75,
    };
    const alea_random_ray_region_t region = {.source = 2.0, .total = 0.8, .scatter = 0.6};
    const double tolerance = 1e-13;
    double flux = 99.0;
    alea_random_ray_result_t result = {0};
    ASSERT_EQ(iterate_mono(&tracks, &region, 1, 200, tolerance, &flux, &result),
              ALEA_OK);

    /* The two rays have vacuum inflow and lengths 1 and 3. For unit source
     * their summed outgoing flux is the sum of the two attenuated paths. */
    const double path = (-expm1(-region.total) - expm1(-3.0 * region.total)) / region.total;
    const double response = (4.0 - path) / (4.0 * region.total);
    const double expected_flux = region.source * response / (1.0 - region.scatter * response);
    const double volume = 4.0 * tracks.weight;
    ASSERT_EQ(result.converged, 1);
    ASSERT(result.iterations > 1 && result.iterations < 200);
    ASSERT(result.residual <= tolerance);
    ASSERT_NEAR(flux, expected_flux, 1e-12);
    ASSERT_NEAR(result.emission, region.source * volume, 1e-14);
    ASSERT_NEAR(result.absorption, (region.total - region.scatter) * expected_flux * volume, 1e-12);
    ASSERT_NEAR(result.leakage, tracks.weight * path *
                (region.source + region.scatter * expected_flux), 1e-12);
    ASSERT_NEAR(result.emission, result.absorption + result.leakage, 1e-12);
}

TEST(random_ray_iteration_absorber_in_one_sweep) {
    const alea_rr_tracks_t tracks = {
        .ray_count = 1,
        .offsets = (const uint64_t[]){0, 2},
        .region_indices = (const size_t[]){0, 1},
        .lengths = (const double[]){1.0, 2.0},
        .weight = 3.0,
    };
    const alea_random_ray_region_t regions[] = {{.source = 2.0}, {.total = 0.5}};
    double flux[] = {99.0, 99.0};
    alea_random_ray_result_t result = {0};
    ASSERT_EQ(iterate_mono(&tracks, regions, 2, 1, 1e-12, flux, &result), ALEA_OK);

    const double attenuation = exp(-1.0);
    ASSERT_EQ(result.converged, 1);
    ASSERT_EQ(result.iterations, 1);
    ASSERT(result.residual == 1.0);
    ASSERT_NEAR(flux[0], 1.0, 1e-15);
    ASSERT_NEAR(flux[1], 2.0 * (1.0 - attenuation), 1e-15);
    ASSERT_NEAR(result.emission, 6.0, 1e-14);
    ASSERT_NEAR(result.absorption, 6.0 * (1.0 - attenuation), 1e-14);
    ASSERT_NEAR(result.leakage, 6.0 * attenuation, 1e-14);
    ASSERT_NEAR(result.emission, result.absorption + result.leakage, 1e-14);
}

TEST(random_ray_iteration_missed_region) {
    const alea_rr_tracks_t tracks = {
        .ray_count = 1,
        .offsets = (const uint64_t[]){0, 1},
        .region_indices = (const size_t[]){0},
        .lengths = (const double[]){1.0},
        .weight = 1.0,
    };
    const alea_random_ray_region_t regions[] = {{.source = 1.0}, {.source = 0.0}};
    double flux[2] = {0};
    alea_random_ray_result_t result = {0};
    ASSERT_EQ(iterate_mono(&tracks, regions, 2, 5, 1e-12, flux, &result),
              ALEA_ERR_INVALID_STATE);
}

TEST(random_ray_iteration_limit) {
    const alea_rr_tracks_t tracks = {
        .ray_count = 2,
        .offsets = (const uint64_t[]){0, 1, 2},
        .region_indices = (const size_t[]){0, 1},
        .lengths = (const double[]){2.0, 2.0},
        .weight = 2.0,
    };
    const alea_random_ray_region_t regions[] = {
        {.source = 1.0, .total = 1.0, .scatter = 0.5},
        {.source = 2.0},
    };
    double flux[] = {99.0, 99.0};
    alea_random_ray_result_t result = {0};
    ASSERT_EQ(iterate_mono(&tracks, regions, 2, 2, 1e-12, flux, &result), ALEA_OK);

    const double path = -expm1(-2.0);
    const double first_flux = 1.0 - path / 2.0;
    const double second_source = regions[0].source + regions[0].scatter * first_flux;
    const double second_flux = second_source * first_flux;
    ASSERT_EQ(result.converged, 0);
    ASSERT_EQ(result.iterations, 2);
    ASSERT_NEAR(flux[0], second_flux, 1e-15);
    ASSERT_NEAR(flux[1], 2.0, 1e-15);
    /* The scattering region's change is normalized by the vacuum region's flux. */
    ASSERT_NEAR(result.residual, (second_flux - first_flux) / 2.0, 1e-15);
    ASSERT_NEAR(result.emission, 12.0, 1e-14);
    ASSERT_NEAR(result.absorption, 2.0 * second_flux, 1e-14);
    ASSERT_NEAR(result.leakage, 2.0 * path * second_source + 8.0, 1e-14);
}

TEST(random_ray_iteration_zero_flux) {
    const alea_rr_tracks_t tracks = {
        .ray_count = 1,
        .offsets = (const uint64_t[]){0, 1},
        .region_indices = (const size_t[]){0},
        .lengths = (const double[]){1.0},
        .weight = 1.0,
    };
    const alea_random_ray_region_t region = {.total = 1.0, .scatter = 1.0};
    double flux = 99.0;
    alea_random_ray_result_t result = {0};
    ASSERT_EQ(iterate_mono(&tracks, &region, 1, 5, 1e-12, &flux, &result), ALEA_OK);
    ASSERT_EQ(result.converged, 1);
    ASSERT_EQ(result.iterations, 1);
    ASSERT(result.residual == 0.0 && flux == 0.0);
    ASSERT(result.emission == 0.0 && result.absorption == 0.0 && result.leakage == 0.0);
}

TEST(random_ray_iteration_nonfinite_segment) {
    const alea_rr_tracks_t tracks = {
        .ray_count = 1,
        .offsets = (const uint64_t[]){0, 1},
        .region_indices = (const size_t[]){0},
        .lengths = (const double[]){4.0},
        .weight = 0.125,
    };
    const alea_random_ray_region_t region = {.source = DBL_MAX / 2.0};
    double flux = 0.0;
    alea_random_ray_result_t result = {0};
    ASSERT_EQ(iterate_mono(&tracks, &region, 1, 5, 1e-12, &flux, &result),
              ALEA_ERR_OVERFLOW);
}

TEST(random_ray_coupled_tiny_prompt_with_self_scatter) {
    const alea_rr_tracks_t tracks = {
        .ray_count = 1, .offsets = (const uint64_t[]){0, 1},
        .region_indices = (const size_t[]){0}, .lengths = (const double[]){2.0},
        .weight = 2.5
    };
    const double prompt = 1e-24;
    const alea_mg_material_t material = {
        .total = (const double[]){1, 1}, .transfer = (const double[]){0.25, prompt, 0, 0.8}
    };
    alea_random_ray_problem_t problem = {
        .region_count = 1, .n_groups = 2, .materials = &material, .source = (const double[]){1, 0}
    };
    const double excess[] = {prompt, 0};
    double flux[2], final_source[2], volume, multiplication;
    alea_random_ray_result_t result;
    ASSERT_EQ(alea_rr_iterate_coupled(&tracks, &problem, 100, 1e-13, flux, &volume, &result,
                                    NULL, final_source, excess, &multiplication, 1), ALEA_OK);
    ASSERT(result.converged);
    ASSERT(result.residual <= 1e-13);
    const double path = -expm1(-2.0);
    const double response = 1.0 - path / 2.0;
    const double neutron = response / (1.0 - 0.25 * response);
    const double photon = response * prompt * neutron / (1.0 - 0.8 * response);
    ASSERT_NEAR(flux[0], neutron, 1e-13);
    ASSERT_NEAR(flux[1] / photon, 1.0, 1e-13);
    ASSERT_NEAR(final_source[0], neutron / response, 1e-13);
    ASSERT_NEAR(final_source[1] / (photon / response), 1.0, 1e-13);
    ASSERT_NEAR(volume, 5.0, 1e-15);
    ASSERT_NEAR(multiplication / (prompt * neutron * volume), 1.0, 1e-13);
    ASSERT_NEAR(result.emission + multiplication, result.absorption + result.leakage, 1e-12);

    problem.adjoint = 1;
    problem.source = (const double[]){0, 1};
    ASSERT_EQ(alea_rr_iterate_coupled(&tracks, &problem, 100, 1e-13, flux, &volume, &result,
                                    NULL, NULL, NULL, NULL, 1), ALEA_OK);
    ASSERT(result.converged);
    ASSERT(result.residual <= 1e-13);
    ASSERT_NEAR(flux[0] / photon, 1.0, 1e-13);
}

static void check_p1_transpose_and_detector_source(const double* multipliers) {
    const alea_rr_tracks_t tracks = {
        .ray_count = 2, .offsets = (const uint64_t[]){0, 1, 2},
        .region_indices = (const size_t[]){0, 0}, .lengths = (const double[]){1, 3},
        .weight = 0.5, .directions = (const double[]){1, 0, 0, -1, 0, 0},
        .multipliers = multipliers
    };
    const double isotropic_prompt = 0.3, anisotropic_prompt = 0.08, photon_scatter = 0.4;
    const alea_mg_material_t material = {
        .total = (const double[]){1, 1},
        .transfer = (const double[]){0, isotropic_prompt, 0, photon_scatter,
                                     0, anisotropic_prompt, 0, 0}
    };
    alea_random_ray_problem_t problem = {
        .region_count = 1, .n_groups = 2, .order = 1, .materials = &material,
        .source = (const double[]){1, 0}
    };
    double forward[2], adjoint[2], volume, final_source[8];
    alea_random_ray_result_t result;

    /* H maps the scalar and x-directed P1 source coefficients to moments.
     * The unequal track lengths produce a nonzero off-diagonal entry. */
    const double short_integral = exp(-1.0), long_integral = 2.0 + exp(-3.0);
    const double w0 = multipliers ? multipliers[0] : 1;
    const double w1 = multipliers ? multipliers[1] : 1;
    const double weighted_length = w0 + 3*w1;
    const double h00 = (w0*short_integral + w1*long_integral) / weighted_length;
    const double h03 = sqrt(3.0) * (w0*short_integral - w1*long_integral) / weighted_length;
    const double photon_factor = 1.0 / (1.0 - photon_scatter * h00);
    const double expected = (isotropic_prompt * h00 * h00 +
                             anisotropic_prompt * h03 * h03) * photon_factor;
    ASSERT_EQ(alea_rr_iterate_coupled(&tracks, &problem, 100, 1e-13, forward, &volume, &result,
                                    NULL, final_source, NULL, NULL, 1), ALEA_OK);
    ASSERT(result.converged);
    ASSERT_NEAR(volume, 0.5*weighted_length, 1e-14);
    ASSERT_NEAR(forward[1], expected, 1e-13);
    ASSERT_NEAR(final_source[4], isotropic_prompt * h00 + photon_scatter * expected, 1e-13);
    ASSERT_NEAR(final_source[7], anisotropic_prompt * h03, 1e-13);
    const double forward_response = volume * forward[1];

    problem.adjoint = 1;
    problem.source = (const double[]){0, 1};
    double multiplication = -1;
    ASSERT_EQ(alea_rr_iterate_coupled(&tracks, &problem, 100, 1e-13, adjoint, &volume, &result,
                                    NULL, final_source, NULL, &multiplication, 1), ALEA_OK);
    ASSERT(result.converged);
    ASSERT_NEAR(volume * adjoint[0], forward_response, 1e-13);
    ASSERT_NEAR(final_source[3], anisotropic_prompt * h03 * photon_factor, 1e-13);
    ASSERT(result.emission == 0 && result.absorption == 0 && result.leakage == 0);
    ASSERT(multiplication == 0);

    const double detector[] = {0, 0, 0, 0, 1, 0, 0, 0.2};
    const double combined_p1 = detector[7] + photon_scatter * photon_factor * h03;
    const double expected_source[] = {
        isotropic_prompt * photon_factor, 0, 0, anisotropic_prompt * combined_p1,
        photon_scatter * photon_factor, 0, 0, 0
    };
    ASSERT_EQ(alea_rr_iterate_coupled(&tracks, &problem, 100, 1e-13, adjoint, &volume, &result,
                                    detector, final_source, NULL, NULL, 1), ALEA_OK);
    ASSERT(result.converged);
    ASSERT_NEAR(adjoint[0], h00 * expected_source[0] + h03 * expected_source[3], 1e-13);
    ASSERT_NEAR(adjoint[1], h00 * expected_source[4], 1e-13);
    for (size_t j = 0; j < 8; ++j)
        ASSERT_NEAR(final_source[j], expected_source[j], 1e-13);
}

TEST(random_ray_coupled_p1_transpose_and_detector_source) {
    check_p1_transpose_and_detector_source(NULL);
    if (alea_test_current_failed) return;
    check_p1_transpose_and_detector_source((double[]){.25, 1.75});
}

TEST(random_ray_weighted_vacuum_tallies) {
    double factors[] = {.25, 1.75};
    const alea_rr_tracks_t tracks = {
        .ray_count = 2, .offsets = (const uint64_t[]){0, 1, 2},
        .region_indices = (const size_t[]){0, 0}, .lengths = (const double[]){1, 3},
        .weight = .5, .multipliers = factors
    };
    const double source = 2, importance = 3;
    const alea_mg_material_t vacuum = {0};
    const alea_random_ray_problem_t problem = {
        .region_count = 1, .n_groups = 1, .materials = &vacuum, .source = &source
    };
    const double weighted_length = .25 + 1.75*3;
    double flux, volume, product = 0;
    alea_random_ray_result_t result;
    ASSERT_EQ(alea_rr_iterate(&tracks, &problem, 1, 1e-12, &flux, &volume, &result, NULL, NULL),
              ALEA_OK);
    ASSERT_NEAR(volume, tracks.weight*weighted_length, 1e-14);
    ASSERT_NEAR(flux, source*(.25 + 1.75*9)/(2*weighted_length), 1e-14);
    ASSERT_NEAR(result.leakage, source*volume, 1e-14);
    ASSERT_NEAR(result.emission, result.leakage, 1e-14);
    ASSERT_EQ(alea_rr_pair(&tracks, &problem, &source, &importance, &product), ALEA_OK);
    ASSERT_NEAR(product, tracks.weight*source*importance*(.25 + 1.75*27)/6, 1e-14);

    const double invalid[] = {0, -1, INFINITY, NAN};
    for (size_t i = 0; i < sizeof(invalid)/sizeof(*invalid); ++i) {
        factors[1] = invalid[i];
        ASSERT_EQ(alea_rr_iterate(&tracks, &problem, 1, 1e-12, &flux, &volume, &result, NULL, NULL),
                  ALEA_ERR_INVALID_ARG);
        ASSERT_EQ(alea_rr_pair(&tracks, &problem, &source, &importance, &product), ALEA_ERR_INVALID_ARG);
    }
}

TEST(random_ray_coupled_iteration_limits_and_leakage) {
    const alea_rr_tracks_t tracks = {
        .ray_count = 1, .offsets = (const uint64_t[]){0, 1},
        .region_indices = (const size_t[]){0}, .lengths = (const double[]){1}, .weight = 2
    };
    const double neutron_scatter = 0.4, photon_scatter = 0.65, prompt = 0.25;
    const alea_mg_material_t material = {
        .total = (const double[]){1, 1},
        .transfer = (const double[]){neutron_scatter, prompt, 0, photon_scatter}
    };
    alea_random_ray_problem_t problem = {
        .region_count = 1, .n_groups = 2, .materials = &material, .source = (const double[]){1, 0}
    };
    const double tolerance = 0.15;
    const double response = exp(-1.0), escape = tracks.weight * (1.0 - response);
    double flux[2], volume, final_source[] = {-1, -1};
    alea_random_ray_result_t result;

    ASSERT_EQ(alea_rr_iterate_coupled(&tracks, &problem, 1, tolerance, flux, &volume, &result,
                                    NULL, final_source, NULL, NULL, 1), ALEA_OK);
    ASSERT(!result.converged);
    ASSERT_EQ(result.iterations, 1);
    ASSERT_NEAR(result.residual, 1.0, 1e-15);
    ASSERT_NEAR(flux[0], response, 1e-15);
    ASSERT(flux[1] == 0);
    ASSERT_NEAR(result.leakage, escape, 1e-15);
    ASSERT(final_source[0] == -1 && final_source[1] == -1);

    /* Neutrons settle in two iterations, photons in three. The second
     * stage starts from the same frozen neutron field for both limits. */
    const double neutron_source = 1.0 + neutron_scatter * response;
    const double neutron = response * neutron_source;
    const double photon_first = response * prompt * neutron;
    const double photon_second_source = prompt * neutron + photon_scatter * photon_first;
    const double photon_second = response * photon_second_source;
    ASSERT_EQ(alea_rr_iterate_coupled(&tracks, &problem, 2, tolerance, flux, &volume, &result,
                                    NULL, final_source, NULL, NULL, 1), ALEA_OK);
    ASSERT(!result.converged);
    ASSERT_EQ(result.iterations, 4);
    ASSERT_NEAR(result.residual, (photon_second - photon_first) / photon_second, 1e-15);
    ASSERT_NEAR(flux[0], neutron, 1e-15);
    ASSERT_NEAR(flux[1], photon_second, 1e-15);
    ASSERT_NEAR(result.leakage, escape * (neutron_source + photon_second_source), 1e-15);
    ASSERT(final_source[0] == -1 && final_source[1] == -1);

    const double photon_third_source = prompt * neutron + photon_scatter * photon_second;
    ASSERT_EQ(alea_rr_iterate_coupled(&tracks, &problem, 3, tolerance, flux, &volume, &result,
                                    NULL, final_source, NULL, NULL, 1), ALEA_OK);
    ASSERT(result.converged);
    ASSERT_EQ(result.iterations, 5);
    ASSERT_NEAR(result.residual, (neutron - response) / neutron, 1e-15);
    ASSERT_NEAR(flux[0], neutron, 1e-15);
    ASSERT_NEAR(flux[1], response * photon_third_source, 1e-15);
    ASSERT_NEAR(result.leakage, escape * (neutron_source + photon_third_source), 1e-15);
    ASSERT_NEAR(final_source[0], 1.0 + neutron_scatter * flux[0], 1e-15);
    ASSERT_NEAR(final_source[1], prompt * neutron + photon_scatter * flux[1], 1e-15);

    problem.adjoint = 1;
    problem.source = (const double[]){0, 1};
    ASSERT_EQ(alea_rr_iterate_coupled(&tracks, &problem, 1, tolerance, flux, &volume, &result,
                                    NULL, NULL, NULL, NULL, 1), ALEA_OK);
    ASSERT(!result.converged);
    ASSERT_EQ(result.iterations, 1);
    ASSERT(flux[0] == 0);
    ASSERT_NEAR(flux[1], response, 1e-15);
}

TEST_MAIN()
