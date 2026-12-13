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

TEST_MAIN()
