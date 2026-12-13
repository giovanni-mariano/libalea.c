// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_random_ray.h"
#include <math.h>

static const alea_random_ray_options_t sphere = {
    .center = {1, 2, 3}, .radius = 1, .seed = 1234,
    .ray_count = 16384, .max_iterations = 100, .tolerance = 1e-12
};

TEST(random_ray_homogeneous_sphere) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    int surface = alea_sphere_surface(sys, 1, 1, 2, 3, 1);
    ASSERT(surface >= 0);
    int material = alea_add_material(sys, 1);
    ASSERT(material >= 0);
    ASSERT_EQ(alea_add_cell(sys, 37, alea_halfspace(sys, surface, -1),
                            material, -1, 0), 0);
    alea_random_ray_region_t region = {.source = 1};
    alea_random_ray_result_t result;
    double flux;
    ASSERT_EQ(alea_random_ray_forward(sys, &region, 1, &sphere, &flux, &result), ALEA_OK);
    ASSERT(result.converged);
    /* Unit sphere chords have density L/2 on [0,2]. The void average
     * is E[L^2]/(2 E[L]). Absolute rates also check the projected area. */
    ASSERT_NEAR(flux, 0.75, 0.012);
    ASSERT_NEAR(result.emission, 4*acos(-1.0)/3, 0.08);
    ASSERT_NEAR(result.leakage, result.emission, 1e-10);

    region.total = 1;
    region.scatter = 0.6;
    ASSERT_EQ(alea_random_ray_forward(sys, &region, 1, &sphere, &flux, &result), ALEA_OK);
    ASSERT(result.converged && result.iterations > 1);
    /* For the flat scattering source, average the track integral
     * L - 1 + exp(-L) and solve the scalar fixed point. */
    double response = 1 - 0.75 * (1 - (1 - 3*exp(-2.0))/2);
    ASSERT_NEAR(flux, response / (1 - 0.6*response), 0.015);
    ASSERT_NEAR(result.emission, result.leakage + result.absorption, 1e-10);
    double replay;
    ASSERT_EQ(alea_random_ray_forward(sys, &region, 1, &sphere, &replay, &result), ALEA_OK);
    ASSERT(replay == flux);
    alea_destroy(sys);
}

TEST(random_ray_source_and_absorber) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    int surface = alea_plane_surface(sys, 1, 1, 0, 0, -1);
    ASSERT(surface >= 0);
    int material = alea_add_material(sys, 1);
    ASSERT(material >= 0);
    ASSERT_EQ(alea_add_cell(sys, 71, alea_halfspace(sys, surface, -1),
                            ALEA_MATERIAL_VOID, 0, 0), 0);
    ASSERT_EQ(alea_add_cell(sys, 18, alea_halfspace(sys, surface, 1),
                            material, -1, 0), 1);
    alea_random_ray_region_t regions[] = {{.source = 2}, {.total = 1}};
    double flux[2];
    alea_random_ray_result_t result;
    ASSERT_EQ(alea_random_ray_forward(sys, regions, 2, &sphere, flux, &result), ALEA_OK);
    ASSERT(result.converged && flux[0] > flux[1] && flux[1] > 0);
    ASSERT_NEAR(result.emission, 4*acos(-1.0)/3, 0.12);
    ASSERT(result.absorption > 0 && result.leakage > 0);
    ASSERT_NEAR(result.emission, result.leakage + result.absorption, 1e-10);

    ASSERT_EQ(alea_surface_set_boundary(sys, 1, ALEA_BOUNDARY_REFLECTIVE), 0);
    ASSERT_EQ(alea_random_ray_forward(sys, regions, 2, &sphere, flux, &result),
              ALEA_ERR_UNSUPPORTED);
    ASSERT(!result.converged && flux[0] == 0 && flux[1] == 0);
    alea_destroy(sys);
}

TEST_MAIN()
