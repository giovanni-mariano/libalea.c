// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_random_ray.h"

#include <math.h>
#include <string.h>

enum { region_count = 2, group_count = 2, flux_count = region_count * group_count };

static const alea_random_ray_options_t sphere = {
    .center = {1, 2, 3}, .radius = 1, .seed = 1234,
    .ray_count = 16384, .max_iterations = 100, .tolerance = 1e-12
};
static const double split_offset = 0.375;

static alea_system_t* create_split_sphere(void) {
    alea_system_t* sys = alea_create();
    if (!sys) return NULL;

    int surface = alea_sphere_surface(sys, 1, sphere.center[0], sphere.center[1],
                                      sphere.center[2], sphere.radius);
    int plane = alea_plane_surface(sys, 2, 1, 0, 0, -(sphere.center[0] + split_offset));
    int left_material = alea_add_material(sys, 1);
    int right_material = alea_add_material(sys, 2);
    if (surface >= 0 && plane >= 0 && left_material >= 0 && right_material >= 0) {
        alea_node_id_t inside = alea_halfspace(sys, surface, -1);
        alea_node_id_t left = alea_intersection(sys, inside, alea_halfspace(sys, plane, -1));
        alea_node_id_t right = alea_intersection(sys, inside, alea_halfspace(sys, plane, 1));
        if (alea_add_cell(sys, 37, left, left_material, -1, 0) == 0 &&
            alea_add_cell(sys, 18, right, right_material, -1, 0) == 1)
            return sys;
    }

    alea_destroy(sys);
    return NULL;
}

/* Each P0 row sums to less than its incoming total. The signed P1 entries
 * satisfy 3*abs(T1) <= T0, so the reconstructed angular kernel is nonnegative. */
static const double transfer[region_count][2 * group_count * group_count] = {
    {0.14, 0.62, 0.08, 0.32,     /* P0[from][to] */
     0.03, 0.19, -0.02, -0.09},  /* P1[from][to] */
    {0.24, 0.91, 0.06, 0.27,
     -0.07, 0.29, 0.015, -0.08}
};
static const alea_mg_material_t two_group_materials[region_count] = {
    {.total = (const double[]){1.05, 0.90}, .transfer = transfer[0]},
    {.total = (const double[]){1.40, 0.72}, .transfer = transfer[1]}
};
static const double source[flux_count] = {0, 0, 1.3, 0};
static const double response[flux_count] = {0, 0.8, 0, 0};

TEST(random_ray_multigroup_reciprocity) {
    alea_system_t* sys = create_split_sphere();
    ASSERT(sys);
    alea_random_ray_problem_t problem = {
        .region_count = region_count, .n_groups = group_count,
        .materials = two_group_materials
    };
    const double pi = acos(-1.0);
    const double radius = sphere.radius;
    const double height = radius - split_offset;
    const double cap_volume = pi * height * height * (radius - height / 3);
    const double sphere_volume = 4 * pi * radius * radius * radius / 3;
    double forward_responses[2];

    for (size_t order = 0; order <= 1; ++order) {
        alea_random_ray_result_t forward_result = {0}, adjoint_result = {0};
        double forward[flux_count] = {0}, adjoint[flux_count] = {0};
        double volumes[region_count] = {0}, adjoint_volumes[region_count] = {0};
        problem.order = order;
        problem.source = source;
        problem.adjoint = 0;
        ASSERT_EQ(alea_random_ray_multigroup(sys, &problem, &sphere, forward, volumes,
                                             &forward_result), ALEA_OK);
        ASSERT(forward_result.converged);

        problem.source = response;
        problem.adjoint = 1;
        ASSERT_EQ(alea_random_ray_multigroup(sys, &problem, &sphere, adjoint, adjoint_volumes,
                                             &adjoint_result), ALEA_OK);
        ASSERT(adjoint_result.converged);

        ASSERT(volumes[0] > volumes[1] && volumes[1] > 0);
        ASSERT_NEAR(volumes[0], sphere_volume - cap_volume, 0.08);
        ASSERT_NEAR(volumes[1], cap_volume, 0.08);

        /* Pair each group-integrated isotropic source with the opposite
         * solution in the same region and group. Both solves use the same seed. */
        double forward_response = 0, adjoint_response = 0;
        for (size_t r = 0; r < region_count; ++r) {
            ASSERT(isfinite(adjoint_volumes[r]));
            ASSERT_NEAR(volumes[r], adjoint_volumes[r], 1e-12);
            for (size_t g = 0; g < group_count; ++g) {
                size_t i = r * group_count + g;
                ASSERT(isfinite(forward[i]) && forward[i] > 0);
                ASSERT(isfinite(adjoint[i]) && adjoint[i] > 0);
                forward_response += volumes[r] * response[i] * forward[i];
                adjoint_response += adjoint_volumes[r] * source[i] * adjoint[i];
            }
        }
        ASSERT_NEAR(forward_response, adjoint_response, 1e-10 * forward_response);
        forward_responses[order] = forward_response;
    }

    ASSERT(fabs(forward_responses[1] - forward_responses[0]) > 1e-4 * forward_responses[0]);
    alea_destroy(sys);
}

TEST(random_ray_multigroup_one_group_matches_mono) {
    alea_system_t* sys = create_split_sphere();
    ASSERT(sys);
    const alea_random_ray_region_t regions[region_count] = {
        {.source = 0.25, .total = 1.05, .scatter = 0.76},
        {.source = 1.30, .total = 1.40, .scatter = 1.15}
    };
    const alea_mg_material_t materials[region_count] = {
        {.total = &regions[0].total, .transfer = &regions[0].scatter},
        {.total = &regions[1].total, .transfer = &regions[1].scatter}
    };
    const double one_group_source[region_count] = {regions[0].source, regions[1].source};
    const alea_random_ray_problem_t problem = {
        .region_count = region_count, .n_groups = 1, .order = 0,
        .materials = materials, .source = one_group_source
    };
    alea_random_ray_result_t mono_result = {0}, mg_result = {0};
    double mono[region_count] = {0}, mg[region_count] = {0}, volumes[region_count] = {0};
    ASSERT_EQ(alea_random_ray_forward(sys, regions, region_count, &sphere, mono, &mono_result),
              ALEA_OK);
    ASSERT_EQ(alea_random_ray_multigroup(sys, &problem, &sphere, mg, volumes, &mg_result),
              ALEA_OK);
    ASSERT(mono_result.converged && mg_result.converged);

    double sampled_emission = 0;
    for (size_t r = 0; r < region_count; ++r) {
        ASSERT(isfinite(mono[r]) && mono[r] > 0 && isfinite(mg[r]));
        ASSERT(isfinite(volumes[r]) && volumes[r] > 0);
        ASSERT_NEAR(mg[r], mono[r], 1e-10);
        sampled_emission += volumes[r] * one_group_source[r];
    }
    ASSERT(mg_result.emission > 0 && mg_result.absorption > 0 && mg_result.leakage > 0);
    ASSERT_NEAR(mg_result.emission, sampled_emission, 1e-10);
    ASSERT_NEAR(mg_result.emission, mono_result.emission, 1e-10);
    ASSERT_NEAR(mg_result.absorption, mono_result.absorption, 1e-10);
    ASSERT_NEAR(mg_result.leakage, mono_result.leakage, 1e-10);
    alea_destroy(sys);
}

TEST(random_ray_multigroup_rejects_invalid_moments_and_resets_outputs) {
    alea_system_t* sys = create_split_sphere();
    ASSERT(sys);
    double invalid_transfer[2 * group_count * group_count];
    const alea_mg_material_t materials[region_count] = {
        {.total = two_group_materials[0].total, .transfer = invalid_transfer},
        two_group_materials[1]
    };
    alea_random_ray_problem_t problem = {
        .region_count = region_count, .n_groups = group_count,
        .materials = materials, .source = source
    };
    static const struct {
        size_t order, index;
        double value;
        const char* description;
    } invalid_moments[] = {
        {0, 2, -0.01, "negative P0 entry"},
        {0, 1, 1.00, "P0 row sum exceeds the incoming total"},
        {1, 5, 0.63, "positive P1 magnitude exceeds P0"},
        {1, 6, -0.09, "negative P1 magnitude exceeds P0"},
        {1, 7, NAN, "nonfinite P1 entry"}
    };

    for (size_t i = 0; i < sizeof(invalid_moments) / sizeof(invalid_moments[0]); ++i) {
        memcpy(invalid_transfer, transfer[0], sizeof(invalid_transfer));
        invalid_transfer[invalid_moments[i].index] = invalid_moments[i].value;
        problem.order = invalid_moments[i].order;
        double flux[flux_count] = {1, 2, 3, 4};
        double volumes[region_count] = {5, 6};
        alea_random_ray_result_t result = {
            .iterations = 7, .residual = 8, .emission = 9, .absorption = 10,
            .leakage = 11, .converged = 1
        };
        alea_error_t error = alea_random_ray_multigroup(sys, &problem, &sphere, flux,
                                                        volumes, &result);
        ASSERT_MSG(error == ALEA_ERR_INVALID_ARG, invalid_moments[i].description);
        for (size_t j = 0; j < flux_count; ++j)
            ASSERT_MSG(flux[j] == 0, invalid_moments[i].description);
        for (size_t j = 0; j < region_count; ++j)
            ASSERT_MSG(volumes[j] == 0, invalid_moments[i].description);
        ASSERT_MSG(result.iterations == 0 && result.residual == 0 && result.emission == 0 &&
                   result.absorption == 0 && result.leakage == 0 && result.converged == 0,
                   invalid_moments[i].description);
    }
    alea_destroy(sys);
}

TEST(random_ray_production_downscatter_balance_and_reciprocity) {
    alea_system_t* sys = create_split_sphere();
    ASSERT(sys);
    double production[] = {0, 1.80, 0, 0};
    const alea_mg_material_t materials[region_count] = {
        {0}, {.total = (const double[]){1.40, 0.72}, .transfer = production}
    };
    const double excess[flux_count] = {0, 0, 0.55, 0};
    alea_random_ray_problem_t problem = {
        .region_count = region_count, .n_groups = group_count,
        .materials = materials, .source = source
    };
    double forward[flux_count], adjoint[flux_count];
    double volumes[region_count], adjoint_volumes[region_count];
    alea_random_ray_result_t result;
    double multiplication = -1;

    ASSERT_EQ(alea_random_ray_multigroup(sys, &problem, &sphere, forward, volumes, &result),
              ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_random_ray_multigroup_production(sys, &problem, &sphere, forward,
        volumes, &result, excess, &multiplication), ALEA_OK);
    ASSERT(result.converged && forward[1] > 0 && result.leakage > 0);
    ASSERT(multiplication > 0);
    ASSERT_NEAR(multiplication, 0.55 * forward[2] * volumes[1], 1e-12);
    ASSERT_NEAR(result.absorption, (0.15 * forward[2] + 0.72 * forward[3]) * volumes[1],
                1e-12);
    ASSERT_NEAR(result.emission, source[2] * volumes[1], 1e-12);
    ASSERT_NEAR(result.emission + multiplication, result.absorption + result.leakage, 1e-10);

    problem.adjoint = 1;
    problem.source = response;
    ASSERT_EQ(alea_random_ray_multigroup_production(sys, &problem, &sphere, adjoint,
        adjoint_volumes, &result, excess, &multiplication), ALEA_OK);
    ASSERT(result.converged && adjoint[2] > 0);
    ASSERT(result.emission == 0 && result.absorption == 0 && result.leakage == 0);
    ASSERT(multiplication == 0);
    ASSERT_NEAR(response[1] * forward[1] * volumes[0],
                source[2] * adjoint[2] * adjoint_volumes[1], 1e-10);

    production[1] = nextafter(materials[1].total[0] + excess[2], INFINITY);
    problem.adjoint = 0;
    problem.source = source;
    ASSERT_EQ(alea_random_ray_multigroup_production(sys, &problem, &sphere, forward,
        volumes, &result, excess, &multiplication), ALEA_OK);
    ASSERT(result.converged);
    ASSERT(result.absorption == 0.72 * forward[3] * volumes[1]);
    alea_destroy(sys);
}

TEST(random_ray_production_rejects_invalid_excess) {
    alea_system_t* sys = create_split_sphere();
    ASSERT(sys);
    double production[] = {0, 1.80, 0, 0};
    const alea_mg_material_t materials[region_count] = {
        {0}, {.total = (const double[]){1.40, 0}, .transfer = production}
    };
    const alea_random_ray_problem_t problem = {
        .region_count = region_count, .n_groups = group_count,
        .materials = materials, .source = source
    };
    static const double invalid_excess[][flux_count] = {
        {0, 0, -0.01, 0}, {0, 0, NAN, 0}, {0, 0, INFINITY, 0},
        {0.1, 0, 0.55, 0}, /* void */
        {0, 0, 0.55, 0.1}, /* zero incoming total */
        {0, 0, 0.39, 0}    /* insufficient excess for the P0 row */
    };
    for (size_t i = 0; i < sizeof(invalid_excess) / sizeof(invalid_excess[0]); ++i) {
        double flux[flux_count] = {1, 2, 3, 4};
        double volumes[region_count] = {5, 6};
        double multiplication = 7;
        alea_random_ray_result_t result = {.converged = 1};
        ASSERT_EQ(alea_random_ray_multigroup_production(sys, &problem, &sphere, flux,
            volumes, &result, invalid_excess[i], &multiplication), ALEA_ERR_INVALID_ARG);
        for (size_t j = 0; j < flux_count; ++j) ASSERT(flux[j] == 0);
        for (size_t j = 0; j < region_count; ++j) ASSERT(volumes[j] == 0);
        ASSERT(multiplication == 0 && !result.converged);
    }

    const double excess[flux_count] = {0, 0, 0.55, 0};
    double flux[flux_count], volumes[region_count], multiplication = 7;
    alea_random_ray_result_t result;
    ASSERT_EQ(alea_random_ray_multigroup_production(sys, &problem, &sphere, flux,
        volumes, &result, NULL, &multiplication), ALEA_ERR_NULL_ARG);
    ASSERT(multiplication == 0);
    ASSERT_EQ(alea_random_ray_multigroup_production(sys, &problem, &sphere, flux,
        volumes, &result, excess, NULL), ALEA_ERR_NULL_ARG);
    production[3] = 0.1;
    ASSERT_EQ(alea_random_ray_multigroup_production(sys, &problem, &sphere, flux,
        volumes, &result, excess, &multiplication), ALEA_ERR_INVALID_ARG);
    alea_destroy(sys);
}

TEST_MAIN()
