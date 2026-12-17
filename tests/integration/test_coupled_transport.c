// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_diagnostics.h"
#include <math.h>

static const alea_random_ray_options_t options = {
    .radius = 2, .seed = 718, .ray_count = 2048,
    .max_iterations = 100, .tolerance = 1e-12
};

static alea_system_t* sphere(void) {
    alea_system_t* sys = alea_create();
    if (!sys) return NULL;
    int surface = alea_sphere_surface(sys, 1, 0, 0, 0, 2);
    int material = alea_add_material(sys, 1);
    if (surface >= 0 && material >= 0 &&
        alea_add_cell(sys, 1, alea_halfspace(sys, surface, -1), material, -1, 0) == 0)
        return sys;
    alea_destroy(sys);
    return NULL;
}

static alea_mg_coupled_t* create_model(double scale) {
    const alea_mg_coupled_material_t blocks = {
        .neutron = {(double[]){1, .6}, (double[]){.2,.3,0,.1, .03,-.08,0,.02}},
        .photon = {(double[]){.8}, (double[]){.5,-.1}},
        .prompt_production = (double[]){.5*scale,.2*scale},
        .prompt_transfer = (double[]){.4*scale,.2*scale,-.1*scale,.05*scale}
    };
    alea_mg_coupled_t* model = NULL;
    const size_t map = 0;
    if (alea_mg_coupled_create(2, 1, 1, &blocks, 1, &map, 1, &model) != ALEA_OK)
        return NULL;
    return model;
}

TEST(coupled_matches_packed_transport_in_both_directions) {
    alea_system_t* sys = sphere();
    alea_mg_coupled_t* model = create_model(1);
    ASSERT(sys && model);
    const alea_mg_material_t packed = {
        (double[]){1,.6,.8},
        (double[]){.2,.3,.4, 0,.1,.2, 0,0,.5, .03,-.08,-.1, 0,.02,.05, 0,0,-.1}
    };
    const double excess[] = {.5,.2,0}, q[][3] = {{1,0,0},{0,0,1}};
    double flux[2][3], volume[2], mult;
    alea_random_ray_result_t result;
    for (int reverse = 0; reverse < 2; ++reverse) {
        const alea_random_ray_problem_t problem = {
            .region_count = 1, .n_groups = 3, .order = 1, .materials = &packed,
            .source = q[reverse], .adjoint = reverse
        };
        double reference[3], v, m;
        alea_random_ray_result_t expected;
        ASSERT_EQ(alea_random_ray_multigroup_production(sys, &problem, &options,
            reference, &v, &expected, excess, &m), ALEA_OK);
        ASSERT_EQ(alea_random_ray_coupled(sys, model, q[reverse], reverse, &options,
            flux[reverse], &volume[reverse], &result, &mult), ALEA_OK);
        ASSERT(expected.converged && result.converged);
        ASSERT_EQ(v, volume[reverse]);
        for (int g = 0; g < 3; ++g)
            ASSERT_NEAR(flux[reverse][g], reference[g], 1e-11);
        ASSERT_NEAR(mult, m, 1e-10);
        ASSERT_NEAR(result.leakage, expected.leakage, 1e-10);
        ASSERT_NEAR(result.absorption, expected.absorption, 1e-10);
    }
    ASSERT(flux[0][2] > 0);
    ASSERT_NEAR(flux[0][2]*volume[0], flux[1][0]*volume[1], 1e-10);
    ASSERT_EQ(alea_random_ray_coupled(sys, model, q[1], 0, &options,
        flux[0], volume, &result, &mult), ALEA_OK);
    ASSERT(result.converged && flux[0][2] > 0);
    ASSERT_EQ(flux[0][0], 0);
    ASSERT_EQ(flux[0][1], 0);
    ASSERT_EQ(alea_random_ray_coupled(sys, model, q[1], 2, &options,
        flux[0], volume, &result, &mult), ALEA_ERR_INVALID_ARG);
    alea_mg_coupled_destroy(model);
    alea_destroy(sys);
}

TEST(coupled_public_compact_mixed_orders_match_classic) {
    alea_system_t* sys = sphere();
    ASSERT(sys);
    const alea_mg_coupled_material_t blocks = {
        .neutron = {(double[]){1, .6}, (double[]){.2,.3,0,.1, .03,-.08,0,.02, -.01,.04,0,.03}},
        .photon = {(double[]){.8}, (double[]){.5}},
        .neutron_excess = (double[]){.01,.02},
        .photon_excess = (double[]){.03},
        .prompt_production = (double[]){.5,.2},
        .prompt_transfer = (double[]){.4,.2,-.1,.05}
    };
    const size_t map = 0;
    const alea_mg_source_mesh_t mesh = {.kind = ALEA_MG_MESH_X, .cut_count = 1, .cuts = (double[]){.35}};
    alea_mg_angular_config_t angular = {2, 0, 1, ALEA_MG_SOLVER_CLASSIC};
    alea_mg_coupled_t *classic = NULL, *compact = NULL;
    ASSERT_EQ(alea_mg_coupled_create_configured(2, 1, &angular, &blocks, 1, &map, &mesh,
              NULL, 1, &classic), ALEA_OK);
    angular.solver = ALEA_MG_SOLVER_COMPACT;
    ASSERT_EQ(alea_mg_coupled_create_configured(2, 1, &angular, &blocks, 1, &map, &mesh,
              NULL, 1, &compact), ALEA_OK);
    ASSERT_EQ(alea_mg_coupled_solver(compact), ALEA_MG_SOLVER_COMPACT);
    ASSERT_EQ(alea_mg_coupled_moments_per_region(classic), 27);
    ASSERT_EQ(alea_mg_coupled_moments_per_region(compact), 22);

    const double sources[][6] = {{1,.05,0, .08,.3,0}, {0,0,.25, 0,0,1}};
    alea_random_ray_options_t run = options;
    run.tolerance = 1e-13;
    double response[2] = {0, 0};
    for (int adjoint = 0; adjoint < 2; ++adjoint) {
        double expected_flux[6], flux[6], expected_volumes[2], volumes[2], expected_mult, mult;
        alea_random_ray_result_t expected, result;
        ASSERT_EQ(alea_random_ray_coupled(sys, classic, sources[adjoint], adjoint, &run,
            expected_flux, expected_volumes, &expected, &expected_mult), ALEA_OK);
        ASSERT_EQ(alea_random_ray_coupled(sys, compact, sources[adjoint], adjoint, &run,
            flux, volumes, &result, &mult), ALEA_OK);
        ASSERT(expected.converged && result.converged);
        ASSERT(result.residual <= run.tolerance);
        for (size_t r = 0; r < 2; ++r) {
            ASSERT(volumes[r] > 0 && volumes[r] == expected_volumes[r]);
            for (size_t g = 0; g < 3; ++g) {
                const size_t index = 3*r + g;
                ASSERT(isfinite(flux[index]));
                ASSERT_NEAR(flux[index], expected_flux[index], 1e-10*fabs(expected_flux[index]) + 1e-12);
                response[adjoint] += flux[index]*sources[1 - adjoint][index]*volumes[r];
            }
        }
        ASSERT_NEAR(mult, expected_mult, 1e-10*fabs(expected_mult) + 1e-12);
        ASSERT_NEAR(result.emission, expected.emission, 1e-10*fabs(expected.emission) + 1e-12);
        ASSERT_NEAR(result.absorption, expected.absorption, 1e-10*fabs(expected.absorption) + 1e-12);
        ASSERT_NEAR(result.leakage, expected.leakage, 1e-10*fabs(expected.leakage) + 1e-12);
    }
    ASSERT(response[0] > 0);
    ASSERT_NEAR(response[1], response[0], 1e-10*response[0] + 1e-12);
    alea_mg_coupled_destroy(classic);
    alea_mg_coupled_destroy(compact);
    alea_destroy(sys);
}

TEST(coupled_weak_prompt_signal_retains_relative_accuracy) {
    alea_system_t* sys = sphere();
    ASSERT(sys);
    const double volume = 32*acos(-1.0)/3, source[] = {1,0,0};
    const alea_coupled_detector_t detector = {
        .aperture = {{0,0,0}, {1,0,0}, .1,.9,2,4,8,8},
        .max_distance = 1.8, .volumes = &volume, .response = (double[]){0,0,1}
    };
    double direct[3], scattered[3], contribution[3], mult, rate = 0;
    alea_detector_result_t result;
    for (int weak = 0; weak <= 1; ++weak) {
        double scale = weak ? 1e-15 : 1;
        alea_mg_coupled_t* model = create_model(scale);
        ASSERT(model);
        ASSERT_EQ(alea_detector_response_coupled(sys, model, &detector, source, &options,
            direct, scattered, contribution, &result, &mult), ALEA_OK);
        ASSERT(result.forward.converged && result.adjoint.converged);
        ASSERT(result.rate > 0 && contribution[0] > 0 && contribution[2] > 0);
        ASSERT_EQ(direct[0], 0);
        ASSERT_NEAR(scattered[0]*volume/result.rate, 1, 1e-11);
        if (!weak) rate = result.rate;
        else ASSERT_NEAR(result.rate/(rate*scale), 1, 1e-11);

        alea_random_ray_options_t limited = options;
        limited.max_iterations = 1;
        ASSERT_EQ(alea_detector_response_coupled(sys, model, &detector, source, &limited,
            direct, scattered, contribution, &result, &mult), ALEA_OK);
        ASSERT(!result.forward.converged);
        ASSERT_EQ(result.rate, 0);
        ASSERT_EQ(mult, 0);
        for (int i = 0; i < 3; ++i) {
            ASSERT_EQ(direct[i], 0);
            ASSERT_EQ(scattered[i], 0);
            ASSERT_EQ(contribution[i], 0);
        }
        alea_mg_coupled_destroy(model);
    }
    alea_destroy(sys);
}

TEST(coupled_vacuum_source_and_converting_shell) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    int inner = alea_sphere_surface(sys, 1, 0, 0, 0, 1);
    int outer = alea_sphere_surface(sys, 2, 0, 0, 0, 2);
    int material = alea_add_material(sys, 1);
    ASSERT(inner >= 0 && outer >= 0 && material >= 0);
    alea_node_id_t shell = alea_intersection(sys, alea_halfspace(sys, inner, 1),
                                            alea_halfspace(sys, outer, -1));
    ASSERT_EQ(alea_add_cell(sys, 22, alea_halfspace(sys, inner, -1), 0, 0, 0), 0);
    ASSERT_EQ(alea_add_cell(sys, 11, shell, material, -1, 0), 1);

    const alea_mg_coupled_material_t blocks = {
        .neutron = {(double[]){.7}, (double[]){.25}},
        .photon = {(double[]){.6}, (double[]){.2}},
        .prompt_production = (double[]){.9}, .prompt_transfer = (double[]){.8}
    };
    const size_t map[] = {SIZE_MAX, 0};
    alea_mg_coupled_t* model = NULL;
    ASSERT_EQ(alea_mg_coupled_create(1, 1, 0, &blocks, 1, map, 2, &model), ALEA_OK);
    const double source[] = {1,0,0,0}, response[] = {0,0,0,1};
    double f[4], a[4], v[2], w[2], mult;
    alea_random_ray_result_t result;
    ASSERT_EQ(alea_random_ray_coupled(sys, model, source, 0, &options,
        f, v, &result, &mult), ALEA_OK);
    ASSERT(result.converged && f[3] > 0);
    ASSERT_NEAR(mult, .9*f[2]*v[1], 1e-11);
    ASSERT_NEAR(result.emission + mult, result.absorption + result.leakage, 1e-10);
    ASSERT_EQ(alea_random_ray_coupled(sys, model, response, 1, &options,
        a, w, &result, &mult), ALEA_OK);
    ASSERT(result.converged);
    ASSERT_NEAR(a[0]*w[0], f[3]*v[1], 1e-10);
    alea_mg_coupled_destroy(model);
    alea_destroy(sys);
}

TEST(coupled_independent_row_budgets_survive_packing) {
    /* Both blocks are within tolerance. Their sum rounds one ULP above
     * the ceiling computed by applying the tolerance after addition. */
    const double nt = 0.10344827586206896, births = 0.3548387096774194;
    const double nn = 0.1034482758620793, np = 0.35483870967745484;
    const double pt = 1, pp = 0;
    const alea_mg_coupled_material_t blocks = {
        .neutron = {&nt, &nn}, .photon = {&pt, &pp},
        .prompt_production = &births, .prompt_transfer = &np
    };
    alea_system_t* sys = sphere();
    ASSERT(sys);
    const size_t index = 0;
    alea_mg_coupled_t* model = NULL;
    ASSERT_EQ(alea_mg_coupled_create(1, 1, 0, &blocks, 1, &index, 1, &model), ALEA_OK);
    double q[] = {1, 0}, flux[2], volume, mult;
    alea_random_ray_result_t result;
    ASSERT_EQ(alea_random_ray_coupled(sys, model, q, 0, &options,
        flux, &volume, &result, &mult), ALEA_OK);
    ASSERT(result.converged && flux[1] > 0);
    q[1] = NAN;
    ASSERT_EQ(alea_random_ray_coupled(sys, model, q, 0, &options,
        flux, &volume, &result, &mult), ALEA_ERR_INVALID_ARG);
    alea_mg_coupled_destroy(model);
    alea_destroy(sys);
}

TEST_MAIN()
