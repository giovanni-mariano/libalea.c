// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_diagnostics.h"

#include <math.h>
#include <string.h>

enum {
    region_count = 2, group_count = 2, order = 1,
    entry_count = region_count * group_count,
    transfer_count = (order + 1) * group_count * group_count
};

static const alea_random_ray_options_t sphere = {
    .radius = 2, .seed = 1234, .ray_count = 1024,
    .max_iterations = 100, .tolerance = 1e-14
};
static const double source[entry_count] = {0.25, 1.10, 0.85, 0.40};
static const double response[group_count] = {0.70, 0.35};
static const double totals[region_count][group_count] = {{0.90, 0.65}, {1.40, 0.80}};

/* Degree-major blocks indexed by incoming, then outgoing group. */
static const double transfer[region_count][transfer_count] = {
    {0.15, 0.40, 0.06, 0.11,      /* P0 */
     0.035, 0.10, -0.018, -0.03}, /* P1 */
    {0.21, 0.53, 0.09, 0.20,
     -0.06, 0.15, 0.024, -0.05}
};

static alea_system_t* create_split_sphere(void) {
    alea_system_t* sys = alea_create();
    if (!sys) return NULL;

    int surface = alea_sphere_surface(sys, 1, 0, 0, 0, sphere.radius);
    int plane = alea_plane_surface(sys, 2, 1, 0, 0, 0);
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

static alea_direct_problem_t detector_problem(const alea_mg_material_t* materials) {
    static const double volumes[region_count] = {
        16.755160819145562, 16.755160819145562 /* 16 pi / 3 cm^3 per hemisphere */
    };
    /* Every aperture ray crosses x=0 and stays inside the sphere for 2 cm. */
    return (alea_direct_problem_t){
        .aperture = {
            .center = {-1, 0, 0}, .normal = {1, 0, 0}, .radius = 0.20, .mu_min = 0.75,
            .radial_bins = 2, .disk_azimuths = 4, .cosine_bins = 8, .direction_azimuths = 8
        },
        .max_distance = 2, .region_count = region_count, .n_groups = group_count,
        .materials = materials, .volumes = volumes, .response = response
    };
}

static double fold_row(const alea_direct_problem_t* detector, const double* row) {
    double rate = 0;
    for (size_t r = 0; r < region_count; ++r) {
        for (size_t g = 0; g < group_count; ++g) {
            size_t i = r * group_count + g;
            rate += row[i] * source[i] * detector->volumes[r];
        }
    }
    return rate;
}

TEST(detector_response_rate_and_contribution) {
    alea_system_t* sys = create_split_sphere();
    ASSERT(sys);
    double perturbed_totals[region_count][group_count];
    memcpy(perturbed_totals, totals, sizeof(perturbed_totals));
    const alea_mg_material_t materials[region_count] = {
        {.total = perturbed_totals[0], .transfer = transfer[0]},
        {.total = perturbed_totals[1], .transfer = transfer[1]}
    };
    const alea_direct_problem_t detector = detector_problem(materials);
    double direct[entry_count], scattered[entry_count], contribution[entry_count];
    double phase3_direct[entry_count];
    alea_detector_result_t result = {0};

    ASSERT_EQ(alea_direct_green_row(sys, &detector, phase3_direct), ALEA_OK);
    ASSERT_EQ(alea_detector_response(sys, &detector, order, source, &sphere,
                                     direct, scattered, contribution, &result), ALEA_OK);
    ASSERT(result.forward.converged && result.adjoint.converged);
    for (size_t i = 0; i < entry_count; ++i) {
        ASSERT(isfinite(direct[i]) && isfinite(phase3_direct[i]) && phase3_direct[i] > 0);
        ASSERT_NEAR(direct[i], phase3_direct[i], 1e-12);
        ASSERT(isfinite(scattered[i]));
        ASSERT(isfinite(contribution[i]) && contribution[i] > 0);
    }

    double direct_rate = fold_row(&detector, direct);
    double scattered_rate = fold_row(&detector, scattered);
    ASSERT(scattered_rate > 1e-12);
    ASSERT(isfinite(result.rate));
    ASSERT_NEAR(result.rate, direct_rate + scattered_rate, 1e-12);

    /* Hold transfer and the sampled chords fixed while varying one total.
     * Extrapolate centered differences at h and 2h to cancel the h^2 error. */
    const double step = 1e-3;
    const int offsets[] = {-2, -1, 1, 2};
    for (size_t r = 0; r < region_count; ++r) {
        for (size_t g = 0; g < group_count; ++g) {
            double rates[4], perturbed_contribution[entry_count];
            for (size_t j = 0; j < sizeof(offsets) / sizeof(offsets[0]); ++j) {
                perturbed_totals[r][g] = totals[r][g] + offsets[j] * step;
                ASSERT_EQ(alea_detector_response(sys, &detector, order, source, &sphere,
                    direct, scattered, perturbed_contribution, &result), ALEA_OK);
                ASSERT(result.forward.converged && result.adjoint.converged);
                ASSERT(isfinite(result.rate));
                rates[j] = result.rate;
            }
            perturbed_totals[r][g] = totals[r][g];
            double coarse = (rates[3] - rates[0]) / (4 * step);
            double fine = (rates[2] - rates[1]) / (2 * step);
            double derivative = (4 * fine - coarse) / 3;
            ASSERT_NEAR(contribution[r * group_count + g], -derivative, 1e-12);
        }
    }
    alea_destroy(sys);
}

TEST(detector_response_without_scattering) {
    alea_system_t* sys = create_split_sphere();
    ASSERT(sys);
    const double zero_transfer[transfer_count] = {0};
    const alea_mg_material_t materials[region_count] = {
        {.total = totals[0], .transfer = zero_transfer},
        {.total = totals[1], .transfer = zero_transfer}
    };
    const alea_direct_problem_t detector = detector_problem(materials);
    double direct[entry_count], contribution[entry_count];
    double scattered[entry_count] = {1, 2, 3, 4};
    double phase3_direct[entry_count];
    alea_detector_result_t result = {0};

    ASSERT_EQ(alea_direct_green_row(sys, &detector, phase3_direct), ALEA_OK);
    ASSERT_EQ(alea_detector_response(sys, &detector, order, source, &sphere,
                                     direct, scattered, contribution, &result), ALEA_OK);
    ASSERT(result.forward.converged && result.adjoint.converged);
    for (size_t i = 0; i < entry_count; ++i) {
        ASSERT(isfinite(direct[i]) && isfinite(phase3_direct[i]) && phase3_direct[i] > 0);
        ASSERT_NEAR(direct[i], phase3_direct[i], 1e-12);
        ASSERT(scattered[i] == 0);
        ASSERT(isfinite(contribution[i]) && contribution[i] > 0);
    }
    ASSERT(isfinite(result.rate));
    ASSERT_NEAR(result.rate, fold_row(&detector, phase3_direct), 1e-12);
    alea_destroy(sys);
}

TEST(detector_response_passive_scatterer_and_limits) {
    alea_system_t* sys = create_split_sphere();
    ASSERT(sys);
    const alea_mg_material_t materials[] = {
        {.total = totals[0], .transfer = transfer[0]}, {0}
    };
    alea_direct_problem_t detector = detector_problem(materials);
    const double volumes[] = {0, detector.volumes[1]};
    const double emission[] = {0, 0, 1, 0};
    detector.volumes = volumes;
    /* All final flights stay in the passive left hemisphere. Emission
     * from the right reaches the detector only through scattering. */
    detector.max_distance = 0.8;
    double direct[entry_count], scattered[entry_count], contribution[entry_count];
    alea_detector_result_t result;
    ASSERT_EQ(alea_detector_response(sys, &detector, 0, emission, &sphere,
        direct, scattered, contribution, &result), ALEA_OK);
    ASSERT(result.forward.converged && result.adjoint.converged);
    ASSERT(result.rate > 0 && contribution[0] > 0 && contribution[2] > 0);
    ASSERT(scattered[0] == 0 && scattered[1] == 0);
    for (size_t i = 0; i < entry_count; ++i) ASSERT(direct[i] == 0);
    ASSERT_NEAR(result.rate, scattered[2]*volumes[1], 1e-12);

    alea_random_ray_options_t limited = sphere;
    limited.max_iterations = 1;
    ASSERT_EQ(alea_detector_response(sys, &detector, 0, emission, &limited,
        direct, scattered, contribution, &result), ALEA_OK);
    ASSERT(!result.forward.converged && result.rate == 0);
    for (size_t i = 0; i < entry_count; ++i)
        ASSERT(direct[i] == 0 && scattered[i] == 0 && contribution[i] == 0);
    detector.max_distance = 4;
    ASSERT_EQ(alea_detector_response(sys, &detector, 0, emission, &sphere,
        direct, scattered, contribution, &result), ALEA_ERR_INVALID_ARG);
    alea_destroy(sys);
}

TEST(detector_production_forward_and_adjoint_rates) {
    alea_system_t* sys = create_split_sphere();
    ASSERT(sys);
    const double production[region_count][transfer_count] = {
        {0.15, 0.85, 0.06, 0.11, 0.035, 0.10, -0.018, -0.03},
        {0.21, 1.30, 0.09, 0.20, -0.06, 0.15, 0.024, -0.05}
    };
    const alea_mg_material_t materials[region_count] = {
        {.total = totals[0], .transfer = production[0]},
        {.total = totals[1], .transfer = production[1]}
    };
    const alea_direct_problem_t detector = detector_problem(materials);
    const double excess[entry_count] = {0.35, 0, 0.30, 0};
    double direct[entry_count], scattered[entry_count], contribution[entry_count];
    double uncollided[entry_count], multiplication = -1;
    alea_detector_result_t result;

    ASSERT_EQ(alea_detector_response(sys, &detector, order, source, &sphere,
        direct, scattered, contribution, &result), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_direct_green_row(sys, &detector, uncollided), ALEA_OK);
    ASSERT_EQ(alea_detector_response_production(sys, &detector, order, source, &sphere,
        direct, scattered, contribution, &result, excess, &multiplication), ALEA_OK);
    ASSERT(result.forward.converged && result.adjoint.converged);
    ASSERT(result.adjoint.emission == 0 && result.adjoint.absorption == 0 &&
           result.adjoint.leakage == 0);
    for (size_t i = 0; i < entry_count; ++i) {
        ASSERT_NEAR(direct[i], uncollided[i], 1e-12);
        ASSERT(isfinite(contribution[i]) && contribution[i] > 0);
    }
    double scattered_rate = fold_row(&detector, scattered);
    ASSERT(scattered_rate > 0);
    ASSERT_NEAR(result.rate, fold_row(&detector, direct) + scattered_rate, 1e-12);

    const alea_random_ray_problem_t problem = {
        .region_count = region_count, .n_groups = group_count, .order = order,
        .materials = materials, .source = source
    };
    double flux[entry_count], volumes[region_count], ray_multiplication;
    alea_random_ray_result_t forward;
    ASSERT_EQ(alea_random_ray_multigroup_production(sys, &problem, &sphere, flux,
        volumes, &forward, excess, &ray_multiplication), ALEA_OK);
    ASSERT(forward.converged && multiplication > 0);
    ASSERT_NEAR(multiplication, ray_multiplication, 1e-12);
    ASSERT_NEAR(multiplication, excess[0] * flux[0] * volumes[0] +
                excess[2] * flux[2] * volumes[1], 1e-12);
    ASSERT_NEAR(result.forward.absorption, forward.absorption, 1e-12);

    alea_random_ray_options_t limited = sphere;
    limited.max_iterations = 1;
    ASSERT_EQ(alea_detector_response_production(sys, &detector, order, source, &limited,
        direct, scattered, contribution, &result, excess, &multiplication), ALEA_OK);
    ASSERT(!result.forward.converged && result.rate == 0 && multiplication == 0);
    for (size_t i = 0; i < entry_count; ++i)
        ASSERT(direct[i] == 0 && scattered[i] == 0 && contribution[i] == 0);
    alea_destroy(sys);
}

TEST_MAIN()
