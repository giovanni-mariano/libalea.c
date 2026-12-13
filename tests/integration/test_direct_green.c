// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_diagnostics.h"
#include <math.h>

static int add_box(alea_system_t* sys, int id, double xmin, double xmax,
                   double zmin, double zmax, int material) {
    int surface = alea_box_surface(sys, id, xmin, xmax, -6, 6, zmin, zmax);
    if (surface < 0) return -1;
    return alea_add_cell(sys, id, alea_halfspace(sys, surface, -1), material,
                         material == ALEA_MATERIAL_VOID ? 0 : -1, 0);
}

static const alea_aperture_t aperture = {
    .normal = {0, 0, 1}, .radius = 0.1, .mu_min = 0.6,
    .radial_bins = 2, .disk_azimuths = 3, .cosine_bins = 8, .direction_azimuths = 5
};

TEST(direct_green_slab_solid_angle_and_refinement) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    int absorber = alea_add_material(sys, 1);
    ASSERT(absorber >= 0);
    ASSERT_EQ(add_box(sys, 41, -6, 6, -1, 1, absorber), 0);
    ASSERT_EQ(add_box(sys, 17, -6, 6, 1, 2, ALEA_MATERIAL_VOID), 1);
    ASSERT_EQ(add_box(sys, 33, -6, 6, 2, 5, ALEA_MATERIAL_VOID), 2);
    const double totals[] = {0, 0.7};
    const alea_mg_material_t materials[] = {{.total = totals}, {0}, {0}};
    const double volumes[] = {0, 144, 0};
    const double response[] = {0.4, 0.8};
    alea_direct_problem_t problem = {
        .aperture = aperture, .max_distance = 4, .region_count = 3, .n_groups = 2,
        .materials = materials, .volumes = volumes, .response = response
    };
    double row[6];
    ASSERT_EQ(alea_direct_green_row(sys, &problem, row), ALEA_OK);
    ASSERT(row[0] == 0 && row[1] == 0 && row[4] == 0 && row[5] == 0);
    /* In the unit source slab ds = dz/mu cancels the projected area
     * cosine. The vacuum group therefore sees the cone solid angle. */
    double area = acos(-1.0)*aperture.radius*aperture.radius;
    double vacuum = response[0]*area*(1-aperture.mu_min)/(2*volumes[1]);
    ASSERT_NEAR(row[2], vacuum, 1e-13*vacuum);
    /* Independent high-precision integral of exp(-0.7/mu), mu in [0.6,1]. */
    double attenuated = response[1]*area*0.16503109082568824/(2*volumes[1]);
    double coarse_error = fabs(row[3] - attenuated);
    problem.aperture.cosine_bins = 128;
    ASSERT_EQ(alea_direct_green_row(sys, &problem, row), ALEA_OK);
    ASSERT_NEAR(row[2], vacuum, 1e-12*vacuum);
    ASSERT(fabs(row[3] - attenuated) < coarse_error/100);
    ASSERT_NEAR(row[3], attenuated, 1e-6*attenuated);

    /* A gap past the final cell must fail even after partial scoring. */
    problem.max_distance = 10;
    ASSERT_EQ(alea_direct_green_row(sys, &problem, row), ALEA_ERR_INVALID_STATE);
    for (size_t i = 0; i < 6; ++i) ASSERT(row[i] == 0);
    alea_destroy(sys);
}

TEST(direct_green_collimator_edge) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    ASSERT_EQ(add_box(sys, 11, -6, 1, -1, 5, ALEA_MATERIAL_VOID), 0);
    ASSERT_EQ(add_box(sys, 52, 1, 6, -1, 5, ALEA_MATERIAL_VOID), 1);
    const alea_mg_material_t materials[2] = {0};
    const double volumes[] = {504, 360}, response[] = {1};
    alea_direct_problem_t problem = {
        .aperture = aperture, .max_distance = 4, .region_count = 2, .n_groups = 1,
        .materials = materials, .volumes = volumes, .response = response
    };
    double row[2];
    /* The cone cannot reach x=1 when radius + 4*sin(alpha) < 1. */
    problem.aperture.mu_min = 0.98;
    ASSERT_EQ(alea_direct_green_row(sys, &problem, row), ALEA_OK);
    ASSERT(row[0] > 0 && row[1] == 0);
    problem.aperture.mu_min = aperture.mu_min;
    ASSERT_EQ(alea_direct_green_row(sys, &problem, row), ALEA_OK);
    ASSERT(row[0] > 0 && row[1] > 0);
    double folded = row[0]*volumes[0] + row[1]*volumes[1];
    double area = acos(-1.0)*aperture.radius*aperture.radius;
    double expected = area*problem.max_distance*(1-aperture.mu_min*aperture.mu_min)/4;
    ASSERT_NEAR(folded, expected, 1e-13*expected);
    alea_destroy(sys);
}

TEST(direct_green_self_attenuation_and_interrupt) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    int material = alea_add_material(sys, 1);
    ASSERT(material >= 0);
    ASSERT_EQ(add_box(sys, 23, -6, 6, -6, 6, material), 0);
    const double sigma = 0.35, volume = 1728, response = 0.75;
    const alea_mg_material_t data = {.total = &sigma};
    alea_direct_problem_t problem = {
        .aperture = aperture, .max_distance = 4, .region_count = 1, .n_groups = 1,
        .materials = &data, .volumes = &volume, .response = &response
    };
    double row;
    alea_interrupt();
    alea_error_t error = alea_direct_green_row(sys, &problem, &row);
    alea_clear_interrupt();
    ASSERT_EQ(error, ALEA_ERR_INTERRUPTED);
    ASSERT_EQ(alea_direct_green_row(sys, &problem, &row), ALEA_OK);
    double area = acos(-1.0)*aperture.radius*aperture.radius;
    double projected = area*(1-aperture.mu_min*aperture.mu_min)/4;
    double path = -expm1(-sigma*problem.max_distance)/sigma;
    double expected = response * projected * path / volume;
    ASSERT(isfinite(row));
    ASSERT_NEAR(row, expected, 1e-13*expected);
    alea_destroy(sys);
}

TEST_MAIN()
