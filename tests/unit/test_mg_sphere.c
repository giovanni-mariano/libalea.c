// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "../reference/mg_sphere.h"

static const double pi = 3.14159265358979323846;
static const double radius[] = {1.0};
static const double source[] = {2.0};
static const double response[] = {3.0};
static const alea_mg_material_t vacuum[] = {{NULL, NULL}};

static const mg_sphere_problem_t vacuum_problem = {
    .shells = 1, .groups = 1, .radii = radius, .materials = vacuum,
    .source = source, .response = response,
    .aperture = {.normal = {0, 0, 3}, .radius = 0.4, .mu_min = 0.35},
    .max_distance = 0.5, .seed = 0, .histories = 100000, .max_collisions = 10,
};

/* A reverse flight of length L from any point of this disk stays inside
 * the sphere. Its uncollided score is the current-weighted cone integral. */
static double expected_direct(const mg_sphere_problem_t* p, double uncollided_length) {
    const alea_aperture_t* a = &p->aperture;
    return p->source[0]*p->response[0]*uncollided_length *
           (pi*a->radius*a->radius)*(1 - a->mu_min*a->mu_min)/4;
}

#define ASSERT_ESTIMATE(estimate, expected) do { \
    ASSERT(isfinite((estimate).mean) && (estimate).stderr_mean > 0.0); \
    ASSERT_NEAR((estimate).mean, (expected), 5*(estimate).stderr_mean); \
} while (0)

TEST(vacuum_flux_and_direct_current) {
    mg_estimate_t flux;
    mg_rates_t rates;
    const mg_sphere_problem_t* p = &vacuum_problem;
    ASSERT_EQ(mg_sphere_run(p, &flux, &rates), ALEA_OK);
    ASSERT_ESTIMATE(flux, source[0]*3*radius[0]/4);
    ASSERT_ESTIMATE(rates.direct, expected_direct(p, p->max_distance));
    ASSERT(rates.collided.mean == 0.0 && rates.collided.stderr_mean == 0.0);
    ASSERT(rates.total.mean == rates.direct.mean && rates.total.stderr_mean == rates.direct.stderr_mean);
    const double full_rate = source[0]*response[0]*4*pi/3;
    ASSERT_NEAR(rates.direct.stderr_mean*rates.direct.stderr_mean,
                rates.direct.mean*(full_rate - rates.direct.mean)/(p->histories - 1), 1e-16);
}

TEST(pure_absorber) {
    const double total[] = {1.0}, transfer[] = {0.0};
    const alea_mg_material_t material[] = {{total, transfer}};
    mg_sphere_problem_t p = vacuum_problem;
    p.materials = material;
    mg_estimate_t flux;
    mg_rates_t rates;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_OK);
    /* Escape-distance density in a unit sphere is 3(1 - s^2/4)/4. */
    ASSERT_ESTIMATE(flux, source[0]*(1 - 3*(1 + 3*exp(-2.0))/8));
    ASSERT_ESTIMATE(rates.direct, expected_direct(&p, -expm1(-p.max_distance)));
    ASSERT(rates.collided.mean == 0.0 && rates.collided.stderr_mean == 0.0);
}

TEST(vacuum_interfaces_and_exterior_disk) {
    const double radii[] = {0.4, 1.0}, densities[] = {2.0, 2.0};
    const alea_mg_material_t materials[] = {{NULL, NULL}, {NULL, NULL}};
    mg_sphere_problem_t p = vacuum_problem;
    p.shells = 2;
    p.radii = radii;
    p.materials = materials;
    p.source = densities;
    p.aperture.center[2] = -0.12;
    p.aperture.radius = 0.25;
    p.max_distance = 0.65;
    mg_estimate_t flux[2], exterior_flux[2];
    mg_rates_t rates;
    ASSERT_EQ(mg_sphere_run(&p, flux, &rates), ALEA_OK);
    ASSERT_ESTIMATE(rates.direct, expected_direct(&p, p.max_distance));

    p.aperture.center[2] = 1.5;
    p.aperture.normal[2] = -10.0;
    p.aperture.mu_min = 0.5;
    p.aperture.radius = 10.0;
    p.max_distance = 5.0;
    ASSERT_EQ(mg_sphere_run(&p, exterior_flux, &rates), ALEA_OK);
    /* The disk and cutoff cover every direction with upward cosine >= 1/2. */
    ASSERT_ESTIMATE(rates.direct, source[0]*(4*pi/3)*response[0]/4);
    for (size_t s = 0; s < 2; ++s) {
        ASSERT(flux[s].mean > 0.0 && flux[s].stderr_mean > 0.0);
        ASSERT(flux[s].mean == exterior_flux[s].mean);
        ASSERT(flux[s].stderr_mean == exterior_flux[s].stderr_mean);
    }
}

TEST(coupled_p1_multiplication_and_history_covariance) {
    const double totals[] = {1.0, 0.0}, densities[] = {2.0, 0.0}, responses[] = {3.0, 1.8};
    double transfer[] = {0, 0.5, 0, 0, 0, -0.125, 0, 0};
    const alea_mg_material_t materials[] = {{totals, transfer}};
    mg_sphere_problem_t p = vacuum_problem;
    p.groups = 2;
    p.order = 1;
    p.source = densities;
    p.response = responses;
    p.materials = materials;
    mg_estimate_t flux[2], repeated_flux[2];
    mg_rates_t rates, repeated;
    ASSERT_EQ(mg_sphere_run(&p, flux, &rates), ALEA_OK);
    ASSERT_EQ(mg_sphere_run(&p, repeated_flux, &repeated), ALEA_OK);
    ASSERT_ESTIMATE(rates.direct, expected_direct(&p, -expm1(-p.max_distance)));
    ASSERT(rates.collided.mean > 0.0 && rates.collided.stderr_mean > 0.0);
    ASSERT(rates.total.mean == repeated.total.mean && rates.total.stderr_mean == repeated.total.stderr_mean);
    ASSERT(flux[1].mean == repeated_flux[1].mean && flux[1].stderr_mean == repeated_flux[1].stderr_mean);

    /* A history can cross before or after its only possible collision.
     * Two eligible crossings would require a return across the disk plane. */
    const double d = rates.direct.stderr_mean, c = rates.collided.stderr_mean;
    const double cov = -rates.direct.mean*rates.collided.mean/(p.histories - 1);
    ASSERT_NEAR(rates.total.mean, rates.direct.mean + rates.collided.mean, 1e-14);
    ASSERT_NEAR(rates.total.stderr_mean*rates.total.stderr_mean, d*d + c*c + 2*cov, 1e-16);

    transfer[1] *= 4;
    transfer[5] *= 4;
    ASSERT_EQ(mg_sphere_run(&p, repeated_flux, &repeated), ALEA_OK);
    ASSERT(repeated.direct.mean == rates.direct.mean);
    ASSERT(repeated.collided.mean == 4*rates.collided.mean);
    ASSERT(repeated.collided.stderr_mean == 4*rates.collided.stderr_mean);
    ASSERT(repeated_flux[1].mean == 4*flux[1].mean);
    ASSERT(repeated_flux[1].stderr_mean == 4*flux[1].stderr_mean);
}

TEST(transparent_disk_scores_repeated_crossings) {
    const double scatter[] = {2.0};
    const alea_mg_material_t materials[] = {{scatter, scatter}};
    mg_sphere_problem_t p = vacuum_problem;
    p.materials = materials;
    p.aperture.radius = 1.0;
    p.aperture.mu_min = 0.0;
    p.max_distance = 2.0;
    p.max_collisions = 200;
    p.histories = 20000;
    mg_estimate_t flux;
    mg_rates_t rates;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_OK);
    const double one_crossing = source[0]*(4*pi/3)*response[0];
    const double mean = rates.total.mean/one_crossing, se = rates.total.stderr_mean/one_crossing;
    /* E[K(K - 1)] is positive only if some histories crossed more than once. */
    ASSERT(se*se*(p.histories - 1) + mean*mean - mean > 0.01);
}

TEST(invalid_input) {
    mg_sphere_problem_t p = vacuum_problem;
    mg_estimate_t flux;
    mg_rates_t rates;
    ASSERT_EQ(mg_sphere_run(NULL, &flux, &rates), ALEA_ERR_NULL_ARG);
    p.histories = 0;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_ERR_INVALID_ARG);
    p = vacuum_problem;
    p.order = 2;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_ERR_INVALID_ARG);
    p = vacuum_problem;
    p.aperture.normal[2] = 0;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_ERR_INVALID_ARG);
    p = vacuum_problem;
    p.max_distance = NAN;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_ERR_INVALID_ARG);
    p = vacuum_problem;
    const double invalid[] = {-1.0};
    p.source = invalid;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_ERR_INVALID_ARG);
    p = vacuum_problem;
    const double radii[] = {1.0, 1.0};
    const double densities[] = {2.0, 0.0};
    const alea_mg_material_t materials[] = {{NULL, NULL}, {NULL, NULL}};
    p.shells = 2;
    p.radii = radii;
    p.materials = materials;
    p.source = densities;
    mg_estimate_t shell_flux[2];
    ASSERT_EQ(mg_sphere_run(&p, shell_flux, &rates), ALEA_ERR_INVALID_ARG);

    p = vacuum_problem;
    const double total[] = {1.0}, zero[] = {0.0};
    double transfer[] = {0.75, -0.25001};
    alea_mg_material_t material[] = {{total, NULL}};
    p.materials = material;
    p.order = 1;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_ERR_INVALID_ARG);
    material[0].transfer = transfer;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_ERR_INVALID_ARG);
    transfer[1] = -0.25;
    p.histories = 100;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_OK);
    material[0].total = zero;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_ERR_INVALID_ARG);
}

TEST(collision_free_escape_scores_exterior_disk_at_zero_cap) {
    /* A diameter uses less depth than the smallest SplitMix64 flight draw.
     * The seed-zero first direction hits the disk below the sphere. */
    const double scatter[] = {0x1p-56};
    const alea_mg_material_t material[] = {{scatter, scatter}};
    mg_sphere_problem_t p = vacuum_problem;
    p.materials = material;
    p.histories = 1;
    p.max_collisions = 0;
    p.aperture.center[2] = -2.0;
    p.aperture.radius = 4.0;
    p.max_distance = 4.0;
    mg_estimate_t flux;
    mg_rates_t rates;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_OK);
    ASSERT_NEAR(rates.direct.mean, source[0]*(4*pi/3)*response[0], 1e-14);
    ASSERT(rates.collided.mean == 0.0 && rates.total.mean == rates.direct.mean);
}

TEST(collision_cap_and_empty_source) {
    const double total[] = {1e6}, transfer[] = {0.0};
    const alea_mg_material_t absorber[] = {{total, transfer}};
    mg_sphere_problem_t p = vacuum_problem;
    p.histories = 16;
    p.max_collisions = 0;
    mg_estimate_t flux;
    mg_rates_t rates;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_OK);
    p.materials = absorber;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_ERR_INVALID_STATE);
    p.max_collisions = 1;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_OK);
    const double zero[] = {0.0};
    p.source = zero;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_OK);
    ASSERT(flux.mean == 0.0 && flux.stderr_mean == 0.0);
    ASSERT(rates.total.mean == 0.0 && rates.total.stderr_mean == 0.0);
    p.histories = 1;
    ASSERT_EQ(mg_sphere_run(&p, &flux, &rates), ALEA_OK);
    ASSERT(flux.mean == 0.0 && isnan(flux.stderr_mean));
    ASSERT(rates.total.mean == 0.0 && isnan(rates.total.stderr_mean));
}

TEST_MAIN()
