// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_diagnostics.h"
#include "transport/random_ray_internal.h"
#include <float.h>

TEST(contributon_fixed_tracks_preserve_direction_weights_and_signed_crossings) {
    const alea_rr_tracks_t tracks = {
        .ray_count = 2,
        .offsets = (uint64_t[]){0,3,6}, .region_indices = (size_t[]){0,1,2,2,1,0},
        .lengths = (double[]){1,2,1,1,2,1}, .weight = .5,
        .directions = (double[]){.6,.8,0,-.6,-.8,0}, .multipliers = (double[]){.25,1.75}
    };
    const alea_mg_material_t vacuum[3] = {{0}};
    const alea_random_ray_problem_t problem = {.region_count = 3, .n_groups = 2, .materials = vacuum};
    const double forward[] = {2,-1,2,-1,2,-1}, adjoint[] = {3,3,3,3,3,3};
    const signed char sides[] = {-1,1,1, 0,-1,1, -1,0,1, 1,-1,1};
    double scalar[6] = {0}, current[18] = {0};
    alea_contributon_crossing_t crossings[8] = {{0}};
    const alea_contributon_scores_t scores = {
        .scalar = scalar, .regions = 3, .groups = 2, .tallies = {current, 4, sides, crossings}
    };
    ASSERT_EQ(alea_rr_pair_scores(&tracks, &problem, forward, adjoint, &scores), ALEA_OK);

    /* In vacuum the first group's product is 6s(4-s). Both orientations
     * integrate the same scalar per region, but their weights differ. */
    const double integrals[] = {10,44,10};
    const double crossing_pos[] = {18*.125,18*.125,0,18};
    const double crossing_neg[] = {18*.875,18*.875,0,18};
    for (size_t g = 0; g < 2; ++g) {
        const double scale = g ? -.5 : 1;
        for (size_t r = 0; r < 3; ++r) {
            const size_t j = 2*r + g;
            const double expected = scale*integrals[r];
            ASSERT(isfinite(scalar[j]) && isfinite(current[3*j]) && isfinite(current[3*j+1]));
            ASSERT_NEAR(scalar[j], expected, 1e-13);
            ASSERT_NEAR(current[3*j], -.45*expected, 1e-13);
            ASSERT_NEAR(current[3*j+1], -.6*expected, 1e-13);
            ASSERT(current[3*j+2] == 0);
        }
        for (size_t s = 0; s < 4; ++s) {
            const alea_contributon_crossing_t c = crossings[2*s+g];
            ASSERT(isfinite(c.positive) && isfinite(c.negative));
            ASSERT_NEAR(c.positive, scale*crossing_pos[s], 1e-13);
            ASSERT_NEAR(c.negative, scale*crossing_neg[s], 1e-13);
        }
    }
}

TEST(contributon_planes_use_partial_characteristics_and_include_disk_edges) {
    const alea_rr_tracks_t tracks = {
        .ray_count = 1, .offsets = (uint64_t[]){0,2}, .region_indices = (size_t[]){0,1},
        .lengths = (double[]){1,3}, .weight = .5, .origins = (double[]){0,0,0},
        .directions = (double[]){.6,.8,0}, .multipliers = (double[]){.25}
    };
    const alea_mg_material_t materials[] = {{0}, {.total = (double[]){1,1}}};
    const alea_random_ray_problem_t problem = {.region_count = 2, .n_groups = 2, .materials = materials};
    const double forward[] = {2,-1,-1,.5}, adjoint[] = {3,3,3,3};
    const alea_contributon_plane_t planes[] = {
        {{0,1.65,0}, {1,2,0}, 0},
        {{0,1.65,0}, {-DBL_MAX/2,-DBL_MAX,0}, 0},
        {{0,0,0}, {1,0,0}, 0},             /* launch endpoint */
        {{2.4,0,0}, {1,0,0}, 0},           /* far endpoint */
        {{0,0,0}, {.8,-.6,0}, 0},          /* coplanar */
        {{0,0,1}, {0,0,1}, 0},             /* parallel and disjoint */
        {{.6,.8,.25}, {DBL_TRUE_MIN,0,0}, .25}, /* edge on the internal boundary */
        {{.6,.8,.25}, {1,0,0}, .125},      /* disk miss */
        {{.6,.8,.125}, {1,0,0}, .25}       /* disk interior */
    };
    enum { count = sizeof(planes)/sizeof(*planes) };
    alea_prepared_plane_t prepared[count];
    for (size_t i = 0; i < count; ++i) ASSERT(alea_prepare_contributon_plane(&planes[i], &prepared[i]));
    alea_contributon_crossing_t crossings[2*count] = {{0}};
    const alea_contributon_scores_t scores = {
        .regions = 2, .groups = 2, .planes = prepared, .plane_count = count, .plane_crossings = crossings
    };
    ASSERT_EQ(alea_rr_pair_scores(&tracks, &problem, forward, adjoint, &scores), ALEA_OK);

    /* At t=1.5 the forward field has traveled 0.5 cm in the absorber,
     * while the adjoint field has traveled 2.5 cm. At t=1 they pair
     * at the material interface and are continuous across it. */
    const double oblique = .125*(3*exp(-.5)-1)*3*(-expm1(-2.5));
    const double boundary = .125*2*3*(-expm1(-3));
    const double positive[] = {oblique,0,0,0,0,0,boundary,0,boundary};
    for (size_t i = 0; i < count; ++i) {
        for (size_t g = 0; g < 2; ++g) {
            const alea_contributon_crossing_t c = crossings[2*i+g];
            const double scale = g ? -.5 : 1;
            ASSERT(isfinite(c.positive) && isfinite(c.negative));
            ASSERT_NEAR(c.positive, scale*positive[i], 1e-14);
            ASSERT_NEAR(c.negative, i == 1 ? scale*oblique : 0, 1e-14);
        }
    }
}

typedef struct {
    alea_system_t* sys;
    alea_mg_coupled_t* model;
    alea_coupled_detector_t detectors[2];
} aperture_fixture_t;

static void setup_aperture_geometry(aperture_fixture_t* fixture, bool scattering) {
    alea_system_t* sys = fixture->sys = alea_create();
    ASSERT(sys);
    const int outer = alea_sphere_surface(sys, 1, 0, 0, 0, 2.25);
    const int plane = alea_plane_surface(sys, 2, 1, 0, 0, 0);
    ASSERT(outer >= 0 && plane >= 0);
    const alea_node_id_t inside = alea_halfspace(sys, outer, -1);
    const alea_node_id_t left = alea_intersection(sys, inside, alea_halfspace(sys, plane, -1));
    const alea_node_id_t right = alea_intersection(sys, inside, alea_halfspace(sys, plane, 1));
    const int material = scattering ? alea_add_material(sys, 1) : ALEA_MATERIAL_VOID;
    const double density = scattering ? -1 : 0;
    ASSERT_EQ(alea_add_cell(sys, 71, left, material, density, 0), 0);
    ASSERT_EQ(alea_add_cell(sys, 33, right, material, density, 0), 1);
    static const double volumes[] = {16*3.14159265358979323846/3, 16*3.14159265358979323846/3};
    static const double response[] = {1,0};
    fixture->detectors[0] = (alea_coupled_detector_t){
        .aperture = {{1,0,0}, {-1,0,0}, .1,.9,1,1,1,1},
        .max_distance = 2.2, .volumes = volumes, .response = response
    };
    fixture->detectors[1] = fixture->detectors[0];
    fixture->detectors[1].aperture.center[0] = -1;
    fixture->detectors[1].aperture.normal[0] = 1;
}

static void setup_aperture(aperture_fixture_t* fixture, bool scattering) {
    setup_aperture_geometry(fixture, scattering);
    if (alea_test_current_failed) return;
    const size_t material_count = scattering ? 1 : 0;
    const size_t map[] = {scattering ? 0 : SIZE_MAX, scattering ? 0 : SIZE_MAX};
    const alea_mg_coupled_material_t blocks = {
        .neutron = {(double[]){1}, (double[]){.4,.08}},
        .photon = {(double[]){.5}, (double[]){.2,-.01}}
    };
    ASSERT_EQ(alea_mg_coupled_create(1, 1, 1, &blocks, material_count, map, 2, &fixture->model),
              ALEA_OK);
}

static const alea_random_ray_options_t sphere = {
    .radius = 2, .seed = 7201, .ray_count = 2048, .max_iterations = 100, .tolerance = 1e-12
};
static const double source[] = {1,0,1,0};
static const signed char aperture_sides[] = {-1,1, 1,-1};

TEST(contributon_aperture_currents_and_crossings_match_vacuum_analytics) {
    aperture_fixture_t f = {0};
    setup_aperture(&f, false);
    if (alea_test_current_failed) return;
    double direct[8], scattered[8], scalar[8], current[24];
    alea_contributon_crossing_t crossings[8];
    alea_detector_result_t results[2];
    alea_contributon_tallies_t tallies = {current, 2, aperture_sides, crossings};
    ASSERT_EQ(alea_detector_response_currents(f.sys, f.model, f.detectors, 2, source, &sphere,
        direct, scattered, NULL, results, NULL, &tallies), ALEA_OK);

    /* With vacuum and no scattering the global adjoint source vanishes.
     * A single midpoint ordinate crosses the plane at distance 1/mu. */
    const double mu = .95, length = 2.2;
    const double near = 1/mu, far = length - near;
    const double weight = .5*acos(-1.0)*.1*.1*.1*mu;
    const double upstream = weight * far*far/2, downstream = weight * near*(far+near/2);
    for (size_t t = 0; t < 2; ++t) {
        ASSERT(results[t].forward.converged && results[t].adjoint.converged && isfinite(results[t].rate));
        ASSERT_NEAR(results[t].rate, weight*length, 1e-15);
        for (size_t r = 0; r < 2; ++r) {
            const size_t j = t*4 + r*2;
            const double magnitude = r == t ? upstream : downstream;
            ASSERT(isfinite(current[3*j]) && isfinite(current[3*j+1]) && isfinite(current[3*j+2]));
            ASSERT_NEAR(current[3*j], (t ? -mu : mu)*magnitude, 1e-15);
            ASSERT_NEAR(current[3*j+1], sqrt(1 - mu*mu)*magnitude, 1e-15);
            ASSERT_NEAR(current[3*j+2], 0, 1e-15);
            for (size_t axis = 0; axis < 3; ++axis) ASSERT(current[3*(j+1)+axis] == 0);
        }
        for (size_t s = 0; s < 2; ++s) {
            const size_t index = t*4 + s*2;
            const alea_contributon_crossing_t c = crossings[index];
            ASSERT(isfinite(c.positive) && isfinite(c.negative));
            ASSERT_NEAR(t == s ? c.positive : c.negative, weight*far, 1e-15);
            ASSERT((t == s ? c.negative : c.positive) == 0);
            ASSERT(crossings[index+1].positive == 0 && crossings[index+1].negative == 0);
        }
    }

    /* Each requested tally can stand alone. Adding tallies preserves the
     * scalar contribution and all D027 detector outputs. */
    double old_direct[8], old_scattered[8], old_scalar[8];
    alea_detector_result_t old_results[2];
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_COMBINED, f.detectors, 2,
        source, &sphere, old_direct, old_scattered, old_scalar, old_results, NULL), ALEA_OK);
    alea_contributon_crossing_t only_crossings[8];
    tallies = (alea_contributon_tallies_t){NULL, 2, aperture_sides, only_crossings};
    ASSERT_EQ(alea_detector_response_currents(f.sys, f.model, f.detectors, 2, source, &sphere,
        direct, scattered, scalar, results, NULL, &tallies), ALEA_OK);
    for (size_t i = 0; i < 8; ++i) {
        ASSERT(direct[i] == old_direct[i] && scattered[i] == old_scattered[i] && scalar[i] == old_scalar[i]);
        ASSERT(only_crossings[i].positive == crossings[i].positive &&
               only_crossings[i].negative == crossings[i].negative);
    }
    double only_current[24];
    tallies = (alea_contributon_tallies_t){.current = only_current};
    ASSERT_EQ(alea_detector_response_currents(f.sys, f.model, f.detectors, 2, source, &sphere,
        direct, scattered, NULL, results, NULL, &tallies), ALEA_OK);
    for (size_t i = 0; i < 24; ++i) ASSERT(only_current[i] == current[i]);
    for (size_t i = 0; i < 2; ++i) ASSERT(results[i].rate == old_results[i].rate);
    alea_mg_coupled_destroy(f.model);
    alea_destroy(f.sys);
}

TEST(contributon_p1_net_crossing_balances_rate_with_recrossings) {
    aperture_fixture_t f = {0};
    setup_aperture(&f, true);
    if (alea_test_current_failed) return;
    ASSERT_EQ(alea_mg_coupled_set_ray_focus(f.model, (double[]){.4,.12,-.1}, .65, .6), ALEA_OK);
    const double left_source[] = {1,0,0,0};
    double direct[4], scattered[4];
    alea_contributon_crossing_t crossings[2];
    alea_detector_result_t result;
    const alea_contributon_tallies_t tallies = {NULL, 1, aperture_sides, crossings};
    ASSERT_EQ(alea_detector_response_currents(f.sys, f.model, f.detectors, 1, left_source, &sphere,
        direct, scattered, NULL, &result, NULL, &tallies), ALEA_OK);
    ASSERT(result.forward.converged && result.adjoint.converged);
    ASSERT(isfinite(result.rate) && result.rate > 0);
    ASSERT(isfinite(crossings[0].positive) && isfinite(crossings[0].negative));
    ASSERT(crossings[0].negative > 0);
    ASSERT(crossings[0].positive > result.rate);
    ASSERT_NEAR((crossings[0].positive - crossings[0].negative)/result.rate, 1, 1e-9);
    ASSERT(crossings[1].positive == 0 && crossings[1].negative == 0);

    const alea_contributon_plane_t aligned[] = {{{0,0,0}, {1,0,0}, 0}, {{0,0,0}, {-1,0,0}, 0}};
    alea_contributon_crossing_t plane_crossings[4];
    alea_detector_result_t plane_result;
    ASSERT_EQ(alea_detector_response_planes(f.sys, f.model, f.detectors, 1, left_source, &sphere,
        direct, scattered, NULL, &plane_result, NULL, aligned, 2, plane_crossings), ALEA_OK);
    ASSERT(plane_result.forward.converged && plane_result.adjoint.converged);
    ASSERT(plane_result.rate == result.rate);
    for (size_t g = 0; g < 2; ++g) {
        const alea_contributon_crossing_t a = plane_crossings[g], b = plane_crossings[2+g];
        ASSERT(isfinite(a.positive) && isfinite(a.negative) && isfinite(b.positive) && isfinite(b.negative));
        ASSERT_NEAR(a.positive, crossings[g].positive, result.rate*1e-12);
        ASSERT_NEAR(a.negative, crossings[g].negative, result.rate*1e-12);
        ASSERT(b.positive == a.negative && b.negative == a.positive);
    }
    alea_mg_coupled_destroy(f.model);
    alea_destroy(f.sys);
}

TEST(contributon_planes_exclude_coincident_oblique_aperture_but_score_nearby_cut) {
    aperture_fixture_t f = {0};
    setup_aperture(&f, false);
    if (alea_test_current_failed) return;
    f.detectors[0].aperture = (alea_aperture_t){{1,0,0},{-1,.2,.3},.1,.9,3,8,2,4};
    const alea_contributon_plane_t planes[] = {
        {{1,0,0},{-1,.2,.3},0},
        {{1-1e-12,0,0},{-1,.2,.3},0},
        {{1-1e-12,0,0},{1,-.2,-.3},0}
    };
    double direct[4], scattered[4];
    alea_contributon_crossing_t crossings[6];
    alea_detector_result_t result;
    ASSERT_EQ(alea_detector_response_planes(f.sys, f.model, f.detectors, 1, source, &sphere,
        direct, scattered, NULL, &result, NULL, planes, 3, crossings), ALEA_OK);
    ASSERT(result.forward.converged && result.adjoint.converged && isfinite(result.rate) && result.rate > 0);
    ASSERT(crossings[0].positive == 0 && crossings[0].negative == 0);
    ASSERT(crossings[2].positive == 0 && isfinite(crossings[2].negative));
    ASSERT_NEAR(crossings[2].negative, result.rate, result.rate*1e-10);
    ASSERT(crossings[4].negative == 0 && crossings[4].positive == crossings[2].negative);
    for (size_t i = 1; i < 6; i += 2)
        ASSERT(crossings[i].positive == 0 && crossings[i].negative == 0);
    alea_mg_coupled_destroy(f.model);
    alea_destroy(f.sys);
}

TEST(contributon_planes_keep_detector_order_and_use_aperture_hit_in_a_region) {
    aperture_fixture_t f = {0};
    setup_aperture(&f, false);
    if (alea_test_current_failed) return;
    const double mu = .95, length = 2.2;
    const double weight = .5*acos(-1.0)*.1*.1*.1*mu;
    const alea_contributon_plane_t planes[] = {
        {{.5,0,0},{1,0,0},0},               /* strictly inside the right region */
        {{1-mu*length,0,0},{1,0,0},0}       /* right detector's far endpoint */
    };
    double direct[8], scattered[8], scalar[8], old_direct[8], old_scattered[8], old_scalar[8];
    alea_contributon_crossing_t crossings[8];
    alea_detector_result_t results[2], old_results[2];
    ASSERT_EQ(alea_detector_response_planes(f.sys, f.model, f.detectors, 2, source, &sphere,
        direct, scattered, scalar, results, NULL, planes, 2, crossings), ALEA_OK);
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_COMBINED, f.detectors, 2, source,
        &sphere, old_direct, old_scattered, old_scalar, old_results, NULL), ALEA_OK);
    for (size_t i = 0; i < 8; ++i)
        ASSERT(direct[i] == old_direct[i] && scattered[i] == old_scattered[i] && scalar[i] == old_scalar[i]);
    for (size_t i = 0; i < 2; ++i) ASSERT(results[i].rate == old_results[i].rate);
    ASSERT(isfinite(crossings[0].positive) && crossings[0].negative == 0);
    ASSERT(isfinite(crossings[4].negative) && crossings[4].positive == 0);
    ASSERT_NEAR(crossings[0].positive, weight*(length-.5/mu), 1e-15);
    ASSERT_NEAR(crossings[4].negative, weight*(length-1.5/mu), 1e-15);
    ASSERT(crossings[2].positive == 0 && crossings[2].negative == 0);
    alea_mg_coupled_destroy(f.model);
    alea_destroy(f.sys);
}

TEST(contributon_rejects_bad_shapes_labels_and_aliases) {
    aperture_fixture_t f = {0};
    setup_aperture(&f, false);
    if (alea_test_current_failed) return;
    double direct[8] = {9}, scattered[8], scalar[8], current[24];
    alea_contributon_crossing_t crossings[8];
    alea_detector_result_t results[2] = {{.rate = 9}};
    const alea_contributon_tallies_t invalid[] = {
        {0},
        {current, 0, aperture_sides, NULL},
        {current, 0, NULL, crossings},
        {current, 1, (signed char[]){-1,2}, crossings},
        {current, 1, (signed char[]){0,1}, crossings},
        {current, 1, (signed char[]){-1,-1}, crossings},
        {direct+1, 2, aperture_sides, crossings},
        {current, 2, (const signed char*)crossings, crossings}
    };
    for (size_t i = 0; i < sizeof(invalid)/sizeof(*invalid); ++i) {
        ASSERT_EQ(alea_detector_response_currents(f.sys, f.model, f.detectors, 2, source, &sphere,
            direct, scattered, scalar, results, NULL, &invalid[i]), ALEA_ERR_INVALID_ARG);
    }
    const alea_contributon_tallies_t no_sides = {current, 2, NULL, crossings};
    ASSERT_EQ(alea_detector_response_currents(f.sys, f.model, f.detectors, 2, source, &sphere,
        direct, scattered, scalar, results, NULL, &no_sides), ALEA_ERR_NULL_ARG);
    const alea_contributon_tallies_t no_crossings = {current, 2, aperture_sides, NULL};
    ASSERT_EQ(alea_detector_response_currents(f.sys, f.model, f.detectors, 2, source, &sphere,
        direct, scattered, scalar, results, NULL, &no_crossings), ALEA_ERR_NULL_ARG);
    const alea_contributon_tallies_t huge = {NULL, SIZE_MAX, aperture_sides, crossings};
    ASSERT_EQ(alea_detector_response_currents(f.sys, f.model, f.detectors, 2, source, &sphere,
        direct, scattered, scalar, results, NULL, &huge), ALEA_ERR_OVERFLOW);
    ASSERT_EQ(alea_detector_response_currents(f.sys, f.model, f.detectors, 2, source, &sphere,
        direct, scattered, scalar, results, NULL, NULL), ALEA_ERR_NULL_ARG);
    ASSERT(direct[0] == 9 && results[0].rate == 9);
    alea_mg_coupled_destroy(f.model);
    alea_destroy(f.sys);
}

TEST(contributon_discards_all_scores_on_late_failure_or_iteration_limit) {
    for (int limited = 0; limited < 2; ++limited) {
        aperture_fixture_t f = {0};
        setup_aperture(&f, limited != 0);
        if (alea_test_current_failed) return;
        alea_random_ray_options_t options = sphere;
        const double tiny[] = {nextafter(0, 1), nextafter(0, 1)};
        if (limited) options.max_iterations = 1;
        else f.detectors[1].volumes = tiny;
        double direct[8], scattered[8], scalar[8], current[24], multiplication = 9;
        alea_contributon_crossing_t crossings[8];
        alea_detector_result_t results[2];
        for (size_t i = 0; i < 8; ++i) {
            direct[i] = scattered[i] = scalar[i] = 9;
            crossings[i] = (alea_contributon_crossing_t){9,9};
        }
        for (size_t i = 0; i < 24; ++i) current[i] = 9;
        const alea_contributon_tallies_t tallies = {current, 2, aperture_sides, crossings};
        ASSERT_EQ(alea_detector_response_currents(f.sys, f.model, f.detectors, 2, source, &options,
            direct, scattered, scalar, results, &multiplication, &tallies),
            limited ? ALEA_OK : ALEA_ERR_OVERFLOW);
        ASSERT(results[0].forward.converged == !limited && results[1].forward.converged == !limited);
        ASSERT(results[0].adjoint.converged == !limited && results[1].adjoint.iterations == 0);
        ASSERT(results[0].rate == 0 && results[1].rate == 0 && multiplication == 0);
        for (size_t i = 0; i < 8; ++i) {
            ASSERT(direct[i] == 0 && scattered[i] == 0 && scalar[i] == 0);
            ASSERT(crossings[i].positive == 0 && crossings[i].negative == 0);
        }
        for (size_t i = 0; i < 24; ++i) ASSERT(current[i] == 0);
        alea_mg_coupled_destroy(f.model);
        alea_destroy(f.sys);
    }
}

TEST(contributon_planes_validate_parameters_and_aliases_before_solving) {
    aperture_fixture_t f = {0};
    setup_aperture(&f, false);
    if (alea_test_current_failed) return;
    double direct[8] = {9}, scattered[8], scalar[8];
    alea_contributon_crossing_t crossings[4] = {{8,7}};
    alea_detector_result_t results[2] = {{.rate = 9}};
    const alea_contributon_plane_t valid = {{0,0,0},{1,0,0},0};
    const alea_contributon_plane_t invalid[] = {
        {{NAN,0,0}, {1,0,0}, 0},
        {{0,0,0}, {0,0,0}, .1},
        {{0,0,0}, {0,INFINITY,0}, 0},
        {{0,0,0}, {1,0,0}, -1},
        {{0,0,0}, {1,0,0}, NAN},
        {{0,0,0}, {1,0,0}, INFINITY}
    };
    for (size_t i = 0; i < sizeof(invalid)/sizeof(*invalid); ++i) {
        ASSERT_EQ(alea_detector_response_planes(f.sys, f.model, f.detectors, 2, source, &sphere,
            direct, scattered, scalar, results, NULL, &invalid[i], 1, crossings), ALEA_ERR_INVALID_ARG);
    }
    ASSERT_EQ(alea_detector_response_planes(f.sys, f.model, f.detectors, 2, source, &sphere,
        direct, scattered, scalar, results, NULL, &valid, 0, crossings), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_detector_response_planes(f.sys, f.model, f.detectors, 2, source, &sphere,
        direct, scattered, scalar, results, NULL, &valid, SIZE_MAX, crossings), ALEA_ERR_OVERFLOW);
    ASSERT_EQ(alea_detector_response_planes(f.sys, f.model, f.detectors, 2, source, &sphere,
        direct, scattered, scalar, results, NULL, &valid, 1, NULL), ALEA_ERR_NULL_ARG);
    ASSERT_EQ(alea_detector_response_planes(f.sys, f.model, f.detectors, 2, source, &sphere,
        direct, scattered, scalar, results, NULL, NULL, 1, crossings), ALEA_ERR_NULL_ARG);
    ASSERT_EQ(alea_detector_response_planes(f.sys, f.model, f.detectors, 2, source, &sphere,
        direct, scattered, scalar, results, &crossings[1].negative, &valid, 1, crossings),
              ALEA_ERR_INVALID_ARG);
    union { alea_contributon_plane_t plane; alea_contributon_crossing_t crossings[4]; } shared = {.plane = valid};
    ASSERT_EQ(alea_detector_response_planes(f.sys, f.model, f.detectors, 2, source, &sphere,
        direct, scattered, scalar, results, NULL, &shared.plane, 1, shared.crossings), ALEA_ERR_INVALID_ARG);
    ASSERT(direct[0] == 9 && results[0].rate == 9 && crossings[0].positive == 8);
    alea_mg_coupled_destroy(f.model);
    alea_destroy(f.sys);
}

TEST(contributon_planes_clear_crossings_on_late_failure_or_nonconvergence) {
    for (int limited = 0; limited < 2; ++limited) {
        aperture_fixture_t f = {0};
        setup_aperture(&f, limited != 0);
        if (alea_test_current_failed) return;
        alea_random_ray_options_t options = sphere;
        const double tiny[] = {nextafter(0, 1), nextafter(0, 1)};
        if (limited) options.max_iterations = 1;
        else f.detectors[1].volumes = tiny;
        double direct[8], scattered[8], scalar[8], multiplication = 9;
        alea_contributon_crossing_t crossings[4];
        alea_detector_result_t results[2];
        for (size_t i = 0; i < 8; ++i) direct[i] = scattered[i] = scalar[i] = 9;
        for (size_t i = 0; i < 4; ++i) crossings[i] = (alea_contributon_crossing_t){9,9};
        const alea_contributon_plane_t plane = {{0,0,0},{1,0,0},0};
        ASSERT_EQ(alea_detector_response_planes(f.sys, f.model, f.detectors, 2, source, &options,
            direct, scattered, scalar, results, &multiplication, &plane, 1, crossings),
            limited ? ALEA_OK : ALEA_ERR_OVERFLOW);
        ASSERT(results[0].forward.converged == !limited && results[1].forward.converged == !limited);
        ASSERT(results[0].adjoint.converged == !limited && results[1].adjoint.iterations == 0);
        ASSERT(results[0].rate == 0 && results[1].rate == 0 && multiplication == 0);
        for (size_t i = 0; i < 8; ++i) ASSERT(direct[i] == 0 && scattered[i] == 0 && scalar[i] == 0);
        for (size_t i = 0; i < 4; ++i) ASSERT(crossings[i].positive == 0 && crossings[i].negative == 0);
        alea_mg_coupled_destroy(f.model);
        alea_destroy(f.sys);
    }
}

static void compare_scores(const double* actual, const double* expected, size_t count) {
    for (size_t i = 0; i < count; ++i) {
        ASSERT(isfinite(actual[i]) && isfinite(expected[i]));
        ASSERT_NEAR(actual[i], expected[i], 1e-10*fabs(expected[i]) + 1e-12);
    }
}

TEST(contributon_mixed_orders_match_classic_for_each_compact_species) {
    enum { neutrons = 2, photons = 3, groups = neutrons + photons, values = 2*groups, bins = 2*values };
    aperture_fixture_t f = {0};
    setup_aperture_geometry(&f, true);
    if (alea_test_current_failed) return;
    const double volumes[] = {0, f.detectors[0].volumes[1]};
    const double emission[values] = {0,0,0,0,0, 1,.4,.1,.2,.3};
    f.detectors[0].volumes = f.detectors[1].volumes = volumes;
    f.detectors[0].response = (double[]){1,.2,.1,.3,.4};
    /* The left detector views only the passive region and responds only to photons. */
    f.detectors[1].response = (double[]){0,0,.7,1,.4};
    f.detectors[1].max_distance = .8;
    const double neutron_transfer[] = {
        .21,.13, .06,.31,
        .05,-.02, .01,.03,
        .01,.01, -.01,.02
    };
    const double photon_transfer[] = {
        .12,.04,.03, .06,.10,.01, .01,.06,.10,
        .02,.01,0, -.01,.01,0, 0,-.01,.01,
        .01,0,0, 0,.01,0, 0,0,.01
    };
    const alea_mg_coupled_material_t blocks = {
        .neutron = {(double[]){1,1.1}, neutron_transfer},
        .photon = {(double[]){.6,.7,.8}, photon_transfer},
        .prompt_production = (double[]){.22,.19},
        .prompt_transfer = (double[]){.10,.07,.05, .06,.04,.09, .02,-.01,.01, .01,.01,-.02}
    };
    alea_random_ray_options_t options = sphere;
    options.ray_count = 512;
    options.tolerance = 1e-13;
    const alea_contributon_plane_t planes[] = {
        {{0,0,0},{1,0,0},0}, {{-.35,0,0},{1,.1,0},0}
    };

    for (size_t n_order = 0; n_order <= 2; n_order += 2) {
        const size_t compact_stride = n_order ? neutrons*9 + photons*4 : neutrons*4 + photons*9;
        double d[2][bins], s[2][bins], c[2][bins], j[2][3*bins], rates[2][2];
        alea_contributon_crossing_t surfaces[2][bins], cuts[2][bins];
        for (size_t solver = 0; solver < 2; ++solver) {
            const alea_mg_angular_config_t config = {n_order, 2-n_order, 1, (alea_mg_solver_t)solver};
            alea_mg_coupled_t* model;
            ASSERT_EQ(alea_mg_coupled_create_configured(neutrons, photons, &config, &blocks, 1,
                (size_t[]){0,0}, NULL, NULL, 2, &model), ALEA_OK);
            ASSERT_EQ(alea_mg_coupled_solver(model), config.solver);
            ASSERT_EQ(alea_mg_coupled_moments_per_region(model),
                solver == ALEA_MG_SOLVER_CLASSIC ? groups*9 : compact_stride);

            alea_detector_result_t results[2];
            const alea_contributon_tallies_t tallies = {j[solver], 2, aperture_sides, surfaces[solver]};
            ASSERT_EQ(alea_detector_response_currents(f.sys, model, f.detectors, 2, emission, &options,
                d[solver], s[solver], c[solver], results, NULL, &tallies), ALEA_OK);
            for (size_t i = 0; i < 2; ++i) {
                ASSERT(results[i].forward.converged && results[i].adjoint.converged);
                rates[solver][i] = results[i].rate;
                double folded = 0;
                for (size_t g = 0; g < groups; ++g) {
                    const size_t k = i*values + groups + g;
                    folded += (d[solver][k] + s[solver][k])*emission[groups + g]*volumes[1];
                }
                compare_scores(&folded, &rates[solver][i], 1);
            }
            ASSERT(rates[solver][1] > 0 && s[solver][values + groups] > 0);
            ASSERT(c[solver][values + neutrons] > 0);
            ASSERT(surfaces[solver][values].negative > 0);

            double direct[bins], scattered[bins], scalar[bins];
            ASSERT_EQ(alea_detector_response_planes(f.sys, model, f.detectors, 2, emission, &options,
                direct, scattered, scalar, results, NULL, planes, 2, cuts[solver]), ALEA_OK);
            ASSERT(results[0].adjoint.converged && results[1].adjoint.converged);
            ASSERT(cuts[solver][values + groups + neutrons].negative > 0);
            compare_scores(scalar, c[solver], bins);

            ASSERT_EQ(alea_detector_response_many(f.sys, model, ALEA_RR_ADJOINT, f.detectors, 2,
                NULL, &options, direct, scattered, NULL, results, NULL), ALEA_OK);
            ASSERT(results[0].adjoint.converged && results[1].adjoint.converged);
            compare_scores(direct, d[solver], bins);
            compare_scores(scattered, s[solver], bins);

            ASSERT_EQ(alea_direct_green_many(f.sys, model, f.detectors, 2, direct), ALEA_OK);
            compare_scores(direct, d[solver], bins);

            ASSERT_EQ(alea_detector_response_many(f.sys, model, ALEA_RR_FORWARD, f.detectors, 2,
                emission, &options, NULL, NULL, NULL, results, NULL), ALEA_OK);
            ASSERT(results[0].forward.converged && results[1].forward.converged);
            for (size_t i = 0; i < 2; ++i) compare_scores(&results[i].rate, &rates[solver][i], 1);

            alea_random_ray_options_t replicate_options = options;
            --replicate_options.seed; /* The last replicate uses the same chords as above. */
            alea_rr_estimate_t rows[values], products[values];
            alea_detector_replicates_t replicate;
            ASSERT_EQ(alea_detector_response_replicates(f.sys, model, &f.detectors[1], emission,
                &replicate_options, 2, direct, rows, products, NULL, &replicate), ALEA_OK);
            ASSERT_EQ(replicate.completed, 2);
            compare_scores(&replicate.last.rate, &rates[solver][1], 1);
            compare_scores(direct, d[solver] + values, values);
            alea_mg_coupled_destroy(model);
        }
        compare_scores(rates[1], rates[0], 2);
        compare_scores(d[1], d[0], bins);
        compare_scores(s[1], s[0], bins);
        compare_scores(c[1], c[0], bins);
        compare_scores(j[1], j[0], 3*bins);
        for (size_t i = 0; i < bins; ++i) {
            compare_scores(&surfaces[1][i].positive, &surfaces[0][i].positive, 1);
            compare_scores(&surfaces[1][i].negative, &surfaces[0][i].negative, 1);
            compare_scores(&cuts[1][i].positive, &cuts[0][i].positive, 1);
            compare_scores(&cuts[1][i].negative, &cuts[0][i].negative, 1);
        }
    }
    alea_destroy(f.sys);
}

TEST_MAIN()
