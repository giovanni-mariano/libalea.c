// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_tally.h"
#include "transport/tally_internal.h"

TEST(tallies_group_terminal_universes_and_commit_source_history_moments) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    int sphere = alea_sphere_surface(sys, 1, 0, 0, 0, 1);
    ASSERT_TRUE(sphere >= 0);
    alea_node_id_t region = alea_halfspace(sys, sphere, -1);
    ASSERT_EQ(alea_add_cell(sys, 11, region, ALEA_MATERIAL_VOID, 0, 7), 0);
    ASSERT_EQ(alea_add_cell(sys, 12, region, ALEA_MATERIAL_VOID, 0, 7), 1);
    ASSERT_EQ(alea_add_cell(sys, 13, region, ALEA_MATERIAL_VOID, 0, 9), 2);
    alea_tally_plan_t* plan = alea_tally_plan_create(sys);
    ASSERT_NOT_NULL(plan);
    alea_tally_spec_t spec = {
        .score = ALEA_TALLY_TRACK_LENGTH,
        .domain = ALEA_TALLY_UNIVERSE,
        .particle_mask = ALEA_TALLY_NEUTRON,
        .energy_min = 1, .energy_max = 3
    };
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_OK);
    spec.domain = ALEA_TALLY_CARTESIAN_MESH;
    spec.lower[0] = 0; spec.lower[1] = -1; spec.lower[2] = -1;
    spec.upper[0] = 2; spec.upper[1] = 1; spec.upper[2] = 1;
    spec.dimensions[0] = 2;
    spec.dimensions[1] = spec.dimensions[2] = 1;
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_OK);
    spec.score = ALEA_TALLY_REACTION_EVENT;
    spec.domain = ALEA_TALLY_UNIVERSE;
    spec.reaction_mt = 16;
    spec.energy_min = 13; spec.energy_max = 15;
    spec.nuclide_zaid = 1001;
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_OK);
    spec.nuclide_zaid = 3006;
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_OK);
    alea_tally_results_t* results = alea_tally_results_create(plan);
    ASSERT_NOT_NULL(results);
    alea_nav_location_t first = {.kind = ALEA_NAV_VOID,
        .cell_id = 11, .cell_index = 0};
    alea_nav_location_t second = {.kind = ALEA_NAV_VOID,
        .cell_id = 12, .cell_index = 1};
    const double start0[3] = {0, 0, 0};
    const double start1[3] = {0, 0.5, 0};
    const double direction[3] = {1, 0, 0};
    ASSERT_EQ(alea_tally_record_track(results, plan, &first,
        start0, direction, 2, 1, 2, 0, 1, ALEA_TALLY_NEUTRON, NULL), ALEA_OK);
    ASSERT_EQ(alea_tally_record_track(results, plan, &second,
        start1, direction, 1, 1, 2, 0, 1, ALEA_TALLY_NEUTRON, NULL), ALEA_OK);
    ASSERT_EQ(alea_tally_record_collision(results, plan, &first,
        start0, 1, 14, 0, ALEA_TALLY_NEUTRON, 16, 1001), ALEA_OK);
    ASSERT_EQ(alea_tally_record_collision(results, plan, &second,
        start1, 1, 14, 0, ALEA_TALLY_NEUTRON, 16, 1001), ALEA_OK);
    ASSERT_EQ(alea_tally_commit_history(results), ALEA_OK);
    ASSERT_EQ(alea_tally_record_track(results, plan, &first,
        start0, direction, 1, 1, 2, 0, 1, ALEA_TALLY_NEUTRON, NULL), ALEA_OK);
    ASSERT_EQ(alea_tally_record_track(results, plan, &first,
        start0, direction, 1, 1, 4, 0, 1, ALEA_TALLY_NEUTRON, NULL), ALEA_OK);
    ASSERT_EQ(alea_tally_record_collision(results, plan, &first,
        start0, 1, 14, 0, ALEA_TALLY_NEUTRON, 102, 1001), ALEA_OK);
    ASSERT_EQ(alea_tally_commit_history(results), ALEA_OK);
    alea_tally_results_finalize(results);
    alea_tally_view_t view;
    ASSERT_EQ(alea_tally_results_view(results, 0, &view), ALEA_OK);
    ASSERT_EQ(view.histories, 2);
    ASSERT_EQ(view.bin_count, 2);
    ASSERT_EQ(view.bin_ids[0], 7);
    ASSERT_EQ(view.bin_ids[1], 9);
    ASSERT_NEAR(view.sum[0], 4, 1e-12);
    ASSERT_NEAR(view.sum_squared[0], 10, 1e-12);
    ASSERT_NEAR(view.sum[1], 0, 1e-12);
    ASSERT_EQ(alea_tally_results_view(results, 1, &view), ALEA_OK);
    ASSERT_NEAR(view.sum[0], 3, 1e-12);
    ASSERT_NEAR(view.sum_squared[0], 5, 1e-12);
    ASSERT_NEAR(view.sum[1], 1, 1e-12);
    ASSERT_EQ(alea_tally_results_view(results, 2, &view), ALEA_OK);
    ASSERT_NEAR(view.sum[0], 2, 1e-12);
    ASSERT_NEAR(view.sum_squared[0], 4, 1e-12);
    ASSERT_EQ(alea_tally_results_view(results, 3, &view), ALEA_OK);
    ASSERT_NEAR(view.sum[0], 0, 1e-12);
    alea_tally_results_free(results);
    alea_tally_plan_free(plan);
    alea_destroy(sys);
}

TEST(tally_plan_rejects_invalid_bins_and_mutated_geometry) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    alea_tally_plan_t* plan = alea_tally_plan_create(sys);
    ASSERT_NOT_NULL(plan);
    alea_tally_spec_t spec = {
        .score = ALEA_TALLY_TRACK_LENGTH,
        .domain = ALEA_TALLY_CARTESIAN_MESH,
        .lower = {0, 0, 0}, .upper = {1, 1, 1},
        .dimensions = {0, 1, 1}
    };
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_ERR_INVALID_ARG);
    spec.dimensions[0] = 1;
    spec.energy_min = 4; spec.energy_max = 2;
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_ERR_INVALID_ARG);
    spec.energy_min = spec.energy_max = 0;
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_OK);
    spec.time_min = 2; spec.time_max = 1;
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_ERR_INVALID_ARG);
    spec.time_min = spec.time_max = 0;
    spec.score = ALEA_TALLY_REACTION_RATE;
    spec.reaction_mt = -1;
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_ERR_INVALID_ARG);
    spec.reaction_mt = 16;
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_OK);
    double bad_edges[3] = {0, 2, 2};
    spec.score = ALEA_TALLY_TRACK_LENGTH;
    spec.reaction_mt = 0;
    spec.energy_edges = bad_edges;
    spec.energy_group_count = 2;
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_ERR_INVALID_ARG);
    ASSERT_TRUE(alea_sphere_surface(sys, 1, 0, 0, 0, 1) >= 0);
    ASSERT_TRUE(!alea_tally_plan_matches_geometry(plan, sys));
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_ERR_INVALID_STATE);
    alea_tally_plan_free(plan);
    alea_destroy(sys);
}

TEST(mesh_tally_clips_reverse_and_corner_crossing_segments) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    alea_tally_plan_t* plan = alea_tally_plan_create(sys);
    ASSERT_NOT_NULL(plan);
    alea_tally_spec_t spec = {
        .score = ALEA_TALLY_TRACK_LENGTH,
        .domain = ALEA_TALLY_CARTESIAN_MESH,
        .lower = {0, 0, -1}, .upper = {2, 2, 1},
        .dimensions = {2, 2, 1}
    };
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_OK);
    alea_tally_results_t* results = alea_tally_results_create(plan);
    ASSERT_NOT_NULL(results);
    alea_nav_location_t void_location = {
        .kind = ALEA_NAV_VOID, .cell_id = -1, .cell_index = -1
    };
    const double start[3] = {-1, 0.5, 0};
    const double positive[3] = {1, 0, 0};
    const double reverse_start[3] = {2, 0.5, 0};
    const double negative[3] = {-1, 0, 0};
    const double corner_start[3] = {0, 0, 0};
    const double diagonal[3] = {0.7071067811865476, 0.7071067811865476, 0};
    ASSERT_EQ(alea_tally_record_track(results, plan, &void_location,
        start, positive, 4, 1, 2, 0, 1, ALEA_TALLY_NEUTRON, NULL), ALEA_OK);
    ASSERT_EQ(alea_tally_record_track(results, plan, &void_location,
        reverse_start, negative, 2, 1, 2, 0, 1, ALEA_TALLY_NEUTRON, NULL), ALEA_OK);
    ASSERT_EQ(alea_tally_record_track(results, plan, &void_location,
        corner_start, diagonal, 2.8284271247461903,
        1, 2, 0, 1, ALEA_TALLY_NEUTRON, NULL), ALEA_OK);
    ASSERT_EQ(alea_tally_commit_history(results), ALEA_OK);
    alea_tally_view_t view;
    ASSERT_EQ(alea_tally_results_view(results, 0, &view), ALEA_OK);
    ASSERT_NEAR(view.sum[0], 2 + 1.4142135623730951, 1e-10);
    ASSERT_NEAR(view.sum[1], 2, 1e-10);
    ASSERT_NEAR(view.sum[2], 0, 1e-10);
    ASSERT_NEAR(view.sum[3], 1.4142135623730951, 1e-10);
    alea_tally_results_free(results);
    alea_tally_plan_free(plan);
    alea_destroy(sys);
}

TEST(time_filter_clips_flights_and_gates_collision_events) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    alea_tally_plan_t* plan = alea_tally_plan_create(sys);
    ASSERT_NOT_NULL(plan);
    alea_tally_spec_t spec = {
        .score = ALEA_TALLY_TRACK_LENGTH,
        .domain = ALEA_TALLY_CARTESIAN_MESH,
        .lower = {0, -1, -1}, .upper = {4, 1, 1},
        .dimensions = {4, 1, 1},
        .time_min = 0.5, .time_max = 1.5
    };
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_OK);
    spec.score = ALEA_TALLY_COLLISION;
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_OK);
    alea_tally_results_t* results = alea_tally_results_create(plan);
    ASSERT_NOT_NULL(results);
    alea_nav_location_t location = {.kind = ALEA_NAV_VOID,
        .cell_id = -1, .cell_index = -1};
    const double start[3] = {0, 0, 0}, direction[3] = {1, 0, 0};
    const double inside[3] = {2, 0, 0};
    ASSERT_EQ(alea_tally_record_track(results, plan, &location,
        start, direction, 4, 2, 1, 0, 2, ALEA_TALLY_NEUTRON, NULL), ALEA_OK);
    ASSERT_EQ(alea_tally_record_collision(results, plan, &location,
        inside, 1, 1, 0.5, ALEA_TALLY_NEUTRON, 2, 0), ALEA_OK);
    ASSERT_EQ(alea_tally_record_collision(results, plan, &location,
        inside, 1, 1, 1.5, ALEA_TALLY_NEUTRON, 2, 0), ALEA_OK);
    ASSERT_EQ(alea_tally_commit_history(results), ALEA_OK);
    alea_tally_view_t view;
    ASSERT_EQ(alea_tally_results_view(results, 0, &view), ALEA_OK);
    ASSERT_NEAR(view.sum[0], 0, 1e-12);
    ASSERT_NEAR(view.sum[1], 2, 1e-12);
    ASSERT_NEAR(view.sum[2], 2, 1e-12);
    ASSERT_NEAR(view.sum[3], 0, 1e-12);
    ASSERT_EQ(alea_tally_results_view(results, 1, &view), ALEA_OK);
    ASSERT_NEAR(view.sum[2], 1, 1e-12);
    ASSERT_EQ(view.time_min, 0.5);
    ASSERT_EQ(view.time_max, 1.5);
    alea_tally_results_free(results);
    alea_tally_plan_free(plan);
    alea_destroy(sys);
}

TEST(energy_axis_groups_mesh_track_and_collision_scores) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    alea_tally_plan_t* plan = alea_tally_plan_create(sys);
    ASSERT_NOT_NULL(plan);
    double edges[3] = {0, 1, 3};
    alea_tally_spec_t spec = {
        .score = ALEA_TALLY_TRACK_LENGTH,
        .domain = ALEA_TALLY_CARTESIAN_MESH,
        .lower = {0, -1, -1}, .upper = {2, 1, 1},
        .dimensions = {2, 1, 1},
        .energy_edges = edges, .energy_group_count = 2
    };
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_OK);
    spec.score = ALEA_TALLY_COLLISION;
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, NULL), ALEA_OK);
    edges[1] = 9; /* The plan owns its own edge array. */
    alea_tally_results_t* results = alea_tally_results_create(plan);
    ASSERT_NOT_NULL(results);
    alea_nav_location_t location = {.kind = ALEA_NAV_VOID,
        .cell_id = -1, .cell_index = -1};
    const double start[3] = {0, 0, 0}, direction[3] = {1, 0, 0};
    const double collision[3] = {1.5, 0, 0};
    ASSERT_EQ(alea_tally_record_track(results, plan, &location,
        start, direction, 2, 1, 0.5, 0, 1, ALEA_TALLY_NEUTRON, NULL), ALEA_OK);
    ASSERT_EQ(alea_tally_record_track(results, plan, &location,
        start, direction, 1, 2, 2, 0, 1, ALEA_TALLY_NEUTRON, NULL), ALEA_OK);
    ASSERT_EQ(alea_tally_record_track(results, plan, &location,
        start, direction, 2, 1, 3, 0, 1, ALEA_TALLY_NEUTRON, NULL), ALEA_OK);
    ASSERT_EQ(alea_tally_record_collision(results, plan, &location,
        collision, 1, 1, 0, ALEA_TALLY_NEUTRON, 2, 0), ALEA_OK);
    ASSERT_EQ(alea_tally_record_collision(results, plan, &location,
        collision, 1, 3, 0, ALEA_TALLY_NEUTRON, 2, 0), ALEA_OK);
    ASSERT_EQ(alea_tally_commit_history(results), ALEA_OK);
    alea_tally_view_t view;
    ASSERT_EQ(alea_tally_results_view(results, 0, &view), ALEA_OK);
    ASSERT_EQ(view.spatial_bin_count, 2);
    ASSERT_EQ(view.energy_group_count, 2);
    ASSERT_EQ(view.bin_count, 4);
    ASSERT_NEAR(view.energy_edges[1], 1, 1e-12);
    ASSERT_NEAR(view.sum[0], 1, 1e-12);
    ASSERT_NEAR(view.sum[1], 1, 1e-12);
    ASSERT_NEAR(view.sum[2], 2, 1e-12);
    ASSERT_NEAR(view.sum[3], 0, 1e-12);
    ASSERT_NEAR(view.sum_squared[2], 4, 1e-12);
    ASSERT_EQ(alea_tally_results_view(results, 1, &view), ALEA_OK);
    ASSERT_NEAR(view.sum[3], 1, 1e-12);
    alea_tally_results_free(results);
    alea_tally_plan_free(plan);
    alea_destroy(sys);
}

TEST(surface_registration_rejects_incompatible_specs_and_invalid_axes) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    ASSERT_TRUE(alea_sphere_surface(sys, 41, 0, 0, 0, 1) >= 0);
    alea_tally_plan_t* plan = alea_tally_plan_create(sys);
    ASSERT_NOT_NULL(plan);
    alea_tally_spec_t spec = {
        .score = ALEA_TALLY_SURFACE_CURRENT, .domain = ALEA_TALLY_SURFACE
    };
    alea_tally_surface_t surface = {
        .shape = ALEA_TALLY_PLANE, .normal = {-1, 0, 0}
    };
    size_t index = SIZE_MAX;
    ASSERT_EQ(alea_tally_plan_add(plan, &spec, &index), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_tally_plan_add_surface(plan, &spec, NULL, &index),
              ALEA_ERR_NULL_ARG);
    spec.score = ALEA_TALLY_COLLISION;
    ASSERT_EQ(alea_tally_plan_add_surface(plan, &spec, &surface, &index),
              ALEA_ERR_INVALID_ARG);
    spec.score = ALEA_TALLY_SURFACE_CURRENT;
    spec.domain = ALEA_TALLY_CELL;
    ASSERT_EQ(alea_tally_plan_add_surface(plan, &spec, &surface, &index),
              ALEA_ERR_INVALID_ARG);
    spec.domain = ALEA_TALLY_SURFACE;
    spec.reaction_mt = 2;
    ASSERT_EQ(alea_tally_plan_add_surface(plan, &spec, &surface, &index),
              ALEA_ERR_INVALID_ARG);
    spec.reaction_mt = 0;
    spec.nuclide_zaid = 1001;
    ASSERT_EQ(alea_tally_plan_add_surface(plan, &spec, &surface, &index),
              ALEA_ERR_INVALID_ARG);
    spec.nuclide_zaid = 0;

    const alea_tally_surface_t invalid[] = {
        {.shape = ALEA_TALLY_PLANE},
        {.shape = ALEA_TALLY_DISK, .normal = {-1, 0, 0}, .radius = 0},
        {.shape = ALEA_TALLY_RECTANGLE, .normal = {-1, 0, 0},
         .axis_u = {2, 0, 0}, .half_width = 1, .half_height = 1},
        {.shape = ALEA_TALLY_BOUNDARY, .surface_id = 0},
        {.shape = ALEA_TALLY_BOUNDARY, .surface_id = 42},
        {.shape = ALEA_TALLY_PLANE, .normal = {-1, 0, 0},
         .history = (alea_tally_history_t)3},
        {.shape = ALEA_TALLY_PLANE, .normal = {-1, 0, 0}, .mu_min = NAN},
        {.shape = ALEA_TALLY_PLANE, .normal = {-1, 0, 0}, .mu_min = 1.1},
        {.shape = ALEA_TALLY_PLANE, .normal = {-1, 0, 0}, .mu_bin_count = 1},
        {.shape = ALEA_TALLY_PLANE, .normal = {-1, 0, 0},
         .mu_edges = (const double[]){0, 1}},
        {.shape = ALEA_TALLY_PLANE, .normal = {-1, 0, 0},
         .mu_edges = (const double[]){0, 0.5, 0.5}, .mu_bin_count = 2},
        {.shape = ALEA_TALLY_PLANE, .normal = {-1, 0, 0},
         .mu_edges = (const double[]){0, 1.1}, .mu_bin_count = 1},
        {.shape = ALEA_TALLY_PLANE, .normal = {-1, 0, 0},
         .response = (const double[]){1}}
    };
    for (size_t i = 0; i < sizeof(invalid) / sizeof(invalid[0]); ++i)
        ASSERT_TRUE(alea_tally_plan_add_surface(plan, &spec, &invalid[i],
                                               &index) != ALEA_OK);
    surface.mu_edges = (const double[]){0, 1};
    surface.mu_bin_count = SIZE_MAX;
    ASSERT_EQ(alea_tally_plan_add_surface(plan, &spec, &surface, &index),
              ALEA_ERR_OVERFLOW);
    surface.mu_edges = NULL;
    surface.mu_bin_count = 0;
    spec.energy_edges = (const double[]){0, 2};
    spec.energy_group_count = 1;
    surface.response = (const double[]){-1};
    ASSERT_EQ(alea_tally_plan_add_surface(plan, &spec, &surface, &index),
              ALEA_ERR_INVALID_ARG);
    surface.response = (const double[]){INFINITY};
    ASSERT_EQ(alea_tally_plan_add_surface(plan, &spec, &surface, &index),
              ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(index, SIZE_MAX);
    ASSERT_EQ(alea_tally_plan_count(plan), 0);
    ASSERT_TRUE(!alea_tally_plan_has_surface_scores(plan));
    surface.response = (const double[]){0};
    ASSERT_EQ(alea_tally_plan_add_surface(plan, &spec, &surface, &index), ALEA_OK);
    ASSERT_EQ(index, 0);
    ASSERT_TRUE(alea_tally_plan_has_surface_scores(plan));
    ASSERT_TRUE(!alea_tally_plan_has_track_scores(plan));
    ASSERT_TRUE(!alea_tally_plan_has_collision_scores(plan));
    ASSERT_TRUE(!alea_tally_plan_has_deposition_scores(plan));
    ASSERT_TRUE(!alea_tally_plan_needs_target(plan));
    ASSERT_TRUE(alea_sphere_surface(sys, 42, 0, 0, 0, 2) >= 0);
    ASSERT_EQ(alea_tally_plan_add_surface(plan, &spec, &surface, NULL),
              ALEA_ERR_INVALID_STATE);
    alea_tally_plan_free(plan);
    alea_destroy(sys);
}

TEST(surface_results_own_registered_geometry_and_arrays) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    alea_tally_plan_t* plan = alea_tally_plan_create(sys);
    ASSERT_NOT_NULL(plan);
    const alea_tally_spec_t ordinary = {
        .score = ALEA_TALLY_COLLISION, .domain = ALEA_TALLY_CELL
    };
    ASSERT_EQ(alea_tally_plan_add(plan, &ordinary, NULL), ALEA_OK);
    double energies[] = {0, 2, 5}, angles[] = {0, 0.5, 1};
    double response[] = {2, 3};
    const alea_tally_spec_t spec = {
        .score = ALEA_TALLY_SURFACE_CURRENT, .domain = ALEA_TALLY_SURFACE,
        .energy_edges = energies, .energy_group_count = 2
    };
    alea_tally_surface_t surface = {
        .shape = ALEA_TALLY_RECTANGLE, .center = {1, 2, 3},
        .normal = {-2, 0, 0}, .axis_u = {3, 4, 0},
        .half_width = 1, .half_height = 2, .history = ALEA_TALLY_COLLIDED,
        .mu_min = 0.25, .mu_edges = angles, .mu_bin_count = 2,
        .response = response
    };
    size_t index;
    ASSERT_EQ(alea_tally_plan_add_surface(plan, &spec, &surface, &index), ALEA_OK);
    ASSERT_EQ(index, 1);
    energies[1] = 4;
    angles[1] = 0.75;
    response[0] = 9;
    surface.center[0] = 0;
    alea_tally_results_t* results = alea_tally_results_create(plan);
    ASSERT_NOT_NULL(results);
    alea_tally_plan_free(plan);
    alea_destroy(sys);
    alea_tally_results_finalize(results);

    alea_tally_surface_t registered;
    ASSERT_EQ(alea_tally_results_surface(results, 0, &registered),
              ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_tally_results_surface(results, 2, &registered),
              ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_tally_results_surface(results, index, &registered), ALEA_OK);
    ASSERT_EQ(registered.shape, ALEA_TALLY_RECTANGLE);
    ASSERT_EQ(registered.center[0], 1);
    ASSERT_NEAR(registered.normal[0], -1, 1e-12);
    ASSERT_NEAR(registered.axis_u[0], 0, 1e-12);
    ASSERT_NEAR(registered.axis_u[1], 1, 1e-12);
    ASSERT_EQ(registered.half_width, 1);
    ASSERT_EQ(registered.half_height, 2);
    ASSERT_EQ(registered.history, ALEA_TALLY_COLLIDED);
    ASSERT_EQ(registered.mu_min, 0.25);
    ASSERT_EQ(registered.mu_bin_count, 2);
    ASSERT_TRUE(registered.mu_edges != angles);
    ASSERT_TRUE(registered.response != response);
    ASSERT_EQ(registered.mu_edges[1], 0.5);
    ASSERT_EQ(registered.response[0], 2);
    alea_tally_view_t view;
    ASSERT_EQ(alea_tally_results_view(results, index, &view), ALEA_OK);
    ASSERT_EQ(view.score, ALEA_TALLY_SURFACE_CURRENT);
    ASSERT_EQ(view.domain, ALEA_TALLY_SURFACE);
    ASSERT_EQ(view.bin_count, 4);
    ASSERT_EQ(view.spatial_bin_count, 2);
    ASSERT_EQ(view.energy_group_count, 2);
    ASSERT_TRUE(view.bin_ids == NULL);
    ASSERT_EQ(view.energy_edges[1], 2);
    alea_tally_results_free(results);
}

TEST(surface_filters_bin_incident_events_and_commit_complete_histories) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    alea_tally_plan_t* plan = alea_tally_plan_create(sys);
    ASSERT_NOT_NULL(plan);
    const alea_tally_spec_t spec = {
        .score = ALEA_TALLY_SURFACE_CURRENT, .domain = ALEA_TALLY_SURFACE,
        .particle_mask = ALEA_TALLY_NEUTRON, .material_id = 7,
        .energy_min = 0.5, .energy_max = 4,
        .energy_edges = (const double[]){0, 2, 4}, .energy_group_count = 2,
        .time_min = 1, .time_max = 2
    };
    alea_tally_surface_t surface = {
        .shape = ALEA_TALLY_PLANE, .normal = {-1, 0, 0},
        .mu_min = 0.4, .mu_edges = (const double[]){0.25, 0.5, 1},
        .mu_bin_count = 2, .response = (const double[]){2, 3}
    };
    const alea_tally_history_t histories[] = {
        ALEA_TALLY_ANY_HISTORY, ALEA_TALLY_UNCOLLIDED, ALEA_TALLY_COLLIDED
    };
    for (size_t i = 0; i < sizeof(histories) / sizeof(histories[0]); ++i) {
        surface.history = histories[i];
        ASSERT_EQ(alea_tally_plan_add_surface(plan, &spec, &surface, NULL),
                  ALEA_OK);
    }
    alea_tally_results_t* results = alea_tally_results_create(plan);
    ASSERT_NOT_NULL(results);
    const alea_nav_location_t incident = {.kind = ALEA_NAV_MATERIAL,
        .material_id = 7, .cell_index = 0};
    const alea_nav_location_t void_location = {.kind = ALEA_NAV_VOID,
        .cell_index = -1};
    const double start[3] = {-1, 0, 0}, split[3] = {0, 0, 0};
    const double oblique[3] = {0.5, 0.8660254037844386, 0};
    const double at_mu_min[3] = {0.4, 0.916515138991168, 0};
    const double below_mu_min[3] = {0.3, 0.9539392014169457, 0};
    const double normal[3] = {1, 0, 0};
    const alea_nav_event_t flight = {
        .kind = ALEA_NAV_DISTANCE_LIMIT, .distance = 4,
        .position = {1, 4 * oblique[1], 0}
    };
    const alea_nav_event_t after_split = {
        .kind = ALEA_NAV_DISTANCE_LIMIT, .distance = 4,
        .position = {2, 4 * oblique[1], 0}
    };
    const alea_nav_event_t at_mu_min_flight = {
        .kind = ALEA_NAV_DISTANCE_LIMIT, .distance = 4,
        .position = {-1 + 4 * at_mu_min[0], 4 * at_mu_min[1], 0}
    };
    const alea_nav_event_t below_mu_min_flight = {
        .kind = ALEA_NAV_DISTANCE_LIMIT, .distance = 4,
        .position = {-1 + 4 * below_mu_min[0], 4 * below_mu_min[1], 0}
    };
    const alea_nav_event_t normal_flight = {
        .kind = ALEA_NAV_DISTANCE_LIMIT, .distance = 4, .position = {3, 0, 0}
    };
    const alea_nav_event_t ending_at_hit = {
        .kind = ALEA_NAV_BOUNDARY, .distance = 2,
        .position = {0, 2 * oblique[1], 0},
        .before = incident, .after = void_location, .surface_id = 1
    };
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, start,
        oblique, &ending_at_hit, 2, 2, 0, 2, ALEA_TALLY_NEUTRON, 0), ALEA_OK);
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, split,
        oblique, &after_split, 100, 2, 1, 2, ALEA_TALLY_NEUTRON, 0), ALEA_OK);
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, start,
        oblique, &flight, 1, 2, 0, 2, ALEA_TALLY_NEUTRON, 1), ALEA_OK);
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, start,
        at_mu_min, &at_mu_min_flight, 1, 1, 0, 2, ALEA_TALLY_NEUTRON, 0),
        ALEA_OK);
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, start,
        normal, &normal_flight, 1, 1, 0.5, 2, ALEA_TALLY_NEUTRON, 0), ALEA_OK);

    /* Each flight fails a filter. The matching neutron reaches the plane at
     * t=1, and each modified case changes only the relevant filter input. */
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, start,
        oblique, &flight, 100, 2, 0, 2, ALEA_TALLY_PHOTON, 0), ALEA_OK);
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &void_location, start,
        oblique, &flight, 100, 2, 0, 2, ALEA_TALLY_NEUTRON, 0), ALEA_OK);
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, start,
        oblique, &flight, 100, 2, 1, 2, ALEA_TALLY_NEUTRON, 0), ALEA_OK);
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, start,
        oblique, &flight, 100, 0.25, 0, 2, ALEA_TALLY_NEUTRON, 0), ALEA_OK);
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, start,
        oblique, &flight, 100, 4, 0, 2, ALEA_TALLY_NEUTRON, 0), ALEA_OK);
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, start,
        below_mu_min, &below_mu_min_flight, 100, 2, 0, 3, ALEA_TALLY_NEUTRON, 0),
        ALEA_OK);
    ASSERT_EQ(alea_tally_record_collision(results, plan, &incident, start,
        100, 2, 1, ALEA_TALLY_NEUTRON, 2, 1001), ALEA_OK);
    ASSERT_EQ(alea_tally_commit_history(results), ALEA_OK);
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, start,
        oblique, &flight, 1, 2, 0, 2, ALEA_TALLY_NEUTRON, 0), ALEA_OK);
    ASSERT_EQ(alea_tally_commit_history(results), ALEA_OK);
    ASSERT_EQ(alea_tally_commit_history(results), ALEA_OK); /* No hits. */

    const double sums[3][4] = {{2, 2, 0, 12}, {2, 2, 0, 9}, {0, 0, 0, 3}};
    const double squares[3][4] = {{4, 4, 0, 90}, {4, 4, 0, 45}, {0, 0, 0, 9}};
    for (size_t i = 0; i < 3; ++i) {
        alea_tally_view_t view;
        ASSERT_EQ(alea_tally_results_view(results, i, &view), ALEA_OK);
        ASSERT_EQ(view.histories, 3);
        ASSERT_EQ(view.bin_count, 4);
        for (size_t bin = 0; bin < view.bin_count; ++bin) {
            ASSERT_NEAR(view.sum[bin], sums[i][bin], 1e-12);
            ASSERT_NEAR(view.sum_squared[bin], squares[i][bin], 1e-12);
        }
    }
    alea_tally_results_free(results);
    alea_tally_plan_free(plan);
    alea_destroy(sys);
}

TEST(boundary_tally_scores_navigator_events_in_both_directions) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    ASSERT_TRUE(alea_sphere_surface(sys, 41, 0, 0, 0, 1) >= 0);
    alea_tally_plan_t* plan = alea_tally_plan_create(sys);
    ASSERT_NOT_NULL(plan);
    const alea_tally_spec_t spec = {
        .score = ALEA_TALLY_SURFACE_CURRENT, .domain = ALEA_TALLY_SURFACE,
        .material_id = -1, .time_min = 1, .time_max = 2
    };
    const alea_tally_surface_t surface = {
        .shape = ALEA_TALLY_BOUNDARY, .surface_id = 41, .mu_min = 1
    };
    ASSERT_EQ(alea_tally_plan_add_surface(plan, &spec, &surface, NULL), ALEA_OK);
    alea_tally_results_t* results = alea_tally_results_create(plan);
    ASSERT_NOT_NULL(results);
    const alea_nav_location_t incident = {.kind = ALEA_NAV_VOID};
    alea_nav_event_t event = {
        .kind = ALEA_NAV_BOUNDARY, .distance = 1, .surface_id = 41,
        .position = {1, 0, 0}, .normal = {1, 0, 0}, .before = incident,
        .after = {.kind = ALEA_NAV_MATERIAL, .material_id = 2}
    };
    const double inside[3] = {0, 0, 0}, outside[3] = {2, 0, 0};
    const double positive[3] = {1, 0, 0}, negative[3] = {-1, 0, 0};
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, outside,
        negative, &event, 1, 2, 0, 1, ALEA_TALLY_PHOTON, 0), ALEA_OK);
    event.kind = ALEA_NAV_BOUNDARY_ACTION;
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, inside,
        positive, &event, 2, 2, 0, 1, ALEA_TALLY_PHOTON, 0), ALEA_OK);
    event.kind = ALEA_NAV_VACUUM;
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, inside,
        positive, &event, 3, 2, 0, 1, ALEA_TALLY_PHOTON, 0), ALEA_OK);
    event.surface_id = 0;
    event.kind = ALEA_NAV_BOUNDARY;
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, inside,
        positive, &event, 100, 2, 0, 1, ALEA_TALLY_PHOTON, 0), ALEA_OK);
    event.surface_id = 41;
    event.kind = ALEA_NAV_COLLISION;
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, inside,
        positive, &event, 100, 2, 0, 1, ALEA_TALLY_PHOTON, 0), ALEA_OK);
    ASSERT_EQ(alea_tally_commit_history(results), ALEA_OK);
    alea_tally_view_t view;
    ASSERT_EQ(alea_tally_results_view(results, 0, &view), ALEA_OK);
    ASSERT_EQ(view.bin_count, 1);
    ASSERT_EQ(view.spatial_bin_count, 1);
    ASSERT_NEAR(view.sum[0], 6, 1e-12);
    ASSERT_NEAR(view.sum_squared[0], 36, 1e-12);
    alea_tally_results_free(results);
    alea_tally_plan_free(plan);
    alea_destroy(sys);
}

TEST(next_event_disk_registration_and_result_metadata) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    alea_tally_plan_t* plan = alea_tally_plan_create(sys);
    ASSERT_NOT_NULL(plan);
    alea_tally_spec_t spec = {
        .score = ALEA_TALLY_SURFACE_CURRENT, .domain = ALEA_TALLY_SURFACE
    };
    alea_tally_surface_t disk = {
        .shape = ALEA_TALLY_PLANE, .normal = {-2, 0, 0}, .radius = 1,
        .history = ALEA_TALLY_COLLIDED
    };
    size_t index = SIZE_MAX;
    ASSERT_EQ(alea_tally_plan_add_next_event_disk(plan, &spec, NULL, &index),
              ALEA_ERR_NULL_ARG);
    ASSERT_EQ(alea_tally_plan_add_next_event_disk(plan, &spec, &disk, &index),
              ALEA_ERR_INVALID_ARG);
    disk.shape = ALEA_TALLY_DISK;
    for (int history = ALEA_TALLY_ANY_HISTORY; history < ALEA_TALLY_COLLIDED;
         ++history) {
        disk.history = history;
        ASSERT_EQ(alea_tally_plan_add_next_event_disk(plan, &spec, &disk, &index),
                  ALEA_ERR_INVALID_ARG);
    }
    disk.history = ALEA_TALLY_COLLIDED;
    disk.radius = 0;
    ASSERT_EQ(alea_tally_plan_add_next_event_disk(plan, &spec, &disk, &index),
              ALEA_ERR_INVALID_ARG);
    disk.radius = 1;
    spec.score = ALEA_TALLY_COLLISION;
    ASSERT_EQ(alea_tally_plan_add_next_event_disk(plan, &spec, &disk, &index),
              ALEA_ERR_INVALID_ARG);
    spec.score = ALEA_TALLY_SURFACE_CURRENT;
    spec.reaction_mt = 2;
    ASSERT_EQ(alea_tally_plan_add_next_event_disk(plan, &spec, &disk, &index),
              ALEA_ERR_INVALID_ARG);
    spec.reaction_mt = 0;
    ASSERT_EQ(index, SIZE_MAX);
    ASSERT_EQ(alea_tally_plan_count(plan), 0);
    ASSERT_EQ(alea_tally_plan_has_next_event(NULL), 0);
    ASSERT_EQ(alea_tally_plan_has_next_event(plan), 0);
    ASSERT_EQ(alea_tally_plan_add_next_event_disk(plan, &spec, &disk, &index),
              ALEA_OK);
    ASSERT_EQ(index, 0);
    ASSERT_EQ(alea_tally_plan_has_next_event(plan), 1);
    ASSERT_EQ(alea_tally_plan_has_surface_scores(plan), 1);
    ASSERT_EQ(alea_tally_plan_add_surface(plan, &spec, &disk, NULL), ALEA_OK);
    const alea_tally_spec_t cell_spec = {
        .score = ALEA_TALLY_COLLISION, .domain = ALEA_TALLY_CELL
    };
    ASSERT_EQ(alea_tally_plan_add(plan, &cell_spec, NULL), ALEA_OK);
    const alea_tally_surface_t* prepared = alea_tally_next_event_disk(
        plan, index, ALEA_TALLY_NEUTRON, 2);
    ASSERT_NOT_NULL(prepared);
    ASSERT_NEAR(prepared->normal[0], -1, 1e-12);
    ASSERT_TRUE(alea_tally_next_event_disk(plan, index, ALEA_TALLY_PHOTON, 2)
                == prepared);
    ASSERT_TRUE(alea_tally_next_event_disk(plan, 1, ALEA_TALLY_NEUTRON, 2)
                == NULL);
    ASSERT_TRUE(alea_tally_next_event_disk(plan, 3, ALEA_TALLY_NEUTRON, 2)
                == NULL);
    alea_tally_results_t* results = alea_tally_results_create(plan);
    ASSERT_NOT_NULL(results);
    alea_tally_plan_free(plan);
    alea_destroy(sys);
    alea_tally_results_finalize(results);
    ASSERT_EQ(alea_tally_results_is_next_event(results, index), 1);
    ASSERT_EQ(alea_tally_results_is_next_event(results, 1), 0);
    ASSERT_EQ(alea_tally_results_is_next_event(results, 2), 0);
    ASSERT_EQ(alea_tally_results_is_next_event(results, 3), 0);
    ASSERT_EQ(alea_tally_results_is_next_event(NULL, index), 0);
    alea_tally_surface_t registered;
    ASSERT_EQ(alea_tally_results_surface(results, index, &registered), ALEA_OK);
    ASSERT_EQ(registered.shape, ALEA_TALLY_DISK);
    ASSERT_EQ(registered.history, ALEA_TALLY_COLLIDED);
    ASSERT_NEAR(registered.normal[0], -1, 1e-12);
    alea_tally_results_free(results);
}

TEST(next_event_disk_filters_and_bins_hits_with_response) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    alea_tally_plan_t* plan = alea_tally_plan_create(sys);
    ASSERT_NOT_NULL(plan);
    const alea_tally_spec_t spec = {
        .score = ALEA_TALLY_SURFACE_CURRENT, .domain = ALEA_TALLY_SURFACE,
        .particle_mask = ALEA_TALLY_PHOTON, .material_id = 7,
        .energy_min = 0.5, .energy_max = 5,
        .energy_edges = (const double[]){0, 2, 4}, .energy_group_count = 2,
        .time_min = 1, .time_max = 2
    };
    const alea_tally_surface_t disk = {
        .shape = ALEA_TALLY_DISK, .normal = {-1, 0, 0}, .radius = 1,
        .history = ALEA_TALLY_COLLIDED, .mu_min = 0.4,
        .mu_edges = (const double[]){0.25, 0.5, 1}, .mu_bin_count = 2,
        .response = (const double[]){2, 3}
    };
    size_t index;
    ASSERT_EQ(alea_tally_plan_add_next_event_disk(plan, &spec, &disk, &index),
              ALEA_OK);
    ASSERT_NOT_NULL(alea_tally_next_event_disk(plan, index, ALEA_TALLY_PHOTON, 2));
    ASSERT_TRUE(alea_tally_next_event_disk(plan, index, ALEA_TALLY_NEUTRON, 2)
                == NULL);
    ASSERT_TRUE(alea_tally_next_event_disk(plan, index, ALEA_TALLY_PHOTON, 0.25)
                == NULL);
    ASSERT_TRUE(alea_tally_next_event_disk(plan, index, ALEA_TALLY_PHOTON, 4)
                == NULL);
    alea_tally_results_t* results = alea_tally_results_create(plan);
    ASSERT_NOT_NULL(results);
    const alea_nav_location_t incident = {.kind = ALEA_NAV_MATERIAL,
        .material_id = 7};
    const alea_nav_location_t void_location = {.kind = ALEA_NAV_VOID};
    const struct {
        const alea_nav_location_t* location;
        double weight, energy, time, mu;
        uint32_t particle_mask;
    } hits[] = {
        {&incident, 1, 1, 1, 0.4, ALEA_TALLY_PHOTON},
        {&incident, 2, 1, 1, 1, ALEA_TALLY_PHOTON},
        {&incident, 3, 2, 1, 0.45, ALEA_TALLY_PHOTON},
        {&incident, 1, 2, 1, 0.5, ALEA_TALLY_PHOTON},
        {&incident, 2, 3, 1.5, 1, ALEA_TALLY_PHOTON},
        {&incident, 100, 2, 0.5, 0.5, ALEA_TALLY_PHOTON},
        {&incident, 100, 2, 2, 0.5, ALEA_TALLY_PHOTON},
        {&incident, 100, 2, 1, 0.5, ALEA_TALLY_NEUTRON},
        {&incident, 100, 0.25, 1, 0.5, ALEA_TALLY_PHOTON},
        {&incident, 100, 4, 1, 0.5, ALEA_TALLY_PHOTON},
        {&incident, 100, 2, 1, 0.3, ALEA_TALLY_PHOTON},
        {&void_location, 100, 2, 1, 0.5, ALEA_TALLY_PHOTON}
    };
    for (size_t i = 0; i < sizeof(hits) / sizeof(hits[0]); ++i)
        ASSERT_EQ(alea_tally_record_next_event(results, plan, index,
            hits[i].location, hits[i].weight, hits[i].energy, hits[i].time,
            hits[i].mu, hits[i].particle_mask), ALEA_OK);
    ASSERT_EQ(alea_tally_commit_history(results), ALEA_OK);
    ASSERT_EQ(alea_tally_record_next_event(results, plan, index, &incident,
        1, 2, 1, 1, ALEA_TALLY_PHOTON), ALEA_OK);
    ASSERT_EQ(alea_tally_commit_history(results), ALEA_OK);
    ASSERT_EQ(alea_tally_commit_history(results), ALEA_OK);
    alea_tally_view_t view;
    ASSERT_EQ(alea_tally_results_view(results, index, &view), ALEA_OK);
    ASSERT_EQ(view.bin_count, 4);
    ASSERT_EQ(view.histories, 3);
    const double sums[] = {2, 4, 9, 12};
    const double squares[] = {4, 16, 81, 90};
    for (size_t bin = 0; bin < view.bin_count; ++bin) {
        ASSERT_NEAR(view.sum[bin], sums[bin], 1e-12);
        ASSERT_NEAR(view.sum_squared[bin], squares[bin], 1e-12);
    }
    alea_tally_results_free(results);
    alea_tally_plan_free(plan);
    alea_destroy(sys);
}

TEST(next_event_disk_scores_crossings_only_after_boundary_actions) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    alea_tally_plan_t* plan = alea_tally_plan_create(sys);
    ASSERT_NOT_NULL(plan);
    const alea_tally_spec_t spec = {
        .score = ALEA_TALLY_SURFACE_CURRENT, .domain = ALEA_TALLY_SURFACE
    };
    const alea_tally_surface_t disk = {
        .shape = ALEA_TALLY_DISK, .normal = {-1, 0, 0}, .radius = 1,
        .history = ALEA_TALLY_COLLIDED
    };
    size_t analogue, next_event;
    ASSERT_EQ(alea_tally_plan_add_surface(plan, &spec, &disk, &analogue), ALEA_OK);
    ASSERT_EQ(alea_tally_plan_has_next_event(plan), 0);
    ASSERT_EQ(alea_tally_plan_add_next_event_disk(plan, &spec, &disk, &next_event),
              ALEA_OK);
    alea_tally_results_t* results = alea_tally_results_create(plan);
    ASSERT_NOT_NULL(results);
    const alea_nav_location_t incident = {.kind = ALEA_NAV_VOID};
    const double start[3] = {-1, 0, 0}, direction[3] = {1, 0, 0};
    const alea_nav_event_t flight = {
        .kind = ALEA_NAV_DISTANCE_LIMIT, .distance = 2, .position = {1, 0, 0}
    };
    ASSERT_EQ(alea_tally_record_next_event(results, plan, analogue, &incident,
        100, 2, 1, 1, ALEA_TALLY_NEUTRON), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_tally_record_next_event(results, plan, next_event, &incident,
        0.5, 2, 1, 1, ALEA_TALLY_NEUTRON), ALEA_OK);
    ASSERT_EQ(alea_tally_record_surfaces(results, plan, &incident, start,
        direction, &flight, 2, 2, 0, 1, ALEA_TALLY_NEUTRON, 1), ALEA_OK);
    ASSERT_EQ(alea_tally_record_surfaces_ex(results, plan, &incident, start,
        direction, &flight, 3, 2, 0, 1, ALEA_TALLY_PHOTON, 1, 0), ALEA_OK);
    ASSERT_EQ(alea_tally_record_surfaces_ex(results, plan, &incident, start,
        direction, &flight, 5, 2, 0, 1, ALEA_TALLY_PHOTON, 1, 1), ALEA_OK);
    ASSERT_EQ(alea_tally_record_surfaces_ex(results, plan, &incident, start,
        direction, &flight, 100, 2, 0, 1, ALEA_TALLY_PHOTON, 0, 1), ALEA_OK);
    ASSERT_EQ(alea_tally_commit_history(results), ALEA_OK);
    ASSERT_EQ(alea_tally_record_next_event(results, plan, next_event, &incident,
        0.25, 2, 1, 1, ALEA_TALLY_PHOTON), ALEA_OK);
    ASSERT_EQ(alea_tally_commit_history(results), ALEA_OK);
    alea_tally_view_t view;
    ASSERT_EQ(alea_tally_results_view(results, analogue, &view), ALEA_OK);
    ASSERT_EQ(view.histories, 2);
    ASSERT_NEAR(view.sum[0], 10, 1e-12);
    ASSERT_NEAR(view.sum_squared[0], 100, 1e-12);
    ASSERT_EQ(alea_tally_results_view(results, next_event, &view), ALEA_OK);
    ASSERT_EQ(view.histories, 2);
    ASSERT_NEAR(view.sum[0], 5.75, 1e-12);
    ASSERT_NEAR(view.sum_squared[0], 30.3125, 1e-12);
    alea_tally_results_free(results);
    alea_tally_plan_free(plan);
    alea_destroy(sys);
}

TEST_MAIN()
