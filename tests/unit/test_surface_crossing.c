// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "transport/surface_crossing.h"

TEST(surface_prepare_validates_only_shape_geometry) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    ASSERT_TRUE(alea_sphere_surface(sys, 42, 0, 0, 0, 4) >= 0);
    alea_tally_surface_t surface = {.shape = ALEA_TALLY_BOUNDARY, .surface_id = 42,
        .center = {NAN, 0, 0}, .mu_min = NAN};
    ASSERT_EQ(alea_surface_prepare(sys, &surface), ALEA_OK);
    ASSERT_TRUE(isnan(surface.mu_min));
    surface.surface_id = 1;
    ASSERT_EQ(alea_surface_prepare(sys, &surface), ALEA_ERR_INVALID_ARG);
    surface.surface_id = 0;
    ASSERT_EQ(alea_surface_prepare(sys, &surface), ALEA_ERR_INVALID_ARG);

    surface.shape = ALEA_TALLY_PLANE;
    ASSERT_EQ(alea_surface_prepare(sys, &surface), ALEA_ERR_INVALID_ARG);
    surface.center[0] = 0;
    ASSERT_EQ(alea_surface_prepare(sys, &surface), ALEA_ERR_INVALID_ARG);
    surface.normal[0] = DBL_MAX;
    surface.normal[1] = DBL_MAX;
    ASSERT_EQ(alea_surface_prepare(sys, &surface), ALEA_OK);
    ASSERT_NEAR(surface.normal[0], sqrt(0.5), 2*DBL_EPSILON);
    ASSERT_NEAR(surface.normal[1], sqrt(0.5), 2*DBL_EPSILON);
    surface.normal[0] = nextafter(0.0, 1.0);
    surface.normal[1] = 0;
    ASSERT_EQ(alea_surface_prepare(sys, &surface), ALEA_OK);
    ASSERT_TRUE(surface.normal[0] == 1);

    surface.shape = ALEA_TALLY_DISK;
    ASSERT_EQ(alea_surface_prepare(sys, &surface), ALEA_ERR_INVALID_ARG);
    surface.radius = INFINITY;
    ASSERT_EQ(alea_surface_prepare(sys, &surface), ALEA_ERR_INVALID_ARG);
    surface.shape = ALEA_TALLY_RECTANGLE;
    surface.half_width = 1;
    surface.half_height = 2;
    surface.normal[0] = 2; surface.normal[1] = 3; surface.normal[2] = 7;
    surface.axis_u[0] = -6; surface.axis_u[1] = -9; surface.axis_u[2] = -21;
    ASSERT_EQ(alea_surface_prepare(sys, &surface), ALEA_ERR_INVALID_ARG);
    alea_destroy(sys);
}

TEST(virtual_plane_uses_published_endpoint_and_open_start) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    alea_tally_surface_t plane = {.shape = ALEA_TALLY_PLANE,
        .center = {1, 0, 0}, .normal = {1, 0, 0}};
    ASSERT_EQ(alea_surface_prepare(sys, &plane), ALEA_OK);
    const double start[3] = {2, 0, 0}, direction[3] = {-1, 0, 0};
    const double split[3] = {1, 0, 0}, backward[3] = {1, 0, 0}, parallel[3] = {0, 1, 0};
    alea_nav_event_t event = {.kind = ALEA_NAV_DISTANCE_LIMIT,
        .distance = 1, .position = {nextafter(1.0, 2.0), 0, 0}};
    double distance, mu;
    ASSERT_EQ(alea_surface_hit(&plane, start, direction, &event, &distance, &mu), ALEA_OK);
    ASSERT_TRUE(distance == 0);
    event.position[0] = 1;
    event.distance = nextafter(1.0, 0.0);
    ASSERT_EQ(alea_surface_hit(&plane, start, direction, &event, &distance, &mu), ALEA_OK);
    ASSERT_TRUE(distance == event.distance && mu == 1);
    event.position[0] = 0;
    event.distance = 1;
    ASSERT_EQ(alea_surface_hit(&plane, split, direction, &event, &distance, &mu), ALEA_OK);
    ASSERT_TRUE(distance == 0);
    ASSERT_EQ(alea_surface_hit(&plane, start, backward, &event, &distance, &mu), ALEA_OK);
    ASSERT_TRUE(distance == 0);
    ASSERT_EQ(alea_surface_hit(&plane, start, parallel, &event, &distance, &mu), ALEA_OK);
    ASSERT_TRUE(distance == 0);

    plane.center[0] = 0;
    const double grazing_start[3] = {1e-20, 0, 0}, grazing[3] = {-1e-20, 1, 0};
    event.position[1] = 1;
    ASSERT_EQ(alea_surface_hit(&plane, grazing_start, grazing, &event, &distance, &mu), ALEA_OK);
    ASSERT_TRUE(distance == 1 && mu == 1e-20);
    alea_destroy(sys);
}

TEST(tilted_plane_coordinate_guard_retains_resolved_misses) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    alea_tally_surface_t plane = {.shape = ALEA_TALLY_PLANE,
        .center = {1e12, 1e12, 0}, .normal = {1, 1, 0}};
    ASSERT_EQ(alea_surface_prepare(sys, &plane), ALEA_OK);
    const double start[3] = {1e12 + 1, 1e12, 1e200}, direction[3] = {-1, 0, 0};
    alea_nav_event_t event = {.kind = ALEA_NAV_DISTANCE_LIMIT,
        .distance = .99, .position = {1e12 + .01, 1e12, 1e200}};
    double distance, mu;
    ASSERT_EQ(alea_surface_hit(&plane, start, direction, &event, &distance, &mu), ALEA_OK);
    ASSERT_TRUE(distance == 0);
    alea_destroy(sys);
}

TEST(virtual_apertures_include_edges_and_clip_outside) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    alea_tally_surface_t disk = {.shape = ALEA_TALLY_DISK,
        .normal = {0, 0, -7}, .radius = 2};
    alea_tally_surface_t rectangle = {.shape = ALEA_TALLY_RECTANGLE,
        .normal = {0, 0, -7}, .axis_u = {3, 4, DBL_MAX/4},
        .half_width = 2, .half_height = 1};
    ASSERT_EQ(alea_surface_prepare(sys, &disk), ALEA_OK);
    ASSERT_EQ(alea_surface_prepare(sys, &rectangle), ALEA_OK);
    ASSERT_NEAR(rectangle.axis_u[0], 0.6, 2*DBL_EPSILON);
    ASSERT_NEAR(rectangle.axis_u[1], 0.8, 2*DBL_EPSILON);
    ASSERT_TRUE(rectangle.axis_u[2] == 0);

    const double direction[3] = {0, 0, 1};
    alea_nav_event_t event = {.kind = ALEA_NAV_COLLISION, .distance = 2,
        .position = {1.2, 1.6, 1}};
    double start[3] = {1.2, 1.6, -1}, distance, mu;
    ASSERT_EQ(alea_surface_hit(&disk, start, direction, &event, &distance, &mu), ALEA_OK);
    ASSERT_TRUE(distance == 1 && mu == 1);
    event.position[0] = start[0] = 1.21;
    ASSERT_EQ(alea_surface_hit(&disk, start, direction, &event, &distance, &mu), ALEA_OK);
    ASSERT_TRUE(distance == 0);

    event.distance = 1;
    event.position[2] = 0;
    event.position[0] = start[0] = 2;
    event.position[1] = start[1] = 1;
    ASSERT_EQ(alea_surface_hit(&rectangle, start, direction, &event, &distance, &mu), ALEA_OK);
    ASSERT_TRUE(distance == 1 && mu == 1);
    event.position[0] = start[0] = 2.08;
    event.position[1] = start[1] = .94;
    ASSERT_EQ(alea_surface_hit(&rectangle, start, direction, &event, &distance, &mu), ALEA_OK);
    ASSERT_TRUE(distance == 0);
    event.position[0] = start[0] = 2.06;
    event.position[1] = start[1] = 1.08;
    ASSERT_EQ(alea_surface_hit(&rectangle, start, direction, &event, &distance, &mu), ALEA_OK);
    ASSERT_TRUE(distance == 0);
    alea_destroy(sys);
}

TEST(physical_surface_requires_matching_navigator_event) {
    const alea_tally_surface_t surface = {.shape = ALEA_TALLY_BOUNDARY, .surface_id = 42};
    const double start[3] = {0, 0, 0}, forward[3] = {0.6, 0.8, 0}, reverse[3] = {-0.6, -0.8, 0};
    const alea_nav_event_kind_t kinds[] = {ALEA_NAV_BOUNDARY, ALEA_NAV_BOUNDARY_ACTION, ALEA_NAV_VACUUM};
    alea_nav_event_t event = {.distance = 2, .surface_id = 42, .normal = {DBL_MAX, 0, 0}};
    double distance, mu;
    for (size_t i = 0; i < sizeof(kinds)/sizeof(kinds[0]); ++i) {
        event.kind = kinds[i];
        ASSERT_EQ(alea_surface_hit(&surface, start, forward, &event, &distance, &mu), ALEA_OK);
        ASSERT_TRUE(distance == 2);
        ASSERT_NEAR(mu, 0.6, 2*DBL_EPSILON);
        ASSERT_EQ(alea_surface_hit(&surface, start, reverse, &event, &distance, &mu), ALEA_OK);
        ASSERT_TRUE(distance == 2);
        ASSERT_NEAR(mu, 0.6, 2*DBL_EPSILON);
    }
    event.kind = ALEA_NAV_COLLISION;
    ASSERT_EQ(alea_surface_hit(&surface, start, forward, &event, &distance, &mu), ALEA_OK);
    ASSERT_TRUE(distance == 0);
    event.kind = ALEA_NAV_BOUNDARY;
    event.surface_id = 0;
    ASSERT_EQ(alea_surface_hit(&surface, start, forward, &event, &distance, &mu), ALEA_OK);
    ASSERT_TRUE(distance == 0);
    event.surface_id = 42;
    event.distance = 0;
    ASSERT_EQ(alea_surface_hit(&surface, start, forward, &event, &distance, &mu), ALEA_OK);
    ASSERT_TRUE(distance == 0);
    event.distance = 2;
    event.normal[0] = 0;
    ASSERT_EQ(alea_surface_hit(&surface, start, forward, &event, &distance, &mu), ALEA_ERR_INVALID_STATE);
}

TEST(tilted_disk_counts_each_vacuum_exit_once_with_or_without_splits) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    int sphere = alea_sphere_surface(sys, 42, 0, 0, 0, 4);
    ASSERT_TRUE(sphere >= 0);
    ASSERT_EQ(alea_add_cell(sys, 1, alea_halfspace(sys, sphere, -1), ALEA_MATERIAL_VOID, 0, 0), 0);
    ASSERT_EQ(alea_surface_set_boundary(sys, 42, ALEA_BOUNDARY_VACUUM), 0);
    alea_ray_navigator_t* nav = alea_ray_navigator_create(sys);
    ASSERT_NOT_NULL(nav);
    const double limits[] = {4, .25};
    for (int i = 1; i <= 120; ++i) {
        const double x = i % 19 - 9.5, y = (7*i) % 29 - 14.5, z = (13*i) % 31 - 15.5;
        const double norm = sqrt(x*x + y*y + z*z);
        const double direction[3] = {x/norm, y/norm, z/norm};
        alea_tally_surface_t disk = {.shape = ALEA_TALLY_DISK, .radius = .1};
        for (int j = 0; j < 3; ++j) {
            disk.normal[j] = -direction[j];
            disk.center[j] = 4*direction[j];
        }
        ASSERT_EQ(alea_surface_prepare(sys, &disk), ALEA_OK);
        for (size_t j = 0; j < sizeof(limits)/sizeof(limits[0]); ++j) {
            double start[3] = {0, 0, 0};
            alea_nav_location_t location;
            ASSERT_EQ(alea_ray_navigator_restart(nav, start, direction, &location), 0);
            int hits = 0;
            bool exited = false;
            for (int step = 0; step < 20 && !exited; ++step) {
                alea_nav_event_t event;
                ASSERT_EQ(alea_ray_navigator_advance(nav, INFINITY, limits[j], &event), 0);
                double distance, mu;
                ASSERT_EQ(alea_surface_hit(&disk, start, direction, &event, &distance, &mu), ALEA_OK);
                if (distance > 0) {
                    ASSERT_TRUE(distance == event.distance && mu == 1);
                    ++hits;
                }
                memcpy(start, event.position, sizeof(start));
                exited = event.kind == ALEA_NAV_VACUUM;
            }
            ASSERT_TRUE(exited);
            ASSERT_EQ(hits, 1);
        }
    }
    alea_ray_navigator_destroy(nav);
    alea_destroy(sys);
}

TEST_MAIN()
