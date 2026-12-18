// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "transport/next_event_angle.h"

static double dot(const double a[3], const double b[3]) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

static alea_error_t disk_score(const alea_tally_surface_t* disk,
    const double position[3], const double direction[3], double* score) {
    alea_nav_event_t event = {.kind = ALEA_NAV_DISTANCE_LIMIT, .distance = 12};
    for (int i = 0; i < 3; ++i)
        event.position[i] = position[i] + event.distance*direction[i];
    double distance, mu;
    const alea_error_t err = alea_surface_hit(disk, position, direction,
        &event, &distance, &mu);
    if (err == ALEA_OK)
        *score = distance > 0.0 && mu >= disk->mu_min ? exp(-0.2 * distance) * mu : 0.0;
    return err;
}

TEST(next_event_weighted_azimuth_matches_full_azimuth_for_inclined_disks) {
    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    const double position[3] = {1.5, -2, 0.3};
    const double axis[3] = {0.36, -0.48, 0.8};
    const double u[3] = {0.8, 0.6, 0}, v[3] = {-0.48, 0.64, 0.6};
    const double cosines[] = {0.8, -0.6};
    for (size_t test = 0; test < sizeof(cosines)/sizeof(cosines[0]); ++test) {
        const double cosine = cosines[test];
        const double sine = sqrt(1.0 - cosine*cosine);
        alea_tally_surface_t disk = {
            .shape = ALEA_TALLY_DISK, .radius = 0.57, .mu_min = 0.25
        };
        double outgoing[3];
        for (int i = 0; i < 3; ++i) {
            outgoing[i] = cosine*axis[i] + sine*u[i];
            const double center_ray = cosine*axis[i] + sine*(0.6*u[i] + 0.8*v[i]);
            disk.center[i] = position[i] + 4*center_ray;
            disk.normal[i] = -center_ray + 0.37*u[i] - 0.61*v[i];
        }
        ASSERT_EQ(alea_surface_prepare(sys, &disk), ALEA_OK);

        const int full_count = 131072, conditional_count = 16384;
        double full = 0.0, conditional = 0.0;
        for (int j = 0; j < full_count; ++j) {
            const double phi = 2.0 * M_PI * (j + 0.5) / full_count;
            const double x = sine*cos(phi), y = sine*sin(phi);
            double direction[3], score;
            for (int i = 0; i < 3; ++i) direction[i] = cosine*axis[i] + x*u[i] + y*v[i];
            ASSERT_EQ(disk_score(&disk, position, direction, &score), ALEA_OK);
            full += score;
        }
        for (int j = 0; j < conditional_count; ++j) {
            double direction[3], probability, score;
            ASSERT_EQ(alea_next_event_direction(&disk, position, axis, outgoing,
                (j + 0.5) / conditional_count, direction, &probability), ALEA_OK);
            ASSERT_TRUE(probability > 0.0 && probability < 0.1);
            ASSERT_NEAR(dot(direction, direction), 1.0, 4*DBL_EPSILON);
            ASSERT_NEAR(dot(axis, direction), cosine, 4*DBL_EPSILON);
            ASSERT_EQ(disk_score(&disk, position, direction, &score), ALEA_OK);
            conditional += probability*score;
        }
        ASSERT_TRUE(full / full_count > 0.005);
        ASSERT_NEAR(conditional / conditional_count, full / full_count, 4e-6);
    }
    alea_destroy(sys);
}

TEST(next_event_encloses_the_full_sphere_arc_even_for_a_narrow_disk) {
    const double origin[3] = {0}, axis[3] = {0, 0, 1}, outgoing[3] = {0, 1, 0};
    alea_tally_surface_t disk = {
        .shape = ALEA_TALLY_DISK, .center = {3, 0, 0}, .normal = {-1, 0, 0}
    };
    const double radii[] = {1.0, 1e-10};
    for (size_t i = 0; i < sizeof(radii)/sizeof(radii[0]); ++i) {
        disk.radius = radii[i];
        const double width = asin(disk.radius / 3.0);
        const double draws[] = {0.0, 0.5, nextafter(1.0, 0.0)};
        for (size_t j = 0; j < sizeof(draws)/sizeof(draws[0]); ++j) {
            double direction[3], probability;
            ASSERT_EQ(alea_next_event_direction(&disk, origin, axis, outgoing, draws[j],
                direction, &probability), ALEA_OK);
            ASSERT_TRUE(probability >= width / M_PI);
            ASSERT_NEAR(probability, width / M_PI, 4e-15);
            ASSERT_NEAR(atan2(direction[1], direction[0]),
                (2*draws[j] - 1)*width, 1e-14);
            ASSERT_TRUE(direction[2] == 0.0);
            ASSERT_NEAR(dot(direction, direction), 1.0, 4*DBL_EPSILON);
        }
    }
}

TEST(next_event_handles_axial_rings_and_the_sphere_boundary) {
    const double origin[3] = {0}, axis[3] = {0, 0, 1}, reverse[3] = {0, 0, -1};
    const double transverse[3] = {1, 0, 0}, near_axis[3] = {1e-13, 0, 1};
    alea_tally_surface_t disk = {
        .shape = ALEA_TALLY_DISK, .center = {0, 0, 3}, .normal = {0, 0, -1},
        .radius = 1
    };
    double direction[3], probability;
    ASSERT_EQ(alea_next_event_direction(&disk, origin, axis, axis, 0.8,
        direction, &probability), ALEA_OK);
    ASSERT_TRUE(probability == 1.0 && direction[2] == 1.0);
    ASSERT_EQ(alea_next_event_direction(&disk, origin, axis, reverse, 0.2,
        direction, &probability), ALEA_OK);
    ASSERT_TRUE(probability == 0.0 && direction[2] == -1.0);
    ASSERT_EQ(alea_next_event_direction(&disk, origin, axis, transverse, 0.2,
        direction, &probability), ALEA_OK);
    ASSERT_TRUE(probability == 0.0);

    disk.center[0] = 1e-16;
    ASSERT_EQ(alea_next_event_direction(&disk, origin, axis, near_axis, 0.75,
        direction, &probability), ALEA_OK);
    ASSERT_TRUE(probability == 1.0 && direction[2] == 1.0);
    ASSERT_NEAR(hypot(direction[0], direction[1]), 1e-13, 1e-28);
    ASSERT_TRUE(fabs(direction[1]) > 0.99e-13);

    disk.center[0] = 0.0;
    disk.center[2] = 1.0;
    ASSERT_EQ(alea_next_event_direction(&disk, origin, axis, reverse, 0.2,
        direction, &probability), ALEA_OK);
    ASSERT_TRUE(probability == 1.0);
    disk.center[2] = 0.0;
    ASSERT_EQ(alea_next_event_direction(&disk, origin, axis, transverse, 0.5,
        direction, &probability), ALEA_OK);
    ASSERT_TRUE(probability == 1.0 && direction[2] == 0.0);
}

TEST(next_event_distinguishes_a_tangent_from_a_resolved_miss) {
    const double origin[3] = {0}, axis[3] = {0, 0, 1}, outgoing[3] = {1, 0, 0};
    alea_tally_surface_t disk = {
        .shape = ALEA_TALLY_DISK, .center = {4, 0, 3}, .normal = {-1, 0, 0},
        .radius = 3
    };
    double direction[3], probability;
    ASSERT_EQ(alea_next_event_direction(&disk, origin, axis, outgoing, 0.5,
        direction, &probability), ALEA_OK);
    ASSERT_TRUE(probability > 0.0 && probability <= 1.0);
    ASSERT_TRUE(direction[0] == 1.0);
    disk.radius -= 1e-10;
    ASSERT_EQ(alea_next_event_direction(&disk, origin, axis, outgoing, 0.5,
        direction, &probability), ALEA_OK);
    ASSERT_TRUE(probability == 0.0);
}

TEST_MAIN()
