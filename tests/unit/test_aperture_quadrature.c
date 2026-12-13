// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "transport/aperture_quadrature.h"

#include <float.h>
#include <math.h>
#include <stdint.h>

static const alea_aperture_t aperture = {
    .center = {0.5, -1.0, 2.0},
    .normal = {0.0, 0.0, 3.0},
    .radius = 2.0,
    .mu_min = 0.25,
    .radial_bins = 3,
    .disk_azimuths = 5,
    .cosine_bins = 4,
    .direction_azimuths = 7,
};

TEST(aperture_projected_weight) {
    const double cutoffs[] = {0.0, 0.37, nextafter(1.0, 0.0)};
    for (size_t j = 0; j < sizeof(cutoffs) / sizeof(cutoffs[0]); ++j) {
        alea_aperture_t spec = aperture;
        spec.mu_min = cutoffs[j];
        alea_aperture_rule_t rule;
        ASSERT_EQ(alea_aperture_rule_init(&spec, &rule), ALEA_OK);
        ASSERT(rule.ray_count == 3 * 5 * 4 * 7);

        double sum = 0.0;
        for (size_t i = 0; i < rule.ray_count; ++i) {
            double origin[3], direction[3];
            const double weight = alea_aperture_ray(&rule, i, origin, direction);
            ASSERT(isfinite(weight) && weight > 0.0);
            sum += weight;
        }
        const double expected = (acos(-1.0) * spec.radius * spec.radius / 4.0) *
                                (1.0 - spec.mu_min) * (1.0 + spec.mu_min);
        ASSERT_NEAR(sum / expected, 1.0, 2e-14);
    }
}

TEST(aperture_disk_and_cone_midpoints) {
    alea_aperture_rule_t rule;
    ASSERT_EQ(alea_aperture_rule_init(&aperture, &rule), ALEA_OK);
    const double pi = acos(-1.0);
    size_t i = 0;
    for (size_t ring = 0; ring < aperture.radial_bins; ++ring) {
        const double radius = aperture.radius * sqrt((2.0 * ring + 1.0) / 6.0);
        for (size_t azimuth = 0; azimuth < aperture.disk_azimuths; ++azimuth) {
            const double disk_angle = pi * (2.0 * azimuth + 1.0) / 5.0;
            for (size_t bin = 0; bin < aperture.cosine_bins; ++bin) {
                const double mu = (11.0 + 6.0 * bin) / 32.0;
                const double sin_theta = sqrt(1.0 - mu * mu);
                for (size_t bearing = 0; bearing < aperture.direction_azimuths; ++bearing) {
                    const double angle = pi * (2.0 * bearing + 1.0) / 7.0;
                    double origin[3], direction[3];
                    const double weight = alea_aperture_ray(&rule, i++, origin, direction);
                    ASSERT(isfinite(origin[0]) && isfinite(origin[1]));
                    ASSERT_NEAR(origin[0], aperture.center[0] + radius * cos(disk_angle), 2e-15);
                    ASSERT_NEAR(origin[1], aperture.center[1] + radius * sin(disk_angle), 2e-15);
                    ASSERT(origin[2] == aperture.center[2]);
                    ASSERT(isfinite(direction[0]) && isfinite(direction[1]));
                    ASSERT_NEAR(direction[0], sin_theta * cos(angle), 2e-15);
                    ASSERT_NEAR(direction[1], sin_theta * sin(angle), 2e-15);
                    ASSERT(direction[2] == mu);
                    ASSERT(isfinite(weight));
                    ASSERT_NEAR(weight, 1.5 * pi * mu / (double)rule.ray_count, 4e-18);
                }
            }
        }
    }
    ASSERT(i == rule.ray_count);
}

TEST(aperture_tilted_centroid_and_unit_directions) {
    const double normal_scales[] = {1.0, DBL_MAX, 2.0 * DBL_TRUE_MIN};
    const double axis = 2.0 / 3.0;
    for (size_t j = 0; j < sizeof(normal_scales) / sizeof(normal_scales[0]); ++j) {
        alea_aperture_t spec = aperture;
        spec.normal[0] = -normal_scales[j];
        spec.normal[1] = normal_scales[j];
        spec.normal[2] = -0.5 * normal_scales[j];
        alea_aperture_rule_t rule;
        ASSERT_EQ(alea_aperture_rule_init(&spec, &rule), ALEA_OK);

        double centroid[3] = {0.0, 0.0, 0.0};
        double total_weight = 0.0;
        for (size_t i = 0; i < rule.ray_count; ++i) {
            double origin[3], direction[3];
            const double weight = alea_aperture_ray(&rule, i, origin, direction);
            const double mu = axis * (-direction[0] + direction[1] - 0.5 * direction[2]);
            const double norm = hypot(hypot(direction[0], direction[1]), direction[2]);
            const double plane_offset = -(origin[0] - spec.center[0]) +
                                         (origin[1] - spec.center[1]) -
                                         0.5 * (origin[2] - spec.center[2]);
            ASSERT(mu > spec.mu_min && mu < 1.0);
            ASSERT_NEAR(norm, 1.0, 8e-16);
            ASSERT(isfinite(plane_offset));
            ASSERT_NEAR(plane_offset, 0.0, 2e-15);
            for (size_t k = 0; k < 3; ++k) centroid[k] += weight * origin[k];
            total_weight += weight;
        }
        ASSERT(isfinite(total_weight) && total_weight > 0.0);
        for (size_t k = 0; k < 3; ++k) {
            ASSERT(isfinite(centroid[k]));
            ASSERT_NEAR(centroid[k] / total_weight, spec.center[k], 2e-14);
        }
    }
}

TEST(aperture_narrow_cone_midpoint) {
    alea_aperture_t spec = aperture;
    spec.mu_min = nextafter(1.0, 0.0);
    spec.cosine_bins = spec.direction_azimuths = 1;
    alea_aperture_rule_t rule;
    ASSERT_EQ(alea_aperture_rule_init(&spec, &rule), ALEA_OK);
    double origin[3], direction[3];
    alea_aperture_ray(&rule, 0, origin, direction);
    const double transverse = hypot(direction[0], direction[1]);
    ASSERT(isfinite(transverse));
    ASSERT_NEAR(transverse / sqrt(1.0 - spec.mu_min), 1.0, 2e-15);
    ASSERT(direction[2] == 1.0);
}

TEST(aperture_invalid_arguments) {
    alea_aperture_rule_t rule;
    ASSERT_EQ(alea_aperture_rule_init(NULL, &rule), ALEA_ERR_NULL_ARG);
    ASSERT_EQ(alea_aperture_rule_init(&aperture, NULL), ALEA_ERR_NULL_ARG);

    alea_aperture_t spec = aperture;
    spec.normal[2] = 0.0;
    ASSERT_EQ(alea_aperture_rule_init(&spec, &rule), ALEA_ERR_INVALID_ARG);
    spec = aperture;
    const double nonfinite[] = {NAN, INFINITY, -INFINITY};
    for (size_t i = 0; i < sizeof(nonfinite) / sizeof(nonfinite[0]); ++i) {
        double* fields[] = {&spec.center[0], &spec.center[1], &spec.center[2],
                            &spec.normal[0], &spec.normal[1], &spec.normal[2],
                            &spec.radius, &spec.mu_min};
        for (size_t j = 0; j < sizeof(fields) / sizeof(fields[0]); ++j) {
            const double saved = *fields[j];
            *fields[j] = nonfinite[i];
            ASSERT_EQ(alea_aperture_rule_init(&spec, &rule), ALEA_ERR_INVALID_ARG);
            *fields[j] = saved;
        }
    }
    spec.radius = 0.0;
    ASSERT_EQ(alea_aperture_rule_init(&spec, &rule), ALEA_ERR_INVALID_ARG);
    spec.radius = -1.0;
    ASSERT_EQ(alea_aperture_rule_init(&spec, &rule), ALEA_ERR_INVALID_ARG);
    spec = aperture;
    spec.mu_min = -0.01;
    ASSERT_EQ(alea_aperture_rule_init(&spec, &rule), ALEA_ERR_INVALID_ARG);
    spec.mu_min = 1.0;
    ASSERT_EQ(alea_aperture_rule_init(&spec, &rule), ALEA_ERR_INVALID_ARG);
    spec = aperture;
    size_t* bins[] = {&spec.radial_bins, &spec.disk_azimuths,
                      &spec.cosine_bins, &spec.direction_azimuths};
    for (size_t j = 0; j < sizeof(bins) / sizeof(bins[0]); ++j) {
        const size_t saved = *bins[j];
        *bins[j] = 0;
        ASSERT_EQ(alea_aperture_rule_init(&spec, &rule), ALEA_ERR_INVALID_ARG);
        *bins[j] = saved;
    }
}

TEST(aperture_count_overflow) {
    alea_aperture_t spec = aperture;
    alea_aperture_rule_t rule;
    spec.radial_bins = SIZE_MAX;
    ASSERT_EQ(alea_aperture_rule_init(&spec, &rule), ALEA_ERR_OVERFLOW);
    spec = aperture;
    spec.cosine_bins = SIZE_MAX;
    ASSERT_EQ(alea_aperture_rule_init(&spec, &rule), ALEA_ERR_OVERFLOW);
    spec.direction_azimuths = 1;
    ASSERT_EQ(alea_aperture_rule_init(&spec, &rule), ALEA_ERR_OVERFLOW);
    spec.radial_bins = spec.disk_azimuths = 1;
    ASSERT_EQ(alea_aperture_rule_init(&spec, &rule), ALEA_OK);
    ASSERT(rule.ray_count == SIZE_MAX);
    double origin[3], direction[3];
    ASSERT(alea_aperture_ray(&rule, SIZE_MAX - 1, origin, direction) > 0.0);
}

TEST(aperture_weight_overflow) {
    alea_aperture_t spec = aperture;
    spec.radial_bins = spec.disk_azimuths = 1;
    spec.cosine_bins = spec.direction_azimuths = 1;
    spec.mu_min = 0.0;
    spec.radius = DBL_MAX;
    alea_aperture_rule_t rule;
    ASSERT_EQ(alea_aperture_rule_init(&spec, &rule), ALEA_ERR_OVERFLOW);

    /* A finite projected midpoint weight can have an overflowing disk area. */
    spec.radius = 1.05 * sqrt(DBL_MAX);
    ASSERT_EQ(alea_aperture_rule_init(&spec, &rule), ALEA_OK);
    double origin[3], direction[3];
    const double weight = alea_aperture_ray(&rule, 0, origin, direction);
    ASSERT(isfinite(weight));
    ASSERT_NEAR(weight / DBL_MAX, 1.05 * 1.05 * acos(-1.0) / 4.0, 2e-15);
}

TEST_MAIN()
