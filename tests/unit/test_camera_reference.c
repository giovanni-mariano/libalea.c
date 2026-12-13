// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "../reference/tokamak_camera.h"

/* Analytic intersection helper private to the reference and this test. */
void cam_reference_segment_lengths(const double start[3], const double end[3], double lengths[2]);

#define ASSERT_LENGTHS(start, end, panel, collimator) do { \
    double lengths_[2]; \
    cam_reference_segment_lengths(start, end, lengths_); \
    ASSERT(isfinite(lengths_[0]) && isfinite(lengths_[1])); \
    ASSERT_NEAR(lengths_[0], panel, 1e-12); \
    ASSERT_NEAR(lengths_[1], collimator, 1e-12); \
} while (0)

TEST(axial_segments_through_both_bores_and_solid) {
    for (int sign = -1; sign <= 1; ++sign) {
        const double a[] = {CAM_INNER - 1, 0, sign*CAM_OFFSET};
        const double b[] = {CAM_OUTER + 1, 0, sign*CAM_OFFSET};
        ASSERT_LENGTHS(a, b, sign ? 0 : CAM_JOINT - CAM_INNER,
                            sign ? 0 : CAM_OUTER - CAM_JOINT);
    }

    /* A ray parallel to the bore axis on the circle stays in material. */
    const double a[] = {CAM_INNER - 1, CAM_BORE, CAM_OFFSET};
    const double b[] = {CAM_OUTER + 1, CAM_BORE, CAM_OFFSET};
    ASSERT_LENGTHS(a, b, CAM_JOINT - CAM_INNER, CAM_OUTER - CAM_JOINT);
}

TEST(transverse_bore_chords_and_grazing) {
    const double x = (CAM_INNER + CAM_JOINT)/2;
    const double y = CAM_BORE/2;
    const double a[] = {x, y, -2}, b[] = {x, y, 2};
    /* Both bores contribute a full chord. The box clips both endpoints. */
    const double solid = 2*CAM_Z - 4*sqrt(CAM_BORE*CAM_BORE - y*y);
    ASSERT_LENGTHS(a, b, solid, 0.0);
    ASSERT_LENGTHS(b, a, solid, 0.0);

    const double g0[] = {x, CAM_BORE, -2}, g1[] = {x, CAM_BORE, 2};
    ASSERT_LENGTHS(g0, g1, 2*CAM_Z, 0.0);
}

TEST(oblique_bore_across_joint_and_box_face) {
    const double a[] = {CAM_JOINT - 1, 0, CAM_OFFSET - 1};
    const double b[] = {CAM_JOINT + 2, 0, CAM_OFFSET + 2};
    /* The lower bore lies before the panel. The upper bore crosses the
     * joint, and the ray exits the collimator through its positive z face. */
    const double panel = sqrt(2.0)*(CAM_JOINT - CAM_INNER - CAM_BORE);
    const double collimator = sqrt(2.0)*(CAM_Z - CAM_OFFSET - CAM_BORE);
    ASSERT_LENGTHS(a, b, panel, collimator);
    ASSERT_LENGTHS(b, a, panel, collimator);
}

TEST(segments_clipped_to_finite_boxes_and_endpoints) {
    const double a[] = {CAM_INNER + 0.1, 0, 0}, b[] = {CAM_JOINT + 0.2, 0, 0};
    ASSERT_LENGTHS(a, b, CAM_JOINT - CAM_INNER - 0.1, 0.2);
    ASSERT_LENGTHS(a, a, 0.0, 0.0);

    const double side[] = {CAM_JOINT, CAM_Y + 0.1, 0};
    const double inside[] = {CAM_JOINT, CAM_Y - 0.3, 0};
    ASSERT_LENGTHS(side, inside, 0.0, 0.3);

    const double miss0[] = {CAM_INNER - 1, CAM_Y + 0.1, 0};
    const double miss1[] = {CAM_OUTER + 1, CAM_Y + 0.1, 0};
    ASSERT_LENGTHS(miss0, miss1, 0.0, 0.0);

    /* Stop inside the upper bore. Only the flight up to its near wall counts. */
    const double x = (CAM_JOINT + CAM_OUTER)/2;
    const double solid[] = {x, 0, CAM_Z}, bore[] = {x, 0, CAM_OFFSET};
    ASSERT_LENGTHS(solid, bore, 0.0, CAM_Z - CAM_OFFSET - CAM_BORE);
    ASSERT_LENGTHS(bore, solid, 0.0, CAM_Z - CAM_OFFSET - CAM_BORE);
}

TEST(history_statistics_and_invalid_arguments) {
    cam_reference_t first, both;
    ASSERT(cam_reference(0, 911, &first) != 0);
    ASSERT(cam_reference(1, 911, NULL) != 0);
    ASSERT_EQ(cam_reference(1, 911, &first), 0);
    ASSERT_EQ(cam_reference(2, 911, &both), 0);
    for (size_t channel = 0; channel < CAM_CHANNELS; ++channel) {
        for (size_t bin = 0; bin < CAM_BINS; ++bin) {
            const cam_estimate_t a = first.bin[channel][bin];
            const cam_estimate_t b = both.bin[channel][bin];
            ASSERT(isfinite(a.mean) && a.mean >= 0.0 && isnan(a.se));
            ASSERT(isfinite(b.mean) && b.mean >= 0.0 && isfinite(b.se));
            /* With two observations, SE(mean) equals half their difference. */
            ASSERT_NEAR(b.se, fabs(b.mean - a.mean), 1e-18);
        }
    }
}

TEST(reproducible_camera_rates_and_production_bounds) {
    cam_reference_t first, repeat, other;
    ASSERT_EQ(cam_reference(100000, 911, &first), 0);
    ASSERT_EQ(cam_reference(100000, 911, &repeat), 0);
    ASSERT_EQ(cam_reference(100000, 0, &other), 0);

    /* Each secondary score has the same incident weight and path. The
     * gamma/slow ratio is bounded by the production ratio and the largest
     * attenuation difference on any accepted path through the boxes. */
    const double p0 = cam_data[0].gamma/cam_data[0].slow;
    const double p1 = cam_data[1].gamma/cam_data[1].slow;
    const double dt0 = cam_data[0].total[CAM_SLOW] - cam_data[0].total[CAM_GAMMA];
    const double dt1 = cam_data[1].total[CAM_SLOW] - cam_data[1].total[CAM_GAMMA];
    const double depth = ((CAM_JOINT - CAM_INNER)*dt0 + (CAM_OUTER - CAM_JOINT)*dt1)/CAM_MU;
    for (size_t channel = 0; channel < CAM_CHANNELS; ++channel) {
        for (size_t bin = 0; bin < CAM_BINS; ++bin) {
            const cam_estimate_t a = first.bin[channel][bin];
            const cam_estimate_t b = repeat.bin[channel][bin];
            const cam_estimate_t c = other.bin[channel][bin];
            ASSERT(a.mean == b.mean && a.se == b.se);
            ASSERT(isfinite(a.mean) && isfinite(a.se));
            ASSERT(isfinite(c.mean) && isfinite(c.se) && c.se > 0.0);
            ASSERT(a.se > 0.0 && a.se < 0.08*a.mean);
            ASSERT(a.mean != c.mean);
            ASSERT_NEAR(a.mean, c.mean, 6*hypot(a.se, c.se));
        }

        const double ratio = first.bin[channel][CAM_GAMMA].mean / first.bin[channel][CAM_SLOW].mean;
        ASSERT(ratio >= fmin(p0, p1) && ratio <= fmax(p0, p1)*exp(depth));
    }
}

TEST(projection_history_statistics_and_invalid_arguments) {
    cam_projection_t first, both;
    const uint64_t seed = 3;
    ASSERT(cam_projection(0, seed, 2, &first) != 0);
    ASSERT(cam_projection(1, seed, 0, &first) != 0);
    ASSERT(cam_projection(1, seed, 2, NULL) != 0);
    ASSERT_EQ(cam_projection(1, seed, 2, &first), 0);
    ASSERT_EQ(cam_projection(2, seed, 2, &both), 0);
    ASSERT(first.point[CAM_ALL].bin[CAM_UPPER][CAM_SLOW].mean > 0);
    ASSERT(first.projected[CAM_ALL].bin[CAM_UPPER][CAM_SLOW].mean > 0);
    ASSERT(both.delta[CAM_ALL].bin[CAM_UPPER][CAM_SLOW].se > 0);

    for (size_t part = 0; part < CAM_PARTS; ++part) {
        for (size_t channel = 0; channel < CAM_CHANNELS; ++channel) {
            for (size_t bin = CAM_SLOW; bin < CAM_BINS; ++bin) {
                const cam_estimate_t a = first.point[part].bin[channel][bin];
                const cam_estimate_t b = first.projected[part].bin[channel][bin];
                const cam_estimate_t d1 = first.delta[part].bin[channel][bin];
                const cam_estimate_t d2 = both.delta[part].bin[channel][bin];
                ASSERT(isnan(a.se) && isnan(b.se) && isnan(d1.se));
                ASSERT(isfinite(d2.mean) && isfinite(d2.se));
                ASSERT_NEAR(d1.mean, b.mean - a.mean, 1e-18);
                /* With two observations, SE(mean) is half their difference.
                 * Apply that identity to the paired differences directly. */
                ASSERT_NEAR(d2.se, fabs(d2.mean - (b.mean - a.mean)), 1e-18);
            }

            /* A single collision has the same outgoing gamma/slow weight
             * ratio for both incident points. */
            const double a = first.point[part].bin[channel][CAM_SLOW].mean *
                             first.projected[part].bin[channel][CAM_GAMMA].mean;
            const double b = first.projected[part].bin[channel][CAM_SLOW].mean *
                             first.point[part].bin[channel][CAM_GAMMA].mean;
            ASSERT_NEAR(a, b, 1e-14*fabs(a));
        }
    }
}

TEST(projection_refinements_are_reproducible_and_close_by_part) {
    const size_t histories = 8192;
    const uint64_t seed = 911;
    const unsigned refinements[] = {1, 2, 4, 8};
    cam_reference_t baseline;
    cam_projection_t coarse;
    ASSERT_EQ(cam_reference(histories, seed, &baseline), 0);
    ASSERT_EQ(cam_projection(histories, seed, 1, &coarse), 0);

    for (size_t i = 0; i < sizeof refinements / sizeof *refinements; ++i) {
        cam_projection_t result, repeat;
        ASSERT_EQ(cam_projection(histories, seed, refinements[i], &result), 0);
        ASSERT_EQ(cam_projection(histories, seed, refinements[i], &repeat), 0);
        const cam_reference_t* series[] = {result.point, result.projected, result.delta};
        const cam_reference_t* repeats[] = {repeat.point, repeat.projected, repeat.delta};

        for (size_t channel = 0; channel < CAM_CHANNELS; ++channel) {
            for (size_t bin = 0; bin < CAM_BINS; ++bin) {
                if (bin != CAM_FAST) {
                    const cam_estimate_t old = baseline.bin[channel][bin];
                    const cam_estimate_t point = result.point[CAM_ALL].bin[channel][bin];
                    ASSERT(point.mean == old.mean && point.se == old.se);
                    if (i > 0) {
                        ASSERT(result.projected[CAM_ALL].bin[channel][bin].mean !=
                               coarse.projected[CAM_ALL].bin[channel][bin].mean);
                    }
                    for (size_t part = 0; part < CAM_PARTS; ++part) {
                        const cam_estimate_t b = coarse.point[part].bin[channel][bin];
                        const cam_estimate_t p = result.point[part].bin[channel][bin];
                        const cam_estimate_t q = result.projected[part].bin[channel][bin];
                        const cam_estimate_t d = result.delta[part].bin[channel][bin];
                        ASSERT(p.mean == b.mean && p.se == b.se);
                        ASSERT(p.mean > 0 && q.mean > 0);
                        ASSERT_NEAR(d.mean, q.mean - p.mean, 1e-18);
                    }
                }

                for (size_t kind = 0; kind < sizeof series / sizeof *series; ++kind) {
                    for (size_t part = 0; part < CAM_PARTS; ++part) {
                        const cam_estimate_t a = series[kind][part].bin[channel][bin];
                        const cam_estimate_t b = repeats[kind][part].bin[channel][bin];
                        ASSERT(a.mean == b.mean && a.se == b.se);
                        if (bin == CAM_FAST) ASSERT(a.mean == 0.0 && a.se == 0.0);
                        else ASSERT(isfinite(a.mean) && isfinite(a.se) && a.se > 0);
                    }

                    const cam_estimate_t total = series[kind][CAM_ALL].bin[channel][bin];
                    const cam_estimate_t panel = series[kind][CAM_PANEL].bin[channel][bin];
                    const cam_estimate_t collimator = series[kind][CAM_COLLIMATOR].bin[channel][bin];
                    ASSERT_NEAR(total.mean, panel.mean + collimator.mean, 1e-18);
                    /* Each history scores at most one part per channel, so
                     * the uncentered panel-collimator cross term is zero. */
                    const double part_variance = panel.se*panel.se + collimator.se*collimator.se;
                    const double covariance = -panel.mean*collimator.mean/(histories - 1);
                    ASSERT_NEAR(total.se*total.se, part_variance + 2*covariance, 1e-12*part_variance);
                }
            }
        }
    }
}

TEST_MAIN()
