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

TEST_MAIN()
