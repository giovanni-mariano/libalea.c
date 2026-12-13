// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "transport/coupled_internal.h"

#include <float.h>
#include <math.h>

typedef struct {
    size_t region;
    double length;
} piece_t;

typedef struct {
    piece_t pieces[16];
    size_t count;
    size_t fail_on_call;
} split_result_t;

static alea_error_t collect(void* context, size_t region, double length) {
    split_result_t* result = context;
    if (result->count == sizeof(result->pieces) / sizeof(result->pieces[0]))
        return ALEA_ERR_OVERFLOW;
    result->pieces[result->count++] = (piece_t){region, length};
    if (result->count == result->fail_on_call) return ALEA_ERR_INTERRUPTED;
    return ALEA_OK;
}

static void check_pieces(const split_result_t* result, const piece_t* expected, size_t count,
                         double length) {
    ASSERT_EQ(result->count, count);
    long double sum = 0;
    for (size_t i = 0; i < count; ++i) {
        const piece_t piece = result->pieces[i];
        ASSERT_EQ(piece.region, expected[i].region);
        ASSERT(isfinite(piece.length) && piece.length > 0);
        ASSERT_NEAR(piece.length, expected[i].length, 32 * DBL_EPSILON * expected[i].length);
        sum += piece.length;
    }
    ASSERT_NEAR(sum, length, 32 * DBL_EPSILON * length);
}

static void check_split(const alea_mg_source_mesh_t* mesh, size_t first,
                        const double origin[3], const double direction[3],
                        double start, double end, const piece_t* expected, size_t count) {
    split_result_t result = {0};
    ASSERT_EQ(alea_mg_split(mesh, first, origin, direction, start, end, collect, &result), ALEA_OK);
    check_pieces(&result, expected, count, end - start);
}

static void check_box_split(const alea_mg_refinement_box_t* box, size_t first,
                            const double origin[3], const double direction[3],
                            double start, double end, const piece_t* expected, size_t count) {
    split_result_t result = {0};
    ASSERT_EQ(alea_mg_split_box(box, first, origin, direction, start, end, collect, &result), ALEA_OK);
    check_pieces(&result, expected, count, end - start);
}

TEST(source_mesh_empty) {
    const double origin[] = {2, -3, 5};
    const double direction[] = {0, 0, 1};
    const alea_mg_source_mesh_t mesh = { .kind = ALEA_MG_MESH_CYLINDER_Z };
    const piece_t expected[] = {{9, 2.5}};
    check_split(NULL, 9, origin, direction, 0.5, 3, expected, 1);
    check_split(&mesh, 9, origin, direction, 0.5, 3, expected, 1);
}

TEST(source_mesh_translated_planes_and_reversal) {
    const double cuts[] = {-2, -1, 0, 3};
    const piece_t forward[] = {{8, 1}, {9, 1}, {10, 3}};
    const piece_t reverse[] = {{10, 3}, {9, 1}, {8, 1}};
    for (size_t axis = 0; axis < 3; ++axis) {
        const alea_mg_source_mesh_t mesh = {ALEA_MG_MESH_X + axis, {17, -3, 2}, 4, cuts};
        double origin_a[] = {17, -3, 2}, origin_b[] = {17, -3, 2};
        double direction[3] = {0};
        origin_a[axis] -= 4;
        origin_b[axis] += 5;
        direction[axis] = 1;
        check_split(&mesh, 7, origin_a, direction, 2, 7, forward, 3);
        direction[axis] = -1;
        check_split(&mesh, 7, origin_b, direction, 2, 7, reverse, 3);
    }
}

TEST(source_mesh_coincident_plane_and_cylinder) {
    const double origin[] = {3, 3, -15};
    const double direction[] = {0, 0, 1};
    const double cuts[] = {1, 3, 5};
    const alea_mg_source_mesh_t plane = {ALEA_MG_MESH_X, {0, 0, 0}, 3, cuts};
    const alea_mg_source_mesh_t cylinder = {ALEA_MG_MESH_CYLINDER_Z, {0, -1, 200}, 3, cuts};
    const piece_t plane_expected[] = {{6, 8}};
    const piece_t cylinder_expected[] = {{7, 8}};
    check_split(&plane, 4, origin, direction, 1, 9, plane_expected, 1);
    check_split(&cylinder, 4, origin, direction, 1, 9, cylinder_expected, 1);
}

TEST(source_mesh_oblique_z_planes) {
    const double cuts[] = {-0.25, 0, 0.75};
    const alea_mg_source_mesh_t mesh = {ALEA_MG_MESH_Z, {9, -3, 32}, 3, cuts};
    const double origin[] = {1, 2, 31.5};
    const double direction[] = {sqrt(0.75), 0, 0.5};
    const piece_t expected[] = {{13, 0.5}, {14, 0.5}, {15, 1.5}, {16, 0.5}};
    check_split(&mesh, 13, origin, direction, 0, 3, expected, 4);
}

TEST(source_mesh_sphere_reentry_and_reversal) {
    const double cuts[] = {1, 5, 9};
    const alea_mg_source_mesh_t mesh = {ALEA_MG_MESH_SPHERE, {20, 7, -15}, 3, cuts};
    const double origin[] = {8, 10, -15};
    const double direction[] = {1, 0, 0};
    const double reverse_origin[] = {32, 10, -15};
    const double reverse_direction[] = {-1, 0, 0};
    const double outer = sqrt(72.0);
    const piece_t forward[] = {{5, 10 - outer}, {4, outer - 4}, {3, 8}, {4, outer - 4}, {5, 11 - outer}};
    const piece_t reverse[] = {{5, 11 - outer}, {4, outer - 4}, {3, 8}, {4, outer - 4}, {5, 10 - outer}};
    check_split(&mesh, 2, origin, direction, 2, 23, forward, 5);
    check_split(&mesh, 2, reverse_origin, reverse_direction, 1, 22, reverse, 5);
}

TEST(source_mesh_sphere_boundary_and_tangency) {
    const double cuts[] = {3, 5};
    const alea_mg_source_mesh_t mesh = {ALEA_MG_MESH_SPHERE, {1, -2, 3}, 2, cuts};
    const double origin[] = {-5, 1, 3};
    const double direction[] = {1, 0, 0};
    const piece_t interior[] = {{11, 8}};
    const piece_t exterior[] = {{12, 2}};
    const piece_t starts_at_tangent[] = {{11, 4}, {12, 2}};
    check_split(&mesh, 10, origin, direction, 2, 10, interior, 1);
    check_split(&mesh, 10, origin, direction, 0, 2, exterior, 1);
    check_split(&mesh, 10, origin, direction, 10, 12, exterior, 1);
    check_split(&mesh, 10, origin, direction, 6, 12, starts_at_tangent, 2);
}

TEST(source_mesh_near_tangent_chord) {
    const double cuts[] = {1};
    const alea_mg_source_mesh_t mesh = {ALEA_MG_MESH_SPHERE, {0, 0, 0}, 1, cuts};
    const double impact = nextafter(1.0, 0.0);
    const double origin[] = {-2, impact, 0};
    const double direction[] = {1, 0, 0};
    const double half = sqrt((1 - impact) * (1 + impact));
    const piece_t expected[] = {{1, 2 - half}, {0, 2 * half}, {1, 2 - half}};
    check_split(&mesh, 0, origin, direction, 0, 4, expected, 3);
}

TEST(source_mesh_oblique_cylinder_reentry) {
    const double cuts[] = {3, 5};
    const alea_mg_source_mesh_t mesh = {ALEA_MG_MESH_CYLINDER_Z, {3, 1, -900}, 2, cuts};
    const double origin[] = {-3, 4, 6};
    const double direction[] = {0.5, 0, sqrt(0.75)};
    const piece_t expected[] = {{6, 1}, {5, 16}, {6, 2}};
    check_split(&mesh, 4, origin, direction, 3, 22, expected, 3);
}

TEST(source_mesh_oblique_sphere_clipped) {
    const double cuts[] = {1, 2, 5};
    const alea_mg_source_mesh_t mesh = {ALEA_MG_MESH_SPHERE, {3, 7, 9}, 3, cuts};
    const double origin[] = {3, 8, 9};
    const double direction[] = {0.6, 0, 0.8};
    const double middle = sqrt(3.0), outer = sqrt(24.0);
    const piece_t expected[] = {{1, middle - 0.5}, {2, outer - middle}, {3, 5 - outer}};
    check_split(&mesh, 0, origin, direction, 0.5, 5, expected, 3);
}

TEST(source_mesh_preserves_adjacent_planar_and_radial_cuts) {
    const double cuts[] = {1, nextafter(1.0, 2.0)};
    const double gap = cuts[1] - cuts[0];
    const alea_mg_source_mesh_t plane = {ALEA_MG_MESH_X, {0, 0, 0}, 2, cuts};
    const alea_mg_source_mesh_t sphere = {ALEA_MG_MESH_SPHERE, {0, 0, 0}, 2, cuts};
    const double origin[] = {-0x1p75, 0.5, 0};
    const double direction[] = {1, 0, 0};
    const piece_t planar[] = {{0, 0x1p75}, {1, gap}, {2, 0x1p75}};
    const double half_inner = sqrt(0.75);
    const double half_outer = sqrt((cuts[1] - 0.5) * (cuts[1] + 0.5));
    const double shell = gap * (cuts[0] + cuts[1]) / (half_inner + half_outer);
    const piece_t radial[] = {{2, 0x1p75}, {1, shell}, {0, 2 * half_inner}, {1, shell}, {2, 0x1p75}};
    check_split(&plane, 0, origin, direction, 0, 0x1p76, planar, 3);
    check_split(&sphere, 0, origin, direction, 0, 0x1p76, radial, 5);
}

TEST(source_mesh_retains_center_at_large_start) {
    const double cuts[] = {0};
    const alea_mg_source_mesh_t mesh = {ALEA_MG_MESH_X, {1, 0, 0}, 1, cuts};
    const double origin[] = {-0x1p75, 0, 0};
    const double direction[] = {1, 0, 0};
    const double start = 0x1p75, end = nextafter(start, INFINITY);
    const piece_t expected[] = {{0, 1}, {1, end - start - 1}};
    check_split(&mesh, 0, origin, direction, start, end, expected, 2);
}

TEST(source_mesh_retains_perpendicular_offset_of_long_oblique_ray) {
    const double cuts[] = {1};
    const alea_mg_source_mesh_t mesh = {ALEA_MG_MESH_SPHERE, {0, 1, 0}, 1, cuts};
    const double origin[] = {-0x1p75, -0x1p75, 0};
    const double direction[] = {sqrt(0.5), sqrt(0.5), 0};
    const double incoming = 0x1p75 * sqrt(2.0);
    const piece_t expected[] = {{1, incoming}, {0, sqrt(2.0)}, {1, 0x1p77 - incoming}};
    check_split(&mesh, 0, origin, direction, 0, 0x1p77, expected, 3);
}

TEST(source_mesh_stops_on_callback_error) {
    const double cuts[] = {1, 2};
    const alea_mg_source_mesh_t mesh = {ALEA_MG_MESH_SPHERE, {0, 0, 0}, 2, cuts};
    const double origin[] = {-3, 0, 0};
    const double direction[] = {1, 0, 0};
    split_result_t result = { .fail_on_call = 2 };
    ASSERT_EQ(alea_mg_split(&mesh, 4, origin, direction, 0, 6, collect, &result), ALEA_ERR_INTERRUPTED);
    ASSERT_EQ(result.count, 2);
    ASSERT_EQ(result.pieces[0].region, 6);
    ASSERT_EQ(result.pieces[1].region, 5);
    ASSERT(result.pieces[0].length == 1 && result.pieces[1].length == 1);
}

TEST(source_mesh_reports_region_overflow) {
    const double cuts[] = {0};
    const alea_mg_source_mesh_t mesh = {ALEA_MG_MESH_X, {0, 0, 0}, 1, cuts};
    const double origin[] = {-1, 0, 0};
    const double direction[] = {1, 0, 0};
    split_result_t result = {0};
    ASSERT_EQ(alea_mg_split(&mesh, SIZE_MAX, origin, direction, 0, 2, collect, &result), ALEA_ERR_OVERFLOW);
    ASSERT_EQ(result.count, 0);
}

TEST(refinement_box_orders_forward_reverse_and_residual_visits) {
    const double z = sqrt(0.5);
    const alea_mg_refinement_box_t box = {
        .lo = {0,0,0}, .hi = {2,2,4*z}, .cut_count = {1,1,1},
        .cuts = {(double[]){.5}, (double[]){1}, (double[]){3*z}}, .remainder = 1
    };
    const double origin[] = {-1,3,-2*z}, direction[] = {.5,-.5,z};
    const double reversed[] = {3,-1,6*z}, backward[] = {-.5,.5,-z};
    const piece_t forward[] = {{18,2}, {12,1}, {16,1}, {14,1}, {15,1}, {18,2}};
    const piece_t reverse[] = {{18,2}, {15,1}, {14,1}, {16,1}, {12,1}, {18,2}};
    check_box_split(&box, 10, origin, direction, 0, 8, forward, 6);
    check_box_split(&box, 10, reversed, backward, 0, 8, reverse, 6);

    split_result_t result = {.fail_on_call = 2};
    ASSERT_EQ(alea_mg_split_box(&box, 10, origin, direction, 0, 8, collect, &result),
              ALEA_ERR_INTERRUPTED);
    ASSERT_EQ(result.count, 2);
    ASSERT_EQ(result.pieces[0].region, 18);
    ASSERT_EQ(result.pieces[1].region, 12);
}

TEST(refinement_box_parallel_faces_and_internal_planes) {
    const alea_mg_refinement_box_t box = {
        .hi = {2,2,2}, .cut_count = {1,1,1},
        .cuts = {(double[]){1}, (double[]){1}, (double[]){1}}, .remainder = 1
    };
    const double direction[] = {1,0,0};
    const double lower[] = {-1,0,1}, upper[] = {-1,2,1};
    const piece_t on_lower[] = {{8,1}, {1,1}, {5,1}, {8,1}};
    const piece_t on_upper[] = {{8,4}};
    check_box_split(&box, 0, lower, direction, 0, 4, on_lower, 4);
    check_box_split(&box, 0, upper, direction, 0, 4, on_upper, 1);
}

TEST(refinement_box_crosses_corner_and_ignores_tangency) {
    const double z = sqrt(0.5);
    const alea_mg_refinement_box_t box = {
        .lo = {0,0,-2}, .hi = {2,2,2}, .cut_count = {1,1,1},
        .cuts = {(double[]){1}, (double[]){1}, (double[]){0}}, .remainder = 1
    };
    const double origin[] = {0,0,-2*z}, direction[] = {.5,.5,z};
    const piece_t diagonal[] = {{0,2}, {7,2}};
    check_box_split(&box, 0, origin, direction, 0, 4, diagonal, 2);
    const double tangent_origin[] = {-1,1,0}, tangent[] = {z,-z,0};
    const piece_t outside[] = {{8,4}};
    check_box_split(&box, 0, tangent_origin, tangent, 0, 4, outside, 1);
}

TEST(refinement_box_retains_adjacent_cuts_at_large_start) {
    const double cuts[] = {1,nextafter(1.0, 2.0)};
    const alea_mg_refinement_box_t box = {
        .lo = {0,-1,-1}, .hi = {2,1,1}, .cut_count = {2}, .cuts = {cuts}, .remainder = 1
    };
    const double origin[] = {-0x1p75,0,0}, direction[] = {1,0,0};
    const double start = 0x1p75, end = nextafter(start, INFINITY);
    const piece_t expected[] = {{0,1}, {1,cuts[1] - cuts[0]}, {2,2 - cuts[1]}, {3,end - start - 2}};
    check_box_split(&box, 0, origin, direction, start, end, expected, 4);
}

TEST(refinement_box_without_remainder_tolerates_only_endpoint_roundoff) {
    const alea_mg_refinement_box_t box = {
        .lo = {1,0,0}, .hi = {3,2,2}, .cut_count = {1}, .cuts = {(double[]){2}}
    };
    const double origin[] = {0,1,1}, direction[] = {1,0,0};
    const double start = nextafter(1.0, 0.0), end = nextafter(3.0, INFINITY);
    const piece_t expected[] = {{6,2-start}, {7,end-2}};
    check_box_split(&box, 6, origin, direction, start, end, expected, 2);

    split_result_t result = {0};
    ASSERT_EQ(alea_mg_split_box(&box, 6, origin, direction, 0.99, 3, collect, &result),
              ALEA_ERR_INVALID_STATE);
    ASSERT_EQ(alea_mg_split_box(&box, 6, origin, direction, 1, 3.01, collect, &result),
              ALEA_ERR_INVALID_STATE);
    const double upper[] = {1,2,1};
    ASSERT_EQ(alea_mg_split_box(&box, 6, upper, direction, 0, 1, collect, &result),
              ALEA_ERR_INVALID_STATE);
    ASSERT_EQ(alea_mg_split_box(&box, SIZE_MAX, origin, direction, 1, 3, collect, &result),
              ALEA_ERR_OVERFLOW);
    alea_mg_refinement_box_t long_box = box;
    long_box.hi[0] = 0x1p60;
    ASSERT_EQ(alea_mg_split_box(&long_box, 6, origin, direction, 0, 0x1p60, collect, &result),
              ALEA_ERR_INVALID_STATE);
    ASSERT_EQ(result.count, 0);
}

TEST_MAIN()
