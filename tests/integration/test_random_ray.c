// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_random_ray.h"
#include "rng/alea_rng.h"
#include "transport/random_ray_internal.h"
#include "util/alea_parallel.h"
#include <float.h>
#include <math.h>

static const alea_random_ray_options_t sphere = {
    .center = {1, 2, 3}, .radius = 1, .seed = 1234,
    .ray_count = 16384, .max_iterations = 100, .tolerance = 1e-12
};

TEST(random_ray_homogeneous_sphere) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    int surface = alea_sphere_surface(sys, 1, 1, 2, 3, 1);
    ASSERT(surface >= 0);
    int material = alea_add_material(sys, 1);
    ASSERT(material >= 0);
    ASSERT_EQ(alea_add_cell(sys, 37, alea_halfspace(sys, surface, -1),
                            material, -1, 0), 0);
    alea_random_ray_region_t region = {.source = 1};
    alea_random_ray_result_t result;
    double flux;
    ASSERT_EQ(alea_random_ray_forward(sys, &region, 1, &sphere, &flux, &result), ALEA_OK);
    ASSERT(result.converged);
    /* Unit sphere chords have density L/2 on [0,2]. The void average
     * is E[L^2]/(2 E[L]). Absolute rates also check the projected area. */
    ASSERT_NEAR(flux, 0.75, 0.012);
    ASSERT_NEAR(result.emission, 4*acos(-1.0)/3, 0.08);
    ASSERT_NEAR(result.leakage, result.emission, 1e-10);

    region.total = 1;
    region.scatter = 0.6;
    ASSERT_EQ(alea_random_ray_forward(sys, &region, 1, &sphere, &flux, &result), ALEA_OK);
    ASSERT(result.converged && result.iterations > 1);
    /* For the flat scattering source, average the track integral
     * L - 1 + exp(-L) and solve the scalar fixed point. */
    double response = 1 - 0.75 * (1 - (1 - 3*exp(-2.0))/2);
    ASSERT_NEAR(flux, response / (1 - 0.6*response), 0.015);
    ASSERT_NEAR(result.emission, result.leakage + result.absorption, 1e-10);
    double replay;
    ASSERT_EQ(alea_random_ray_forward(sys, &region, 1, &sphere, &replay, &result), ALEA_OK);
    ASSERT(replay == flux);
    alea_destroy(sys);
}

TEST(random_ray_source_and_absorber) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    int surface = alea_plane_surface(sys, 1, 1, 0, 0, -1);
    ASSERT(surface >= 0);
    int material = alea_add_material(sys, 1);
    ASSERT(material >= 0);
    ASSERT_EQ(alea_add_cell(sys, 71, alea_halfspace(sys, surface, -1),
                            ALEA_MATERIAL_VOID, 0, 0), 0);
    ASSERT_EQ(alea_add_cell(sys, 18, alea_halfspace(sys, surface, 1),
                            material, -1, 0), 1);
    alea_random_ray_region_t regions[] = {{.source = 2}, {.total = 1}};
    double flux[2];
    alea_random_ray_result_t result;
    ASSERT_EQ(alea_random_ray_forward(sys, regions, 2, &sphere, flux, &result), ALEA_OK);
    ASSERT(result.converged && flux[0] > flux[1] && flux[1] > 0);
    ASSERT_NEAR(result.emission, 4*acos(-1.0)/3, 0.12);
    ASSERT(result.absorption > 0 && result.leakage > 0);
    ASSERT_NEAR(result.emission, result.leakage + result.absorption, 1e-10);

    ASSERT_EQ(alea_surface_set_boundary(sys, 1, ALEA_BOUNDARY_REFLECTIVE), 0);
    ASSERT_EQ(alea_random_ray_forward(sys, regions, 2, &sphere, flux, &result),
              ALEA_ERR_UNSUPPORTED);
    ASSERT(!result.converged && flux[0] == 0 && flux[1] == 0);
    alea_destroy(sys);
}

typedef struct {
    size_t region;
    double length;
    double replay_length;
} reference_segment_t;

typedef struct {
    double* directions;
    uint64_t* offsets;
    reference_segment_t* segments;
    size_t count, capacity;
    bool replay;
} reference_tracks_t;

/* Preserve the original sampler and full-diameter trace as the reference. */
static void reference_chords(double* origins, double* directions, double* chords) {
    const double pi = 3.14159265358979323846;
    for (size_t ray = 0; ray < sphere.ray_count; ++ray) {
        double points[2][3];
        for (size_t end = 0; end < 2; ++end) {
            double u, v;
            ASSERT_EQ(alea_rng_uniform53_at(ALEA_RNG_PHILOX4X32_10, sphere.seed,
                ALEA_RNG_DOMAIN_TRANSPORT_SOURCE_POSITION, ray, 2*end, &u), 0);
            ASSERT_EQ(alea_rng_uniform53_at(ALEA_RNG_PHILOX4X32_10, sphere.seed,
                ALEA_RNG_DOMAIN_TRANSPORT_SOURCE_POSITION, ray, 2*end+1, &v), 0);
            double z = 2*u - 1;
            double radial = sqrt(1 - z*z);
            points[end][0] = radial * cos(2*pi*v);
            points[end][1] = radial * sin(2*pi*v);
            points[end][2] = z;
        }
        double* d = directions + 3*ray;
        for (size_t axis = 0; axis < 3; ++axis) {
            origins[3*ray+axis] = sphere.center[axis] + sphere.radius * points[0][axis];
            d[axis] = points[1][axis] - points[0][axis];
        }
        double norm = hypot(hypot(d[0], d[1]), d[2]);
        chords[ray] = sphere.radius * norm;
        for (size_t axis = 0; axis < 3; ++axis) d[axis] /= norm;
    }
}

static alea_error_t append_reference_segment(void* opaque, size_t region, double length) {
    reference_tracks_t* ref = opaque;
    if (ref->count == ref->capacity) return ALEA_ERR_OVERFLOW;
    ref->segments[ref->count++] = (reference_segment_t){.region = region, .length = length};
    return ALEA_OK;
}

static alea_error_t compare_tracks(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, const alea_random_ray_options_t* options, void* opaque) {
    (void)problem;
    reference_tracks_t* ref = opaque;
    if (tracks->ray_count != options->ray_count ||
        memcmp(tracks->directions, ref->directions, 3*tracks->ray_count*sizeof(double)) ||
        memcmp(tracks->offsets, ref->offsets, (tracks->ray_count+1)*sizeof(uint64_t)))
        return ALEA_ERR_INVALID_STATE;
    for (size_t i = 0; i < ref->count; ++i) {
        reference_segment_t* segment = &ref->segments[i];
        if (tracks->region_indices[i] != segment->region) return ALEA_ERR_INVALID_STATE;
        if (ref->replay) {
            if (memcmp(&tracks->lengths[i], &segment->replay_length, sizeof(double)))
                return ALEA_ERR_INVALID_STATE;
        } else {
            if (!(fabs(tracks->lengths[i] - segment->length) <= 32*DBL_EPSILON*sphere.radius))
                return ALEA_ERR_INVALID_STATE;
            segment->replay_length = tracks->lengths[i];
        }
    }
    return ALEA_OK;
}

typedef struct {
    alea_system_t* sys;
    const alea_mg_coupled_t* model;
    const alea_random_ray_problem_t* problem;
    reference_tracks_t* reference;
    alea_error_t error;
} serial_trace_t;

static int trace_on_caller(void* opaque, size_t worker, size_t begin, size_t end) {
    (void)worker;
    (void)begin;
    (void)end;
    serial_trace_t* run = opaque;
    /* A nested range uses the serial path regardless of the executor size. */
    run->error = alea_rr_with_tracks(run->sys, run->problem, &sphere, NULL, run->model,
                                    compare_tracks, run->reference);
    return 0;
}

TEST(random_ray_per_chord_limits_preserve_order_and_replay) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    const int outer = alea_sphere_surface(sys, 1, 1, 2, 3, 1);
    const int center = alea_plane_surface(sys, 2, 1, 0, 0, -1);
    ASSERT(outer >= 0 && center >= 0);
    const alea_node_id_t inside = alea_halfspace(sys, outer, -1);
    const alea_node_id_t left = alea_intersection(sys, inside, alea_halfspace(sys, center, -1));
    const alea_node_id_t right = alea_intersection(sys, inside, alea_halfspace(sys, center, 1));
    ASSERT_EQ(alea_add_cell(sys, 71, left, ALEA_MATERIAL_VOID, 0, 0), 0);
    ASSERT_EQ(alea_add_cell(sys, 18, right, ALEA_MATERIAL_VOID, 0, 0), 1);
    const size_t vacuum[] = {SIZE_MAX, SIZE_MAX};
    const alea_mg_source_mesh_t meshes[] = {{.cut_count = 1, .cuts = (double[]){2.2},
                                           .kind = ALEA_MG_MESH_Y}, {0}};
    const alea_mg_refinement_box_t boxes[] = {
        {.lo = {0,0,0}},
        {.lo = {1.1,1.5,2.4}, .hi = {1.7,2.6,3.6},
         .cut_count = {1,1,1}, .cuts = {(double[]){1.3}, (double[]){2.1}, (double[]){3.2}},
         .remainder = 1}
    };
    alea_mg_coupled_t* model = NULL;
    ASSERT_EQ(alea_mg_coupled_create_refined(1, 1, 0, NULL, 0, vacuum, meshes, boxes, 2, &model),
              ALEA_OK);
    const double source[22] = {0};
    const alea_random_ray_problem_t problem = {
        .region_count = 11, .n_groups = 2, .materials = model->regions, .source = source
    };

    double* origins = malloc(7*sphere.ray_count*sizeof(*origins));
    ASSERT(origins);
    double* chords = origins + 6*sphere.ray_count;
    reference_tracks_t ref = {
        .directions = origins + 3*sphere.ray_count,
        .offsets = calloc(sphere.ray_count+1, sizeof(*ref.offsets)),
        .segments = malloc(10*sphere.ray_count*sizeof(*ref.segments)),
        .capacity = 10*sphere.ray_count
    };
    ASSERT(ref.offsets && ref.segments);
    reference_chords(origins, ref.directions, chords);
    if (alea_test_current_failed) return;
    const alea_raycast_batch_options_t request = {.struct_size = sizeof(request), .projected_depth = -1};
    alea_raycast_batch_result_t* batch = alea_raycast_batch_result_create();
    ASSERT(batch);
    ASSERT_EQ(alea_raycast_hier_batch(sys, origins, ref.directions, sphere.ray_count,
        2*sphere.radius, &request, batch), 0);
    for (size_t ray = 0; ray < sphere.ray_count; ++ray) {
        ASSERT_EQ(alea_rr_trace_row(sys, model, batch, ray, origins+3*ray, ref.directions+3*ray,
            chords[ray], 1e-10*sphere.radius, append_reference_segment, &ref), ALEA_OK);
        ref.offsets[ray+1] = ref.count;
    }
    ASSERT(ref.count > 2*sphere.ray_count);
    alea_raycast_batch_result_destroy(batch);

    serial_trace_t serial = {sys, model, &problem, &ref, ALEA_ERR_INVALID_STATE};
    ASSERT_EQ(alea_parallel_for(1, 1, 1, ALEA_PARALLEL_STATIC_BLOCK, trace_on_caller, &serial, NULL),
              ALEA_PARALLEL_OK);
    ASSERT_EQ(serial.error, ALEA_OK);
    ref.replay = true;
    ASSERT_EQ(alea_rr_with_tracks(sys, &problem, &sphere, NULL, model, compare_tracks, &ref), ALEA_OK);
    free(ref.segments);
    free(ref.offsets);
    free(origins);
    alea_mg_coupled_destroy(model);
    alea_destroy(sys);
}

TEST(random_ray_rejects_uncovered_tracks_and_missed_bins) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    const int outer = alea_sphere_surface(sys, 1, 1, 2, 3, 1);
    ASSERT(outer >= 0);
    ASSERT_EQ(alea_add_cell(sys, 71, alea_halfspace(sys, outer, -1), ALEA_MATERIAL_VOID, 0, 0), 0);
    const size_t vacuum = SIZE_MAX;
    const double source[] = {1,0, 1,0};
    const alea_mg_source_mesh_t mesh = {0};
    const alea_mg_refinement_box_t boxes[] = {
        {.lo = {0,1.5,1}, .hi = {3,4,5}, .remainder = 0},
        {.lo = {-1,0,1}, .hi = {3,4,5}, .remainder = 1}
    };
    for (size_t i = 0; i < sizeof(boxes)/sizeof(*boxes); ++i) {
        alea_mg_coupled_t* model = NULL;
        ASSERT_EQ(alea_mg_coupled_create_refined(1, 1, 0, NULL, 0, &vacuum, &mesh,
            &boxes[i], 1, &model), ALEA_OK);
        alea_random_ray_result_t result = {.converged = 1};
        double flux[] = {9,9,9,9}, volumes[] = {9,9}, multiplication;
        ASSERT_EQ(alea_random_ray_coupled(sys, model, source, 0, &sphere,
            flux, volumes, &result, &multiplication), ALEA_ERR_INVALID_STATE);
        ASSERT(!result.converged && flux[0] == 0 && flux[1] == 0 && volumes[0] == 0);
        if (i == 1) ASSERT(flux[2] == 0 && flux[3] == 0 && volumes[1] == 0);
        alea_mg_coupled_destroy(model);
    }
    alea_destroy(sys);
}

TEST_MAIN()
