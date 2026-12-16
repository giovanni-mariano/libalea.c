// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_random_ray.h"
#include "rng/alea_rng.h"
#include "transport/random_ray_internal.h"
#include "util/alea_parallel.h"
#include <float.h>
#include <inttypes.h>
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
    const double* chords;
    uint64_t* offsets;
    reference_segment_t* segments;
    size_t count, capacity;
    bool replay, callback_reached;
} reference_tracks_t;

/* Preserve the original sampler and full-diameter trace as the reference. */
static void reference_chords(const alea_random_ray_options_t* options,
    double* origins, double* directions, double* chords) {
    const double pi = 3.14159265358979323846;
    for (size_t ray = 0; ray < options->ray_count; ++ray) {
        double points[2][3];
        for (size_t end = 0; end < 2; ++end) {
            double u, v;
            ASSERT_EQ(alea_rng_uniform53_at(ALEA_RNG_PHILOX4X32_10, options->seed,
                ALEA_RNG_DOMAIN_TRANSPORT_SOURCE_POSITION, ray, 2*end, &u), 0);
            ASSERT_EQ(alea_rng_uniform53_at(ALEA_RNG_PHILOX4X32_10, options->seed,
                ALEA_RNG_DOMAIN_TRANSPORT_SOURCE_POSITION, ray, 2*end+1, &v), 0);
            double z = 2*u - 1;
            double radial = sqrt(1 - z*z);
            points[end][0] = radial * cos(2*pi*v);
            points[end][1] = radial * sin(2*pi*v);
            points[end][2] = z;
        }
        double* d = directions + 3*ray;
        for (size_t axis = 0; axis < 3; ++axis) {
            origins[3*ray+axis] = options->center[axis] + options->radius * points[0][axis];
            d[axis] = points[1][axis] - points[0][axis];
        }
        double norm = hypot(hypot(d[0], d[1]), d[2]);
        chords[ray] = options->radius * norm;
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
    ref->callback_reached = true;
    const char* phase = ref->replay ? "replay" : "serial";
    const size_t rays = tracks->ray_count;
    if (rays != options->ray_count) {
        fprintf(stderr, "compare_tracks (%s): ray count expected %zu, got %zu\n",
                phase, options->ray_count, rays);
        return ALEA_ERR_INVALID_STATE;
    }
    if (memcmp(tracks->directions, ref->directions, 3*rays*sizeof(double))) {
        size_t i = 0;
        while (!memcmp(&tracks->directions[i], &ref->directions[i], sizeof(double))) ++i;
        fprintf(stderr, "compare_tracks (%s): ray %zu direction %c expected %a, got %a\n",
                phase, i/3, "xyz"[i%3], ref->directions[i], tracks->directions[i]);
        return ALEA_ERR_INVALID_STATE;
    }
    if (memcmp(tracks->offsets, ref->offsets, (rays+1)*sizeof(uint64_t))) {
        size_t i = 0;
        while (tracks->offsets[i] == ref->offsets[i]) ++i;
        fprintf(stderr, "compare_tracks (%s): ray %zu %s offset[%zu] expected %" PRIu64
                ", got %" PRIu64 "\n", phase, i ? i-1 : 0, i ? "end" : "start", i,
                ref->offsets[i], tracks->offsets[i]);
        return ALEA_ERR_INVALID_STATE;
    }
    const char* length_reference = ref->replay ? "serial" : "diameter reference";
    const double radius = options->radius;
    const double base_tolerance = 32*DBL_EPSILON*radius;
    for (size_t ray = 0; ray < rays; ++ray) {
        const size_t start = (size_t)ref->offsets[ray], end = (size_t)ref->offsets[ray+1];
        for (size_t i = start; i < end; ++i) {
            reference_segment_t* segment = &ref->segments[i];
            if (tracks->region_indices[i] != segment->region) {
                fprintf(stderr, "compare_tracks (%s): ray %zu segment %zu (flat index %zu) "
                        "region expected %zu, got %zu\n",
                        phase, ray, i-start, i, segment->region, tracks->region_indices[i]);
                return ALEA_ERR_INVALID_STATE;
            }
            const double* expected = ref->replay ? &segment->replay_length : &segment->length;
            double tolerance = base_tolerance;
            if (!ref->replay && i+1 == end) {
                /* The sphere exit root amplifies roundoff by 1/mu near grazing.
                 * Allow this only at the chord end, up to the coverage tolerance. */
                const double mu = ref->chords[ray] / (2*radius);
                tolerance = fmin(fmax(base_tolerance, 2*DBL_EPSILON*radius/mu), 1e-10*radius);
            }
            const bool mismatch = ref->replay
                ? memcmp(&tracks->lengths[i], expected, sizeof(double)) != 0
                : !(fabs(tracks->lengths[i] - *expected) <= tolerance);
            if (mismatch) {
                fprintf(stderr, "compare_tracks (%s): ray %zu segment %zu (flat index %zu, "
                        "region %zu) length expected %a cm (%s), got %a cm\n",
                        phase, ray, i-start, i, segment->region, *expected, length_reference,
                        tracks->lengths[i]);
                return ALEA_ERR_INVALID_STATE;
            }
            if (!ref->replay) segment->replay_length = tracks->lengths[i];
        }
    }
    return ALEA_OK;
}

typedef struct {
    alea_system_t* sys;
    const alea_mg_coupled_t* model;
    const alea_random_ray_problem_t* problem;
    const alea_random_ray_options_t* options;
    alea_rr_solve_fn inspect;
    void* context;
    alea_error_t error;
} serial_trace_t;

static int trace_on_caller(void* opaque, size_t worker, size_t begin, size_t end) {
    (void)worker;
    (void)begin;
    (void)end;
    serial_trace_t* run = opaque;
    /* A nested range uses the serial path regardless of the executor size. */
    run->error = alea_rr_with_tracks(run->sys, run->problem, run->options, NULL, run->model,
                                    run->inspect, run->context);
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
        .chords = chords,
        .offsets = calloc(sphere.ray_count+1, sizeof(*ref.offsets)),
        .segments = malloc(10*sphere.ray_count*sizeof(*ref.segments)),
        .capacity = 10*sphere.ray_count
    };
    ASSERT(ref.offsets && ref.segments);
    reference_chords(&sphere, origins, ref.directions, chords);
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

    serial_trace_t serial = {sys, model, &problem, &sphere, compare_tracks, &ref, ALEA_ERR_INVALID_STATE};
    ASSERT_EQ(alea_parallel_for(1, 1, 1, ALEA_PARALLEL_STATIC_BLOCK, trace_on_caller, &serial, NULL),
              ALEA_PARALLEL_OK);
    if (serial.error != ALEA_OK && !ref.callback_reached)
        fprintf(stderr, "compare_tracks (serial): callback not reached (%s)\n",
                alea_error_string(serial.error));
    ASSERT_EQ(serial.error, ALEA_OK);
    ref.replay = true;
    ref.callback_reached = false;
    const alea_error_t replay_error = alea_rr_with_tracks(sys, &problem, &sphere, NULL, model,
                                                        compare_tracks, &ref);
    if (replay_error != ALEA_OK && !ref.callback_reached)
        fprintf(stderr, "compare_tracks (replay): callback not reached (%s)\n",
                alea_error_string(replay_error));
    ASSERT_EQ(replay_error, ALEA_OK);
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

static double reference_impact(const double origin[3], const double direction[3],
                               const double center[3]) {
    const double x = origin[0]-center[0], y = origin[1]-center[1], z = origin[2]-center[2];
    const double dx = direction[0], dy = direction[1], dz = direction[2];
    const double cx = y*dz-z*dy, cy = z*dx-x*dz, cz = x*dy-y*dx;
    return sqrt(cx*cx + cy*cy + cz*cz);
}

typedef struct {
    const double *outer_origins, *focus_origins, *directions, *outer_lengths, *focus_lengths;
    double center[3], radius, volume[2];
    size_t targeted_count;
    uint64_t digest;
    bool replay;
} focused_reference_t;

static uint64_t hash_bytes(uint64_t hash, const void* data, size_t count) {
    const unsigned char* bytes = data;
    for (size_t i = 0; i < count; ++i) hash = (hash ^ bytes[i])*UINT64_C(1099511628211);
    return hash;
}

static alea_error_t compare_focused_tracks(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, const alea_random_ray_options_t* options, void* opaque) {
    (void)problem;
    focused_reference_t* ref = opaque;
    const size_t count = options->ray_count, uniform = count - ref->targeted_count;
    if (tracks->ray_count != count || !tracks->multipliers ||
        memcmp(tracks->directions, ref->directions, 3*count*sizeof(double)))
        return ALEA_ERR_INVALID_STATE;
    const double ratio = options->radius / ref->radius;
    const double weights[] = {(double)count / uniform,
                              (double)count / (uniform + ref->targeted_count*ratio*ratio)};
    const size_t segments = tracks->offsets[count];
    uint64_t digest = hash_bytes(0, tracks->offsets, (count+1)*sizeof(*tracks->offsets));
    digest = hash_bytes(digest, tracks->region_indices, segments*sizeof(*tracks->region_indices));
    digest = hash_bytes(digest, tracks->lengths, segments*sizeof(*tracks->lengths));
    digest = hash_bytes(digest, tracks->multipliers, count*sizeof(*tracks->multipliers));
    if (ref->replay) return digest == ref->digest ? ALEA_OK : ALEA_ERR_INVALID_STATE;
    ref->digest = digest;

    size_t uniform_hits = 0;
    for (size_t ray = 0; ray < count; ++ray) {
        const double* direction = ref->directions + 3*ray;
        const bool targeted = ray >= uniform;
        double outer_length = ref->outer_lengths[ray], focus_length = 0;
        if (targeted) {
            double b = reference_impact(ref->focus_origins + 3*ray, direction, options->center);
            outer_length = 2*sqrt((options->radius-b)*(options->radius+b));
            focus_length = ref->focus_lengths[ray];
        } else {
            double b = reference_impact(ref->outer_origins + 3*ray, direction, ref->center);
            if (b < ref->radius) {
                focus_length = 2*sqrt((ref->radius-b)*(ref->radius+b));
                ++uniform_hits;
            }
        }
        const double multiplier = tracks->multipliers[ray];
        if (!(fabs(multiplier - weights[focus_length > 0]) <= 4*DBL_EPSILON))
            return ALEA_ERR_INVALID_STATE;
        double measured[2] = {0};
        for (size_t j = tracks->offsets[ray]; j < tracks->offsets[ray+1]; ++j) {
            const size_t region = tracks->region_indices[j];
            if (region > 1) return ALEA_ERR_INVALID_STATE;
            measured[region] += tracks->lengths[j];
            ref->volume[region] += multiplier * tracks->lengths[j];
        }
        if (targeted && !(measured[0] > 0)) return ALEA_ERR_INVALID_STATE;
        if (!(fabs(measured[0] - focus_length) <= 2e-12 &&
              fabs(measured[0] + measured[1] - outer_length) <= 2e-12))
            return ALEA_ERR_INVALID_STATE;
    }
    if (uniform_hits == 0 || uniform_hits == uniform) return ALEA_ERR_INVALID_STATE;
    for (size_t region = 0; region < 2; ++region) ref->volume[region] *= tracks->weight;
    return ALEA_OK;
}

TEST(random_ray_focus_chords_weights_volumes_and_replay) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    double center[] = {1.17,1.9,3.1};
    const double radius = .43, fraction = .37;
    const int outer = alea_sphere_surface(sys, 1, 1, 2, 3, 1.25);
    const int inner = alea_sphere_surface(sys, 2, center[0], center[1], center[2], radius);
    ASSERT(outer >= 0 && inner >= 0);
    const alea_node_id_t ambient = alea_intersection(sys, alea_halfspace(sys, outer, -1),
                                                     alea_halfspace(sys, inner, 1));
    ASSERT_EQ(alea_add_cell(sys, 37, alea_halfspace(sys, inner, -1), ALEA_MATERIAL_VOID, 0, 0), 0);
    ASSERT_EQ(alea_add_cell(sys, 18, ambient, ALEA_MATERIAL_VOID, 0, 0), 1);
    const size_t vacuum[] = {SIZE_MAX, SIZE_MAX};
    alea_mg_coupled_t* model = NULL;
    ASSERT_EQ(alea_mg_coupled_create(1, 1, 0, NULL, 0, vacuum, 2, &model), ALEA_OK);
    ASSERT_EQ(alea_mg_coupled_set_ray_focus(model, center, radius, fraction), ALEA_OK);

    const size_t count = sphere.ray_count;
    double* storage = malloc(11*count*sizeof(*storage));
    ASSERT(storage);
    double *outer_o = storage, *focus_o = storage+3*count, *directions = storage+6*count;
    double *outer_l = storage+9*count, *focus_l = storage+10*count;
    reference_chords(&sphere, outer_o, directions, outer_l);
    alea_random_ray_options_t small = sphere;
    memcpy(small.center, center, sizeof(center));
    small.radius = radius;
    reference_chords(&small, focus_o, directions, focus_l);
    if (alea_test_current_failed) return;
    focused_reference_t ref = {
        .outer_origins = outer_o, .focus_origins = focus_o, .directions = directions,
        .outer_lengths = outer_l, .focus_lengths = focus_l, .center = {center[0],center[1],center[2]},
        .radius = radius, .targeted_count = (size_t)floor(count*fraction)
    };
    center[0] = NAN; /* The setter owns a copy. */
    ASSERT_EQ(alea_mg_coupled_set_ray_focus(model, center, radius, fraction), ALEA_ERR_INVALID_ARG);
    const double source[] = {1,0, 1,0};
    const alea_random_ray_problem_t problem = {
        .region_count = 2, .n_groups = 2, .materials = model->regions, .source = source
    };
    ASSERT_EQ(alea_rr_with_tracks(sys, &problem, &sphere, NULL, model, compare_focused_tracks, &ref),
              ALEA_OK);
    ref.replay = true;
    serial_trace_t serial = {sys, model, &problem, &sphere, compare_focused_tracks, &ref,
                             ALEA_ERR_INVALID_STATE};
    ASSERT_EQ(alea_parallel_for(1, 1, 1, ALEA_PARALLEL_STATIC_BLOCK, trace_on_caller, &serial, NULL),
              ALEA_PARALLEL_OK);
    ASSERT_EQ(serial.error, ALEA_OK);

    double flux[4], volume[2], multiplication;
    alea_random_ray_result_t result;
    ASSERT_EQ(alea_random_ray_coupled(sys, model, source, 0, &sphere, flux, volume,
        &result, &multiplication), ALEA_OK);
    ASSERT(result.converged);
    ASSERT_EQ(memcmp(volume, ref.volume, sizeof(volume)), 0);
    const double inner_volume = 4*acos(-1.0)*radius*radius*radius/3;
    const double outer_volume = 4*acos(-1.0)/3;
    ASSERT_NEAR(volume[0], inner_volume, .03*inner_volume);
    ASSERT_NEAR(volume[1], outer_volume - inner_volume, .04*outer_volume);
    ASSERT_NEAR(result.leakage, volume[0]+volume[1], 1e-12);
    ASSERT_NEAR(result.emission, result.leakage, 1e-12);
    free(storage);
    alea_mg_coupled_destroy(model);
    alea_destroy(sys);
}

static alea_error_t inspect_two_chord_weights(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, const alea_random_ray_options_t* options, void* opaque) {
    (void)problem;
    (void)options;
    const double* expected = opaque;
    if (!expected) return tracks->multipliers ? ALEA_ERR_INVALID_STATE : ALEA_OK;
    return tracks->multipliers && tracks->ray_count == 2 &&
           tracks->multipliers[0] == expected[0] && tracks->multipliers[1] == expected[1]
        ? ALEA_OK : ALEA_ERR_INVALID_STATE;
}

TEST(random_ray_focus_validation_clamping_and_reset) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    const int outer = alea_sphere_surface(sys, 1, 1, 2, 3, 1.25);
    ASSERT(outer >= 0);
    ASSERT_EQ(alea_add_cell(sys, 37, alea_halfspace(sys, outer, -1), ALEA_MATERIAL_VOID, 0, 0), 0);
    const size_t vacuum = SIZE_MAX;
    alea_mg_coupled_t* model = NULL;
    ASSERT_EQ(alea_mg_coupled_create(1, 1, 0, NULL, 0, &vacuum, 1, &model), ALEA_OK);
    ASSERT_EQ(alea_mg_coupled_set_ray_focus(NULL, NULL, 0, 0), ALEA_ERR_NULL_ARG);
    ASSERT_EQ(alea_mg_coupled_set_ray_focus(model, NULL, 1, .5), ALEA_ERR_INVALID_ARG);
    const double invalid[] = {-1, 0, INFINITY, NAN};
    for (size_t i = 0; i < sizeof(invalid)/sizeof(*invalid); ++i) {
        ASSERT_EQ(alea_mg_coupled_set_ray_focus(model, sphere.center, invalid[i], .5),
                  ALEA_ERR_INVALID_ARG);
        ASSERT_EQ(alea_mg_coupled_set_ray_focus(model, sphere.center, .5, invalid[i]),
                  ALEA_ERR_INVALID_ARG);
    }
    ASSERT_EQ(alea_mg_coupled_set_ray_focus(model, sphere.center, .5, 1), ALEA_ERR_INVALID_ARG);

    const double source[] = {1,0};
    const alea_random_ray_problem_t problem = {
        .region_count = 1, .n_groups = 2, .materials = model->regions, .source = source
    };
    alea_random_ray_options_t options = sphere;
    options.ray_count = 2;
    double expected[] = {2,0x1p-1063}; /* One ray in each stratum, representable subnormal area. */
    ASSERT_EQ(alea_rr_with_tracks(sys, &problem, &options, NULL, model, inspect_two_chord_weights, NULL),
              ALEA_OK);
    ASSERT_EQ(alea_mg_coupled_set_ray_focus(model, sphere.center, 0x1p-532, .01), ALEA_OK);
    ASSERT_EQ(alea_rr_with_tracks(sys, &problem, &options, NULL, model, inspect_two_chord_weights,
        expected), ALEA_OK);
    ASSERT_EQ(alea_mg_coupled_set_ray_focus(model, sphere.center, 0x1p-532, .99), ALEA_OK);
    ASSERT_EQ(alea_rr_with_tracks(sys, &problem, &options, NULL, model, inspect_two_chord_weights,
        expected), ALEA_OK);

    options.ray_count = 1;
    double flux[] = {9,9}, volume = 9, multiplication = 9;
    alea_random_ray_result_t result = {.converged = 1};
    ASSERT_EQ(alea_random_ray_coupled(sys, model, source, 0, &options, flux, &volume,
        &result, &multiplication), ALEA_ERR_INVALID_ARG);
    ASSERT(!result.converged && flux[0] == 0 && flux[1] == 0 && volume == 0 && multiplication == 0);

    options.ray_count = 2;
    ASSERT_EQ(alea_mg_coupled_set_ray_focus(model, sphere.center, 0x1p-600, .5), ALEA_OK);
    ASSERT_EQ(alea_rr_with_tracks(sys, &problem, &options, NULL, model, inspect_two_chord_weights,
        NULL), ALEA_ERR_INVALID_ARG);
    const double outside[] = {1.6,2,3};
    ASSERT_EQ(alea_mg_coupled_set_ray_focus(model, outside, .5, .5), ALEA_OK);
    ASSERT_EQ(alea_rr_with_tracks(sys, &problem, &options, NULL, model, inspect_two_chord_weights,
        NULL), ALEA_ERR_INVALID_ARG);

    ASSERT_EQ(alea_mg_coupled_set_ray_focus(model, NULL, 0, 0), ALEA_OK);
    ASSERT_EQ(alea_rr_with_tracks(sys, &problem, &options, NULL, model, inspect_two_chord_weights,
        NULL), ALEA_OK);
    alea_mg_coupled_destroy(model);
    alea_destroy(sys);
}

TEST_MAIN()
