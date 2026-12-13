// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_diagnostics.h"
#include "transport/random_ray_internal.h"
#include "transport/aperture_quadrature.h"
#include "transport/replicate_stats.h"
#include "util/compat.h"
#include "../reference/tokamak_camera.h"

/* In this synthetic problem the plasma has no attenuation. The upper and
 * lower halves form independent source bases. The panel and collimator
 * allow a single conversion, leaving an independent collision integral. */
enum { layers = 6, strips = 2, bands = 6,
       max_refine = 2, cells = 2 + layers*strips*max_refine*max_refine,
       regions = 3500, /* room for the local boxes and the uniform study */
       entries = regions*CAM_BINS };
typedef struct {
    alea_system_t* sys;
    alea_mg_coupled_t* model;
    double volumes[regions], source[entries];
    size_t joint_region, count;
} camera_t;

static double edge(const double* edges, int index, int refine) {
    int i = index / refine;
    return index % refine ? (edges[i] + edges[i+1])/2 : edges[i];
}

/* Keep the D026 CSG intact. The accepted cone has transverse reach
 * disk_radius + (CAM_X - x)*tan(acos(CAM_MU)). Outside that reach the
 * metal cannot send a secondary directly to either aperture. */
typedef struct { double x[2], y[6], z[33]; } local_cuts_t;

static size_t local_box(int layer, int side, alea_mg_refinement_box_t* box,
                        local_cuts_t* cuts) {
    size_t ny = cam_local_ny(layer, side);
    if (!ny) return 1;
    size_t nx = cam_local_nx(layer, side);
    size_t nz = cam_local_nz(side);
    const double* y = side ? cam_side_y : cam_core_y;
    const double* z = side ? cam_side_z : cam_core_z;
    double lo = cam_x_edges[layer], hi = cam_x_edges[layer+1];
    for (size_t i = 1; i < nx; ++i) cuts->x[i-1] = lo + i*(hi-lo)/nx;
    for (size_t i = 1; i < ny; ++i) {
        cuts->y[ny-1-i] = -y[i];
        cuts->y[ny-2+i] = y[i];
    }
    for (size_t i = 0; i < nz; ++i) {
        cuts->z[nz-1-i] = -z[i];
        cuts->z[nz-1+i] = z[i];
    }
    *box = (alea_mg_refinement_box_t){
        .lo = {lo,-y[ny],-CAM_Z}, .hi = {hi,y[ny],CAM_Z},
        .cut_count = {nx-1,2*(ny-1),2*nz-1},
        .cuts = {cuts->x,cuts->y,cuts->z}, .remainder = side
    };
    return nx*(2*ny-1)*2*nz + side;
}

static void build_camera_mesh(camera_t* camera, int factor, int split_vacuum) {
    int local = factor == 0;
    ASSERT(!split_vacuum || factor == 1);
    int refine = local ? 1 : factor;
    ASSERT(refine == 1 || refine == 2);
    int nx = layers*refine, ny = strips*refine, nz = bands*refine;
    int cell_count = 2 + nx*ny;
    camera->joint_region = 3 + 2*refine*ny*nz;
    camera->count = 3 + nx*ny*nz;
    alea_system_t* sys = camera->sys = alea_create();
    ASSERT(sys);
    int torus = alea_torus_z_surface(sys, 1, 0, 0, 0, CAM_MAJOR, CAM_MINOR);
    int upper = alea_cylinder_x_surface(sys, 2, 0, CAM_OFFSET, CAM_BORE);
    int lower = alea_cylinder_x_surface(sys, 3, 0, -CAM_OFFSET, CAM_BORE);
    /* Extend the explicit exterior vacuum past chord launch points.
     * Transport clips tracks at CAM_BOUNDARY, including grazing chords. */
    int sphere = alea_sphere_surface(sys, 4, 0, 0, 0, CAM_BOUNDARY + 1);
    int strip[strips*max_refine];
    for (int j = 0; j < ny-1; ++j) {
        double y = refine == 2 && j == 0 ? CAM_BORE : edge(cam_y_edges, j+1, refine);
        strip[j] = alea_box_surface(sys, 30+j, CAM_INNER, CAM_OUTER, -y, y, -CAM_Z, CAM_Z);
        ASSERT(strip[j] >= 0);
    }
    int block = alea_box_surface(sys, 6, CAM_INNER, CAM_OUTER, -CAM_Y, CAM_Y, -CAM_Z, CAM_Z);
    ASSERT(torus >= 0 && upper >= 0 && lower >= 0 && sphere >= 0 && block >= 0);
    alea_node_id_t plasma = alea_halfspace(sys, torus, -1);
    alea_node_id_t outside_bores = alea_intersection(sys, alea_halfspace(sys, upper, 1),
                                                     alea_halfspace(sys, lower, 1));
    alea_node_id_t wall = alea_intersection(sys, alea_halfspace(sys, block, -1), outside_bores);
    alea_node_id_t rest = alea_intersection(sys, alea_halfspace(sys, sphere, -1),
        alea_complement(sys, alea_union(sys, plasma, wall)));
    ASSERT_EQ(alea_add_cell(sys, 1, plasma, ALEA_MATERIAL_VOID, 0, 0), 0);
    ASSERT_EQ(alea_add_cell(sys, 2, rest, ALEA_MATERIAL_VOID, 0, 0), 1);

    const double midplane = 0;
    double heights[bands*max_refine-1];
    for (int j = 1; j < nz; ++j) heights[j-1] = edge(cam_z_edges, j, refine);
    alea_mg_source_mesh_t mesh[cells] = {
        {.kind = ALEA_MG_MESH_Z, .cut_count = 1, .cuts = &midplane}
    };
    if (split_vacuum) {
        mesh[1] = (alea_mg_source_mesh_t){
            .kind = ALEA_MG_MESH_X, .cut_count = layers+1, .cuts = cam_x_edges
        };
        camera->joint_region += layers+1;
        camera->count += layers+1;
    }
    alea_mg_refinement_box_t boxes[cells] = {0};
    local_cuts_t cuts[cells];
    if (local) camera->count = 3;
    size_t map[cells] = {SIZE_MAX, SIZE_MAX};
    int material[] = {alea_add_material(sys, 1), alea_add_material(sys, 2)};
    ASSERT(material[0] >= 0 && material[1] >= 0);
    for (int l = 0; l < nx; ++l) {
        double x = edge(cam_x_edges, l, refine);
        int slab = alea_box_surface(sys, 10+l, x, edge(cam_x_edges, l+1, refine),
                                    -CAM_Y, CAM_Y, -CAM_Z, CAM_Z);
        ASSERT(slab >= 0);
        alea_node_id_t metal = alea_intersection(sys, alea_halfspace(sys, slab, -1), outside_bores);
        for (int side = 0; side < ny; ++side) {
            int cell = 2 + ny*l + side;
            int m = x >= CAM_JOINT;
            alea_node_id_t part = metal;
            if (side > 0) part = alea_intersection(sys, part, alea_halfspace(sys, strip[side-1], 1));
            if (side+1 < ny) part = alea_intersection(sys, part, alea_halfspace(sys, strip[side], -1));
            ASSERT_EQ(alea_add_cell(sys, 10+cell, part, material[m], -1, 0), cell);
            map[cell] = m;
            if (local) {
                if (l == 2 && !side) camera->joint_region = camera->count;
                camera->count += local_box(l, side, &boxes[cell], &cuts[cell]);
                ASSERT(camera->count <= regions);
                continue;
            }
            mesh[cell] = (alea_mg_source_mesh_t){
                .kind = ALEA_MG_MESH_Z, .cut_count = nz-1, .cuts = heights
            };
        }
    }

    const double zero = 0;
    double transfer[2][4] = {{0}}, prompt[2][2] = {{0}};
    alea_mg_coupled_material_t blocks[2];
    for (int m = 0; m < 2; ++m) {
        transfer[m][1] = cam_data[m].slow;
        prompt[m][0] = cam_data[m].gamma;
        blocks[m] = (alea_mg_coupled_material_t){
            .neutron = {cam_data[m].total, transfer[m]},
            .photon = {cam_data[m].total+2, &zero},
            .prompt_production = prompt[m], .prompt_transfer = prompt[m]
        };
    }
    if (local) {
        ASSERT_EQ(alea_mg_coupled_create_refined(2, 1, 0, blocks, 2, map, mesh, boxes,
                                                 cell_count, &camera->model), ALEA_OK);
    } else {
        ASSERT_EQ(alea_mg_coupled_create_meshed(2, 1, 0, blocks, 2, map, mesh,
                                               cell_count, &camera->model), ALEA_OK);
    }
    ASSERT_EQ(alea_mg_coupled_region_count(camera->model), camera->count);
    /* Passive regions use zero scoring volume. Only the two plasma
     * source columns are needed. Mesh bins run from negative z upward. */
    const double pi = acos(-1.0);
    camera->volumes[0] = camera->volumes[1] = pi*pi*CAM_MAJOR*CAM_MINOR*CAM_MINOR;
    camera->source[CAM_BINS + CAM_FAST] = 1/camera->volumes[1];
}

static void build_camera(camera_t* camera, int factor) {
    build_camera_mesh(camera, factor, 0);
}

static alea_aperture_t aperture(int channel, size_t q) {
    return (alea_aperture_t){{CAM_X,0,channel == CAM_UPPER ? CAM_OFFSET : -CAM_OFFSET},
        {-1,0,0}, CAM_DISK,CAM_MU, 3*q,8*q,24*q,32*q};
}

static void solve_camera(camera_t* camera, size_t rays, size_t repeats,
                         cam_reference_t* rr) {
    const alea_random_ray_options_t options = {
        .radius = CAM_BOUNDARY, .seed = 9001, .ray_count = rays,
        .max_iterations = 8, .tolerance = 1e-11
    };
    double reflected[CAM_CHANNELS];
    for (int channel = 0; channel < CAM_CHANNELS; ++channel) {
        double response[CAM_BINS] = {0};
        const alea_coupled_detector_t detector = {
            .aperture = aperture(channel, 1),
            .max_distance = CAM_FLIGHT, .volumes = camera->volumes, .response = response
        };
        /* Fast and slow counts separate exactly into direct and collided
         * components. A second energy bin isolates secondary photons. */
        for (int gamma = 0; gamma <= 1; ++gamma) {
            response[CAM_FAST] = response[CAM_SLOW] = !gamma;
            response[CAM_GAMMA] = gamma;
            double direct[entries];
            alea_rr_estimate_t row[entries], contribution[entries];
            alea_detector_replicates_t result;
            alea_error_t err = alea_detector_response_replicates(camera->sys, camera->model,
                &detector, camera->source, &options, repeats, direct, row, contribution, NULL, &result);
            ASSERT_EQ(err, ALEA_OK);
            ASSERT_EQ(result.completed, repeats);
            const size_t j = CAM_BINS + CAM_FAST;
            ASSERT_NEAR(result.rate.mean, direct[j]+row[j].mean, 1e-13);
            ASSERT_NEAR(result.rate.standard_error, row[j].standard_error, 1e-13);
            ASSERT(row[j].mean > 0 && row[j].standard_error > 0);
            if (gamma) ASSERT(direct[j] == 0);
            else {
                rr->bin[channel][CAM_FAST] = (cam_estimate_t){direct[j], 0};
                reflected[channel] = direct[CAM_FAST];
            }
            double panel = 0, collimator = 0;
            for (size_t r = 3; r < camera->count; ++r) {
                double c = contribution[CAM_BINS*r + (gamma ? CAM_GAMMA : CAM_SLOW)].mean;
                if (r < camera->joint_region) panel += c;
                else collimator += c;
            }
            ASSERT(panel > 0 && collimator > 0);
            rr->bin[channel][gamma ? CAM_GAMMA : CAM_SLOW] =
                (cam_estimate_t){row[j].mean, row[j].standard_error};
        }
    }
    /* Mirror symmetry exchanges both source halves and both views. */
    ASSERT_NEAR(reflected[CAM_LOWER], rr->bin[CAM_UPPER][CAM_FAST].mean, 1e-13);
    ASSERT_NEAR(reflected[CAM_UPPER], rr->bin[CAM_LOWER][CAM_FAST].mean, 1e-13);
}

/* A secondary has only one flight. Integrate the detector importance
 * along that flight once, then fold any sampled fast flux into both bins. */
typedef struct { double value[CAM_BINS][regions]; } weights_t;
typedef struct {
    const camera_t* camera;
    weights_t* weights;
    double current[CAM_BINS];
} flight_t;

static alea_error_t score_segment(void* ctx, size_t region, double length) {
    flight_t* f = ctx;
    for (int b = 0; b < CAM_BINS; ++b) {
        if (region < 3) {
            if (region == 1 && b == CAM_FAST)
                f->weights->value[b][region] += f->current[b]*length*f->camera->source[CAM_BINS];
            continue;
        }
        const cam_material_t* m = &cam_data[region >= f->camera->joint_region];
        double removed = f->current[b]*(-expm1(-m->total[b]*length));
        f->current[b] -= removed;
        if (b != CAM_FAST)
            f->weights->value[b][region] += removed/m->total[b]*(b == CAM_SLOW ? m->slow : m->gamma);
    }
    return ALEA_OK;
}

static void integrate_weights(const camera_t* cam, int channel, int q, weights_t* weights) {
    alea_aperture_t disk = aperture(channel, q);
    alea_aperture_rule_t rule;
    ASSERT_EQ(alea_aperture_rule_init(&disk, &rule), ALEA_OK);
    alea_raycast_batch_result_t* batch = alea_raycast_batch_result_create();
    ASSERT(batch);
    const alea_raycast_batch_options_t request = {
        .struct_size = sizeof(request), .projected_depth = -1
    };
    enum { chunk = 1024 };
    double xyz[3*chunk], dir[3*chunk], area[chunk];
    for (size_t first = 0; first < rule.ray_count; first += chunk) {
        size_t n = rule.ray_count - first;
        if (n > chunk) n = chunk;
        for (size_t i = 0; i < n; ++i)
            area[i] = alea_aperture_ray(&rule, first+i, xyz+3*i, dir+3*i);
        ASSERT_EQ(alea_raycast_hier_batch(cam->sys, xyz, dir, n, CAM_FLIGHT, &request, batch), 0);
        for (size_t i = 0; i < n; ++i) {
            flight_t f = {cam, weights, {area[i],area[i],area[i]}};
            ASSERT_EQ(alea_rr_trace_row(cam->sys, cam->model, batch, i, xyz+3*i, dir+3*i,
                CAM_FLIGHT, 1e-10*CAM_FLIGHT, score_segment, &f), ALEA_OK);
        }
    }
    alea_raycast_batch_result_destroy(batch);
}

typedef alea_rr_estimate_t camera_rates_t[CAM_CHANNELS][CAM_BINS];

static void sample_camera(const camera_t* camera, size_t chords, uint64_t seed,
                          const weights_t w[][CAM_CHANNELS], int rules,
                          size_t sample, camera_rates_t* rates) {
    const alea_random_ray_options_t options = {
        .radius = CAM_BOUNDARY, .seed = seed, .ray_count = chords,
        .max_iterations = 8, .tolerance = 1e-11
    };
    double flux[entries], volumes[regions], production;
    alea_random_ray_result_t report;
    ASSERT_EQ(alea_random_ray_coupled(camera->sys, camera->model, camera->source,
        0, &options, flux, volumes, &report, &production), ALEA_OK);
    ASSERT(report.converged);
    for (int q = 0; q < rules; ++q)
        for (int c = 0; c < CAM_CHANNELS; ++c)
            for (int b = 0; b < CAM_BINS; ++b) {
                const double* coeff = w[q][c].value[b];
                double rate = coeff[1];
                for (size_t r = 3; r < camera->count; ++r)
                    rate += flux[CAM_BINS*r]*coeff[r];
                ASSERT_EQ(alea_rr_update_estimate(&rates[q][c][b], sample, rate), ALEA_OK);
            }
}

static void study_mesh(const camera_t* camera, int refine, const cam_reference_t* baseline,
                       int extended, int full) {
    weights_t w[2][CAM_CHANNELS] = {0};
    for (int q = 0; q <= full; ++q)
        for (int c = 0; c < CAM_CHANNELS; ++c) {
            integrate_weights(camera, c, q+1, &w[q][c]);
            if (alea_test_current_failed) return;
        }
    /* The first five seeds pair all settings. Use a disjoint series for the repeat check. */
    const size_t counts[] = {32768, 131072, 262144, 262144};
    for (size_t k = 0; k < 4; ++k) {
        if (!full && k != (extended ? 2u : 0u)) continue;
        if (refine > 1 && k != 2) continue;
        alea_rr_estimate_t rates[2][CAM_CHANNELS][CAM_BINS] = {0};
        size_t repeats = k == 3 ? 16 : (full || extended ? 5 : 4);
        uint64_t seed = k == 3 ? 9101 : 9001;
        for (size_t i = 0; i < repeats; ++i) {
            sample_camera(camera, counts[k], seed+i, w, full+1, i+1, rates);
            if (alea_test_current_failed) return;
        }
        for (int q = 0; q <= full; ++q)
            for (int c = 0; c < CAM_CHANNELS; ++c)
                for (int b = 0; b < CAM_BINS; ++b) {
                    alea_rr_estimate_t x = rates[q][c][b];
                    ASSERT(isfinite(x.mean) && x.mean > 0);
                    if (baseline && !q && k == (extended ? 2u : 0u)) {
                        cam_estimate_t original = baseline->bin[c][b];
                        ASSERT_NEAR(x.mean, original.mean, 1e-13);
                        ASSERT_NEAR(x.standard_error, original.se, 1e-13);
                    }
                    if (full)
                        printf("\nRR,%d,%zu,%d,%zu,%d,%d,%.12g,%.12g", refine, counts[k],
                               q+1, repeats, c, b, x.mean*1e6, x.standard_error*1e6);
                }
        fflush(stdout);
    }
}

static void study_projection(void) {
    for (unsigned f = 1; f <= 8; f *= 2) {
        cam_projection_t p;
        ASSERT_EQ(cam_projection(1000000, 911, f, &p), 0);
        for (int part = 0; part < CAM_PARTS; ++part)
            for (int c = 0; c < CAM_CHANNELS; ++c)
                for (int b = CAM_SLOW; b < CAM_BINS; ++b) {
                    cam_estimate_t x = p.point[part].bin[c][b];
                    cam_estimate_t y = p.projected[part].bin[c][b];
                    cam_estimate_t d = p.delta[part].bin[c][b];
                    ASSERT_NEAR(y.mean - x.mean, d.mean, 1e-17);
                    printf("\nMC,%u,%d,%d,%d,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g",
                        f, part, c, b, x.mean*1e6, x.se*1e6, y.mean*1e6, y.se*1e6,
                        d.mean*1e6, d.se*1e6);
                }
        fflush(stdout);
    }
}

TEST(tokamak_camera) {
    const char* mode = getenv("ALEA_CAMERA_EXTENDED");
    int extended = mode && strcmp(mode, "1") == 0;
    camera_t camera = {0};
    build_camera(&camera, 1);
    if (alea_test_current_failed) return;
    cam_reference_t rr = {0}, mc;
    solve_camera(&camera, extended ? 262144 : 32768, extended ? 5 : 4, &rr);
    if (!alea_test_current_failed) study_mesh(&camera, 1, &rr, extended, 0);
    alea_mg_coupled_destroy(camera.model);
    alea_destroy(camera.sys);
    if (alea_test_current_failed) return;
    ASSERT_EQ(cam_reference(1000000, 911, &mc), 0);
    const char* names[] = {"direct n", "slow n", "gamma"};
    printf("\n    Counts per emitted neutron, mean +/- one standard error\n");
    for (int c = 0; c < CAM_CHANNELS; ++c) {
        for (int b = 0; b < CAM_BINS; ++b) {
            cam_estimate_t r = rr.bin[c][b], m = mc.bin[c][b];
            printf("    %s %-8s  RR %.7g +/- %.3g   MC %.7g +/- %.3g\n",
                   c == CAM_UPPER ? "upper" : "lower", names[b], r.mean, r.se, m.mean, m.se);
            ASSERT(isfinite(m.mean) && m.mean > 0 && m.se > 0 && m.se < .01*m.mean);
            ASSERT(isfinite(r.mean) && r.mean > 0 && r.se >= 0);
            /* Regression thresholds for this synthetic geometry. Aperture
             * quadrature affects all bins. The converted sources additionally
             * use a piecewise constant approximation in the two solids. */
            double allowance = b == CAM_FAST ? .03 : .15;
            ASSERT(r.se < (extended ? .10 : .30)*m.mean);
            ASSERT_NEAR(r.mean, m.mean, allowance*m.mean + 4*hypot(r.se, m.se));
        }
    }
    const double ratio = rr.bin[CAM_LOWER][CAM_FAST].mean / rr.bin[CAM_UPPER][CAM_FAST].mean;
    const double reference = mc.bin[CAM_LOWER][CAM_FAST].mean / mc.bin[CAM_UPPER][CAM_FAST].mean;
    printf("    Direct lower/upper ratio  RR %.6f   MC %.6f\n", ratio, reference);
    ASSERT(ratio > 0 && ratio < 1);
    ASSERT_NEAR(ratio, reference, .03*reference);
}

TEST(camera_convergence) {
    const char* mode = getenv("ALEA_CAMERA_STUDY");
    int full = mode && strcmp(mode, "1") == 0;
    if (full) {
        study_projection();
        if (alea_test_current_failed) return;
    }
    for (int refine = full ? 1 : 2; refine <= 2; ++refine) {
        camera_t camera = {0};
        build_camera(&camera, refine);
        if (alea_test_current_failed) return;
        /* Exercise the finer geometry in routine tests with one aperture
         * integration. The full chord study is opt-in. */
        if (full) study_mesh(&camera, refine, NULL, 0, 1);
        else {
            weights_t w = {0};
            integrate_weights(&camera, CAM_UPPER, 1, &w);
            ASSERT_NEAR(w.value[CAM_FAST][1], 3.2127374e-5, 1e-11);
        }
        alea_mg_coupled_destroy(camera.model);
        alea_destroy(camera.sys);
        if (alea_test_current_failed) return;
    }
    if (full) printf("\n");
}

/* Enclose the accepted part of both views in one sphere. Use a single
 * proposal for all response bins, leaving 20% of draws global. */
static void focus_camera(camera_t* camera) {
    const double center[] = {5.3, 0, 0};
    const double radius = 1.6;
    const double slope = sqrt(1-CAM_MU*CAM_MU)/CAM_MU;
    /* The squared distance bound is convex along x. */
    for (int i = 0; i < 2; ++i) {
        double x = i ? CAM_OUTER : CAM_INNER;
        double reach = CAM_OFFSET + CAM_DISK + (CAM_X-x)*slope;
        ASSERT(hypot(x-center[0], reach) < radius);
    }
    ASSERT_EQ(alea_mg_coupled_set_ray_focus(camera->model, center, radius, .8), ALEA_OK);
}

/* Compare D030 with the same seven cuts in an independent solve. The
 * vacuum (including both bores) is now one unsplit transport region.
 * Scattering regions and random rays are unchanged. */
static void check_camera_planes(const alea_coupled_detector_t* reference,
    const alea_random_ray_options_t* options, const alea_detector_result_t* expected,
    const alea_contributon_crossing_t* faces, int surface_count) {
    camera_t camera = {0};
    build_camera(&camera, 1);
    if (alea_test_current_failed) return;
    focus_camera(&camera);
    if (alea_test_current_failed) return;
    enum { upper = layers+1, lower, tilted, interior, count, ng = CAM_BINS,
           entries_per_set = ng*(3+layers*strips*bands)*ng };
    alea_contributon_plane_t planes[count] = {
        [upper] = {{CAM_JOINT,0,CAM_OFFSET}, {1,0,0}, CAM_BORE},
        [lower] = {{CAM_JOINT,0,-CAM_OFFSET}, {1,0,0}, CAM_BORE},
        /* Separates plasma and aperture without intersecting the metal. */
        [tilted] = {{4.25,0,0}, {10,0,1}, 0},
        /* Cuts the first collimator layer in half. */
        [interior] = {{5.1875,0,0}, {1,0,0}, 0}
    };
    for (int p = 0; p <= layers; ++p)
        planes[p] = (alea_contributon_plane_t){{cam_x_edges[p],0,0}, {1,0,0}, 0};
    alea_coupled_detector_t detectors[ng];
    for (int d = 0; d < ng; ++d) {
        detectors[d] = reference[d];
        detectors[d].volumes = camera.volumes;
    }
    ASSERT_EQ(ng*camera.count*ng, entries_per_set);
    double direct[entries_per_set], scattered[entries_per_set];
    alea_contributon_crossing_t hits[ng*count*ng];
    alea_detector_result_t results[ng];
    ASSERT_EQ(alea_detector_response_planes(camera.sys, camera.model, detectors, ng,
        camera.source, options, direct, scattered, NULL, results, NULL, planes, count, hits), ALEA_OK);
    for (int d = 0; d < ng; ++d) {
        double rate = results[d].rate;
        ASSERT(results[d].forward.converged && results[d].adjoint.converged);
        ASSERT(isfinite(rate) && rate > 0);
        ASSERT_NEAR(rate, expected[d].rate, rate*1e-10);
        double net[count] = {0};
        for (int p = 0; p < count; ++p) {
            for (int g = 0; g < ng; ++g) {
                alea_contributon_crossing_t hit = hits[(d*count+p)*ng+g];
                ASSERT(isfinite(hit.positive) && isfinite(hit.negative));
                net[p] += hit.positive-hit.negative;
                if (p <= layers) {
                    alea_contributon_crossing_t ref = faces[(d*surface_count+p)*ng+g];
                    ASSERT_NEAR(hit.positive, ref.positive, rate*1e-10);
                    ASSERT_NEAR(hit.negative, ref.negative, rate*1e-10);
                }
            }
        }
        ASSERT_NEAR(net[tilted], rate, rate*1e-10);
        /* The fast bin has no in-scattering. Its current must also
         * balance inside a material layer with attenuation. */
        if (d == CAM_FAST) {
            ASSERT_NEAR(net[interior], rate, rate*1e-10);
            /* The upper aperture cone fits inside the block at x = 5
             * and cannot reach the lower bore. The reference vacuum
             * patch at this plane is the first one after the full cuts. */
            ASSERT_NEAR(net[lower], 0, rate*1e-10);
            alea_contributon_crossing_t vac = faces[(d*surface_count+layers+1)*ng+CAM_FAST];
            ASSERT_NEAR(net[upper], vac.positive-vac.negative, rate*1e-10);
        }
        ASSERT(net[upper] > 0 && net[upper] < rate);
        printf("\n    Upper bin %d, bore %.3f%%, interior balance %.3f%%\n",
               d, 100*net[upper]/rate, 100*net[interior]/rate);
    }
    alea_mg_coupled_destroy(camera.model);
    alea_destroy(camera.sys);
}

/* Each coarse layer midpoint becomes a material boundary on the
 * refined mesh. Keep the scoring planes fixed between the two runs. */
static void study_camera_planes(void) {
    enum { cuts = 4*layers+1, count = cuts+2 };
    alea_contributon_plane_t planes[count];
    for (int p = 0; p < cuts; ++p) {
        int layer = p/4;
        double x = cam_x_edges[layer];
        if (p%4) x += .25*(p%4)*(cam_x_edges[layer+1]-x);
        planes[p] = (alea_contributon_plane_t){{x,0,0}, {1,0,0}, 0};
    }
    planes[cuts] = (alea_contributon_plane_t){{CAM_JOINT,0,CAM_OFFSET}, {1,0,0}, CAM_BORE};
    planes[cuts+1] = (alea_contributon_plane_t){{CAM_JOINT,0,-CAM_OFFSET}, {1,0,0}, CAM_BORE};
    for (int refine = 1; refine <= 2; ++refine) {
        camera_t camera = {0};
        build_camera(&camera, refine);
        if (alea_test_current_failed) return;
        focus_camera(&camera);
        if (alea_test_current_failed) return;
        const double response[] = {0,0,1};
        const alea_coupled_detector_t detector = {
            .aperture = aperture(CAM_UPPER, 1), .max_distance = CAM_FLIGHT,
            .volumes = camera.volumes, .response = response
        };
        double direct[entries], scattered[entries];
        alea_contributon_crossing_t hits[count*CAM_BINS];
        alea_rr_estimate_t rates[count] = {0};
        for (size_t k = 0; k < 8; ++k) {
            const alea_random_ray_options_t options = {
                .radius = CAM_BOUNDARY, .seed = 9401+k, .ray_count = 65536,
                .max_iterations = 8, .tolerance = 1e-11
            };
            alea_detector_result_t result;
            ASSERT_EQ(alea_detector_response_planes(camera.sys, camera.model, &detector,
                1, camera.source, &options, direct, scattered, NULL, &result, NULL,
                planes, count, hits), ALEA_OK);
            ASSERT(result.forward.converged && result.adjoint.converged && result.rate > 0);
            for (int p = 0; p < count; ++p) {
                double net = 0;
                for (int g = 0; g < CAM_BINS; ++g) {
                    const alea_contributon_crossing_t hit = hits[p*CAM_BINS+g];
                    net += hit.positive-hit.negative;
                }
                if (p < cuts && p % (4/refine) == 0)
                    ASSERT_NEAR(net, result.rate, 1e-10*result.rate);
                ASSERT_EQ(alea_rr_update_estimate(&rates[p], k+1, 100*net/result.rate), ALEA_OK);
            }
        }
        printf("\n    Mesh %d, upper photon response, mean percent and standard error\n", refine);
        for (int p = 0; p < count; ++p)
            printf("    %-10s x=%7.5f  %9.5f +/- %.5f\n",
                   p < cuts ? "plane" : p == cuts ? "upper bore" : "lower bore",
                   planes[p].center[0], rates[p].mean, rates[p].standard_error);
        alea_mg_coupled_destroy(camera.model);
        alea_destroy(camera.sys);
    }
}

/* Each x plane separates the entire source from the aperture. The vacuum
 * mesh continues the material interfaces through the bores and exterior.
 * Only fast neutrons leave the plasma, even for the photon detector. */
TEST(camera_contributon_balance) {
    const char* mode = getenv("ALEA_CAMERA_CURRENTS");
    if (mode && strcmp(mode, "planes") == 0) {
        study_camera_planes();
        return;
    }
    camera_t camera = {0};
    build_camera_mesh(&camera, 1, 1);
    if (alea_test_current_failed) return;
    focus_camera(&camera);
    if (alea_test_current_failed) return;
    enum { planes = layers+1, vacuum = planes, metal, plasma, surfaces,
           solid = 2+planes+1, nr = solid+layers*strips*bands, ng = CAM_BINS,
           size = ng*nr*ng };
    ASSERT_EQ(camera.count, nr);
    signed char sides[surfaces*nr] = {0};
    for (int r = 0; r < nr; ++r) {
        /* x slab 0 is upstream, 1..6 inside the panel and collimator. */
        int slab = r < 2 ? 0 : r < solid ? r-2 : 1+(r-solid)/(strips*bands);
        for (int p = 0; p < planes; ++p)
            sides[p*nr+r] = slab > p ? 1 : -1;
        sides[plasma*nr+r] = r < 2 ? -1 : 1;
        /* Partition the x = 5 cm interface by material on both sides. */
        if (r >= 2) sides[(r < solid ? vacuum : metal)*nr+r] = sides[2*nr+r];
    }
    const double response[ng][ng] = {{1,0,0},{0,1,0},{0,0,1}};
    alea_coupled_detector_t detectors[ng];
    for (int d = 0; d < ng; ++d)
        detectors[d] = (alea_coupled_detector_t){
            .aperture = aperture(CAM_UPPER, 1), .max_distance = CAM_FLIGHT,
            .volumes = camera.volumes, .response = response[d]
        };
    double direct[size], scattered[size], scalar[size], current[3*size];
    alea_detector_result_t results[ng];
    alea_contributon_crossing_t crossed[ng*surfaces*ng];
    const alea_contributon_tallies_t tallies = {
        .current = current, .surface_count = surfaces, .sides = sides, .crossings = crossed
    };
    alea_random_ray_options_t options = {
        .radius = CAM_BOUNDARY, .seed = 9401, .ray_count = 8192,
        .max_iterations = 8, .tolerance = 1e-11
    };
    const int study = mode && strcmp(mode, "1") == 0;
    if (study) options.ray_count = 65536;
    for (int k = 0; k < (study ? 16 : 1); ++k, ++options.seed) {
        ASSERT_EQ(alea_detector_response_currents(camera.sys, camera.model, detectors, ng,
            camera.source, &options, direct, scattered, scalar, results, NULL, &tallies), ALEA_OK);
        for (int d = 0; d < ng; ++d) {
            const double rate = results[d].rate;
            ASSERT(results[d].forward.converged && results[d].adjoint.converged);
            ASSERT(isfinite(rate) && rate > 0);
            double net[surfaces] = {0};
            for (int p = 0; p < surfaces; ++p) {
                for (int g = 0; g < ng; ++g) {
                    const alea_contributon_crossing_t c = crossed[(d*surfaces+p)*ng+g];
                    ASSERT(isfinite(c.positive) && c.positive >= 0);
                    ASSERT(isfinite(c.negative) && c.negative >= 0);
                    const double value = c.positive-c.negative;
                    net[p] += value;
                    if (p == plasma || p == 0)
                        ASSERT_NEAR(value, g == CAM_FAST ? rate : 0, rate*1e-10);
                    if (p == layers)
                        ASSERT_NEAR(value, g == d ? rate : 0, rate*1e-10);
                    if (study && d == CAM_GAMMA)
                        printf("\nface,%d,%d,%d,%.16g,%.16g,%.16g\n",
                               k, p, g, c.positive, c.negative, rate);
                }
                if (p < planes || p == plasma) ASSERT_NEAR(net[p], rate, rate*1e-10);
            }
            ASSERT_NEAR(net[vacuum]+net[metal], rate, rate*1e-10);
            ASSERT(net[vacuum] > 0 && net[metal] > 0);
            for (int r = 0; r < nr; ++r) {
                double fast_x = 0;
                for (int g = 0; g < ng; ++g) {
                    int i = (d*nr+r)*ng+g;
                    const double* j = current+3*i;
                    double norm = hypot(hypot(j[0], j[1]), j[2]);
                    ASSERT(isfinite(norm) && norm <= scalar[i]*(1+1e-10));
                    if (d == CAM_FAST) {
                        ASSERT(j[0] >= CAM_MU*scalar[i]*(1-1e-10));
                        fast_x += j[0];
                    }
                    if (study && d == CAM_GAMMA && r >= solid)
                        printf("\nvector,%d,%d,%d,%.16g,%.16g,%.16g\n",
                               k, r-solid, g, j[0], j[1], j[2]);
                }
                if (d == CAM_FAST && r == 2+planes)
                    ASSERT_NEAR(fast_x, rate*(CAM_X-CAM_OUTER), rate*1e-10);
            }
            if (!study)
                printf("\n    Upper bin %d at x=5 cm, vacuum %.3f%%, metal %.3f%%\n",
                       d, 100*net[vacuum]/rate, 100*net[metal]/rate);
        }
        if (!study) check_camera_planes(detectors, &options, results, crossed, surfaces);
    }
    alea_mg_coupled_destroy(camera.model);
    alea_destroy(camera.sys);
}

TEST(camera_focused_green_row) {
    /* Compare a replicated adjoint Green row with a direct forward fold
     * on the same weighted chords. Use the small mesh in routine tests. */
    camera_t camera = {0};
    build_camera(&camera, 1);
    if (alea_test_current_failed) return;
    focus_camera(&camera);
    if (alea_test_current_failed) return;
    const double response[CAM_BINS] = {0,0,1};
    const alea_coupled_detector_t detector = {
        .aperture = aperture(CAM_UPPER, 1), .max_distance = CAM_FLIGHT,
        .volumes = camera.volumes, .response = response
    };
    alea_random_ray_options_t options = {
        .radius = CAM_BOUNDARY, .seed = 9401, .ray_count = 8192,
        .max_iterations = 8, .tolerance = 1e-11
    };
    double direct[entries];
    alea_rr_estimate_t row[entries], contribution[entries];
    alea_detector_replicates_t result;
    ASSERT_EQ(alea_detector_response_replicates(camera.sys, camera.model, &detector,
        camera.source, &options, 2, direct, row, contribution, NULL, &result), ALEA_OK);
    ASSERT_EQ(result.completed, 2);
    weights_t w[CAM_CHANNELS] = {0};
    integrate_weights(&camera, CAM_UPPER, 1, &w[CAM_UPPER]);
    if (alea_test_current_failed) return;
    camera_rates_t rates = {0};
    for (size_t i = 0; i < 2; ++i) {
        sample_camera(&camera, options.ray_count, options.seed+i, &w, 1, i+1, &rates);
        if (alea_test_current_failed) return;
    }
    const alea_rr_estimate_t folded = rates[CAM_UPPER][CAM_GAMMA];
    ASSERT(folded.mean > 0 && folded.standard_error > 0);
    ASSERT_NEAR(result.rate.mean, folded.mean, 1e-13);
    ASSERT_NEAR(result.rate.standard_error, folded.standard_error, 1e-13);
    alea_mg_coupled_destroy(camera.model);
    alea_destroy(camera.sys);
}

/* Build the response matrix before choosing either plasma profile.
 * The two profiles put different fractions of unit emission in z > 0. */
TEST(camera_reuse_adjoint_rows_for_two_plasma_profiles) {
    camera_t camera = {0};
    build_camera(&camera, 1);
    if (alea_test_current_failed) return;
    focus_camera(&camera);
    if (alea_test_current_failed) return;

    enum { tallies = 2*CAM_CHANNELS, stride = (3 + layers*strips*bands)*CAM_BINS };
    ASSERT_EQ(camera.count*CAM_BINS, stride);
    const double response[2][CAM_BINS] = {{1,1,0}, {0,0,1}};
    alea_coupled_detector_t detectors[tallies];
    for (int i = 0; i < tallies; ++i) {
        alea_aperture_t disk = aperture(i/2, 1);
        disk.radial_bins = 2;
        disk.disk_azimuths = 4;
        disk.cosine_bins = 8;
        disk.direction_azimuths = 12;
        detectors[i] = (alea_coupled_detector_t){
            .aperture = disk, .max_distance = CAM_FLIGHT,
            .volumes = camera.volumes, .response = response[i%2]
        };
    }
    enum { samples = 2, profiles = 2, rows = tallies*stride, bins = stride/CAM_BINS };
    alea_random_ray_options_t options = {
        .radius = CAM_BOUNDARY, .seed = 9401, .ray_count = 8192,
        .max_iterations = 8, .tolerance = 1e-11
    };
    double direct[rows], check[rows], scattered[samples*rows], volumes[tallies*bins];
    for (int i = 0; i < tallies; ++i)
        memcpy(volumes+i*bins, camera.volumes, bins*sizeof(double));
    char metadata[768];
    int length = snprintf(metadata, sizeof metadata,
            "{\"model\":\"tokamak_camera_v1\",\"data\":\"synthetic cam_data v1\","
            "\"groups\":[\"fast\",\"slow\",\"photon\"],\"source\":\"particles/cm3/s\","
            "\"regions\":[\"lower plasma\",\"upper plasma\",\"remaining passive\"],"
            "\"detectors\":[\"upper n\",\"upper gamma\",\"lower n\",\"lower gamma\"],"
            "\"rays\":8192,\"focus_cm\":[5.3,0,0,1.6],\"focus_fraction\":0.8,"
            "\"quadrature\":[2,4,8,12],\"radius_cm\":7,\"flight_cm\":11,"
            "\"iterations\":8,\"tolerance\":1e-11,\"libalea\":\"%s\"}", alea_version());
    ASSERT(length > 0 && (size_t)length < sizeof metadata);
    const alea_green_matrix_t matrix = {
        .detector_count = tallies, .region_count = bins, .neutron_groups = 2,
        .photon_groups = 1, .sample_count = samples, .first_seed = options.seed,
        .volumes = volumes, .direct = direct, .scattered = scattered, .metadata = metadata
    };
    alea_detector_result_t results[tallies];
    for (int k = 0; k < samples; ++k) {
        options.seed = matrix.first_seed+k;
        ASSERT_EQ(alea_detector_response_many(camera.sys, camera.model, ALEA_RR_ADJOINT,
            detectors, tallies, NULL, &options, k ? check : direct, scattered+k*rows, NULL,
            results, NULL), ALEA_OK);
        if (k) ASSERT_EQ(memcmp(direct, check, sizeof direct), 0);
        for (int i = 0; i < tallies; ++i) {
            ASSERT(results[i].adjoint.converged && results[i].forward.iterations == 0);
            ASSERT(results[i].rate == 0);
            size_t upper = i*stride + CAM_BINS + CAM_FAST;
            ASSERT(scattered[k*rows+upper] > 0);
            if (i%2) ASSERT(direct[upper] == 0);
            else ASSERT(direct[upper] > 0);
        }
    }
    const char* output = getenv("ALEA_CAMERA_GREEN_PATH");
    char temporary[4096];
    const int keep = output && *output;
    const char* path = keep ? output : temporary;
    FILE* reserved = keep ? fopen(output, "wbx") : alea_tmpfile(temporary);
    ASSERT(reserved);
    ASSERT_EQ(fclose(reserved), 0);
    ASSERT_EQ(alea_green_matrix_write(path, &matrix), ALEA_OK);

    /* Independent forward reference for the same two track sets. */
    for (int i = 0; i < tallies; ++i) detectors[i].volumes = NULL;
    const double upper_fraction[profiles] = {1, .25};
    double source[profiles*stride] = {0}, reference[samples][profiles*tallies];
    for (int j = 0; j < profiles; ++j) {
        source[j*stride+CAM_FAST] = (1-upper_fraction[j])/camera.volumes[0];
        source[j*stride+CAM_BINS+CAM_FAST] = upper_fraction[j]/camera.volumes[1];
        for (int k = 0; k < samples; ++k) {
            options.seed = matrix.first_seed+k;
            ASSERT_EQ(alea_detector_response_many(camera.sys, camera.model, ALEA_RR_FORWARD,
                detectors, tallies, source+j*stride, &options, NULL, NULL, NULL, results, NULL), ALEA_OK);
            for (int i = 0; i < tallies; ++i) {
                ASSERT(results[i].forward.converged && results[i].adjoint.iterations == 0);
                reference[k][j*tallies+i] = results[i].rate;
            }
            const double upper = results[CAM_UPPER*2].rate;
            const double lower = results[CAM_LOWER*2].rate;
            ASSERT(j == 0 ? upper > lower : lower > upper);
        }
    }
    alea_mg_coupled_destroy(camera.model);
    alea_destroy(camera.sys);

    alea_green_matrix_t* saved = NULL;
    alea_rr_estimate_t rates[profiles*tallies];
    ASSERT_EQ(alea_green_matrix_read(path, 0, &saved), ALEA_OK);
    if (!keep) ASSERT_EQ(remove(path), 0);
    /* A swap of two samples would preserve both summary statistics. */
    for (int k = 0; k < samples; ++k) {
        alea_green_matrix_t one = *saved;
        one.sample_count = 1;
        one.first_seed += k;
        one.scattered += k*rows;
        ASSERT_EQ(alea_green_matrix_fold(&one, source, profiles, rates), ALEA_OK);
        for (int i = 0; i < profiles*tallies; ++i) {
            ASSERT(isfinite(rates[i].mean) && isnan(rates[i].standard_error));
            ASSERT_NEAR(rates[i].mean, reference[k][i], 1e-10*reference[k][i]);
        }
    }
    ASSERT_EQ(alea_green_matrix_fold(saved, source, profiles, rates), ALEA_OK);
    alea_green_matrix_destroy(saved);
    for (int i = 0; i < profiles*tallies; ++i) {
        const double a = reference[0][i], b = reference[1][i];
        ASSERT(a > 0 && b > 0);
        ASSERT(isfinite(rates[i].mean) && isfinite(rates[i].standard_error));
        ASSERT_NEAR(rates[i].mean, (a+b)/2, 1e-10*a);
        ASSERT_NEAR(rates[i].standard_error, fabs(a-b)/2, 1e-10*a);
    }
}

TEST(camera_local_refinement) {
    /* Prove the omitted strips and box remainders cannot contribute.
     * The last layer stays entirely within the corresponding bore. */
    const double slope = sqrt(1-CAM_MU*CAM_MU)/CAM_MU;
    for (int l = 0; l < layers; ++l) {
        const double reach = CAM_DISK + (CAM_X-cam_x_edges[l])*slope;
        ASSERT(reach < cam_side_y[cam_local_ny(l, 1)]);
        if (!cam_local_ny(l, 0)) ASSERT(reach < CAM_BORE);
    }
    camera_t camera = {0};
    build_camera(&camera, 0);
    if (alea_test_current_failed) return;
    ASSERT_EQ(camera.count, 3440);
    weights_t w[CAM_CHANNELS] = {0};
    for (int c = 0; c < CAM_CHANNELS; ++c) {
        integrate_weights(&camera, c, 1, &w[c]);
        if (alea_test_current_failed) return;
        ASSERT_NEAR(w[c].value[CAM_FAST][1], c == CAM_UPPER ? 3.2127374e-5 : 1.39221e-5, 1e-10);
    }
    const char* mode = getenv("ALEA_CAMERA_LOCAL");
    int precision = mode && strcmp(mode, "precision") == 0;
    int focused = mode && strcmp(mode, "focused") == 0;
    int extended = precision || focused || (mode && strcmp(mode, "1") == 0);
    cam_projection_t p;
    ASSERT_EQ(cam_local_projection(extended ? 4000000 : 50000, 17321, &p), 0);
    for (int c = 0; c < CAM_CHANNELS; ++c)
        for (int b = CAM_SLOW; b < CAM_BINS; ++b) {
            cam_estimate_t a = p.point[CAM_ALL].bin[c][b];
            cam_estimate_t d = p.delta[CAM_ALL].bin[c][b];
            ASSERT(a.mean > 0 && d.se > 0);
            if (extended) ASSERT(fabs(d.mean) + 3*d.se < .01*a.mean);
            else ASSERT(fabs(d.mean) < .01*a.mean + 4*d.se);
        }
    if (extended) {
        const size_t repeats = focused ? 32 : precision ? 48 : 5;
        const size_t seed = focused ? 9401 : precision ? 9201 : 9001;
        const size_t chords = focused ? 131072 : 1048576;
        if (focused) {
            focus_camera(&camera);
            if (alea_test_current_failed) return;
        }
        camera_rates_t rates = {0};
        printf("\n    %zu material bins\n", camera.count-3);
        for (size_t i = 0; i < repeats; ++i) {
            camera_rates_t one = {0};
            sample_camera(&camera, chords, seed+i, &w, 1, 1, &one);
            if (alea_test_current_failed) return;
            if (focused) printf("FOCUS,%zu", seed+i);
            for (int c = 0; c < CAM_CHANNELS; ++c)
                for (int b = CAM_SLOW; b < CAM_BINS; ++b) {
                    double rate = one[c][b].mean;
                    ASSERT_EQ(alea_rr_update_estimate(&rates[c][b], i+1, rate), ALEA_OK);
                    if (focused) printf(",%.17g", 1e6*rate);
                }
            if (focused) printf("\n");
            else printf("    Finished seed %zu\n", seed+i);
            fflush(stdout);
        }
        for (int c = 0; c < CAM_CHANNELS; ++c)
            for (int b = CAM_SLOW; b < CAM_BINS; ++b) {
                cam_estimate_t a = p.point[CAM_ALL].bin[c][b];
                cam_estimate_t m = p.projected[CAM_ALL].bin[c][b];
                cam_estimate_t d = p.delta[CAM_ALL].bin[c][b];
                alea_rr_estimate_t r = rates[c][b];
                printf("    %d %d  loss %.4f%%  projected %.6f +/- %.6f  RR %.6f +/- %.6f\n",
                       c, b, -100*d.mean/a.mean, 1e6*m.mean, 1e6*m.se,
                       1e6*r.mean, 1e6*r.standard_error);
                ASSERT(r.mean > 0 && r.standard_error > 0);
                if (precision || focused) ASSERT(r.standard_error < .01*r.mean);
                ASSERT_NEAR(r.mean, m.mean, .001*m.mean + 4*hypot(m.se, r.standard_error));
            }
    }
    alea_mg_coupled_destroy(camera.model);
    alea_destroy(camera.sys);
}

TEST_MAIN()
