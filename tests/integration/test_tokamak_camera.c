// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_diagnostics.h"
#include "transport/random_ray_internal.h"
#include "transport/aperture_quadrature.h"
#include "transport/replicate_stats.h"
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

static void build_camera(camera_t* camera, int factor) {
    int local = factor == 0;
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
    int extended = precision || (mode && strcmp(mode, "1") == 0);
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
        const size_t repeats = precision ? 48 : 5;
        const size_t seed = precision ? 9201 : 9001;
        camera_rates_t rates = {0};
        printf("\n    %zu material bins\n", camera.count-3);
        for (size_t i = 0; i < repeats; ++i) {
            sample_camera(&camera, 1048576, seed+i, &w, 1, i+1, &rates);
            if (alea_test_current_failed) return;
            printf("    Finished seed %zu\n", seed+i);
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
                if (precision) ASSERT(r.standard_error < .01*r.mean);
                ASSERT_NEAR(r.mean, m.mean, .001*m.mean + 4*hypot(m.se, r.standard_error));
            }
    }
    alea_mg_coupled_destroy(camera.model);
    alea_destroy(camera.sys);
}

TEST_MAIN()
