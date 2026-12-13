// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_diagnostics.h"
#include "../reference/tokamak_camera.h"

/* In this synthetic problem the plasma has no attenuation. The upper and
 * lower halves form independent source bases. The panel and collimator
 * allow a single conversion, leaving an independent collision integral. */
enum { layers = 6, strips = 2, bands = 6,
       cells = 2 + layers*strips, regions = 3 + layers*strips*bands,
       entries = regions*CAM_BINS };
typedef struct {
    alea_system_t* sys;
    alea_mg_coupled_t* model;
    double volumes[regions], source[entries];
} camera_t;

static void build_camera(camera_t* camera) {
    alea_system_t* sys = camera->sys = alea_create();
    ASSERT(sys);
    int torus = alea_torus_z_surface(sys, 1, 0, 0, 0, CAM_MAJOR, CAM_MINOR);
    int upper = alea_cylinder_x_surface(sys, 2, 0, CAM_OFFSET, CAM_BORE);
    int lower = alea_cylinder_x_surface(sys, 3, 0, -CAM_OFFSET, CAM_BORE);
    /* Extend the explicit exterior vacuum past chord launch points.
     * Transport clips tracks at CAM_BOUNDARY, including grazing chords. */
    int sphere = alea_sphere_surface(sys, 4, 0, 0, 0, CAM_BOUNDARY + 1);
    int strip = alea_box_surface(sys, 5, CAM_INNER, CAM_OUTER, -.42, .42, -CAM_Z, CAM_Z);
    int block = alea_box_surface(sys, 6, CAM_INNER, CAM_OUTER, -CAM_Y, CAM_Y, -CAM_Z, CAM_Z);
    ASSERT(torus >= 0 && upper >= 0 && lower >= 0 && sphere >= 0 && strip >= 0 && block >= 0);
    alea_node_id_t plasma = alea_halfspace(sys, torus, -1);
    alea_node_id_t outside_bores = alea_intersection(sys, alea_halfspace(sys, upper, 1),
                                                     alea_halfspace(sys, lower, 1));
    alea_node_id_t wall = alea_intersection(sys, alea_halfspace(sys, block, -1), outside_bores);
    alea_node_id_t rest = alea_intersection(sys, alea_halfspace(sys, sphere, -1),
        alea_complement(sys, alea_union(sys, plasma, wall)));
    ASSERT_EQ(alea_add_cell(sys, 1, plasma, ALEA_MATERIAL_VOID, 0, 0), 0);
    ASSERT_EQ(alea_add_cell(sys, 2, rest, ALEA_MATERIAL_VOID, 0, 0), 1);

    const double midplane = 0, heights[] = {-.85,-.45,0,.45,.85};
    alea_mg_source_mesh_t mesh[cells] = {
        {.kind = ALEA_MG_MESH_Z, .cut_count = 1, .cuts = &midplane}
    };
    size_t map[cells] = {SIZE_MAX, SIZE_MAX};
    int material[] = {alea_add_material(sys, 1), alea_add_material(sys, 2)};
    ASSERT(material[0] >= 0 && material[1] >= 0);
    const double edges[] = {CAM_INNER,4.75,CAM_JOINT,5.375,5.75,6.125,CAM_OUTER};
    for (int l = 0; l < layers; ++l) {
        int slab = alea_box_surface(sys, 10+l, edges[l], edges[l+1], -CAM_Y, CAM_Y, -CAM_Z, CAM_Z);
        ASSERT(slab >= 0);
        alea_node_id_t metal = alea_intersection(sys, alea_halfspace(sys, slab, -1), outside_bores);
        for (int side = 0; side < strips; ++side) {
            int cell = 2 + strips*l + side;
            int m = edges[l] >= CAM_JOINT;
            alea_node_id_t part = alea_intersection(sys, metal, alea_halfspace(sys, strip, side ? 1 : -1));
            ASSERT_EQ(alea_add_cell(sys, 10+cell, part, material[m], -1, 0), cell);
            map[cell] = m;
            mesh[cell] = (alea_mg_source_mesh_t){
                .kind = ALEA_MG_MESH_Z, .cut_count = bands-1, .cuts = heights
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
    ASSERT_EQ(alea_mg_coupled_create_meshed(2, 1, 0, blocks, 2, map, mesh, cells, &camera->model),
              ALEA_OK);
    ASSERT_EQ(alea_mg_coupled_region_count(camera->model), regions);
    /* Passive regions use zero scoring volume. Only the two plasma
     * source columns are needed. Mesh bins run from negative z upward. */
    const double pi = acos(-1.0);
    camera->volumes[0] = camera->volumes[1] = pi*pi*CAM_MAJOR*CAM_MINOR*CAM_MINOR;
    camera->source[CAM_BINS + CAM_FAST] = 1/camera->volumes[1];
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
            .aperture = {{CAM_X,0,channel == CAM_UPPER ? CAM_OFFSET : -CAM_OFFSET},
                         {-1,0,0}, CAM_DISK,CAM_MU, 3,8,24,32},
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
            for (size_t r = 3; r < regions; ++r) {
                double c = contribution[CAM_BINS*r + (gamma ? CAM_GAMMA : CAM_SLOW)].mean;
                if (r < 3 + 2*strips*bands) panel += c;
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

TEST(tokamak_camera) {
    const char* mode = getenv("ALEA_CAMERA_EXTENDED");
    int extended = mode && strcmp(mode, "1") == 0;
    camera_t camera = {0};
    build_camera(&camera);
    if (alea_test_current_failed) return;
    cam_reference_t rr = {0}, mc;
    solve_camera(&camera, extended ? 262144 : 32768, extended ? 5 : 4, &rr);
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

TEST_MAIN()
