// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_diagnostics.h"

enum { bins = 3, entries = 2*bins };
typedef struct {
    double forward[entries], adjoint[entries], sampled[bins];
    double direct[entries], collided[entries], product[entries];
    double rate, multiplication;
} observables_t;

static const alea_random_ray_options_t sphere = {
    .radius = 2, .seed = 7201, .ray_count = 4096,
    .max_iterations = 100, .tolerance = 1e-12
};

/* Split the converting half-sphere at x=1 in CSG, with a planar mesh,
 * or with a box that covers the entire converter. */
static void solve_slabs(int overlay, bool focused, double perturbation, observables_t* out) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    int outer = alea_sphere_surface(sys, 1, 0, 0, 0, 2);
    int plane = alea_plane_surface(sys, 2, 1, 0, 0, 0);
    int mat = alea_add_material(sys, 1);
    ASSERT(outer >= 0 && plane >= 0 && mat >= 0);
    alea_node_id_t inside = alea_halfspace(sys, outer, -1);
    alea_node_id_t left = alea_intersection(sys, inside, alea_halfspace(sys, plane, -1));
    alea_node_id_t right = alea_intersection(sys, inside, alea_halfspace(sys, plane, 1));
    ASSERT_EQ(alea_add_cell(sys, 71, left, ALEA_MATERIAL_VOID, 0, 0), 0);
    if (overlay) {
        ASSERT_EQ(alea_add_cell(sys, 33, right, mat, -1, 0), 1);
    } else {
        int cut = alea_plane_surface(sys, 3, 1, 0, 0, -1);
        ASSERT(cut >= 0);
        alea_node_id_t middle = alea_intersection(sys, right, alea_halfspace(sys, cut, -1));
        alea_node_id_t cap = alea_intersection(sys, right, alea_halfspace(sys, cut, 1));
        ASSERT_EQ(alea_add_cell(sys, 33, middle, mat, -1, 0), 1);
        ASSERT_EQ(alea_add_cell(sys, 19, cap, mat, -1, 0), 2);
    }
    const alea_mg_coupled_material_t blocks = {
        .neutron = {(double[]){.8 + perturbation}, (double[]){.25,.04}},
        .photon = {(double[]){.6}, (double[]){.19,-.03}},
        .prompt_production = (double[]){.75}, .prompt_transfer = (double[]){.7,.15}
    };
    const size_t map[] = {SIZE_MAX, 0, 0};
    alea_mg_coupled_t* model = NULL;
    if (overlay == 2) {
        const alea_mg_source_mesh_t meshes[2] = {{0}};
        const alea_mg_refinement_box_t boxes[] = {
            {.lo = {0,0,0}},
            {.lo = {0,-2,-2}, .hi = {2,2,2}, .cut_count = {1}, .cuts = {(double[]){1}}}
        };
        ASSERT_EQ(alea_mg_coupled_create_refined(1, 1, 1, &blocks, 1, map, meshes,
            boxes, 2, &model), ALEA_OK);
    } else if (overlay) {
        const alea_mg_source_mesh_t meshes[] = {
            {0}, {.kind = ALEA_MG_MESH_X, .center = {.25,0,0},
                  .cut_count = 1, .cuts = (double[]){.75}}
        };
        ASSERT_EQ(alea_mg_coupled_create_meshed(1, 1, 1, &blocks, 1, map, meshes, 2, &model),
                  ALEA_OK);
    } else {
        ASSERT_EQ(alea_mg_coupled_create(1, 1, 1, &blocks, 1, map, 3, &model), ALEA_OK);
    }
    ASSERT_EQ(alea_mg_coupled_region_count(model), bins);
    if (focused) {
        const double center[] = {1.1,.1,-.15};
        ASSERT_EQ(alea_mg_coupled_set_ray_focus(model, center, .45, .55), ALEA_OK);
    }
    const double source[] = {1,0, .2,.3, .7,0}, importance[] = {0,.1, 0,1, 0,.3};
    alea_random_ray_result_t report;
    double v[bins], mult;
    ASSERT_EQ(alea_random_ray_coupled(sys, model, source, 0, &sphere,
        out->forward, out->sampled, &report, &mult), ALEA_OK);
    ASSERT(report.converged);
    ASSERT_EQ(alea_random_ray_coupled(sys, model, importance, 1, &sphere,
        out->adjoint, v, &report, &mult), ALEA_OK);
    ASSERT(report.converged);
    double f = 0, a = 0;
    for (size_t j = 0; j < entries; ++j) {
        f += out->forward[j]*importance[j]*out->sampled[j/2];
        a += out->adjoint[j]*source[j]*v[j/2];
    }
    ASSERT(f > 0);
    ASSERT_NEAR(f, a, 1e-10);

    const double unit = acos(-1.0)/3, volumes[] = {16*unit,11*unit,5*unit};
    const alea_coupled_detector_t detector = {
        .aperture = {{-1.3,0,0}, {1,0,0}, .12,.98,2,4,8,8},
        .max_distance = 2.95, .volumes = volumes, .response = (double[]){.1,1}
    };
    alea_detector_result_t result;
    ASSERT_EQ(alea_detector_response_coupled(sys, model, &detector, source, &sphere,
        out->direct, out->collided, out->product, &result, &out->multiplication), ALEA_OK);
    ASSERT(result.forward.converged && result.adjoint.converged);
    out->rate = result.rate;
    double folded = 0;
    for (size_t j = 0; j < entries; ++j)
        folded += volumes[j/2]*source[j]*(out->direct[j]+out->collided[j]);
    ASSERT(out->rate > 0 && out->product[4] > 0 && out->collided[0] > 0);
    ASSERT_NEAR(out->rate, folded, 1e-12);
    ASSERT_EQ(alea_cell_count(sys), overlay ? 2 : 3);
    alea_mg_coupled_destroy(model);
    alea_destroy(sys);
}

TEST(source_mesh_matches_explicit_slabs) {
    observables_t x, y;
    solve_slabs(0, false, 0, &x);
    if (alea_test_current_failed) return;
    for (int overlay = 1; overlay <= 2; ++overlay) {
        solve_slabs(overlay, false, 0, &y);
        if (alea_test_current_failed) return;
        ASSERT_NEAR(x.rate, y.rate, 1e-13);
        ASSERT_NEAR(x.multiplication, y.multiplication, 1e-10);
        for (size_t i = 0; i < bins; ++i)
            ASSERT_NEAR(x.sampled[i], y.sampled[i], 1e-10);
        for (size_t i = 0; i < entries; ++i) {
            ASSERT_NEAR(x.forward[i], y.forward[i], 1e-11);
            ASSERT_NEAR(x.adjoint[i], y.adjoint[i], 1e-11);
            ASSERT_NEAR(x.direct[i], y.direct[i], 1e-13);
            ASSERT_NEAR(x.collided[i], y.collided[i], 1e-13);
            ASSERT_NEAR(x.product[i], y.product[i], 1e-13);
        }
    }
}

TEST(focused_p1_solve_preserves_reciprocity_green_fold_and_absorption_derivative) {
    observables_t focused, lower, upper;
    solve_slabs(2, true, 0, &focused);
    if (alea_test_current_failed) return;
    const double step = 1e-4;
    solve_slabs(2, true, -step, &lower);
    if (alea_test_current_failed) return;
    solve_slabs(2, true, step, &upper);
    if (alea_test_current_failed) return;
    /* The two converter bins share the perturbed neutron material. */
    ASSERT_NEAR((lower.rate - upper.rate)/(2*step), focused.product[2] + focused.product[4], 1e-10);
}

TEST(source_mesh_rejects_missed_bins_and_wrong_cell_count) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    int outer = alea_sphere_surface(sys, 1, 0, 0, 0, 2);
    ASSERT(outer >= 0);
    ASSERT_EQ(alea_add_cell(sys, 1, alea_halfspace(sys, outer, -1), ALEA_MATERIAL_VOID, 0, 0), 0);
    const alea_mg_source_mesh_t meshes[] = {
        {.kind = ALEA_MG_MESH_CYLINDER_Z, .cut_count = 1, .cuts = (double[]){3}}, {0}
    };
    const size_t map[] = {SIZE_MAX, SIZE_MAX};
    const double source[] = {1,0, 1,0, 1,0};
    for (size_t cells = 1; cells <= 2; ++cells) {
        alea_mg_coupled_t* model = NULL;
        ASSERT_EQ(alea_mg_coupled_create_meshed(1, 1, 0, NULL, 0, map, meshes, cells, &model),
                  ALEA_OK);
        double flux[entries], v[bins], mult;
        alea_random_ray_result_t report;
        ASSERT_EQ(alea_random_ray_coupled(sys, model, source, 0, &sphere,
            flux, v, &report, &mult), cells == 1 ? ALEA_ERR_INVALID_STATE : ALEA_ERR_INVALID_ARG);
        ASSERT(!report.converged);
        alea_mg_coupled_destroy(model);
    }
    alea_destroy(sys);
}

TEST(source_mesh_cylinder_vacuum_green_row) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    int outer = alea_sphere_surface(sys, 1, 0, 0, 0, 2);
    ASSERT(outer >= 0);
    ASSERT_EQ(alea_add_cell(sys, 1, alea_halfspace(sys, outer, -1), ALEA_MATERIAL_VOID, 0, 0), 0);
    const double cut = .75, pi = acos(-1.0);
    const alea_mg_source_mesh_t mesh = {
        .kind = ALEA_MG_MESH_CYLINDER_Z, .cut_count = 1, .cuts = &cut
    };
    const size_t vacuum = SIZE_MAX;
    alea_mg_coupled_t* model = NULL;
    ASSERT_EQ(alea_mg_coupled_create_meshed(1, 1, 0, NULL, 0, &vacuum, &mesh, 1, &model),
              ALEA_OK);
    /* Two azimuths put all rays in the xz plane. Each crosses the outer bin
     * twice and travels one full cylinder diameter projected onto x. */
    const double outside = 4*pi*pow(4-cut*cut, 1.5)/3;
    const double volumes[] = {32*pi/3-outside, outside};
    const alea_coupled_detector_t detector = {
        .aperture = {{-1.3,0,0}, {1,0,0}, .1,.9,1,2,1,2},
        .max_distance = 2.7, .volumes = volumes, .response = (double[]){1,0}
    };
    const double source[] = {2,0, 1,0};
    double direct[4], collided[4], product[4], mult;
    alea_detector_result_t result;
    ASSERT_EQ(alea_detector_response_coupled(sys, model, &detector, source, &sphere,
        direct, collided, product, &result, &mult), ALEA_OK);
    ASSERT(result.forward.converged && result.adjoint.converged);
    const double weight = .01*pi*.1*.95/2, interior = 2*cut/.95;
    ASSERT_NEAR(direct[0]*volumes[0], weight*interior, 1e-14);
    ASSERT_NEAR(direct[2]*volumes[1], weight*(2.7-interior), 1e-14);
    ASSERT_NEAR(result.rate, weight*(2.7+interior), 1e-14);
    ASSERT_EQ(collided[0], 0);
    ASSERT_EQ(collided[2], 0);
    alea_mg_coupled_destroy(model);
    alea_destroy(sys);
}

TEST(refinement_box_matches_explicit_subcells_and_remainder) {
    enum { regions = 11, values = 2*regions };
    double forward[2][values], adjoint[2][values], sampled[2][regions], rates[2], mult[2];
    double direct[2][values], collided[2][values], product[2][values];
    double source[values], importance[values];
    for (size_t i = 0; i < values; ++i) {
        source[i] = .05*(1 + i % 7);
        importance[i] = .11*(1 + i % 5);
    }

    for (int overlay = 0; overlay <= 1; ++overlay) {
        alea_system_t* sys = alea_create();
        ASSERT(sys);
        const int outer = alea_sphere_surface(sys, 1, 0, 0, 0, 2);
        const int block = alea_box_surface(sys, 2, 0,1.3, -.8,.8, -.75,.75);
        const int interior = alea_box_surface(sys, 3, .1,1.2, -.65,.6, -.55,.65);
        const int material = alea_add_material(sys, 1);
        ASSERT(outer >= 0 && block >= 0 && interior >= 0 && material >= 0);
        const alea_node_id_t vacuum = alea_intersection(sys, alea_halfspace(sys, outer, -1),
                                                       alea_halfspace(sys, block, 1));
        ASSERT_EQ(alea_add_cell(sys, 71, vacuum, ALEA_MATERIAL_VOID, 0, 0), 0);

        double x[] = {.1,.5,1.2}, y[] = {-.65,.05,.6}, z[] = {-.55,.1,.65};
        const double pi = acos(-1.0), vacuum_cut = -.35, block_volume = 1.3*1.6*1.5;
        double volumes[regions] = {
            pi*(4*vacuum_cut - vacuum_cut*vacuum_cut*vacuum_cut/3 + 16./3)
        };
        volumes[1] = 32*pi/3 - block_volume - volumes[0];
        size_t local = 0;
        for (size_t i = 0; i < 2; ++i)
            for (size_t j = 0; j < 2; ++j)
                for (size_t k = 0; k < 2; ++k, ++local) {
                    if (!overlay) {
                        const int cell = alea_box_surface(sys, 4+(int)local,
                            x[i],x[i+1], y[j],y[j+1], z[k],z[k+1]);
                        ASSERT(cell >= 0);
                        ASSERT_EQ(alea_add_cell(sys, 21+(int)local, alea_halfspace(sys, cell, -1),
                            material, -1, 0), 1+local);
                    }
                    volumes[2+local] = (x[i+1]-x[i])*(y[j+1]-y[j])*(z[k+1]-z[k]);
                }
        volumes[10] = block_volume - (x[2]-x[0])*(y[2]-y[0])*(z[2]-z[0]);
        alea_node_id_t remaining = alea_halfspace(sys, block, -1);
        if (!overlay)
            remaining = alea_intersection(sys, remaining, alea_halfspace(sys, interior, 1));
        const size_t cells = overlay ? 2 : 10;
        ASSERT_EQ(alea_add_cell(sys, 31, remaining, material, -1, 0), cells-1);

        const alea_mg_coupled_material_t blocks = {
            .neutron = {(double[]){.8}, (double[]){.25,.04}},
            .photon = {(double[]){.6}, (double[]){.19,-.03}},
            .prompt_production = (double[]){.75}, .prompt_transfer = (double[]){.7,.15}
        };
        double mesh_cut = vacuum_cut;
        const size_t map[10] = {SIZE_MAX};
        const alea_mg_source_mesh_t meshes[10] = {
            {.kind = ALEA_MG_MESH_X, .cut_count = 1, .cuts = &mesh_cut}
        };
        alea_mg_coupled_t* model = NULL;
        if (overlay) {
            alea_mg_refinement_box_t boxes[] = {
                {.lo = {0,0,0}},
                {.lo = {x[0],y[0],z[0]}, .hi = {x[2],y[2],z[2]},
                 .cut_count = {1,1,1}, .cuts = {x+1,y+1,z+1}, .remainder = 1}
            };
            ASSERT_EQ(alea_mg_coupled_create_refined(1, 1, 1, &blocks, 1, map, meshes,
                boxes, cells, &model), ALEA_OK);
            boxes[1] = (alea_mg_refinement_box_t){0};
        } else {
            ASSERT_EQ(alea_mg_coupled_create_meshed(1, 1, 1, &blocks, 1, map, meshes,
                cells, &model), ALEA_OK);
        }
        ASSERT_EQ(alea_mg_coupled_region_count(model), regions);
        x[1] = y[1] = z[1] = mesh_cut = NAN;

        alea_random_ray_result_t report;
        double v[regions], adjoint_mult;
        ASSERT_EQ(alea_random_ray_coupled(sys, model, source, 0, &sphere,
            forward[overlay], sampled[overlay], &report, &mult[overlay]), ALEA_OK);
        ASSERT(report.converged);
        ASSERT_EQ(alea_random_ray_coupled(sys, model, importance, 1, &sphere,
            adjoint[overlay], v, &report, &adjoint_mult), ALEA_OK);
        ASSERT(report.converged);
        double f = 0, a = 0;
        for (size_t i = 0; i < values; ++i) {
            f += forward[overlay][i]*importance[i]*sampled[overlay][i/2];
            a += adjoint[overlay][i]*source[i]*v[i/2];
        }
        ASSERT(f > 0);
        ASSERT_NEAR(f, a, 1e-10);

        const alea_coupled_detector_t detector = {
            .aperture = {{-1.3,.07,.11}, {1,0,0}, .12,.98,2,4,8,8},
            .max_distance = 2.95, .volumes = volumes, .response = (double[]){.1,1}
        };
        alea_detector_result_t result;
        ASSERT_EQ(alea_detector_response_coupled(sys, model, &detector, source, &sphere,
            direct[overlay], collided[overlay], product[overlay], &result, &mult[overlay]), ALEA_OK);
        ASSERT(result.forward.converged && result.adjoint.converged);
        double folded = 0;
        for (size_t i = 0; i < values; ++i)
            folded += volumes[i/2]*source[i]*(direct[overlay][i]+collided[overlay][i]);
        ASSERT(result.rate > 0 && direct[overlay][20] > 0 && collided[overlay][20] > 0);
        ASSERT_NEAR(result.rate, folded, 1e-12);
        rates[overlay] = result.rate;
        alea_mg_coupled_destroy(model);
        alea_destroy(sys);
    }

    ASSERT_NEAR(rates[0], rates[1], 1e-13);
    ASSERT_NEAR(mult[0], mult[1], 1e-10);
    for (size_t i = 0; i < regions; ++i)
        ASSERT_NEAR(sampled[0][i], sampled[1][i], 1e-10);
    for (size_t i = 0; i < values; ++i) {
        ASSERT_NEAR(forward[0][i], forward[1][i], 1e-11);
        ASSERT_NEAR(adjoint[0][i], adjoint[1][i], 1e-11);
        ASSERT_NEAR(direct[0][i], direct[1][i], 1e-13);
        ASSERT_NEAR(collided[0][i], collided[1][i], 1e-13);
        ASSERT_NEAR(product[0][i], product[1][i], 1e-13);
    }
}

TEST(refinement_box_rejects_invalid_models) {
    const alea_mg_source_mesh_t mesh = {0};
    const size_t vacuum = SIZE_MAX, unknown = 0;
    const alea_mg_refinement_box_t valid = {.hi = {1,1,1}};
    const alea_mg_refinement_box_t invalid[] = {
        {.hi = {1,1,0}},
        {.hi = {1,INFINITY,1}},
        {.lo = {NAN,0,0}, .hi = {1,1,1}},
        {.hi = {1,1,1}, .remainder = -1},
        {.hi = {1,1,1}, .remainder = 2},
        {.hi = {1,1,1}, .cut_count = {0,1}},
        {.hi = {1,1,1}, .cut_count = {1}, .cuts = {(double[]){0}}},
        {.hi = {1,1,1}, .cut_count = {0,1}, .cuts = {NULL,(double[]){1}}},
        {.hi = {1,1,1}, .cut_count = {0,0,1}, .cuts = {NULL,NULL,(double[]){NAN}}},
        {.hi = {1,1,1}, .cut_count = {2}, .cuts = {(double[]){.3,.3}}},
        {.hi = {1,1,1}, .cut_count = {2}, .cuts = {(double[]){.4,.3}}}
    };
    alea_mg_coupled_t* model = NULL;
    for (size_t i = 0; i < sizeof(invalid)/sizeof(*invalid); ++i) {
        ASSERT_EQ(alea_mg_coupled_create_refined(1, 1, 0, NULL, 0, &vacuum, &mesh,
            &invalid[i], 1, &model), ALEA_ERR_INVALID_ARG);
        ASSERT_NULL(model);
    }
    const alea_mg_source_mesh_t with_cut = {.cut_count = 1, .cuts = (double[]){.5}};
    ASSERT_EQ(alea_mg_coupled_create_refined(1, 1, 0, NULL, 0, &vacuum, &with_cut,
        &valid, 1, &model), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_mg_coupled_create_refined(1, 1, 0, NULL, 0, &unknown, &mesh,
        &valid, 1, &model), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_mg_coupled_create_refined(1, 1, 0, NULL, 0, &vacuum, &mesh,
        NULL, 1, &model), ALEA_ERR_NULL_ARG);

    alea_mg_refinement_box_t large = valid;
    large.cut_count[0] = SIZE_MAX;
    ASSERT_EQ(alea_mg_coupled_create_refined(1, 1, 0, NULL, 0, &vacuum, &mesh,
        &large, 1, &model), ALEA_ERR_OVERFLOW);
    large.cut_count[0] = SIZE_MAX/4;
    large.cut_count[1] = 4;
    ASSERT_EQ(alea_mg_coupled_create_refined(1, 1, 0, NULL, 0, &vacuum, &mesh,
        &large, 1, &model), ALEA_ERR_OVERFLOW);
    ASSERT_EQ(alea_mg_coupled_create_refined(1, 1, 0, NULL, 0, &vacuum, &mesh,
        &valid, SIZE_MAX/sizeof(valid)+1, &model), ALEA_ERR_OVERFLOW);
    ASSERT_NULL(model);
}

TEST(refinement_box_requires_covered_and_sampled_regions) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    const int outer = alea_sphere_surface(sys, 1, 0, 0, 0, 2);
    ASSERT(outer >= 0);
    ASSERT_EQ(alea_add_cell(sys, 1, alea_halfspace(sys, outer, -1), ALEA_MATERIAL_VOID, 0, 0), 0);
    const alea_mg_source_mesh_t mesh = {0};
    const size_t vacuum = SIZE_MAX;
    const alea_mg_refinement_box_t boxes[] = {
        {.lo = {-1,-2,-2}, .hi = {2,2,2}},
        {.lo = {-3,-3,-3}, .hi = {3,3,3}, .remainder = 1}
    };
    for (size_t i = 0; i < sizeof(boxes)/sizeof(*boxes); ++i) {
        alea_mg_coupled_t* model = NULL;
        ASSERT_EQ(alea_mg_coupled_create_refined(1, 1, 0, NULL, 0, &vacuum, &mesh,
            &boxes[i], 1, &model), ALEA_OK);
        const double source[] = {1,0, 1,0};
        double flux[4], v[2], mult;
        alea_random_ray_result_t report;
        ASSERT_EQ(alea_random_ray_coupled(sys, model, source, 0, &sphere,
            flux, v, &report, &mult), ALEA_ERR_INVALID_STATE);
        ASSERT(!report.converged);
        alea_mg_coupled_destroy(model);
    }
    alea_destroy(sys);
}

enum { tally_count = 3, tally_size = 4, batch_size = tally_count*tally_size };
typedef struct {
    alea_system_t* sys;
    alea_mg_coupled_t* model;
    alea_coupled_detector_t detectors[tally_count];
} many_fixture_t;

static const double many_source[tally_size] = {1,.15,.4,.2};

static void setup_many(many_fixture_t* fixture) {
    alea_system_t* sys = fixture->sys = alea_create();
    ASSERT(sys);
    const int outer = alea_sphere_surface(sys, 1, 0, 0, 0, 2.25);
    const int plane = alea_plane_surface(sys, 2, 1, 0, 0, 0);
    const int mat = alea_add_material(sys, 1);
    ASSERT(outer >= 0 && plane >= 0 && mat >= 0);
    const alea_node_id_t inside = alea_halfspace(sys, outer, -1);
    const alea_node_id_t left = alea_intersection(sys, inside, alea_halfspace(sys, plane, -1));
    const alea_node_id_t right = alea_intersection(sys, inside, alea_halfspace(sys, plane, 1));
    ASSERT_EQ(alea_add_cell(sys, 71, left, mat, -1, 0), 0);
    ASSERT_EQ(alea_add_cell(sys, 33, right, mat, -1, 0), 1);

    const alea_mg_coupled_material_t blocks = {
        .neutron = {(double[]){.8}, (double[]){.25,.04}},
        .photon = {(double[]){.6}, (double[]){.19,-.03}},
        .prompt_production = (double[]){.75}, .prompt_transfer = (double[]){.7,.15}
    };
    const size_t map[] = {0,0};
    ASSERT_EQ(alea_mg_coupled_create(1, 1, 1, &blocks, 1, map, 2, &fixture->model), ALEA_OK);
    ASSERT_EQ(alea_mg_coupled_set_ray_focus(fixture->model, (double[]){.6,.12,.05}, .55, .55), ALEA_OK);

    static const double volumes[] = {16*3.14159265358979323846/3, 16*3.14159265358979323846/3};
    static const double neutron[] = {1,0}, photon[] = {0,1};
    fixture->detectors[0] = (alea_coupled_detector_t){
        .aperture = {{-1.3,0,.1}, {1,0,0}, .12,.98,2,4,4,4},
        .max_distance = 2.95, .volumes = volumes, .response = neutron
    };
    fixture->detectors[1] = (alea_coupled_detector_t){
        .aperture = {{1.3,.1,0}, {-1,0,0}, .1,.97,2,4,4,4},
        .max_distance = 2.8, .volumes = volumes, .response = photon
    };
    fixture->detectors[2] = fixture->detectors[0];
}

static void assert_same_report(const alea_random_ray_result_t* expected,
    const alea_random_ray_result_t* actual) {
    ASSERT_EQ(actual->converged, expected->converged);
    ASSERT_EQ(actual->iterations, expected->iterations);
    ASSERT(actual->residual == expected->residual && actual->emission == expected->emission &&
           actual->absorption == expected->absorption && actual->leakage == expected->leakage);
}

TEST(detector_many_modes_match_single_focused_p1_tallies) {
    many_fixture_t fixture = {0};
    setup_many(&fixture);
    if (alea_test_current_failed) return;
    alea_detector_result_t expected[tally_count], actual[tally_count];
    double direct[batch_size], scattered[batch_size], product[batch_size], mult;
    double want_direct[batch_size], want_scattered[batch_size], want_product[batch_size], want_mult = 0;
    for (size_t i = 0; i < tally_count; ++i) {
        const size_t offset = tally_size*i;
        ASSERT_EQ(alea_detector_response_coupled(fixture.sys, fixture.model, &fixture.detectors[i],
            many_source, &sphere, want_direct+offset, want_scattered+offset, want_product+offset,
            &expected[i], &mult), ALEA_OK);
        ASSERT(expected[i].forward.converged && expected[i].adjoint.converged && expected[i].rate > 0);
        if (i == 0) want_mult = mult;
        ASSERT(mult == want_mult && mult > 0);
    }

    for (int mode = ALEA_RR_FORWARD; mode <= ALEA_RR_COMBINED; ++mode) {
        const bool forward = mode != ALEA_RR_ADJOINT, green = mode != ALEA_RR_FORWARD;
        alea_coupled_detector_t detectors[tally_count];
        memcpy(detectors, fixture.detectors, sizeof(detectors));
        if (!green) for (size_t i = 0; i < tally_count; ++i) detectors[i].volumes = NULL;
        ASSERT_EQ(alea_detector_response_many(fixture.sys, fixture.model, mode, detectors, tally_count,
            forward ? many_source : NULL, &sphere, green ? direct : NULL, green ? scattered : NULL,
            mode == ALEA_RR_COMBINED ? product : NULL, actual, &mult), ALEA_OK);
        ASSERT(mult == (forward ? want_mult : 0));
        const alea_random_ray_result_t absent = {0};
        for (size_t i = 0; i < tally_count; ++i) {
            assert_same_report(forward ? &expected[i].forward : &absent, &actual[i].forward);
            if (alea_test_current_failed) return;
            assert_same_report(green ? &expected[i].adjoint : &absent, &actual[i].adjoint);
            if (alea_test_current_failed) return;
            ASSERT(actual[i].rate == (forward ? expected[i].rate : 0));
            if (!green) continue;
            double folded = 0;
            for (size_t j = 0; j < tally_size; ++j) {
                const size_t index = i*tally_size+j;
                ASSERT(direct[index] == want_direct[index] && scattered[index] == want_scattered[index]);
                if (mode == ALEA_RR_COMBINED) ASSERT(product[index] == want_product[index]);
                folded += detectors[i].volumes[j/2]*many_source[j]*(direct[index]+scattered[index]);
            }
            ASSERT_NEAR(folded, expected[i].rate, 1e-12);
        }
    }

    ASSERT_EQ(alea_detector_response_many(fixture.sys, fixture.model, ALEA_RR_COMBINED, fixture.detectors,
        tally_count, many_source, &sphere, direct, scattered, NULL, actual, NULL), ALEA_OK);
    for (size_t i = 0; i < tally_count; ++i)
        ASSERT(actual[i].rate == expected[i].rate && actual[i].adjoint.converged);
    ASSERT_EQ(alea_detector_response_many(fixture.sys, fixture.model, ALEA_RR_ADJOINT, fixture.detectors,
        tally_count, (double[]){NAN}, &sphere, direct, scattered, NULL, actual, NULL), ALEA_OK);
    for (size_t i = 0; i < batch_size; ++i)
        ASSERT(direct[i] == want_direct[i] && scattered[i] == want_scattered[i]);
    alea_mg_coupled_destroy(fixture.model);
    alea_destroy(fixture.sys);
}

TEST(detector_many_rejects_invalid_modes_and_overlaps_before_solving) {
    many_fixture_t f = {0};
    setup_many(&f);
    if (alea_test_current_failed) return;
    double direct[batch_size] = {9}, scattered[batch_size], product[batch_size], mult = 8;
    alea_detector_result_t results[tally_count] = {{.rate = 7}};
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_COMBINED, f.detectors, 0,
        many_source, &sphere, direct, scattered, product, results, &mult), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_COMBINED, f.detectors, SIZE_MAX,
        many_source, &sphere, direct, scattered, product, results, &mult), ALEA_ERR_OVERFLOW);
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, (alea_rr_mode_t)-1, f.detectors, tally_count,
        many_source, &sphere, direct, scattered, product, results, &mult), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_FORWARD, f.detectors, tally_count,
        NULL, &sphere, NULL, NULL, NULL, results, &mult), ALEA_ERR_NULL_ARG);
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_FORWARD, f.detectors, tally_count,
        many_source, &sphere, direct, NULL, NULL, results, &mult), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_ADJOINT, f.detectors, tally_count,
        NULL, &sphere, direct, scattered, product, results, &mult), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_ADJOINT, f.detectors, tally_count,
        NULL, &sphere, direct, NULL, NULL, results, &mult), ALEA_ERR_NULL_ARG);
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_COMBINED, f.detectors, tally_count,
        many_source, &sphere, direct, direct+1, product, results, &mult), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_COMBINED, f.detectors, tally_count,
        many_source, &sphere, direct, scattered, product, results, &results[1].rate), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_COMBINED, f.detectors, tally_count,
        direct, &sphere, direct, scattered, product, results, &mult), ALEA_ERR_INVALID_ARG);
    f.detectors[2].volumes = direct;
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_ADJOINT, f.detectors, tally_count,
        NULL, &sphere, direct, scattered, NULL, results, &mult), ALEA_ERR_INVALID_ARG);
    f.detectors[2].volumes = NULL;
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_ADJOINT, f.detectors, tally_count,
        NULL, &sphere, direct, scattered, NULL, results, &mult), ALEA_ERR_NULL_ARG);
    f.detectors[2].volumes = f.detectors[0].volumes;
    f.detectors[2].aperture.normal[0] = 0;
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_COMBINED, f.detectors, tally_count,
        many_source, &sphere, direct, scattered, product, results, &mult), ALEA_ERR_INVALID_ARG);
    ASSERT(direct[0] == 9 && results[0].rate == 7 && mult == 8);

    const alea_mg_material_t materials[2] = {{0}};
    const alea_direct_problem_t wrong_cells = {
        .aperture = f.detectors[0].aperture, .max_distance = f.detectors[0].max_distance,
        .region_count = 3, .n_groups = 2, .materials = materials,
        .volumes = f.detectors[0].volumes, .response = f.detectors[0].response
    };
    ASSERT_EQ(alea_direct_green_row(f.sys, &wrong_cells, direct), ALEA_ERR_INVALID_ARG);
    alea_mg_coupled_destroy(f.model);
    alea_destroy(f.sys);
}

TEST(detector_many_discards_all_tallies_after_a_late_failure) {
    many_fixture_t f = {0};
    setup_many(&f);
    if (alea_test_current_failed) return;
    const double tiny = nextafter(0, 1);
    const double invalid_normalization[] = {tiny, tiny};
    f.detectors[1].volumes = invalid_normalization;
    double direct[batch_size], scattered[batch_size], product[batch_size], mult;
    for (size_t i = 0; i < batch_size; ++i) direct[i] = scattered[i] = product[i] = 9;
    alea_detector_result_t results[tally_count];
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_COMBINED, f.detectors, tally_count,
        many_source, &sphere, direct, scattered, product, results, &mult), ALEA_ERR_OVERFLOW);
    ASSERT(mult == 0 && results[0].adjoint.converged);
    ASSERT(results[1].adjoint.iterations == 0 && results[2].adjoint.iterations == 0);
    for (size_t i = 0; i < tally_count; ++i) ASSERT(results[i].rate == 0 && results[i].forward.converged);
    for (size_t i = 0; i < batch_size; ++i) ASSERT(direct[i] == 0 && scattered[i] == 0 && product[i] == 0);
    alea_mg_coupled_destroy(f.model);
    alea_destroy(f.sys);
}

TEST(detector_many_keeps_unconverged_reports_and_clears_the_batch) {
    many_fixture_t f = {0};
    setup_many(&f);
    if (alea_test_current_failed) return;
    alea_random_ray_options_t limit = sphere;
    limit.max_iterations = 1;
    alea_detector_result_t results[tally_count];
    double mult;
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_FORWARD, f.detectors, tally_count,
        many_source, &limit, NULL, NULL, NULL, results, &mult), ALEA_OK);
    ASSERT(mult == 0);
    for (size_t i = 0; i < tally_count; ++i) {
        ASSERT(!results[i].forward.converged && results[i].forward.iterations == 1);
        ASSERT(results[i].rate == 0 && results[i].adjoint.iterations == 0);
    }

    f.detectors[0].response = (double[]){0,0};
    double direct[batch_size], scattered[batch_size], product[batch_size];
    for (size_t i = 0; i < batch_size; ++i) direct[i] = scattered[i] = 9;
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_ADJOINT, f.detectors, tally_count,
        NULL, &limit, direct, scattered, NULL, results, &mult), ALEA_OK);
    ASSERT(mult == 0 && results[0].adjoint.converged);
    ASSERT(!results[1].adjoint.converged && results[1].adjoint.iterations == 1);
    ASSERT(!results[2].adjoint.converged && results[2].adjoint.iterations == 0);
    for (size_t i = 0; i < tally_count; ++i) ASSERT(results[i].rate == 0 && results[i].forward.iterations == 0);
    for (size_t i = 0; i < batch_size; ++i) ASSERT(direct[i] == 0 && scattered[i] == 0);

    const double no_source[tally_size] = {0};
    for (size_t i = 0; i < batch_size; ++i) direct[i] = scattered[i] = product[i] = 9;
    ASSERT_EQ(alea_detector_response_many(f.sys, f.model, ALEA_RR_COMBINED, f.detectors, tally_count,
        no_source, &limit, direct, scattered, product, results, &mult), ALEA_OK);
    ASSERT(mult == 0 && results[0].adjoint.converged);
    ASSERT(!results[1].adjoint.converged && results[1].adjoint.iterations == 1);
    ASSERT(results[2].adjoint.iterations == 0);
    for (size_t i = 0; i < tally_count; ++i) ASSERT(results[i].rate == 0 && results[i].forward.converged);
    for (size_t i = 0; i < batch_size; ++i) ASSERT(direct[i] == 0 && scattered[i] == 0 && product[i] == 0);
    alea_mg_coupled_destroy(f.model);
    alea_destroy(f.sys);
}

TEST_MAIN()
