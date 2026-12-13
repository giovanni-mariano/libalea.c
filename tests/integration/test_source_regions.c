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

/* A vacuum half-sphere and a converting half-sphere. Split the converter
 * at x=1, either in the CSG or solely in the source model. */
static void solve_slabs(int overlay, observables_t* out) {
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
        .neutron = {(double[]){.8}, (double[]){.25,.04}},
        .photon = {(double[]){.6}, (double[]){.19,-.03}},
        .prompt_production = (double[]){.75}, .prompt_transfer = (double[]){.7,.15}
    };
    const size_t map[] = {SIZE_MAX, 0, 0};
    alea_mg_coupled_t* model = NULL;
    if (overlay) {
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
    solve_slabs(0, &x);
    if (alea_test_current_failed) return;
    solve_slabs(1, &y);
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

TEST_MAIN()
