// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "transport/coupled_internal.h"

#include <float.h>

TEST(coupled_material_owns_and_reuses_packed_blocks) {
    enum { N = 2, P = 3, G = N + P, L = 1, STRIDE = G + (L + 1)*G*G };
    struct inputs {
        double neutron_total[N], photon_total[P];
        double neutron_transfer[(L + 1)*N*N], photon_transfer[(L + 1)*P*P];
        double neutron_excess[N], photon_excess[P];
        double prompt_production[N], prompt_transfer[(L + 1)*N*P];
        double uncoupled_neutron_total[N], uncoupled_photon_total[P];
        size_t mapping[5];
    } *data = malloc(sizeof(*data));
    ASSERT(data);
    *data = (struct inputs){
        .neutron_total = {1, 2}, .photon_total = {0, 2, 1},
        .neutron_transfer = {0.5, 1, 0.125, 0.5,
                            -0.25, 0.375, 0.0625, -0.5},
        .photon_transfer = {0, 0, 0, 0.25, 0.5, 0.25, 0.5, 0.25, 0.5,
                           0, 0, 0, -0.125, 0.25, -0.25, 0.375, 0, -0.5},
        .neutron_excess = {0.5, 0.125}, .photon_excess = {0, 0, 0.25},
        .prompt_production = {1, 1.5},
        .prompt_transfer = {0.125, 0.25, 0.375, 0, 0.5, 0.75,
                            -0.125, 0.125, 0, 0, -0.25, 0.5},
        .uncoupled_neutron_total = {2, 3}, .uncoupled_photon_total = {1, 2, 2},
        .mapping = {1, SIZE_MAX, 0, 1, 0},
    };
    alea_mg_coupled_material_t materials[] = {
        {.neutron = {data->neutron_total, data->neutron_transfer},
         .photon = {data->photon_total, data->photon_transfer},
         .neutron_excess = data->neutron_excess, .photon_excess = data->photon_excess,
         .prompt_production = data->prompt_production, .prompt_transfer = data->prompt_transfer},
        {.neutron = {data->uncoupled_neutron_total, data->neutron_transfer},
         .photon = {data->uncoupled_photon_total, data->photon_transfer}},
    };
    alea_mg_coupled_t* model = NULL;
    alea_error_t err = alea_mg_coupled_create(N, P, L, materials, 2, data->mapping, 5, &model);
    free(data);
    ASSERT_EQ(err, ALEA_OK);
    ASSERT(model);
    ASSERT_EQ(model->neutron_groups, N);
    ASSERT_EQ(model->photon_groups, P);
    ASSERT_EQ(model->order, L);
    ASSERT_EQ(alea_mg_coupled_solver(model), ALEA_MG_SOLVER_CLASSIC);
    ASSERT_EQ(alea_mg_coupled_moments_per_region(model), G*(L + 1)*(L + 1));
    ASSERT_EQ(model->region_count, 5);
    ASSERT_EQ(alea_mg_coupled_region_count(model), 5);
    ASSERT_EQ(model->cell_count, 5);
    ASSERT(!model->meshes && !model->first_region && !model->cuts);

    const alea_mg_material_t* coupled = &model->regions[2];
    const alea_mg_material_t* uncoupled = &model->regions[0];
    ASSERT(coupled->total == model->storage);
    ASSERT(uncoupled->total == model->storage + STRIDE);
    ASSERT(coupled->transfer == coupled->total + G);
    ASSERT(uncoupled->transfer == uncoupled->total + G);
    ASSERT(model->regions[3].total == uncoupled->total);
    ASSERT(model->regions[3].transfer == uncoupled->transfer);
    ASSERT(model->regions[4].total == coupled->total);
    ASSERT(model->regions[4].transfer == coupled->transfer);
    ASSERT(!model->regions[1].total && !model->regions[1].transfer);

    const double expected_coupled_total[G] = {1, 2, 0, 2, 1};
    const double expected_uncoupled_total[G] = {2, 3, 1, 2, 2};
    const double expected_transfer[L + 1][G][G] = {
        {{0.5, 1, 0.125, 0.25, 0.375},
         {0.125, 0.5, 0, 0.5, 0.75},
         {0, 0, 0, 0, 0},
         {0, 0, 0.25, 0.5, 0.25},
         {0, 0, 0.5, 0.25, 0.5}},
        {{-0.25, 0.375, -0.125, 0.125, 0},
         {0.0625, -0.5, 0, -0.25, 0.5},
         {0, 0, 0, 0, 0},
         {0, 0, -0.125, 0.25, -0.25},
         {0, 0, 0.375, 0, -0.5}},
    };
    const double expected_excess[5][G] = {
        {0}, {0}, {1.5, 1.625, 0, 0, 0.25}, {0}, {1.5, 1.625, 0, 0, 0.25},
    };
    for (size_t g = 0; g < G; ++g) {
        ASSERT(coupled->total[g] == expected_coupled_total[g]);
        ASSERT(uncoupled->total[g] == expected_uncoupled_total[g]);
        for (size_t l = 0; l <= L; ++l) {
            for (size_t h = 0; h < G; ++h) {
                size_t index = (l*G + g)*G + h;
                double expected = expected_transfer[l][g][h];
                ASSERT(coupled->transfer[index] == expected);
                ASSERT(uncoupled->transfer[index] == (g < N && h >= N ? 0.0 : expected));
            }
        }
        for (size_t r = 0; r < model->region_count; ++r)
            ASSERT(model->excess[r*G + g] == expected_excess[r][g]);
    }
    alea_mg_coupled_destroy(model);
}

TEST(coupled_material_all_void_without_materials) {
    const size_t mapping[] = {SIZE_MAX, SIZE_MAX};
    alea_mg_coupled_t* model = NULL;
    ASSERT_EQ(alea_mg_coupled_create(1, 2, 32, NULL, 0, mapping, 2, &model), ALEA_OK);
    ASSERT(model && !model->storage);
    for (size_t r = 0; r < 2; ++r) {
        ASSERT(!model->regions[r].total && !model->regions[r].transfer);
        for (size_t g = 0; g < 3; ++g)
            ASSERT(model->excess[r*3 + g] == 0.0);
    }
    alea_mg_coupled_destroy(model);
    alea_mg_coupled_destroy(NULL);
}

static void check_create_error(size_t neutron_groups, size_t photon_groups, size_t order,
    const alea_mg_coupled_material_t* materials, size_t material_count,
    const size_t* mapping, size_t region_count, alea_error_t expected) {
    alea_mg_coupled_t sentinel = {0};
    alea_mg_coupled_t* model = &sentinel;
    ASSERT_EQ(alea_mg_coupled_create(neutron_groups, photon_groups, order, materials,
        material_count, mapping, region_count, &model), expected);
    ASSERT(!model);
}

TEST(coupled_material_checks_dimensions_pointers_and_indices) {
    const double zero = 0.0;
    const alea_mg_coupled_material_t good = {.neutron = {&zero, &zero}, .photon = {&zero, &zero}};
    const size_t index = 0, bad_index = 1;
    ASSERT_EQ(alea_mg_coupled_create(1, 1, 0, &good, 1, &index, 1, NULL), ALEA_ERR_NULL_ARG);
    check_create_error(1, 1, 0, NULL, 1, &index, 1, ALEA_ERR_NULL_ARG);
    check_create_error(1, 1, 0, &good, 1, NULL, 1, ALEA_ERR_NULL_ARG);
    check_create_error(1, 1, 0, NULL, 0, &index, 1, ALEA_ERR_INVALID_ARG);
    check_create_error(1, 1, 0, &good, 1, &bad_index, 1, ALEA_ERR_INVALID_ARG);
    check_create_error(0, 1, 0, &good, 1, &index, 1, ALEA_ERR_INVALID_ARG);
    check_create_error(1, 0, 0, &good, 1, &index, 1, ALEA_ERR_INVALID_ARG);
    check_create_error(1, 1, 0, &good, 1, &index, 0, ALEA_ERR_INVALID_ARG);
    check_create_error(1, 1, 33, &good, 1, &index, 1, ALEA_ERR_INVALID_ARG);

    const alea_mg_coupled_material_t invalid[] = {
        {.neutron = {NULL, &zero}, .photon = {&zero, &zero}},
        {.neutron = {&zero, NULL}, .photon = {&zero, &zero}},
        {.neutron = {&zero, &zero}, .photon = {NULL, &zero}},
        {.neutron = {&zero, &zero}, .photon = {&zero, NULL}},
        {.neutron = {&zero, &zero}, .photon = {&zero, &zero}, .prompt_production = &zero},
        {.neutron = {&zero, &zero}, .photon = {&zero, &zero}, .prompt_transfer = &zero},
    };
    for (size_t i = 0; i < sizeof(invalid)/sizeof(invalid[0]); ++i) {
        const alea_mg_coupled_material_t materials[] = {good, invalid[i]};
        check_create_error(1, 1, 0, materials, 2, &index, 1, ALEA_ERR_INVALID_ARG);
    }
}

TEST(coupled_material_validates_each_coefficient_and_block) {
    const size_t index = 0;
    double nt = 1.0, pt = 1.0, nx = 0.25, px = 0.25, prod = 0.5;
    double nn[] = {1.25, -0.5}, pp[] = {1.25, 0.5}, np[] = {0.5, -0.25};
    const alea_mg_coupled_material_t material = {
        .neutron = {&nt, nn}, .photon = {&pt, pp}, .neutron_excess = &nx, .photon_excess = &px,
        .prompt_production = &prod, .prompt_transfer = np,
    };
    double* nonnegative[] = {&nt, &pt, &nx, &px, &prod, &nn[0], &pp[0], &np[0]};
    for (size_t i = 0; i < sizeof(nonnegative)/sizeof(nonnegative[0]); ++i) {
        const double invalid[] = {NAN, INFINITY, -0.125};
        double original = *nonnegative[i];
        for (size_t j = 0; j < sizeof(invalid)/sizeof(invalid[0]); ++j) {
            *nonnegative[i] = invalid[j];
            check_create_error(1, 1, 1, &material, 1, &index, 1, ALEA_ERR_INVALID_ARG);
        }
        *nonnegative[i] = original;
    }

    double* moments[] = {&nn[1], &pp[1], &np[1]};
    for (size_t i = 0; i < sizeof(moments)/sizeof(moments[0]); ++i) {
        const double invalid[] = {NAN, INFINITY, 2.0, -2.0};
        double original = *moments[i];
        for (size_t j = 0; j < sizeof(invalid)/sizeof(invalid[0]); ++j) {
            *moments[i] = invalid[j];
            check_create_error(1, 1, 1, &material, 1, &index, 1, ALEA_ERR_INVALID_ARG);
        }
        *moments[i] = original;
    }

    /* Slack in the prompt budget cannot cover the diagonal overage. */
    nn[0] = 1.375;
    np[0] = 0.25;
    check_create_error(1, 1, 1, &material, 1, &index, 1, ALEA_ERR_INVALID_ARG);
    /* Slack in the neutron budget cannot cover the prompt overage. */
    nn[0] = 1.0;
    np[0] = 0.625;
    check_create_error(1, 1, 1, &material, 1, &index, 1, ALEA_ERR_INVALID_ARG);
    np[0] = 0.5;
    pp[0] = 1.375;
    check_create_error(1, 1, 1, &material, 1, &index, 1, ALEA_ERR_INVALID_ARG);
}

TEST(coupled_material_zero_total_and_relative_row_tolerance) {
    const size_t index = 0;
    double total = 0.0, extra = 0.0, produced = 0.0, nn = 0.0;
    const double zero = 0.0;
    const alea_mg_coupled_material_t material = {
        .neutron = {&total, &nn}, .photon = {&total, &zero}, .neutron_excess = &extra,
        .prompt_production = &produced, .prompt_transfer = &zero,
    };
    extra = DBL_MIN;
    check_create_error(1, 1, 0, &material, 1, &index, 1, ALEA_ERR_INVALID_ARG);
    extra = 0;
    produced = DBL_MIN;
    check_create_error(1, 1, 0, &material, 1, &index, 1, ALEA_ERR_INVALID_ARG);
    produced = 0;
    nn = DBL_MIN;
    check_create_error(1, 1, 0, &material, 1, &index, 1, ALEA_ERR_INVALID_ARG);

    total = 1e-20;
    nn = total * (1.0 + 5e-14);
    alea_mg_coupled_t* model = NULL;
    ASSERT_EQ(alea_mg_coupled_create(1, 1, 0, &material, 1, &index, 1, &model), ALEA_OK);
    alea_mg_coupled_destroy(model);
    nn = total * (1.0 + 2e-13);
    check_create_error(1, 1, 0, &material, 1, &index, 1, ALEA_ERR_INVALID_ARG);
}

TEST(coupled_material_stores_and_validates_order_32) {
    const size_t index = 0;
    const double total = 1.0;
    const double photon[33] = {0};
    double prompt[33] = {[0] = 0.25, [32] = -0.25};
    const alea_mg_coupled_material_t material = {
        .neutron = {&total, photon}, .photon = {&total, photon},
        .prompt_production = &total, .prompt_transfer = prompt,
    };
    alea_mg_coupled_t* model = NULL;
    ASSERT_EQ(alea_mg_coupled_create(1, 1, 32, &material, 1, &index, 1, &model), ALEA_OK);
    ASSERT_EQ(model->order, 32);
    ASSERT(model->regions[0].transfer[32*4 + 1] == -0.25);
    alea_mg_coupled_destroy(model);
    prompt[32] = nextafter(-0.25, -1.0);
    check_create_error(1, 1, 32, &material, 1, &index, 1, ALEA_ERR_INVALID_ARG);
}

TEST(coupled_material_rejects_nonfinite_sums_and_dimension_overflow) {
    const size_t index = 0;
    const double photon_total[] = {DBL_MAX, 0}, zero = 0.0, huge = DBL_MAX;
    double neutron_total = DBL_MAX, diagonal[] = {DBL_MAX, DBL_MAX, 0, 0};
    double prompt[] = {DBL_MAX, DBL_MAX};
    alea_mg_coupled_material_t material = {
        .neutron = {&neutron_total, &zero}, .photon = {photon_total, diagonal},
    };
    check_create_error(1, 2, 0, &material, 1, &index, 1, ALEA_ERR_INVALID_ARG);
    diagonal[1] = 0.0;
    material.prompt_production = &huge;
    material.prompt_transfer = prompt;
    neutron_total = 1.0;
    check_create_error(1, 2, 0, &material, 1, &index, 1, ALEA_ERR_INVALID_ARG);
    prompt[1] = 0.0;
    material.neutron_excess = &huge;
    check_create_error(1, 2, 0, &material, 1, &index, 1, ALEA_ERR_INVALID_ARG);
    material.neutron_excess = NULL;
    neutron_total = DBL_MAX;
    check_create_error(1, 2, 0, &material, 1, &index, 1, ALEA_ERR_INVALID_ARG);

    /* Both block rows meet their own bounds with tolerance, but their sum overflows. */
    neutron_total = DBL_MAX/2;
    const double above_half = nextafter(neutron_total, DBL_MAX);
    material.neutron.transfer = &above_half;
    material.prompt_production = &neutron_total;
    prompt[0] = above_half;
    check_create_error(1, 2, 0, &material, 1, &index, 1, ALEA_ERR_INVALID_ARG);

    check_create_error(SIZE_MAX, 1, 0, &material, 1, &index, 1, ALEA_ERR_OVERFLOW);
    check_create_error(SIZE_MAX/2, 1, 32, &material, 1, &index, 1, ALEA_ERR_OVERFLOW);
    check_create_error(1, 2, 32, &material, SIZE_MAX/sizeof(material), &index, 1, ALEA_ERR_OVERFLOW);
    check_create_error(1, 2, 0, &material, 1, &index, SIZE_MAX/sizeof(alea_mg_material_t), ALEA_ERR_OVERFLOW);
}

TEST(coupled_material_meshed_expands_mapping_and_owns_cuts) {
    struct inputs {
        size_t mapping[6];
        alea_mg_source_mesh_t meshes[6];
        double cuts[7];
    } *data = malloc(sizeof(*data));
    ASSERT(data);
    *data = (struct inputs){
        .mapping = {0, SIZE_MAX, 1, 0, 1, SIZE_MAX},
        .meshes = {
            {.kind = ALEA_MG_MESH_X, .center = {1, 2, 3}, .cut_count = 2, .cuts = data->cuts},
            {.kind = ALEA_MG_MESH_SPHERE, .center = {4, 5, 6}, .cut_count = 1, .cuts = data->cuts + 2},
            {.kind = (alea_mg_mesh_kind_t)-1, .center = {NAN, INFINITY, NAN}, .cuts = data->cuts},
            {.kind = ALEA_MG_MESH_CYLINDER_Z, .center = {-1, -2, -3}, .cut_count = 2, .cuts = data->cuts + 3},
            {.kind = ALEA_MG_MESH_Y, .cut_count = 1, .cuts = data->cuts + 5},
            {.kind = ALEA_MG_MESH_Z, .cut_count = 1, .cuts = data->cuts + 6},
        },
        .cuts = {-2, 0, 0.5, 1, 4, -3, 0},
    };
    const double zero = 0.0, one = 1.0, two = 2.0, excess = 0.25;
    const alea_mg_coupled_material_t materials[] = {
        {.neutron = {&one, &zero}, .photon = {&two, &zero}, .neutron_excess = &excess},
        {.neutron = {&two, &zero}, .photon = {&one, &zero}, .photon_excess = &excess},
    };
    alea_mg_coupled_t* model = NULL;
    ASSERT_EQ(alea_mg_coupled_create_meshed(1, 1, 0, materials, 2,
        data->mapping, data->meshes, 6, &model), ALEA_OK);
    ASSERT(model && model->meshes && model->cuts);
    ASSERT_EQ(alea_mg_coupled_solver(model), ALEA_MG_SOLVER_CLASSIC);
    ASSERT_EQ(alea_mg_coupled_moments_per_region(model), 2);
    ASSERT(model->meshes != data->meshes && model->cuts != data->cuts);
    free(data);

    ASSERT_EQ(model->cell_count, 6);
    ASSERT_EQ(alea_mg_coupled_region_count(model), 13);
    const size_t first[] = {0, 3, 5, 6, 9, 11};
    const size_t counts[] = {2, 1, 0, 2, 1, 1};
    const alea_mg_mesh_kind_t kinds[] = {
        ALEA_MG_MESH_X, ALEA_MG_MESH_SPHERE, ALEA_MG_MESH_X,
        ALEA_MG_MESH_CYLINDER_Z, ALEA_MG_MESH_Y, ALEA_MG_MESH_Z,
    };
    const double centers[][3] = {{1, 2, 3}, {4, 5, 6}, {0}, {-1, -2, -3}, {0}, {0}};
    const double cuts[] = {-2, 0, 0.5, 1, 4, -3, 0};
    for (size_t c = 0; c < model->cell_count; ++c) {
        ASSERT_EQ(model->first_region[c], first[c]);
        const alea_mg_source_mesh_t* mesh = &model->meshes[c];
        ASSERT_EQ(mesh->cut_count, counts[c]);
        if (!counts[c]) {
            ASSERT(!mesh->cuts);
            continue;
        }
        ASSERT_EQ(mesh->kind, kinds[c]);
        for (size_t axis = 0; axis < 3; ++axis)
            ASSERT(mesh->center[axis] == centers[c][axis]);
        size_t offset = first[c] - c;
        ASSERT(mesh->cuts == model->cuts + offset);
        for (size_t i = 0; i < counts[c]; ++i)
            ASSERT(mesh->cuts[i] == cuts[offset + i]);
    }

    const alea_mg_material_t* first_material = &model->regions[0];
    const alea_mg_material_t* second_material = &model->regions[5];
    ASSERT(first_material->total && first_material->transfer);
    ASSERT(second_material->total && second_material->transfer);
    ASSERT(first_material->total[0] == one && second_material->total[0] == two);
    ASSERT(first_material->total != second_material->total);
    const alea_mg_material_t* expected[] = {
        first_material, first_material, first_material, NULL, NULL, second_material,
        first_material, first_material, first_material, second_material, second_material,
        NULL, NULL,
    };
    for (size_t r = 0; r < model->region_count; ++r) {
        const alea_mg_material_t* material = expected[r];
        ASSERT(model->regions[r].total == (material ? material->total : NULL));
        ASSERT(model->regions[r].transfer == (material ? material->transfer : NULL));
        ASSERT(model->excess[r*2] == (material == first_material ? excess : 0.0));
        ASSERT(model->excess[r*2 + 1] == (material == second_material ? excess : 0.0));
    }
    alea_mg_coupled_destroy(model);
}

TEST(coupled_material_meshed_accepts_all_unsplit_void_cells) {
    const size_t mapping[] = {SIZE_MAX, SIZE_MAX};
    const alea_mg_source_mesh_t meshes[] = {{0}, {0}};
    alea_mg_coupled_t* model = NULL;
    ASSERT_EQ(alea_mg_coupled_create_meshed(1, 1, 0, NULL, 0, mapping, meshes, 2, &model), ALEA_OK);
    ASSERT_EQ(alea_mg_coupled_region_count(model), 2);
    ASSERT_EQ(alea_mg_coupled_region_count(NULL), 0);
    ASSERT(model->meshes && model->first_region && !model->cuts && !model->storage);
    for (size_t c = 0; c < 2; ++c) {
        ASSERT_EQ(model->first_region[c], c);
        ASSERT(!model->meshes[c].cut_count && !model->meshes[c].cuts);
        ASSERT(!model->regions[c].total && !model->regions[c].transfer);
    }
    alea_mg_coupled_destroy(model);
}

static void check_create_meshed_error(size_t neutron_groups, size_t photon_groups, size_t order,
    const alea_mg_coupled_material_t* materials, size_t material_count,
    const size_t* mapping, const alea_mg_source_mesh_t* meshes, size_t cell_count,
    alea_error_t expected) {
    alea_mg_coupled_t sentinel = {0};
    alea_mg_coupled_t* model = &sentinel;
    ASSERT_EQ(alea_mg_coupled_create_meshed(neutron_groups, photon_groups, order, materials,
        material_count, mapping, meshes, cell_count, &model), expected);
    ASSERT(!model);
}

TEST(coupled_material_meshed_rejects_invalid_inputs) {
    const size_t vacuum = SIZE_MAX, index = 0;
    const alea_mg_source_mesh_t empty = {0};
    const alea_mg_coupled_material_t invalid_material = {0};
    ASSERT_EQ(alea_mg_coupled_create_meshed(1, 1, 0, NULL, 0, &vacuum, &empty, 1, NULL),
        ALEA_ERR_NULL_ARG);
    check_create_meshed_error(1, 1, 0, NULL, 0, &vacuum, NULL, 1, ALEA_ERR_NULL_ARG);
    check_create_meshed_error(1, 1, 0, NULL, 0, NULL, &empty, 1, ALEA_ERR_NULL_ARG);
    check_create_meshed_error(1, 1, 0, NULL, 1, &index, &empty, 1, ALEA_ERR_NULL_ARG);
    check_create_meshed_error(1, 1, 0, NULL, 0, &vacuum, &empty, 0, ALEA_ERR_INVALID_ARG);
    check_create_meshed_error(0, 1, 0, NULL, 0, &vacuum, &empty, 1, ALEA_ERR_INVALID_ARG);
    check_create_meshed_error(1, 0, 0, NULL, 0, &vacuum, &empty, 1, ALEA_ERR_INVALID_ARG);
    check_create_meshed_error(1, 1, 33, NULL, 0, &vacuum, &empty, 1, ALEA_ERR_INVALID_ARG);
    check_create_meshed_error(1, 1, 0, NULL, 0, &index, &empty, 1, ALEA_ERR_INVALID_ARG);
    check_create_meshed_error(1, 1, 0, &invalid_material, 1, &index, &empty, 1, ALEA_ERR_INVALID_ARG);

    const double good[] = {1, 2}, reversed[] = {2, 1}, equal[] = {1, 1};
    const double nan_cut[] = {1, NAN}, infinite_cut[] = {1, INFINITY}, nonpositive[] = {-1, 0};
    const alea_mg_source_mesh_t invalid[] = {
        {.kind = ALEA_MG_MESH_X, .cut_count = 1},
        {.kind = (alea_mg_mesh_kind_t)-1, .cut_count = 1, .cuts = good},
        {.kind = ALEA_MG_MESH_Y, .center = {NAN, 1, 2}, .cut_count = 1, .cuts = good},
        {.kind = ALEA_MG_MESH_Z, .center = {1, INFINITY, 2}, .cut_count = 1, .cuts = good},
        {.kind = ALEA_MG_MESH_CYLINDER_Z, .center = {1, 2, -INFINITY}, .cut_count = 1, .cuts = good},
        {.kind = ALEA_MG_MESH_X, .cut_count = 2, .cuts = reversed},
        {.kind = ALEA_MG_MESH_X, .cut_count = 2, .cuts = equal},
        {.kind = ALEA_MG_MESH_X, .cut_count = 2, .cuts = nan_cut},
        {.kind = ALEA_MG_MESH_X, .cut_count = 2, .cuts = infinite_cut},
        {.kind = ALEA_MG_MESH_SPHERE, .cut_count = 1, .cuts = nonpositive + 1},
        {.kind = ALEA_MG_MESH_CYLINDER_Z, .cut_count = 2, .cuts = nonpositive},
    };
    for (size_t i = 0; i < sizeof(invalid)/sizeof(invalid[0]); ++i)
        check_create_meshed_error(1, 1, 0, NULL, 0, &vacuum, &invalid[i], 1, ALEA_ERR_INVALID_ARG);
}

TEST(coupled_material_meshed_rejects_dimension_overflow) {
    const size_t mapping[] = {SIZE_MAX, SIZE_MAX};
    const alea_mg_coupled_material_t material = {0};
    alea_mg_source_mesh_t meshes[2] = {{0}, {0}};
    check_create_meshed_error(SIZE_MAX, 1, 0, NULL, 0, mapping, meshes, 1, ALEA_ERR_OVERFLOW);
    check_create_meshed_error(SIZE_MAX/2, 1, 32, NULL, 0, mapping, meshes, 1, ALEA_ERR_OVERFLOW);
    check_create_meshed_error(1, 2, 32, &material, SIZE_MAX/sizeof(material),
        mapping, meshes, 1, ALEA_ERR_OVERFLOW);
    check_create_meshed_error(1, 1, 0, NULL, 0, mapping, meshes,
        SIZE_MAX/sizeof(*meshes) + 1, ALEA_ERR_OVERFLOW);

    meshes[0].cut_count = SIZE_MAX;
    check_create_meshed_error(1, 1, 0, NULL, 0, mapping, meshes, 1, ALEA_ERR_OVERFLOW);
    meshes[0].cut_count = SIZE_MAX - 2;
    meshes[1].cut_count = 1;
    check_create_meshed_error(1, 1, 0, NULL, 0, mapping, meshes, 2, ALEA_ERR_OVERFLOW);
    meshes[0].cut_count = SIZE_MAX/sizeof(double);
    check_create_meshed_error(1, 1, 0, NULL, 0, mapping, meshes, 1, ALEA_ERR_OVERFLOW);
    meshes[0].cut_count = SIZE_MAX/(3*sizeof(double));
    check_create_meshed_error(1, 2, 0, NULL, 0, mapping, meshes, 1, ALEA_ERR_OVERFLOW);
}

TEST(coupled_material_configured_pads_physical_planes) {
    enum { N = 2, P = 3, G = N + P, L = 2 };
    const double neutron_total[N] = {2, 1}, photon_total[P] = {1, 2, 3};
    const double neutron_transfer[N*N] = {0.25, 0.5, 0.125, 0.375};
    const double photon_transfer[(L + 1)*P*P] = {
        0.25, 0.5, 0, 0, 0.5, 0.125, 0.25, 0, 0.75,
        0.125, 0.25, 0, 0, 0.25, 0, -0.125, 0, 0.25,
        -0.125, 0, 0, 0, 0.125, -0.0625, 0.25, 0, -0.25,
    };
    const double prompt_production[N] = {1, 2}, prompt_transfer[2*N*P] = {
        0.125, 0.25, 0.375, 0, 0.5, 0.75,
        -0.125, 0.125, 0, 0, -0.25, 0.5,
    };
    const double neutron_excess[N] = {0, 0.25}, photon_excess[P] = {0.5, 0, 0.25};
    const alea_mg_coupled_material_t material = {
        .neutron = {neutron_total, neutron_transfer},
        .photon = {photon_total, photon_transfer},
        .neutron_excess = neutron_excess, .photon_excess = photon_excess,
        .prompt_production = prompt_production, .prompt_transfer = prompt_transfer,
    };
    double padded_neutron[(L + 1)*N*N] = {0}, padded_prompt[(L + 1)*N*P] = {0};
    memcpy(padded_neutron, neutron_transfer, sizeof(neutron_transfer));
    memcpy(padded_prompt, prompt_transfer, sizeof(prompt_transfer));
    alea_mg_coupled_material_t padded = material;
    padded.neutron.transfer = padded_neutron;
    padded.prompt_transfer = padded_prompt;

    const size_t mapping = 0;
    alea_mg_coupled_t* reference = NULL;
    ASSERT_EQ(alea_mg_coupled_create(N, P, L, &padded, 1, &mapping, 1, &reference), ALEA_OK);
    const alea_mg_solver_t requests[] = {ALEA_MG_SOLVER_CLASSIC, ALEA_MG_SOLVER_COMPACT, ALEA_MG_SOLVER_AUTO};
    for (size_t i = 0; i < sizeof(requests)/sizeof(requests[0]); ++i) {
        const alea_mg_angular_config_t config = {0, L, 1, requests[i]};
        alea_mg_coupled_t* model = NULL;
        ASSERT_EQ(alea_mg_coupled_create_configured(N, P, &config, &material, 1,
            &mapping, NULL, NULL, 1, &model), ALEA_OK);
        const bool compact = requests[i] != ALEA_MG_SOLVER_CLASSIC;
        size_t neutron_moments = compact ? 4 : 9;
        ASSERT_EQ(alea_mg_coupled_solver(model), compact ? ALEA_MG_SOLVER_COMPACT : ALEA_MG_SOLVER_CLASSIC);
        ASSERT_EQ(model->neutron_moments, neutron_moments);
        ASSERT_EQ(model->photon_moments, 9);
        ASSERT_EQ(model->order, L);
        ASSERT_EQ(alea_mg_coupled_moments_per_region(model), N*neutron_moments + P*9);
        ASSERT(memcmp(model->regions[0].total, reference->regions[0].total, G*sizeof(double)) == 0);
        ASSERT(memcmp(model->regions[0].transfer, reference->regions[0].transfer,
            (L + 1)*G*G*sizeof(double)) == 0);
        ASSERT(memcmp(model->excess, reference->excess, G*sizeof(double)) == 0);
        alea_mg_coupled_destroy(model);
    }
    alea_mg_coupled_destroy(reference);
}

TEST(coupled_material_configured_expands_meshes_and_boxes) {
    const size_t mapping[] = {0, SIZE_MAX, 0};
    double mesh_cut = 0.5, box_cut = 0.0;
    const alea_mg_source_mesh_t meshes[] = {
        {.kind = ALEA_MG_MESH_Y, .cut_count = 1, .cuts = &mesh_cut}, {0}, {0},
    };
    const alea_mg_refinement_box_t boxes[] = {
        {.remainder = 0},
        {.lo = {-1, -1, -1}, .hi = {1, 1, 1}, .cut_count = {1, 0, 0},
         .cuts = {&box_cut}, .remainder = 1},
        {.remainder = 0},
    };
    const double total = 1, neutron[] = {0.5, 0.25}, photon = 0.5;
    const double prompt[] = {0.25, 0.125, -0.125};
    const alea_mg_coupled_material_t material = {
        .neutron = {&total, neutron}, .photon = {&total, &photon},
        .prompt_production = &total, .prompt_transfer = prompt,
    };
    alea_mg_angular_config_t config = {1, 0, 2, ALEA_MG_SOLVER_AUTO};
    alea_mg_coupled_t* model = NULL;
    ASSERT_EQ(alea_mg_coupled_create_configured(1, 1, &config, &material, 1,
        mapping, meshes, boxes, 3, &model), ALEA_OK);
    ASSERT_EQ(alea_mg_coupled_solver(model), ALEA_MG_SOLVER_CLASSIC);
    ASSERT_EQ(alea_mg_coupled_moments_per_region(model), 18);
    ASSERT_EQ(alea_mg_coupled_region_count(model), 6);
    ASSERT_EQ(model->first_region[0], 0);
    ASSERT_EQ(model->first_region[1], 2);
    ASSERT_EQ(model->first_region[2], 5);
    ASSERT(model->regions[1].transfer == model->regions[5].transfer);
    ASSERT(model->regions[5].transfer[2*4 + 1] == prompt[2]);
    ASSERT(!model->regions[2].total && !model->regions[4].total);
    mesh_cut = 0.75;
    box_cut = 0.25;
    ASSERT(model->meshes[0].cuts[0] == 0.5 && model->boxes[1].cuts[0][0] == 0.0);
    alea_mg_coupled_destroy(model);

    config.solver = ALEA_MG_SOLVER_COMPACT;
    ASSERT_EQ(alea_mg_coupled_create_configured(1, 1, &config, &material, 1,
        mapping, NULL, boxes, 3, &model), ALEA_OK);
    ASSERT_EQ(alea_mg_coupled_solver(model), ALEA_MG_SOLVER_COMPACT);
    ASSERT_EQ(alea_mg_coupled_moments_per_region(model), 18);
    ASSERT_EQ(alea_mg_coupled_region_count(model), 5);
    ASSERT_EQ(model->first_region[1], 1);
    ASSERT_EQ(model->first_region[2], 4);
    ASSERT_EQ(model->meshes[2].cut_count, 0);
    ASSERT(model->regions[0].transfer == model->regions[4].transfer);
    alea_mg_coupled_destroy(model);

    ASSERT_EQ(alea_mg_coupled_create_configured(1, 1, &config, &material, 1,
        mapping, meshes, NULL, 3, &model), ALEA_OK);
    ASSERT_EQ(alea_mg_coupled_region_count(model), 4);
    ASSERT_EQ(model->first_region[2], 3);
    alea_mg_coupled_destroy(model);
}

TEST(coupled_material_configured_rejects_invalid_orders_solver_and_moments) {
    const size_t mapping = 0;
    const double total = 1, neutron[] = {0.25, -0.25}, photon = 0.125;
    double prompt[] = {0.25, 0.125, -0.25};
    const alea_mg_coupled_material_t material = {
        .neutron = {&total, neutron}, .photon = {&total, &photon},
        .prompt_production = &total, .prompt_transfer = prompt,
    };
    const alea_mg_angular_config_t invalid[] = {
        {33, 0, 2, ALEA_MG_SOLVER_AUTO},
        {1, SIZE_MAX, 2, ALEA_MG_SOLVER_AUTO},
        {1, 0, 33, ALEA_MG_SOLVER_AUTO},
        {1, 0, 2, (alea_mg_solver_t)3},
    };
    const alea_mg_angular_config_t config = {1, 0, 2, ALEA_MG_SOLVER_COMPACT};
    alea_mg_coupled_t sentinel = {0};
    alea_mg_coupled_t* model = &sentinel;
    ASSERT_EQ(alea_mg_coupled_create_configured(1, 1, NULL, &material, 1,
        &mapping, NULL, NULL, 1, &model), ALEA_ERR_NULL_ARG);
    ASSERT(!model);
    for (size_t i = 0; i < sizeof(invalid)/sizeof(invalid[0]); ++i) {
        model = &sentinel;
        ASSERT_EQ(alea_mg_coupled_create_configured(1, 1, &invalid[i], &material, 1,
            &mapping, NULL, NULL, 1, &model), ALEA_ERR_INVALID_ARG);
        ASSERT(!model);
    }

    model = &sentinel;
    ASSERT_EQ(alea_mg_coupled_create_configured(SIZE_MAX, 1, &config, &material, 1,
        &mapping, NULL, NULL, 1, &model), ALEA_ERR_OVERFLOW);
    ASSERT(!model);

    const double cut = 0;
    const alea_mg_source_mesh_t mesh = {.cut_count = 1, .cuts = &cut};
    const alea_mg_refinement_box_t box = {.lo = {-1, -1, -1}, .hi = {1, 1, 1}};
    model = &sentinel;
    ASSERT_EQ(alea_mg_coupled_create_configured(1, 1, &config, &material, 1,
        &mapping, &mesh, &box, 1, &model), ALEA_ERR_INVALID_ARG);
    ASSERT(!model);

    prompt[2] = nextafter(-0.25, -1.0);
    model = &sentinel;
    ASSERT_EQ(alea_mg_coupled_create_configured(1, 1, &config, &material, 1,
        &mapping, NULL, NULL, 1, &model), ALEA_ERR_INVALID_ARG);
    ASSERT(!model);
    ASSERT_EQ(alea_mg_coupled_solver(NULL), ALEA_MG_SOLVER_CLASSIC);
    ASSERT_EQ(alea_mg_coupled_moments_per_region(NULL), 0);
}

TEST_MAIN()
