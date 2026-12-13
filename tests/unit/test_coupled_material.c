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
    ASSERT_EQ(model->region_count, 5);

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

TEST_MAIN()
