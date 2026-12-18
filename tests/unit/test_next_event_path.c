// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "transport/next_event_path.h"

#include <float.h>

TEST(void_path_stops_at_escape_or_reflection_and_counts_the_boundary_endpoint) {
    const alea_boundary_type_t types[] = {
        ALEA_BOUNDARY_VACUUM, ALEA_BOUNDARY_REFLECTIVE
    };
    const double position[] = {0, 0, 0};
    const alea_nuc_particle_state_t particle = {
        ALEA_NUC_PARTICLE_PHOTON, 2.0, {1, 0, 0}, 1.0, 0.0
    };
    alea_nuc_evaluation_workspace_t workspace = {0};
    alea_rng_event_t rng;
    ASSERT_EQ(alea_rng_event_init(&rng, ALEA_RNG_PHILOX4X32_10,
        41, ALEA_RNG_DOMAIN_TEST_ONLY, 0, 0), 0);

    for (size_t i = 0; i < sizeof(types) / sizeof(types[0]); ++i) {
        alea_system_t* sys = alea_create();
        ASSERT_NOT_NULL(sys);
        int outer = alea_sphere_surface(sys, 1, 0, 0, 0, 2);
        ASSERT_TRUE(outer >= 0);
        ASSERT_EQ(alea_surface_set_boundary(sys, 1, types[i]), 0);
        ASSERT_EQ(alea_add_cell(sys, 10, alea_halfspace(sys, outer, -1),
            ALEA_MATERIAL_VOID, 0.0, 0), 0);
        alea_nuc_xsdir_t xsdir = {0};
        alea_nuc_cell_bindings_t* bindings = NULL;
        ASSERT_EQ(alea_nuc_cell_bindings_prepare(sys, &xsdir,
            ALEA_NUC_BIND_PHOTON, NULL, NULL, &bindings), ALEA_OK);
        alea_ray_navigator_t* nav = alea_ray_navigator_create(sys);
        ASSERT_NOT_NULL(nav);
        alea_transport_options_t options = {
            .max_events_per_history = 100, .max_segment_distance = 0.3
        };
        double transmission;
        alea_nav_location_t incident;
        ASSERT_EQ(alea_next_event_trace(nav, bindings, &options, &workspace,
            &rng, position, &particle, 1.5, &transmission, &incident), ALEA_OK);
        ASSERT_TRUE(transmission == 1.0);
        ASSERT_EQ(incident.kind, ALEA_NAV_VOID);
        ASSERT_EQ(incident.cell_id, 10);
        ASSERT_EQ(alea_next_event_trace(nav, bindings, &options, &workspace,
            &rng, position, &particle, 2.0, &transmission, &incident), ALEA_OK);
        ASSERT_TRUE(transmission == 1.0);
        ASSERT_EQ(incident.cell_id, 10);
        ASSERT_EQ(alea_next_event_trace(nav, bindings, &options, &workspace,
            &rng, position, &particle, nextafter(2.0, INFINITY),
            &transmission, &incident), ALEA_OK);
        ASSERT_TRUE(transmission == 0.0);
        ASSERT_EQ(incident.kind, ALEA_NAV_UNRESOLVED);
        ASSERT_EQ(alea_next_event_trace(nav, bindings, &options, &workspace,
            &rng, position, &particle, INFINITY, &transmission, &incident),
            ALEA_ERR_INVALID_ARG);
        options.max_events_per_history = 1;
        ASSERT_EQ(alea_next_event_trace(nav, bindings, &options, &workspace,
            &rng, position, &particle, 1.5, &transmission, &incident),
            ALEA_ERR_OVERFLOW);
        ASSERT_EQ(alea_rng_event_position(&rng), 0);

        alea_ray_navigator_destroy(nav);
        alea_nuc_cell_bindings_free(bindings);
        alea_destroy(sys);
    }
}

/* A pure absorber with two equally likely URR bands of 5 and 15 barns. */
static int write_slab_neutron_ace(const char* path) {
    FILE* fp = fopen(path, "w");
    if (!fp) return 0;
    fprintf(fp, "1001.80c 1.0 2.53e-8 01/01/26\nsynthetic URR absorber\n");
    for (int row = 0; row < 4; ++row)
        fprintf(fp, "0 0.0 0 0.0 0 0.0 0 0.0\n");
    fprintf(fp, "50 1001 2 1 0 0 0 0\n0 0 0 0 0 0 0 0\n");
    fprintf(fp, "1 0 11 12 13 14 15 0\n0 0 0 0 0 0 0 0\n");
    fprintf(fp, "0 0 0 0 0 0 19 0\n0 0 0 0 0 0 0 0\n");
    fprintf(fp, "1 3 10 10\n10 10 0 0\n3 3 102 0\n0 1 1 2\n10 10\n");
    fprintf(fp, "2 2 2 0 0 1 1 3\n");
    for (int row = 0; row < 2; ++row)
        fprintf(fp, "0.5 1 0.5 1.5 0 0 0 0 0.5 1.5 1 1\n");
    return fclose(fp) == 0;
}

/* Photoelectric cross section of 10 barns at 1 MeV and 12000 at 2 MeV. */
static int write_slab_photon_ace(const char* path) {
    FILE* fp = fopen(path, "w");
    if (!fp) return 0;
    fprintf(fp, "1000.31p 1.0 0.0 01/01/26\nsynthetic photoatomic absorber\n");
    for (int row = 0; row < 4; ++row)
        fprintf(fp, "0 0.0 0 0.0 0 0.0 0 0.0\n");
    fprintf(fp, "10 1 2 0 0 0 0 0\n0 0 0 0 0 0 0 0\n");
    fprintf(fp, "1 0 0 0 0 0 0 0\n");
    for (int row = 0; row < 3; ++row)
        fprintf(fp, "0 0 0 0 0 0 0 0\n");
    fprintf(fp, "0 %.17g -1e99 -1e99\n-1e99 -1e99 %.17g %.17g\n0 0\n",
        log(2.0), log(10.0), log(12000.0));
    return fclose(fp) == 0;
}

TEST(slab_attenuation_and_urr_replay_across_cells_and_distance_splits) {
    const char* neutron_path = "next_event_path_neutron.tmp";
    const char* photon_path = "next_event_path_photon.tmp";
    ASSERT_TRUE(write_slab_neutron_ace(neutron_path));
    ASSERT_TRUE(write_slab_photon_ace(photon_path));
    alea_nuc_xsdir_t* xsdir = calloc(1, sizeof(*xsdir));
    ASSERT_NOT_NULL(xsdir);
    xsdir->entries = calloc(2, sizeof(*xsdir->entries));
    ASSERT_NOT_NULL(xsdir->entries);
    xsdir->count = 2;
    xsdir->entries[0] = (alea_nuc_xsdir_entry_t){
        .zaid = "1001.80c", .type = ALEA_NUC_TABLE_CONTINUOUS_NEUTRON,
        .file_type = 1, .address = 1
    };
    xsdir->entries[1] = (alea_nuc_xsdir_entry_t){
        .zaid = "1000.31p", .type = ALEA_NUC_TABLE_PHOTOATOMIC,
        .file_type = 1, .address = 1
    };
    snprintf(xsdir->entries[0].filename, sizeof(xsdir->entries[0].filename),
        "%s", neutron_path);
    snprintf(xsdir->entries[1].filename, sizeof(xsdir->entries[1].filename),
        "%s", photon_path);

    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    int material = alea_add_material(sys, 1);
    ASSERT_TRUE(material >= 0);
    ASSERT_EQ(alea_material_add_nuclide(sys, material, 1001, ".80c", 1.0), 0);
    const double densities[] = {0.02, 0.04, 0, 0.02};
    /* Each slab shares a plane with its neighbor and a common lateral box. */
    int outer = alea_box_surface(sys, 1, -1, 5, -1, 1, -1, 1);
    ASSERT_TRUE(outer >= 0);
    ASSERT_EQ(alea_surface_set_boundary(sys, 1, ALEA_BOUNDARY_VACUUM), 0);
    int planes[3];
    for (int i = 0; i < 3; ++i) {
        planes[i] = alea_plane_surface(sys, i + 2, 1, 0, 0, -(i + 1.0));
        ASSERT_TRUE(planes[i] >= 0);
    }
    for (int i = 0; i < 4; ++i) {
        alea_node_id_t region = alea_halfspace(sys, outer, -1);
        if (i > 0) region = alea_intersection(sys, region,
            alea_halfspace(sys, planes[i - 1], +1));
        if (i < 3) region = alea_intersection(sys, region,
            alea_halfspace(sys, planes[i], -1));
        ASSERT_EQ(alea_add_cell(sys, i + 11, region, i == 2 ? ALEA_MATERIAL_VOID : material,
            densities[i], 0), i);
    }

    alea_nuc_prepare_requirements_t req = {
        .required_capabilities = ALEA_NUC_CAP_RESTRICTED_NEUTRON | ALEA_NUC_CAP_URR
    };
    alea_nuc_cell_bindings_t* bindings = NULL;
    alea_error_t err = alea_nuc_cell_bindings_prepare(sys, xsdir,
        ALEA_NUC_BIND_NEUTRON | ALEA_NUC_BIND_PHOTON, &req, NULL, &bindings);
    ASSERT_MSG(err == ALEA_OK, alea_get_error_detail());
    alea_ray_navigator_t* nav = alea_ray_navigator_create(sys);
    ASSERT_NOT_NULL(nav);
    const double position[] = {0, 0, 0};
    const alea_nuc_particle_state_t particle = {
        ALEA_NUC_PARTICLE_NEUTRON, 2.0, {1, 0, 0}, 1.0, 0.0
    };
    alea_nuc_urr_sample_t sample;
    alea_nuc_evaluation_workspace_t workspace = { .components = &sample, .capacity = 1 };
    alea_rng_event_t initial_rng;
    ASSERT_EQ(alea_rng_event_init(&initial_rng, ALEA_RNG_PHILOX4X32_10,
        41, ALEA_RNG_DOMAIN_TEST_ONLY, 0, 0), 0);
    alea_rng_event_t reference_rng = initial_rng;
    double first, second;
    ASSERT_EQ(alea_rng_event_next_uniform(&reference_rng, &first), 0);
    ASSERT_EQ(alea_rng_event_next_uniform(&reference_rng, &second), 0);
    const double first_xs = first < 0.5 ? 5.0 : 15.0;
    const double second_xs = second < 0.5 ? 5.0 : 15.0;
    const double step_limits[] = {10.0, 0.125, 0.3};
    for (size_t i = 0; i < sizeof(step_limits) / sizeof(step_limits[0]); ++i) {
        alea_transport_options_t options = {
            .max_events_per_history = 100, .max_segment_distance = step_limits[i]
        };
        alea_rng_event_t rng = initial_rng;
        double transmission;
        alea_nav_location_t incident;
        ASSERT_EQ(alea_next_event_trace(nav, bindings, &options, &workspace,
            &rng, position, &particle, 2.0, &transmission, &incident), ALEA_OK);
        ASSERT_TRUE(transmission > 0.0 && transmission < 1.0);
        ASSERT_NEAR(transmission, exp(-first_xs * (0.02 + 0.04)), 1e-14);
        ASSERT_EQ(incident.kind, ALEA_NAV_MATERIAL);
        ASSERT_EQ(incident.cell_id, 12);
        ASSERT_EQ(alea_rng_event_position(&rng), 2);

        rng = initial_rng;
        ASSERT_EQ(alea_next_event_trace(nav, bindings, &options, &workspace,
            &rng, position, &particle, 3.5, &transmission, &incident), ALEA_OK);
        ASSERT_TRUE(transmission > 0.0 && transmission < 1.0);
        ASSERT_NEAR(transmission, exp(-first_xs * (0.02 + 0.04) - second_xs * 0.01), 1e-14);
        ASSERT_EQ(incident.cell_id, 14);
        ASSERT_EQ(alea_rng_event_position(&rng), 4);

        alea_nuc_particle_state_t photon = {
            ALEA_NUC_PARTICLE_PHOTON, 1.0, {1, 0, 0}, 1.0, 0.0
        };
        ASSERT_EQ(alea_next_event_trace(nav, bindings, &options, &workspace,
            &rng, position, &photon, 3.5, &transmission, &incident), ALEA_OK);
        ASSERT_TRUE(transmission > 0.0 && transmission < 1.0);
        ASSERT_NEAR(transmission, exp(-0.7), 1e-14);
        ASSERT_EQ(incident.cell_id, 14);

        photon.energy = 2.0;
        ASSERT_EQ(alea_next_event_trace(nav, bindings, &options, &workspace,
            &rng, position, &photon, 2.0, &transmission, &incident), ALEA_OK);
        ASSERT_TRUE(transmission > 0.0 && transmission < DBL_MIN);
        ASSERT_NEAR(transmission / exp(-720.0), 1.0, 1e-10);
        ASSERT_EQ(alea_rng_event_position(&rng), 4);
    }
    alea_ray_navigator_destroy(nav);
    alea_nuc_cell_bindings_free(bindings);
    alea_destroy(sys);
    alea_nuc_xsdir_free(xsdir);
    ASSERT_EQ(remove(neutron_path), 0);
    ASSERT_EQ(remove(photon_path), 0);
}

TEST_MAIN()
