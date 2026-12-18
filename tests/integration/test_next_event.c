// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_transport.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Constant neutron elastic and capture rates. Capture produces prompt photons
 * through an isotropic, correlated energy-angle law. */
static int write_neutron_ace(const char* path) {
    FILE* fp = fopen(path, "w");
    if (!fp) return 0;
    fputs("1001.80c 1.0 2.53e-8 01/01/26\nsynthetic n-gamma slab\n", fp);
    for (int i = 0; i < 4; ++i)
        fputs("0 0.0 0 0.0 0 0.0 0 0.0\n", fp);
    fputs("58 1001 2 1 0 1 0 0\n0 0 0 0 0 0 0 0\n", fp);
    fputs("1 0 11 12 13 14 15 0\n0 0 0 57 19 20 21 31\n"
          "46 32 33 44 0 0 0 0\n0 0 0 0 0 0 0 0\n", fp);
    const double xss[] = {
        1e-8, 3, 10, 10, 7, 7, 3, 3, 0, 0,
        102, 0, 0, 1, 1, 2, 7, 7,
        102001, 1, 12, 102, 1, 2, 2, 2,
        1.0, 2.0, 0.5, 1.5, 1, 1,
        0, 2, 10, 0, 2, 1.0, 2.0, 1.0, 1.0,
        2, 0.9, 1, 102, 1, 1.0, 4,
        2, 2, -1.0, 1.0, 0.5, 0.5, 0.0, 1.0,
        5.0, 15.0
    };
    for (size_t i = 0; i < sizeof(xss)/sizeof(xss[0]); ++i)
        fprintf(fp, "%.17g%c", xss[i], i % 4 == 3 ? '\n' : ' ');
    return fclose(fp) == 0;
}

/* Constant incoherent, coherent and photoelectric cross sections. */
static int write_photon_ace(const char* path) {
    FILE* fp = fopen(path, "w");
    if (!fp) return 0;
    fputs("1000.31p 1.0 0.0 01/01/26\nsynthetic photoatomic slab\n", fp);
    for (int i = 0; i < 4; ++i)
        fputs("0 0.0 0 0.0 0 0.0 0 0.0\n", fp);
    fputs("167 1 2 6 0 0 0 0\n0 0 0 0 0 0 0 0\n", fp);
    fputs("1 11 32 142 166 0 0 0\n0 0 0 0 0 0 0 0\n"
          "0 0 0 0 0 0 0 0\n0 0 0 0 0 0 0 0\n", fp);
    double xss[167] = {log(0.001), log(20.0)};
    for (int i = 0; i < 21; ++i) xss[10 + i] = i;
    for (int i = 0; i < 55; ++i) xss[31 + i] = xss[86 + i] = i;
    const double fluorescence[] = {
        0.02, 0.02, 0.12, 0.12, 0.12, 0.12,
        0.2, 1.0, 2.0, 3.0, 4.0, 5.0,
        0.0, 0.3, 1.0, 2.0, 3.0, 4.0,
        0.0, 0.015, 0.09, 0.10, 0.11, 0.115
    };
    memcpy(&xss[141], fluorescence, sizeof(fluorescence));
    xss[165] = xss[166] = 0.5;
    for (size_t i = 0; i < sizeof(xss)/sizeof(xss[0]); ++i)
        fprintf(fp, "%.17g%c", xss[i], i % 4 == 3 ? '\n' : ' ');
    return fclose(fp) == 0;
}

static double variance(const alea_tally_view_t* view) {
    double n = view->histories;
    return (view->sum_squared[0] - view->sum[0]*view->sum[0]/n) / (n - 1);
}

TEST(next_event_slab_matches_analogue_and_preserves_history_replay) {
    const char* neutron_path = "next_event_neutron.tmp";
    const char* photon_path = "next_event_photon.tmp";
    ASSERT(write_neutron_ace(neutron_path));
    ASSERT(write_photon_ace(photon_path));
    alea_nuc_xsdir_entry_t entries[] = {
        {.zaid = "1001.80c", .filename = "next_event_neutron.tmp",
         .type = ALEA_NUC_TABLE_CONTINUOUS_NEUTRON, .file_type = 1, .address = 1},
        {.zaid = "1000.31p", .filename = "next_event_photon.tmp",
         .type = ALEA_NUC_TABLE_PHOTOATOMIC, .file_type = 1, .address = 1}
    };
    alea_nuc_xsdir_t* xsdir = calloc(1, sizeof(*xsdir));
    ASSERT_NOT_NULL(xsdir);
    xsdir->entries = malloc(sizeof(entries));
    ASSERT_NOT_NULL(xsdir->entries);
    memcpy(xsdir->entries, entries, sizeof(entries));
    xsdir->count = xsdir->capacity = sizeof(entries)/sizeof(entries[0]);

    alea_system_t* sys = alea_create();
    ASSERT_NOT_NULL(sys);
    int box = alea_box_surface(sys, 1, -6, 6, -6, 6, 0, 5);
    int slab_end = alea_plane_surface(sys, 2, 0, 0, 1, -2);
    int mirror = alea_plane_surface(sys, 3, 0, 0, 1, -4);
    int material = alea_add_material(sys, 1);
    ASSERT(box >= 0 && slab_end >= 0 && mirror >= 0 && material >= 0);
    ASSERT_EQ(alea_material_add_nuclide(sys, material, 1001, NULL, 1), 0);
    alea_node_id_t inside = alea_halfspace(sys, box, -1);
    ASSERT_EQ(alea_add_cell(sys, 1, alea_intersection(sys, inside,
        alea_halfspace(sys, slab_end, -1)), material, 0.35, 0), 0);
    alea_node_id_t void_slab = alea_intersection(sys,
        alea_halfspace(sys, slab_end, 1), alea_halfspace(sys, mirror, -1));
    ASSERT_EQ(alea_add_cell(sys, 2, alea_intersection(sys, inside, void_slab),
                            ALEA_MATERIAL_VOID, 0, 0), 1);
    ASSERT_EQ(alea_surface_set_boundary(sys, 1, ALEA_BOUNDARY_VACUUM), 0);
    ASSERT_EQ(alea_surface_set_boundary(sys, 3, ALEA_BOUNDARY_REFLECTIVE), 0);

    const alea_nuc_prepare_requirements_t req = {
        .required_capabilities = ALEA_NUC_CAP_RESTRICTED_NEUTRON |
                                 ALEA_NUC_CAP_PHOTON_PRODUCTION
    };
    alea_nuc_cell_bindings_t* bindings = NULL;
    ASSERT_MSG(alea_nuc_cell_bindings_prepare(sys, xsdir,
        ALEA_NUC_BIND_NEUTRON | ALEA_NUC_BIND_PHOTON, &req, NULL, &bindings) == ALEA_OK,
        alea_get_error_detail());
    alea_tally_plan_t* plan = alea_tally_plan_create(sys);
    ASSERT_NOT_NULL(plan);
    alea_tally_spec_t spec = {
        .score = ALEA_TALLY_SURFACE_CURRENT, .domain = ALEA_TALLY_SURFACE,
        .time_min = 1e-9, .time_max = 2e-8
    };
    const uint32_t masks[] = {ALEA_TALLY_NEUTRON, ALEA_TALLY_PHOTON, ALEA_TALLY_PHOTON};
    const alea_tally_surface_t disks[] = {
        {.shape = ALEA_TALLY_DISK, .history = ALEA_TALLY_COLLIDED,
         .center = {0.6, 0.15, 1.5}, .normal = {0, 0, -1}, .radius = 0.8, .mu_min = 0.7},
        {.shape = ALEA_TALLY_DISK, .history = ALEA_TALLY_COLLIDED,
         .center = {0.6, 0.15, 1.5}, .normal = {0, 0, -1}, .radius = 0.8, .mu_min = 0.7},
        /* This disk accepts only mirror-returning flights from the material. */
        {.shape = ALEA_TALLY_DISK, .history = ALEA_TALLY_COLLIDED,
         .center = {0.35, -0.15, 3}, .normal = {0, 0, 1}, .radius = 1.5}
    };
    const size_t disk_count = sizeof(disks)/sizeof(disks[0]);
    for (size_t i = 0; i < disk_count; ++i) {
        spec.particle_mask = masks[i];
        ASSERT_EQ(alea_tally_plan_add_surface(plan, &spec, &disks[i], NULL), ALEA_OK);
    }

    const alea_transport_source_t source = {
        .position = {0, 0, 0.1},
        .particle = {ALEA_NUC_PARTICLE_NEUTRON, 2, {5e-7, 0, 1}, 1.25, 1e-9}
    };
    alea_transport_options_t options = {
        .histories = 16000, .history_offset = 401, .seed = 77351,
        .max_events_per_history = 300, .max_segment_distance = 1.25,
        .navigation_validation = ALEA_NAV_VALIDATE_TRANSPORT, .tally_plan = plan
    };
    alea_transport_failure_t failure = {0};
    alea_transport_result_t analogue = {0}, scored = {0};
    ASSERT_MSG(alea_transport_run_fixed_source(sys, bindings, &source, &options,
        &analogue, &failure) == ALEA_OK, alea_get_error_detail());
    for (size_t i = 0; i < disk_count; ++i) {
        spec.particle_mask = masks[i];
        ASSERT_EQ(alea_tally_plan_add_next_event_disk(plan, &spec, &disks[i], NULL), ALEA_OK);
    }
    ASSERT_MSG(alea_transport_run_fixed_source(sys, bindings, &source, &options,
        &scored, &failure) == ALEA_OK, alea_get_error_detail());

    ASSERT(scored.emitted_photons > 0 && scored.photon_collisions > 0 && scored.reflections > 0);
    ASSERT_EQ(scored.collisions, analogue.collisions);
    ASSERT_EQ(scored.photon_collisions, analogue.photon_collisions);
    ASSERT_EQ(scored.emitted_photons, analogue.emitted_photons);
    ASSERT_EQ(scored.absorbed, analogue.absorbed);
    ASSERT_EQ(scored.leaked, analogue.leaked);
    ASSERT_EQ(scored.reflections, analogue.reflections);
    ASSERT(memcmp(scored.track_length, analogue.track_length,
                  scored.cell_count * sizeof(double)) == 0);
    ASSERT(memcmp(scored.track_length_squared, analogue.track_length_squared,
                  scored.cell_count * sizeof(double)) == 0);

    for (size_t i = 0; i < disk_count; ++i) {
        alea_tally_view_t baseline, physical, next_event;
        ASSERT_EQ(alea_tally_results_view(analogue.tallies, i, &baseline), ALEA_OK);
        ASSERT_EQ(alea_tally_results_view(scored.tallies, i, &physical), ALEA_OK);
        ASSERT_EQ(alea_tally_results_view(scored.tallies, disk_count + i, &next_event), ALEA_OK);
        ASSERT(baseline.sum[0] > 0 && next_event.sum[0] > 0);
        ASSERT(baseline.sum[0] == physical.sum[0]);
        ASSERT(baseline.sum_squared[0] == physical.sum_squared[0]);
        if (i == disk_count - 1) {
            ASSERT(next_event.sum[0] == physical.sum[0]);
            ASSERT(next_event.sum_squared[0] == physical.sum_squared[0]);
        } else {
            const double n = next_event.histories;
            /* Shared transport correlates the estimators. Bound the standard
             * error of their difference using the sum of marginal errors. */
            const double error_bound = sqrt(variance(&physical)/n) +
                                       sqrt(variance(&next_event)/n);
            ASSERT_NEAR(next_event.sum[0]/n, physical.sum[0]/n, 5 * error_bound);
            ASSERT(variance(&next_event) < variance(&physical));
        }
    }

    /* A selected history range has the same moments when run one at a time. */
    options.histories = 48;
    options.history_offset += 127;
    alea_transport_result_t batch = {0};
    ASSERT_MSG(alea_transport_run_fixed_source(sys, bindings, &source, &options,
        &batch, &failure) == ALEA_OK, alea_get_error_detail());
    double sum[3] = {0}, sum_squared[3] = {0};
    options.histories = 1;
    for (uint32_t j = 0; j < 48; ++j, ++options.history_offset) {
        alea_transport_result_t replay = {0};
        ASSERT_MSG(alea_transport_run_fixed_source(sys, bindings, &source, &options,
            &replay, &failure) == ALEA_OK, alea_get_error_detail());
        for (size_t i = 0; i < disk_count; ++i) {
            alea_tally_view_t view;
            ASSERT_EQ(alea_tally_results_view(replay.tallies, disk_count + i, &view), ALEA_OK);
            sum[i] += view.sum[0];
            sum_squared[i] += view.sum_squared[0];
        }
        alea_transport_result_free(&replay);
    }
    ASSERT(sum[0] > 0 && sum[1] > 0);
    for (size_t i = 0; i < disk_count; ++i) {
        alea_tally_view_t view;
        ASSERT_EQ(alea_tally_results_view(batch.tallies, disk_count + i, &view), ALEA_OK);
        ASSERT(view.sum[0] == sum[i] && view.sum_squared[0] == sum_squared[i]);
    }

    alea_transport_result_free(&batch);
    alea_transport_result_free(&scored);
    alea_transport_result_free(&analogue);
    alea_tally_plan_free(plan);
    alea_nuc_cell_bindings_free(bindings);
    alea_nuc_xsdir_free(xsdir);
    alea_destroy(sys);
    remove(photon_path);
    remove(neutron_path);
}

TEST_MAIN()
