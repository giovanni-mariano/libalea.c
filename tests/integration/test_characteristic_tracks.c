// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_raycast.h"
#include "transport/characteristic.h"
#include <math.h>

TEST(characteristic_response_is_reciprocal_across_absorber) {
    /* A unit directional source and unit volumetric response in distinct
     * voids. The track spans 1.5 cm of source and 0.75 cm of detector. */
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    int absorber = alea_add_material(sys, 1);
    ASSERT(absorber >= 0);
    const double edges[] = {0, 2, 3, 4};
    for (int i = 0; i < 3; ++i) {
        int surface = alea_box_surface(sys, i+1, edges[i], edges[i+1], -1, 1, -1, 1);
        ASSERT(surface >= 0);
        int material = i == 1 ? absorber : ALEA_MATERIAL_VOID;
        ASSERT(alea_add_cell(sys, i+1, alea_halfspace(sys, surface, -1),
                             material, i == 1 ? -1.0 : 0.0, 0) >= 0);
    }

    const double origins[] = {0.5, 0, 0, 3.75, 0, 0};
    const double directions[] = {1, 0, 0, -1, 0, 0};
    const alea_raycast_batch_options_t options = {
        .struct_size = sizeof(options), .projected_depth = -1
    };
    alea_raycast_batch_result_t* tracks = alea_raycast_batch_result_create();
    ASSERT(tracks);
    ASSERT_EQ(alea_raycast_hier_batch(sys, origins, directions, 2, 3.25,
                                      &options, tracks), 0);
    const uint64_t* offsets = alea_raycast_batch_ray_offsets(tracks);
    const double* enter = alea_raycast_batch_t_enter(tracks);
    const double* exit_t = alea_raycast_batch_t_exit(tracks);
    const int32_t* cells = alea_raycast_batch_cell_ids(tracks);
    for (int ray = 0; ray < 2; ++ray) {
        int source_cell = ray == 0 ? 1 : 3;
        int response_cell = ray == 0 ? 3 : 1;
        double flux = 0.0;
        double response = 0.0;
        ASSERT_EQ(offsets[ray+1] - offsets[ray], 3);
        for (size_t j = offsets[ray]; j < offsets[ray+1]; ++j) {
            double source = cells[j] == source_cell ? 1.0 : 0.0;
            double sigma = cells[j] == 2 ? 0.8 : 0.0;
            alea_characteristic_result_t segment =
                alea_characteristic_integrate(flux, source, sigma, exit_t[j] - enter[j]);
            flux = segment.outgoing;
            if (cells[j] == response_cell) response += segment.integral;
        }
        ASSERT_NEAR(response, 1.5 * exp(-0.8) * 0.75, 1e-13);
    }
    alea_raycast_batch_result_destroy(tracks);
    alea_destroy(sys);
}

TEST_MAIN()
