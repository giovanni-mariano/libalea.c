// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

/* D023 sphere with the D024 source mesh. Compare uniform neutron emission
 * with the same total emission confined to the inner half of the radius.
 * All standard errors measure chord sampling at fixed discretization. */
#include "alea_diagnostics.h"
#include <math.h>
#include <stdio.h>

int main(void) {
    enum { shells = 10, entries = 2*shells };
    int status = 1;
    alea_system_t* sys = alea_create();
    alea_mg_coupled_t* model = NULL;
    if (!sys) return 1;
    int surface = alea_sphere_surface(sys, 1, 0, 0, 0, 2);
    int material = alea_add_material(sys, 1);
    if (surface < 0 || material < 0 ||
        alea_add_cell(sys, 1, alea_halfspace(sys, surface, -1), material, -1, 0) != 0)
        goto done;

    const alea_mg_coupled_material_t blocks = {
        .neutron = {(double[]){.9}, (double[]){0}},
        .photon = {(double[]){.6}, (double[]){.24}},
        .prompt_production = (double[]){1.2}, .prompt_transfer = (double[]){1.08}
    };
    double cuts[shells-1], volumes[shells], uniform[entries] = {0}, core[entries] = {0};
    double previous = 0;
    for (size_t j = 0; j < shells; ++j) {
        double r = 2.0*(j+1)/shells;
        if (j+1 < shells) cuts[j] = r;
        double enclosed = 4*acos(-1.0)*r*r*r/3;
        volumes[j] = enclosed - previous;
        previous = enclosed;
        uniform[2*j] = 1;
        if (r <= 1) core[2*j] = 8;
    }
    const size_t map = 0;
    const alea_mg_source_mesh_t mesh = {
        .kind = ALEA_MG_MESH_SPHERE, .cut_count = shells-1, .cuts = cuts
    };
    if (alea_mg_coupled_create_meshed(1, 1, 0, &blocks, 1, &map, &mesh, 1, &model)
        != ALEA_OK) goto done;

    const alea_coupled_detector_t detector = {
        .aperture = {{0,0,0}, {1,0,0}, .85,.15,10,4,12,16},
        .max_distance = 1.1, .volumes = volumes, .response = (double[]){1,1}
    };
    const alea_random_ray_options_t options = {
        .radius = 2, .seed = 3001, .ray_count = 8192,
        .max_iterations = 100, .tolerance = 1e-10
    };
    double direct[entries];
    alea_rr_estimate_t scattered[entries], contribution[entries], folded;
    const alea_detector_profiles_t profiles = {.count = 1, .density = core, .rates = &folded};
    alea_detector_replicates_t result;
    alea_error_t err = alea_detector_response_replicates(sys, model, &detector,
        uniform, &options, 4, direct, scattered, contribution, &profiles, &result);
    if (err != ALEA_OK) {
        fprintf(stderr, "Detector error %d after %zu complete runs\n", err, result.completed);
        goto done;
    }
    printf("Counts/s, mean +/- one standard error over %zu chord sets\n", result.completed);
    printf("Uniform    %.8f +/- %.8f\n", result.rate.mean, result.rate.standard_error);
    printf("Core only  %.8f +/- %.8f\n", folded.mean, folded.standard_error);
    printf("Shell  neutron Green coefficient (counts/particle)  photon contribution (counts cm/s)\n");
    for (size_t j = 0; j < shells; ++j) {
        alea_rr_estimate_t g = scattered[2*j], c = contribution[2*j+1];
        printf("%5zu  %12.5e +/- %-12.5e              %12.5e +/- %.5e\n",
               j, direct[2*j]+g.mean, g.standard_error, c.mean, c.standard_error);
    }
    status = 0;
done:
    alea_mg_coupled_destroy(model);
    alea_destroy(sys);
    return status;
}
