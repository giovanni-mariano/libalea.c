// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "nucdata/nuclear_internal.h"

#include <inttypes.h>
#include <stdio.h>

enum { GROUPS = 5, ORDER = 1, REPLICATES = 8 };

/* D038 neutron grid, subdivisions, baseline seed and proxy number densities. */
static const double edges[] = {14.2, 14, 10, 5, 1, 0.1};
static const uint64_t baseline_seed = 4101;
static const size_t draw_counts[] = {1, 4, 16, 64, 256, 1024};

typedef struct {
    const char *name, *ace_id;
    double density, weight_fraction;
    uint64_t first_seed;
} isotope_t;

static const isotope_t isotopes[] = {
    {"Fe56", "26056.00c", 7.9, 0.70, 4102},
    {"W184", "74184.00c", 19.25, 1.0, 5102}
};

static double flat_spectrum(double energy, void* context) {
    (void)energy;
    (void)context;
    return 1.0;
}

static bool emit_row(const alea_nuc_multigroup_t* grid, const isotope_t* isotope,
                     const alea_nuc_nuclide_t* table, double number_density,
                     size_t draws, uint64_t seed) {
    double total[GROUPS], excess[GROUPS], moments[(ORDER + 1) * GROUPS * GROUPS];
    alea_error_t error = alea_nuc_mg_production_first_row(grid, table, number_density,
        ORDER, 1, draws, seed, total, moments, excess);
    if (error != ALEA_OK) {
        fprintf(stderr, "camera_rows: %s (%s), %zu draws, seed %" PRIu64 ": %s\n",
                isotope->name, isotope->ace_id, draws, seed, alea_error_string(error));
        return false;
    }
    for (size_t h = 0; h < GROUPS; ++h)
        printf("%s,%zu,%" PRIu64 ",%zu,%.17g,%.17g\n", isotope->name, draws, seed,
               h, moments[h], moments[GROUPS * GROUPS + h]);
    if (fflush(stdout) == EOF || ferror(stdout)) {
        fprintf(stderr, "camera_rows: cannot write CSV to stdout\n");
        return false;
    }
    return true;
}

static bool sweep(const alea_nuc_multigroup_t* grid, const isotope_t* isotope,
                  const alea_nuc_nuclide_t* table, bool smoke) {
    /* AWR times the neutron mass gives the same proxy molar mass as D038. */
    const double number_density = 0.602214076 * isotope->density * isotope->weight_fraction /
                                  (table->awr * 1.00866491595);
    if (!emit_row(grid, isotope, table, number_density, 1, baseline_seed)) return false;
    if (smoke) return true;
    for (size_t i = 0; i < sizeof(draw_counts) / sizeof(*draw_counts); ++i) {
        for (size_t replicate = 0; replicate < REPLICATES; ++replicate) {
            if (!emit_row(grid, isotope, table, number_density, draw_counts[i],
                          isotope->first_seed + replicate)) return false;
        }
    }
    return true;
}

int main(int argc, char** argv) {
    if (argc < 2 || argc > 3 || !*argv[1] || (argc == 3 && strcmp(argv[2], "--smoke") != 0)) {
        fprintf(stderr, "Usage: %s DATA_ROOT [--smoke]\n", argv[0]);
        return EXIT_FAILURE;
    }
    const bool smoke = argc == 3;
    char path[512];
    int length = snprintf(path, sizeof(path), "%s/Lib80x/xsdir", argv[1]);
    if (length < 0 || (size_t)length >= sizeof(path)) {
        fprintf(stderr, "camera_rows: Lib80x xsdir path is too long\n");
        return EXIT_FAILURE;
    }
    alea_nuc_xsdir_t* xsdir = alea_nuc_xsdir_load(path);
    if (!xsdir) {
        fprintf(stderr, "camera_rows: cannot load ACE directory %s\n", path);
        return EXIT_FAILURE;
    }
    int status = EXIT_FAILURE;
    alea_nuc_multigroup_t* grid = alea_nuc_mg_create(GROUPS, edges);
    if (!grid) {
        fprintf(stderr, "camera_rows: cannot create neutron group grid\n");
        goto cleanup;
    }
    alea_nuc_mg_set_spectrum(grid, flat_spectrum, NULL);

    enum { ISOTOPES = sizeof(isotopes) / sizeof(*isotopes) };
    const alea_nuc_nuclide_t* tables[ISOTOPES];
    for (size_t i = 0; i < ISOTOPES; ++i) {
        tables[i] = alea_nuc_xsdir_get_nuclide(xsdir, isotopes[i].ace_id);
        if (!tables[i] || !isfinite(tables[i]->awr) || tables[i]->awr <= 0.0) {
            fprintf(stderr, "camera_rows: cannot load neutron table %s from %s\n", isotopes[i].ace_id, path);
            goto cleanup;
        }
    }
    puts("isotope,draws,seed,outgoing,p0,p1");
    for (size_t i = 0; i < ISOTOPES; ++i)
        if (!sweep(grid, &isotopes[i], tables[i], smoke)) goto cleanup;
    status = EXIT_SUCCESS;

cleanup:
    alea_nuc_mg_destroy(grid);
    alea_nuc_xsdir_free(xsdir);
    return status;
}
