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

typedef struct {
    double width, low, high;
} incident_window_t;

static const incident_window_t incident_windows[] = {
    {0.2, 14.0, 14.2},
    {0.1, 14.05, 14.15},
    {0.05, 14.075, 14.125}
};

static double flat_spectrum(double energy, void* context) {
    (void)energy;
    (void)context;
    return 1.0;
}

static double gaussian_spectrum(double energy, void* context) {
    (void)context;
    const double z = (energy - 14.1) / 0.03;
    return exp(-0.5 * z * z);
}

static bool flush_csv(void) {
    if (fflush(stdout) == EOF || ferror(stdout)) {
        fprintf(stderr, "camera_rows: cannot write CSV to stdout\n");
        return false;
    }
    return true;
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
    return flush_csv();
}

static bool sweep(const alea_nuc_multigroup_t* grid, const isotope_t* isotope,
                  const alea_nuc_nuclide_t* table, double number_density, bool smoke) {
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

static bool emit_window_row(const alea_nuc_multigroup_t* grid, const isotope_t* isotope,
                            const alea_nuc_nuclide_t* table, double number_density,
                            const incident_window_t* window, const char* spectrum,
                            uint64_t seed) {
    const size_t draws = 1024;
    double total[GROUPS], excess[GROUPS], moments[(ORDER + 1) * GROUPS * GROUPS];
    alea_error_t error = alea_nuc_mg_production_window(grid, window->low, window->high,
        table, number_density, ORDER, 1, draws, seed, total, moments, excess);
    if (error != ALEA_OK) {
        fprintf(stderr, "camera_rows: %s (%s), %g MeV %s, %zu draws, seed %" PRIu64 ": %s\n",
                isotope->name, isotope->ace_id, window->width, spectrum, draws, seed,
                alea_error_string(error));
        return false;
    }
    for (size_t h = 0; h < GROUPS; ++h)
        printf("%s,%g,%s,%zu,%" PRIu64 ",%zu,%.17g,%.17g,%.17g,%.17g\n",
               isotope->name, window->width, spectrum, draws, seed, h,
               total[0], excess[0], moments[h], moments[GROUPS * GROUPS + h]);
    return flush_csv();
}

static bool sweep_windows(alea_nuc_multigroup_t* grid, const isotope_t* isotope,
                          const alea_nuc_nuclide_t* table, double number_density) {
    static const struct {
        const char* name;
        alea_nuc_spectrum_fn weight;
    } spectra[] = {{"flat", flat_spectrum}, {"gaussian", gaussian_spectrum}};

    for (size_t w = 0; w < sizeof(incident_windows) / sizeof(*incident_windows); ++w) {
        for (size_t s = 0; s < sizeof(spectra) / sizeof(*spectra); ++s) {
            alea_nuc_mg_set_spectrum(grid, spectra[s].weight, NULL);
            for (size_t replicate = 0; replicate < REPLICATES; ++replicate) {
                if (!emit_window_row(grid, isotope, table, number_density,
                                     &incident_windows[w], spectra[s].name,
                                     isotope->first_seed + replicate)) return false;
            }
        }
    }
    return true;
}

int main(int argc, char** argv) {
    const bool smoke = argc == 3 && strcmp(argv[2], "--smoke") == 0;
    const bool windows = argc == 3 && strcmp(argv[2], "--windows") == 0;
    if (argc < 2 || argc > 3 || !*argv[1] || (argc == 3 && !smoke && !windows)) {
        fprintf(stderr, "Usage: %s DATA_ROOT [--smoke|--windows]\n", argv[0]);
        return EXIT_FAILURE;
    }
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
    puts(windows ? "isotope,width_mev,spectrum,draws,seed,outgoing,total,excess,p0,p1"
                 : "isotope,draws,seed,outgoing,p0,p1");
    for (size_t i = 0; i < ISOTOPES; ++i) {
        const isotope_t* isotope = &isotopes[i];
        /* AWR times the neutron mass gives the same proxy molar mass as D038. */
        const double number_density = 0.602214076 * isotope->density * isotope->weight_fraction /
                                      (tables[i]->awr * 1.00866491595);
        bool ok = windows ? sweep_windows(grid, isotope, tables[i], number_density)
                          : sweep(grid, isotope, tables[i], number_density, smoke);
        if (!ok) goto cleanup;
    }
    status = EXIT_SUCCESS;

cleanup:
    alea_nuc_mg_destroy(grid);
    alea_nuc_xsdir_free(xsdir);
    return status;
}
