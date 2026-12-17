// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "nucdata/nuclear_internal.h"

#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define ARRAY_LEN(array) (sizeof(array) / sizeof((array)[0]))

enum { MAX_ORDER = 32, MAX_PROXIES = 3 };

typedef struct {
    const char* name;
    const double *neutron_edges, *photon_edges;
    size_t neutrons, photons;
} grid_t;

static const double coarse_neutrons[] = {14.2, 14, 10, 5, 1, 0.1};
static const double coarse_photons[] = {20, 10, 5, 2, 1, 0.5, 0.1};
static const double intermediate_neutrons[] = {
    14.2, 14.15, 14.05, 14, 12, 10, 7.5, 5, 3, 1, 0.5, 0.25, 0.1
};
static const double intermediate_photons[] = {20, 10, 7.5, 5, 3, 2, 1, 0.5, 0.1};
static const double fine_neutrons[] = {
    14.2, 14.175, 14.15, 14.125, 14.075, 14.05, 14.025, 14, 13, 12, 11, 10,
    8.75, 7.5, 6.25, 5, 4, 3, 2, 1, 0.75, 0.5, 0.375, 0.25, 0.1
};
#define FINE_PHOTON_UPPER_EDGES 20, 15, 10, 8.75, 7.5, 6.25, 5, 4, 3, 2.5, 2, 1.5, 1, 0.75
static const double fine_photons[] = {
    FINE_PHOTON_UPPER_EDGES, 0.5, 0.3, 0.1
};
static const double low16_photons[] = {
    FINE_PHOTON_UPPER_EDGES,
    20 / 40.0, 19 / 40.0, 18 / 40.0, 17 / 40.0, 16 / 40.0, 15 / 40.0,
    14 / 40.0, 13 / 40.0, 12 / 40.0, 11 / 40.0, 10 / 40.0, 9 / 40.0,
    8 / 40.0, 7 / 40.0, 6 / 40.0, 5 / 40.0, 4 / 40.0
};
#undef FINE_PHOTON_UPPER_EDGES
static const grid_t grids[] = {
    {"coarse", coarse_neutrons, coarse_photons,
     ARRAY_LEN(coarse_neutrons) - 1, ARRAY_LEN(coarse_photons) - 1},
    {"intermediate", intermediate_neutrons, intermediate_photons,
     ARRAY_LEN(intermediate_neutrons) - 1, ARRAY_LEN(intermediate_photons) - 1},
    {"fine", fine_neutrons, fine_photons,
     ARRAY_LEN(fine_neutrons) - 1, ARRAY_LEN(fine_photons) - 1},
    {"low16", fine_neutrons, low16_photons,
     ARRAY_LEN(fine_neutrons) - 1, ARRAY_LEN(low16_photons) - 1}
};

static const double source_neutron_energy = 14.1;
static const char neutron_xsdir[] = "Lib80x/xsdir";
static const char photon_xsdir[] = "eprdata14/eprdata14/xsdir";
static const size_t subdivisions = 1;
static const uint64_t neutron_seed = 4101, prompt_seed = 4102, photon_seed = 4103;

typedef struct {
    const char *isotope, *neutron_id, *photon_id;
    double weight_fraction;
} proxy_t;

typedef struct {
    const char* name;
    double density;
    size_t count;
    proxy_t proxies[MAX_PROXIES];
} composition_t;

static const composition_t compositions[] = {
    {"panel", 7.9, 3, {{"Fe56", "26056.00c", "26000.14p", 0.70},
                       {"Cr52", "24052.00c", "24000.14p", 0.18},
                       {"Ni58", "28058.00c", "28000.14p", 0.12}}},
    {"collimator", 19.25, 1, {{"W184", "74184.00c", "74000.14p", 1.0}}}
};

typedef struct {
    double* coefficients;
    double *neutron_total, *neutron_excess, *neutron_transfer;
    double *photon_total, *photon_excess, *photon_transfer;
    double *prompt_production, *prompt_transfer;
    const alea_nuc_nuclide_t *neutrons[MAX_PROXIES], *photons[MAX_PROXIES];
    double number_densities[MAX_PROXIES];
} material_t;

static const grid_t* find_grid(const char* name) {
    for (size_t i = 0; i < ARRAY_LEN(grids); ++i)
        if (strcmp(grids[i].name, name) == 0) return &grids[i];
    return NULL;
}

static bool allocate_coefficients(material_t* material, const grid_t* grid, size_t order) {
    const size_t n = grid->neutrons, p = grid->photons;
    const size_t nn = (order + 1) * n * n, pp = (order + 1) * p * p;
    const size_t np = (order + 1) * n * p;
    material->coefficients = calloc(3*n + 2*p + nn + pp + np, sizeof(double));
    if (!material->coefficients) return false;
    material->neutron_total = material->coefficients;
    material->neutron_excess = material->neutron_total + n;
    material->photon_total = material->neutron_excess + n;
    material->photon_excess = material->photon_total + p;
    material->prompt_production = material->photon_excess + p;
    material->neutron_transfer = material->prompt_production + n;
    material->photon_transfer = material->neutron_transfer + nn;
    material->prompt_transfer = material->photon_transfer + pp;
    return true;
}

static bool parse_size(const char* text, size_t* result) {
    if (*text < '0' || *text > '9') return false;
    errno = 0;
    char* end;
    const uintmax_t value = strtoumax(text, &end, 10);
    if (errno || *end || value > SIZE_MAX) return false;
    *result = (size_t)value;
    return true;
}

static alea_nuc_xsdir_t* load_xsdir(const char* root, const char* relative) {
    char path[512];
    int length = snprintf(path, sizeof(path), "%s/%s", root, relative);
    if (length < 0 || (size_t)length >= sizeof(path)) {
        fprintf(stderr, "camera_material: path too long for %s\n", relative);
        return NULL;
    }
    alea_nuc_xsdir_t* xsdir = alea_nuc_xsdir_load(path);
    if (!xsdir) fprintf(stderr, "camera_material: cannot load ACE directory %s\n", path);
    return xsdir;
}

static bool load_proxies(const composition_t* composition, alea_nuc_xsdir_t* neutron_library,
                        alea_nuc_xsdir_t* photon_library, material_t* material) {
    for (size_t i = 0; i < composition->count; ++i) {
        const proxy_t* proxy = &composition->proxies[i];
        const alea_nuc_nuclide_t* neutron = alea_nuc_xsdir_get_nuclide(neutron_library, proxy->neutron_id);
        if (!neutron || !isfinite(neutron->awr) || neutron->awr <= 0.0) {
            fprintf(stderr, "camera_material: cannot load neutron table %s from %s\n",
                    proxy->neutron_id, neutron_xsdir);
            return false;
        }
        if (!neutron->n_photon_productions) {
            fprintf(stderr, "camera_material: neutron table %s has no explicit photon channels\n",
                    proxy->neutron_id);
            return false;
        }
        const alea_nuc_nuclide_t* photon = alea_nuc_xsdir_get_nuclide(photon_library, proxy->photon_id);
        if (!photon) {
            fprintf(stderr, "camera_material: cannot load photoatomic table %s from %s\n",
                    proxy->photon_id, photon_xsdir);
            return false;
        }
        material->neutrons[i] = neutron;
        material->photons[i] = photon;
        /* Use the proxy isotope mass for both species, with N_A in barn units. */
        material->number_densities[i] = 0.602214076 * composition->density * proxy->weight_fraction /
                                        (neutron->awr * 1.00866491595);
    }
    return true;
}

static double flat_spectrum(double energy, void* context) {
    (void)energy;
    (void)context;
    return 1.0;
}

static bool collapse(const composition_t* composition, const alea_nuc_multigroup_t* neutrons,
                     const alea_nuc_multigroup_t* photons, size_t order, size_t samples,
                     size_t source_group, size_t source_samples, material_t* material) {
    const double* density = material->number_densities;
    const size_t count = composition->count;
    fprintf(stderr, "camera_material: %s neutron production (P%zu, %zu draws",
            composition->name, order, samples);
    if (source_samples)
        fprintf(stderr, ", %zu draws in source group %zu", source_samples, source_group);
    fprintf(stderr, ")\n");
    alea_error_t error;
    if (source_samples) {
        error = alea_nuc_mg_production_refined(neutrons, material->neutrons, density,
            count, order, subdivisions, samples, neutron_seed, source_group, source_samples,
            material->neutron_total, material->neutron_transfer, material->neutron_excess);
    } else {
        error = alea_nuc_mg_production_material(neutrons, material->neutrons, density,
            count, order, subdivisions, samples, neutron_seed,
            material->neutron_total, material->neutron_transfer, material->neutron_excess);
    }
    const char* stage = "neutron production";
    if (error == ALEA_OK) {
        stage = "prompt photon production";
        fprintf(stderr, "camera_material: %s %s\n", composition->name, stage);
        error = alea_nuc_mg_prompt_photon_material(neutrons, photons, material->neutrons, density,
            count, order, subdivisions, samples, prompt_seed,
            material->prompt_production, material->prompt_transfer);
    }
    if (error == ALEA_OK) {
        stage = "photoatomic transport";
        fprintf(stderr, "camera_material: %s %s\n", composition->name, stage);
        error = alea_nuc_mg_photon_material(photons, material->photons, density,
            count, order, subdivisions, samples, photon_seed,
            material->photon_total, material->photon_transfer, material->photon_excess);
    }
    if (error != ALEA_OK)
        fprintf(stderr, "camera_material: %s %s failed: %s\n",
                composition->name, stage, alea_error_string(error));
    return error == ALEA_OK;
}

static void vector(const double* values, size_t count) {
    putchar('[');
    for (size_t i = 0; i < count; ++i) printf("%s%.17g", i ? ", " : "", values[i]);
    putchar(']');
}

static void transfer(const double* values, size_t order, size_t incoming, size_t outgoing) {
    putchar('[');
    for (size_t l = 0; l <= order; ++l) {
        printf("%s[", l ? ", " : "");
        for (size_t g = 0; g < incoming; ++g) {
            if (g) printf(", ");
            vector(values + (l*incoming + g)*outgoing, outgoing);
        }
        putchar(']');
    }
    putchar(']');
}

static void material_json(const material_t* material, const grid_t* grid, size_t order) {
    const size_t n = grid->neutrons, p = grid->photons;
    printf("{\"neutron_total\": "); vector(material->neutron_total, n);
    printf(", \"neutron_excess\": "); vector(material->neutron_excess, n);
    printf(", \"neutron_transfer\": "); transfer(material->neutron_transfer, order, n, n);
    printf(", \"photon_total\": "); vector(material->photon_total, p);
    printf(", \"photon_excess\": "); vector(material->photon_excess, p);
    printf(", \"photon_transfer\": "); transfer(material->photon_transfer, order, p, p);
    printf(", \"prompt_production\": "); vector(material->prompt_production, n);
    printf(", \"prompt_transfer\": "); transfer(material->prompt_transfer, order, n, p);
    putchar('}');
}

static void provenance_json(const composition_t* composition, const material_t* material) {
    printf("{\"name\": \"%s\", \"density_g_cm3\": %.17g, \"composition\": [",
           composition->name, composition->density);
    for (size_t i = 0; i < composition->count; ++i) {
        const proxy_t* proxy = &composition->proxies[i];
        printf("%s{\"proxy_isotope\": \"%s\", \"weight_fraction\": %.17g, "
               "\"number_density_atoms_per_barn_cm\": %.17g, "
               "\"neutron_ace_id\": \"%s\", \"neutron_kT_mev\": %.17g, \"neutron_awr\": %.17g, "
               "\"photoatomic_ace_id\": \"%s\", \"photoatomic_kT_mev\": %.17g}",
               i ? ", " : "", proxy->isotope, proxy->weight_fraction, material->number_densities[i],
               proxy->neutron_id, material->neutrons[i]->temperature, material->neutrons[i]->awr,
               proxy->photon_id, material->photons[i]->temperature);
    }
    printf("]}");
}

static void write_json(const material_t* materials, size_t count, const grid_t* grid,
                       size_t order, size_t samples, size_t source_group, size_t source_samples) {
    printf("{\n  \"neutron_edges_mev\": "); vector(grid->neutron_edges, grid->neutrons + 1);
    printf(",\n  \"photon_edges_mev\": "); vector(grid->photon_edges, grid->photons + 1);
    printf(",\n  \"order\": %zu,\n  \"materials\": [\n", order);
    for (size_t i = 0; i < count; ++i) {
        printf("%s    ", i ? ",\n" : "");
        material_json(&materials[i], grid, order);
    }
    printf("\n  ],\n  \"metadata\": {\n"
           "    \"coefficient_units\": \"cm^-1\",\n"
           "    \"source_neutron_energy_mev\": %.1f,\n"
           "    \"source_neutron_group\": %zu,\n"
           "    \"libraries\": {\"neutron\": \"ENDF/B-VIII.0 Lib80x\", \"photoatomic\": \"eprdata14\"},\n"
           "    \"spectra\": {\"neutron\": \"flat in energy\", \"photon\": \"flat in energy\"},\n"
           "    \"subdivisions\": %zu,\n"
           "    \"samples_per_energy\": %zu,\n", source_neutron_energy, source_group, subdivisions, samples);
    if (source_samples) printf("    \"source_neutron_samples\": %zu,\n", source_samples);
    printf("    \"seeds\": {\"neutron_production\": %" PRIu64 ", \"prompt_photon\": %" PRIu64
           ", \"photoatomic\": %" PRIu64 "},\n"
           "    \"materials\": [\n", neutron_seed, prompt_seed, photon_seed);
    for (size_t i = 0; i < count; ++i) {
        printf("%s      ", i ? ",\n" : "");
        provenance_json(&compositions[i], &materials[i]);
    }
    printf("\n    ]\n  }\n}\n");
}

int main(int argc, char** argv) {
    size_t order = 1, samples = 1, source_samples = 0;
    const grid_t* grid = argc > 4 ? find_grid(argv[4]) : &grids[0];
    if (argc < 2 || argc > 6 || !*argv[1] || !grid ||
        (argc > 2 && (!parse_size(argv[2], &order) || order > MAX_ORDER)) ||
        (argc > 3 && (!parse_size(argv[3], &samples) || !samples || samples > UINT32_MAX)) ||
        (argc > 5 && (!parse_size(argv[5], &source_samples) || !source_samples || source_samples > UINT32_MAX))) {
        fprintf(stderr, "Usage: %s DATA_ROOT [order [samples [coarse|intermediate|fine|low16 [source_samples]]]]\n"
                "  order 0..%d, samples and source_samples 1..%" PRIu32 "\n"
                "  defaults P1, 1 draw, coarse\n"
                "  source_samples overrides neutron production draws in the source group\n",
                argv[0], MAX_ORDER, UINT32_MAX);
        return EXIT_FAILURE;
    }

    size_t source_group = 0;
    while (source_group < grid->neutrons && source_neutron_energy < grid->neutron_edges[source_group + 1])
        ++source_group;
    if (source_group == grid->neutrons || source_neutron_energy > grid->neutron_edges[0]) {
        fprintf(stderr, "camera_material: source neutron energy is outside the %s grid\n", grid->name);
        return EXIT_FAILURE;
    }

    enum { MATERIALS = ARRAY_LEN(compositions) };
    material_t materials[MATERIALS] = {0};
    int status = EXIT_FAILURE;
    alea_nuc_xsdir_t* neutron_library = load_xsdir(argv[1], neutron_xsdir);
    alea_nuc_xsdir_t* photon_library = load_xsdir(argv[1], photon_xsdir);
    alea_nuc_multigroup_t* neutrons = alea_nuc_mg_create((int)grid->neutrons, grid->neutron_edges);
    alea_nuc_multigroup_t* photons = alea_nuc_mg_create((int)grid->photons, grid->photon_edges);
    if (!neutrons || !photons) fprintf(stderr, "camera_material: cannot create group grids\n");
    if (!neutron_library || !photon_library || !neutrons || !photons) goto cleanup;
    alea_nuc_mg_set_spectrum(neutrons, flat_spectrum, NULL);
    alea_nuc_mg_set_spectrum(photons, flat_spectrum, NULL);

    for (size_t i = 0; i < MATERIALS; ++i) {
        if (!allocate_coefficients(&materials[i], grid, order)) {
            fprintf(stderr, "camera_material: cannot allocate coefficients for %s\n", compositions[i].name);
            goto cleanup;
        }
        if (!load_proxies(&compositions[i], neutron_library, photon_library, &materials[i])) goto cleanup;
    }
    for (size_t i = 0; i < MATERIALS; ++i)
        if (!collapse(&compositions[i], neutrons, photons, order, samples,
                      source_group, source_samples, &materials[i])) goto cleanup;

    write_json(materials, MATERIALS, grid, order, samples, source_group, source_samples);
    if (fflush(stdout) == EOF || ferror(stdout)) {
        fprintf(stderr, "camera_material: cannot write JSON to stdout\n");
        goto cleanup;
    }
    status = EXIT_SUCCESS;

cleanup:
    for (size_t i = 0; i < MATERIALS; ++i) free(materials[i].coefficients);
    alea_nuc_mg_destroy(neutrons);
    alea_nuc_mg_destroy(photons);
    alea_nuc_xsdir_free(neutron_library);
    alea_nuc_xsdir_free(photon_library);
    return status;
}
