// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_nucdata.h"

#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

enum { NEUTRONS = 5, PHOTONS = 6, MAX_ORDER = 32, MAX_PROXIES = 3 };

static const double neutron_edges[] = {14.2, 14, 10, 5, 1, 0.1};
static const double photon_edges[] = {20, 10, 5, 2, 1, 0.5, 0.1};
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
    double neutron_total[NEUTRONS], neutron_excess[NEUTRONS];
    double photon_total[PHOTONS], photon_excess[PHOTONS];
    double prompt_production[NEUTRONS];
    double neutron_transfer[(MAX_ORDER+1)*NEUTRONS*NEUTRONS];
    double photon_transfer[(MAX_ORDER+1)*PHOTONS*PHOTONS];
    double prompt_transfer[(MAX_ORDER+1)*NEUTRONS*PHOTONS];
    const alea_nuc_nuclide_t *neutrons[MAX_PROXIES], *photons[MAX_PROXIES];
    double number_densities[MAX_PROXIES];
} material_t;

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
                     material_t* material) {
    const double* density = material->number_densities;
    const size_t count = composition->count;
    fprintf(stderr, "camera_material: %s neutron production (P%zu, %zu draws)\n",
            composition->name, order, samples);
    alea_error_t error = alea_nuc_mg_production_material(neutrons, material->neutrons, density,
        count, order, subdivisions, samples, neutron_seed,
        material->neutron_total, material->neutron_transfer, material->neutron_excess);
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

static void material_json(const material_t* material, size_t order) {
    printf("{\"neutron_total\": "); vector(material->neutron_total, NEUTRONS);
    printf(", \"neutron_excess\": "); vector(material->neutron_excess, NEUTRONS);
    printf(", \"neutron_transfer\": "); transfer(material->neutron_transfer, order, NEUTRONS, NEUTRONS);
    printf(", \"photon_total\": "); vector(material->photon_total, PHOTONS);
    printf(", \"photon_excess\": "); vector(material->photon_excess, PHOTONS);
    printf(", \"photon_transfer\": "); transfer(material->photon_transfer, order, PHOTONS, PHOTONS);
    printf(", \"prompt_production\": "); vector(material->prompt_production, NEUTRONS);
    printf(", \"prompt_transfer\": "); transfer(material->prompt_transfer, order, NEUTRONS, PHOTONS);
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

static void write_json(const material_t* materials, size_t count, size_t order, size_t samples) {
    printf("{\n  \"neutron_edges_mev\": "); vector(neutron_edges, NEUTRONS+1);
    printf(",\n  \"photon_edges_mev\": "); vector(photon_edges, PHOTONS+1);
    printf(",\n  \"order\": %zu,\n  \"materials\": [\n", order);
    for (size_t i = 0; i < count; ++i) {
        printf("%s    ", i ? ",\n" : "");
        material_json(&materials[i], order);
    }
    printf("\n  ],\n  \"metadata\": {\n"
           "    \"coefficient_units\": \"cm^-1\",\n"
           "    \"source_neutron_energy_mev\": 14.1,\n"
           "    \"source_neutron_group\": 0,\n"
           "    \"libraries\": {\"neutron\": \"ENDF/B-VIII.0 Lib80x\", \"photoatomic\": \"eprdata14\"},\n"
           "    \"spectra\": {\"neutron\": \"flat in energy\", \"photon\": \"flat in energy\"},\n"
           "    \"subdivisions\": %zu,\n"
           "    \"samples_per_energy\": %zu,\n"
           "    \"seeds\": {\"neutron_production\": %" PRIu64 ", \"prompt_photon\": %" PRIu64
           ", \"photoatomic\": %" PRIu64 "},\n"
           "    \"materials\": [\n", subdivisions, samples, neutron_seed, prompt_seed, photon_seed);
    for (size_t i = 0; i < count; ++i) {
        printf("%s      ", i ? ",\n" : "");
        provenance_json(&compositions[i], &materials[i]);
    }
    printf("\n    ]\n  }\n}\n");
}

int main(int argc, char** argv) {
    size_t order = 1, samples = 1;
    if (argc < 2 || argc > 4 || !*argv[1] ||
        (argc > 2 && (!parse_size(argv[2], &order) || order > MAX_ORDER)) ||
        (argc > 3 && (!parse_size(argv[3], &samples) || !samples || samples > UINT32_MAX))) {
        fprintf(stderr, "Usage: %s DATA_ROOT [order [samples]]\n"
                "  order 0..%d, samples 1..%" PRIu32 " (defaults P1 and 1 draw)\n",
                argv[0], MAX_ORDER, UINT32_MAX);
        return EXIT_FAILURE;
    }

    enum { MATERIALS = sizeof(compositions) / sizeof(compositions[0]) };
    material_t materials[MATERIALS];
    int status = EXIT_FAILURE;
    alea_nuc_xsdir_t* neutron_library = load_xsdir(argv[1], neutron_xsdir);
    alea_nuc_xsdir_t* photon_library = load_xsdir(argv[1], photon_xsdir);
    alea_nuc_multigroup_t* neutrons = alea_nuc_mg_create(NEUTRONS, neutron_edges);
    alea_nuc_multigroup_t* photons = alea_nuc_mg_create(PHOTONS, photon_edges);
    if (!neutrons || !photons) fprintf(stderr, "camera_material: cannot create group grids\n");
    if (!neutron_library || !photon_library || !neutrons || !photons) goto cleanup;
    alea_nuc_mg_set_spectrum(neutrons, flat_spectrum, NULL);
    alea_nuc_mg_set_spectrum(photons, flat_spectrum, NULL);

    for (size_t i = 0; i < MATERIALS; ++i)
        if (!load_proxies(&compositions[i], neutron_library, photon_library, &materials[i])) goto cleanup;
    for (size_t i = 0; i < MATERIALS; ++i)
        if (!collapse(&compositions[i], neutrons, photons, order, samples, &materials[i])) goto cleanup;

    write_json(materials, MATERIALS, order, samples);
    if (fflush(stdout) == EOF || ferror(stdout)) {
        fprintf(stderr, "camera_material: cannot write JSON to stdout\n");
        goto cleanup;
    }
    status = EXIT_SUCCESS;

cleanup:
    alea_nuc_mg_destroy(neutrons);
    alea_nuc_mg_destroy(photons);
    alea_nuc_xsdir_free(neutron_library);
    alea_nuc_xsdir_free(photon_library);
    return status;
}
