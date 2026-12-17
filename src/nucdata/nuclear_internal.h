// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

/**
 * @file nuclear_internal.h
 * @brief Internal declarations shared between source files
 *
 * Not part of the public API.
 */

#ifndef NUCLEAR_INTERNAL_H
#define NUCLEAR_INTERNAL_H

#include "alea_nucdata.h"
#include "util/alea_log.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <limits.h>

/* Module-local allocation layer. The hook is test-only and must only be
 * changed while no other thread is using the nuclear-data module. */
void alea_nuc_set_alloc_failure(bool (*should_fail)(void*), void* context);
void* alea_nuc_malloc(size_t size);
void* alea_nuc_calloc(size_t count, size_t size);
void* alea_nuc_realloc(void* pointer, size_t size);
char* alea_nuc_strdup(const char* text);

/* Flag the table as corrupt after an out-of-bounds XSS access. The table is a
 * genuinely mutable, heap-owned object — the const on the helper parameters is
 * only an API courtesy — so recording the error through it is well-defined.
 * The helpers still return a safe value so the in-progress decode does not read
 * out of bounds; the loader inspects this flag afterwards and fails closed. */
static inline void xss_mark_corrupt(const alea_nuc_ace_table_t* t) {
    ((alea_nuc_ace_table_t*)t)->decode_error = true;
}

static inline void xss_mark_allocation_error(const alea_nuc_ace_table_t* t) {
    ((alea_nuc_ace_table_t*)t)->allocation_error = true;
}

/* Helper: get XSS value at 1-based index, with bounds checking */
static inline double xss(const alea_nuc_ace_table_t* t, int idx) {
    if (idx < 1 || idx > t->xss_length) {
        ALEA_LOG_ERROR("XSS out of bounds: index %d, length %d", idx, t->xss_length);
        xss_mark_corrupt(t);
        return 0.0;
    }
    int i = idx - 1;
    return t->xss[i];
}

/* Helper: get XSS value as integer at 1-based index, with bounds checking */
static inline int xss_int(const alea_nuc_ace_table_t* t, int idx) {
    if (idx < 1 || idx > t->xss_length) {
        ALEA_LOG_ERROR("XSS out of bounds: index %d, length %d", idx, t->xss_length);
        xss_mark_corrupt(t);
        return 0;
    }
    int i = idx - 1;
    double value = t->xss[i];
    if (!isfinite(value) || value < INT_MIN || value > INT_MAX || value != trunc(value)) {
        ALEA_LOG_ERROR("invalid integer in XSS at index %d: %.17g", idx, value);
        xss_mark_corrupt(t);
        return 0;
    }
    return (int)value;
}

/* Check a 1-based XSS range without overflowing signed arithmetic. */
static inline bool xss_range_valid(const alea_nuc_ace_table_t* t,
                                   int start, int n) {
    if (start < 1 || n < 0 || n > t->xss_length ||
        start - 1 > t->xss_length - n) {
        ALEA_LOG_ERROR("XSS range out of bounds: start %d, n %d, length %d",
                       start, n, t->xss_length);
        xss_mark_corrupt(t);
        return false;
    }
    return true;
}

/* Resolve a positive 1-based locator relative to a 1-based XSS block. */
static inline int xss_relative_loc(const alea_nuc_ace_table_t* t,
                                   int base, int locator) {
    if (base < 1 || locator < 1 ||
        locator - 1 > t->xss_length - base) {
        ALEA_LOG_ERROR("invalid XSS locator: base %d, locator %d, length %d",
                       base, locator, t->xss_length);
        xss_mark_corrupt(t);
        return 0;
    }
    return base + locator - 1;
}

/* Copy n doubles from XSS starting at 1-based index, with bounds checking */
static inline double* xss_copy(const alea_nuc_ace_table_t* t, int start, int n) {
    if (n <= 0) return NULL;
    if (!xss_range_valid(t, start, n)) return NULL;
    int i = start - 1;
    double* arr = alea_nuc_malloc((size_t)n * sizeof(double));
    if (arr)
        memcpy(arr, &t->xss[i], (size_t)n * sizeof(double));
    else
        xss_mark_allocation_error(t);
    return arr;
}

/* angular.c — decode */
alea_nuc_angular_dist_t* alea_nuc_decode_angular(const alea_nuc_ace_table_t* t, int n_reactions);
alea_nuc_angular_dist_t* alea_nuc_decode_angular_base(
    const alea_nuc_ace_table_t* table, int locator, int and_base);
void alea_nuc_decode_all_angular(alea_nuc_nuclide_t* nuc);

/* energy_dist.c — decode */
alea_nuc_energy_dist_t* alea_nuc_decode_energy_dist(const alea_nuc_ace_table_t* t, int ldlw_loc);
alea_nuc_energy_dist_t* alea_nuc_decode_energy_dist_base(
    const alea_nuc_ace_table_t* t, int ldlw_loc, int dlw_base);
void alea_nuc_decode_all_energy(alea_nuc_nuclide_t* nuc);
void alea_nuc_energy_dist_free(alea_nuc_energy_dist_t* distribution);
alea_error_t alea_nuc_decode_delayed_neutrons(
    alea_nuc_nuclide_t* nuc, const alea_nuc_ace_table_t* table);
alea_error_t alea_nuc_decode_photon_production(
    alea_nuc_nuclide_t* nuc, const alea_nuc_ace_table_t* table);
double alea_nuc_photon_production_event_yield(
    const alea_nuc_nuclide_t* nuc,
    const alea_nuc_photon_production_t* production,
    int event_mt, double energy);

/* lookup.c — fast path for immutable grids validated during decoding */
int alea_nuc_energy_lookup_trusted(const double* energy, int n, double E,
                                   double* frac);

/* interpolation.c — validated ENDF/ACE interpolation and tabular sampling */
bool alea_nuc_interp_regions_valid(const int* nbt, const int* interp,
                                   int n_regions, int n_points);
int alea_nuc_interp_code_for_interval(const int* nbt, const int* interp,
                                      int n_regions, int interval);
alea_error_t alea_nuc_interp_pair(double x0, double x1, double y0, double y1,
                                  double query, int interpolation,
                                  double* value);
alea_error_t alea_nuc_interp_eval(const double* x, const double* y, int n,
                                  const int* nbt, const int* interp,
                                  int n_regions, double query, double* value);
bool alea_nuc_tabular_pdf_valid(const double* x, const double* pdf,
                                const double* cdf, int n, int interpolation,
                                int n_discrete);
alea_error_t alea_nuc_tabular_pdf_sample(const double* x, const double* pdf,
                                         const double* cdf, int n,
                                         int interpolation, int n_discrete,
                                         double xi, double* value,
                                         int* sampled_index);
alea_error_t alea_nuc_energy_dist_validate(
    const alea_nuc_energy_dist_t* distribution, int* unsupported_law);
double alea_nuc_sample_angular_mu_internal(
    const alea_nuc_angular_dist_t* angular, double energy,
    double select_xi, double sample_xi);
int alea_nuc_validate_angular_internal(
    const alea_nuc_angular_dist_t* angular);
alea_error_t alea_nuc_elastic_project(const alea_nuc_angular_point_t* point,
    double awr, double energy, const double* bounds, size_t groups,
    size_t order, double weight, double* row);

/* Collapse the full neutron production matrix using refined_samples draws
 * per sampled reaction and incident quadrature node in the zero-based
 * refined_group for every nuclide. Other groups use samples_per_energy.
 * Both sample counts must be in [1, UINT32_MAX]. The event sequence, output
 * layout, and transactional error behavior match production_material. */
alea_error_t alea_nuc_mg_production_refined(const alea_nuc_multigroup_t* grid,
    const alea_nuc_nuclide_t* const* nuclides, const double* number_densities,
    size_t count, size_t order, size_t subdivisions, size_t samples_per_energy,
    uint64_t seed, size_t refined_group, size_t refined_samples,
    double* total, double* transfer, double* excess);

/* Collapse the first incident row for one nuclide, with the full grid and
 * output layout of alea_nuc_mg_production_material. All other rows are zero
 * on success, and outputs are unchanged on error. Use one nuclide to retain
 * the full collapse's RNG sequence for the selected row. */
alea_error_t alea_nuc_mg_production_first_row(const alea_nuc_multigroup_t* grid,
    const alea_nuc_nuclide_t* nuclide, double number_density, size_t order,
    size_t subdivisions, size_t samples_per_energy, uint64_t seed,
    double* total, double* transfer, double* excess);

/* Collapse and normalize the first row over the finite incident interval
 * [low, high] in MeV, with bounds[1] <= low < high <= bounds[0]. The outgoing
 * grid, output layout, and error behavior match the full first-row collapse. */
alea_error_t alea_nuc_mg_production_window(const alea_nuc_multigroup_t* grid,
    double low, double high, const alea_nuc_nuclide_t* nuclide, double number_density,
    size_t order, size_t subdivisions, size_t samples_per_energy, uint64_t seed,
    double* total, double* transfer, double* excess);

#define ALEA_NUC_ELECTRON_REST_MEV 0.51099895069
alea_error_t alea_nuc_mg_photoatomic_project(
    const alea_nuc_nuclide_t* element, double energy, const double xs[4],
    const alea_nuc_multigroup_t* grid, size_t order, size_t samples,
    uint64_t seed, uint64_t event, double weight, double* scratch, double* row,
    double* excess, alea_nuc_secondary_buffer_t* buffer);
alea_error_t alea_nuc_mg_photon_probabilities(
    const alea_nuc_prepared_photon_production_t* channel, double energy,
    const alea_nuc_multigroup_t* photons, double* probabilities);
alea_error_t alea_nuc_mg_photon_project(
    const alea_nuc_prepared_photon_production_t* channel, double energy,
    const alea_nuc_multigroup_t* photons, size_t order, size_t samples,
    uint64_t seed, uint64_t event, double factor, double* scratch, double* row);
alea_error_t alea_nuc_photon_response_checked(
    const alea_nuc_prepared_photon_production_t* prepared, double energy,
    double* response);
alea_error_t alea_nuc_mg_yield(const alea_nuc_nuclide_t* nuc,
    const alea_nuc_reaction_t* reaction, double energy, double* yield,
    double* next_knot);
double alea_nuc_reaction_xs_at(const alea_nuc_reaction_t* reaction,
    int ie, double f);
alea_error_t alea_nuc_sample_neutron_lab(const alea_nuc_reaction_t* reaction,
    double incident, double awr, alea_nuc_random_fn random, void* random_context,
    double* energy_lab, double* mu_lab);
alea_error_t alea_nuc_level_project(const alea_nuc_angular_point_t* point,
    double translation, double outgoing, const double* bounds, size_t groups,
    size_t order, double weight, double* row);
void alea_nuc_rotate_direction_internal(
    const double incident[3], double mu, double phi, double output[3]);

/* thermal.c — thermal ACE decode and sampling */
alea_error_t alea_nuc_decode_thermal_internal(
    const alea_nuc_ace_table_t* table, alea_nuc_thermal_t** thermal);
int alea_nuc_thermal_validate_internal(const alea_nuc_thermal_t* thermal);

#endif /* NUCLEAR_INTERNAL_H */
