// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

/**
 * @file multigroup.c
 * @brief Multigroup cross sections and adjoint scattering matrix
 *
 * Collapses continuous-energy cross sections into group constants
 * using a weighting spectrum (default: 1/E in slowing-down range,
 * Maxwellian below 0.625 eV, fission spectrum above 0.1 MeV).
 *
 * Group convention: group 0 = highest energy, group G-1 = lowest.
 * Group boundaries are in descending order: bounds[0] > bounds[1] > ... > bounds[G].
 *
 * The scattering matrix scatter[g_from * n_groups + g_to] gives the
 * group transfer cross section from group g_from to g_to,
 * including elastic, inelastic, and (n,Xn) contributions.
 * The adjoint matrix is the transpose.
 */

#include "nuclear_internal.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

alea_nuc_multigroup_t* alea_nuc_mg_create(int n_groups, const double* bounds) {
    if (n_groups <= 0 || !bounds) return NULL;

    for (int i = 0; i <= n_groups; i++) {
        if (!isfinite(bounds[i]) || bounds[i] < 0.0) return NULL;
        if (i > 0 && !(bounds[i - 1] > bounds[i])) return NULL;
    }

    size_t groups = (size_t)n_groups;
    if (groups > SIZE_MAX / groups) return NULL;

    alea_nuc_multigroup_t* mg = alea_nuc_calloc(1, sizeof(*mg));
    if (!mg) return NULL;

    mg->n_groups = n_groups;
    mg->bounds = alea_nuc_malloc((groups + 1) * sizeof(double));
    mg->sigma_t = alea_nuc_calloc(groups, sizeof(double));
    mg->sigma_a = alea_nuc_calloc(groups, sizeof(double));
    mg->sigma_s = alea_nuc_calloc(groups, sizeof(double));
    mg->sigma_f = alea_nuc_calloc(groups, sizeof(double));
    mg->nu_sigma_f = alea_nuc_calloc(groups, sizeof(double));
    mg->chi = alea_nuc_calloc(groups, sizeof(double));
    mg->scatter = alea_nuc_calloc(groups * groups, sizeof(double));

    if (!mg->bounds || !mg->sigma_t || !mg->sigma_a ||
        !mg->sigma_s || !mg->sigma_f || !mg->nu_sigma_f ||
        !mg->chi || !mg->scatter) {
        alea_nuc_mg_destroy(mg);
        return NULL;
    }

    for (int i = 0; i <= n_groups; i++)
        mg->bounds[i] = bounds[i];

    return mg;
}

void alea_nuc_mg_destroy(alea_nuc_multigroup_t* mg) {
    if (!mg) return;
    free(mg->bounds);
    free(mg->sigma_t);
    free(mg->sigma_a);
    free(mg->sigma_s);
    free(mg->sigma_f);
    free(mg->nu_sigma_f);
    free(mg->chi);
    free(mg->scatter);
    free(mg);
}

/* ============================================================================
 * Default weighting spectrum: Maxwellian + 1/E + fission
 *
 *   φ(E) = C₁ · E · exp(-E/kT)     for E < E_thermal   (0.625 eV)
 *   φ(E) = C₂ / E                   for E_thermal ≤ E ≤ E_fission (0.1 MeV)
 *   φ(E) = C₃ · exp(-E/a) · sinh(√(bE))  for E > E_fission
 *
 * The constants C₁,C₂,C₃ ensure continuity. For group averaging we only
 * need the shape within each group, so absolute normalization cancels.
 * ============================================================================ */

#define E_THERMAL  0.625e-6   /* 0.625 eV in MeV */
#define E_FISSION  0.1        /* 100 keV in MeV */
#define KT_DEFAULT 2.53e-8    /* 293.6 K in MeV */
#define WATT_A_DEFAULT 0.988  /* U-235 thermal Watt parameter */
#define WATT_B_DEFAULT 2.249

static double default_weight(double E, void* ctx) {
    (void)ctx;
    if (E <= 0.0) return 0.0;
    if (E < E_THERMAL) {
        /* Maxwellian: E·exp(-E/kT) */
        return E * exp(-E / KT_DEFAULT);
    } else if (E < E_FISSION) {
        /* 1/E spectrum, continuous with Maxwellian at E_THERMAL:
         * Maxwellian at E_THERMAL = E_T · exp(-E_T/kT)
         * 1/E at E_THERMAL = C/E_T => C = E_T² · exp(-E_T/kT) */
        double C = E_THERMAL * E_THERMAL * exp(-E_THERMAL / KT_DEFAULT);
        return C / E;
    } else {
        /* Fission (Watt) spectrum, continuous with 1/E at E_FISSION:
         * 1/E at E_FISSION = C/E_F */
        double C = E_THERMAL * E_THERMAL * exp(-E_THERMAL / KT_DEFAULT);
        double val_1overE = C / E_FISSION;
        double watt = exp(-E / WATT_A_DEFAULT) * sinh(sqrt(WATT_B_DEFAULT * E));
        double watt_ref = exp(-E_FISSION / WATT_A_DEFAULT) *
                          sinh(sqrt(WATT_B_DEFAULT * E_FISSION));
        return (watt_ref > 0.0) ? val_1overE * watt / watt_ref : 0.0;
    }
}

/** Evaluate the weighting spectrum, using default if none set. */
static inline double weight(const alea_nuc_multigroup_t* mg, double E) {
    if (mg->spectrum)
        return mg->spectrum(E, mg->spectrum_ctx);
    return default_weight(E, NULL);
}

/* The ACE angular sampler interpolates distributions by mixing adjacent
 * incident-energy tables. Integrate both laws at the same incident energy. */
static alea_error_t angular_at_energy(const alea_nuc_nuclide_t* nuc,
    const alea_nuc_reaction_t* level, const alea_nuc_multigroup_t* grid,
    size_t order, double energy, double factor, double* row) {
    const alea_nuc_angular_dist_t* angular = level ? level->angular : nuc->elastic_angular;
    double translation = 0, outgoing = 0;
    if (level) {
        const alea_nuc_energy_dist_t* law = level->energy;
        double out = law->level_Q * (energy - law->level_A);
        if (!isfinite(out) || out < 0) return ALEA_ERR_INVALID_STATE;
        if (level->center_of_mass) translation = sqrt(energy)/(1+nuc->awr);
        outgoing = sqrt(out);
    }
    double fraction = 0;
    int lo = 0;
    if (angular && angular->n_energies > 1)
        lo = alea_nuc_energy_lookup_trusted(angular->energy,
            angular->n_energies, energy, &fraction);
    for (int k = 0; k <= 1; ++k) {
        double mass = factor * (k ? fraction : 1-fraction);
        if (!mass) continue;
        const alea_nuc_angular_point_t* point = angular ? &angular->data[lo+k] : NULL;
        /* For elastic events the speed ratio is exactly the target AWR. */
        alea_error_t error = !level
            ? alea_nuc_elastic_project(point, nuc->awr, energy, grid->bounds,
                                       grid->n_groups, order, mass, row)
            : alea_nuc_level_project(point, translation, outgoing, grid->bounds,
                                     grid->n_groups, order, mass, row);
        if (error != ALEA_OK) return error;
    }
    return ALEA_OK;
}

typedef struct {
    double low, high;
} incident_window_t;

typedef struct {
    size_t group, samples;
} production_refinement_t;

typedef struct {
    const alea_nuc_reaction_t** channels;
    size_t count, capacity, samples;
    uint64_t seed, event;
    double* moments;
    bool photoatomic, first_row_only;
    const incident_window_t* window;
    const production_refinement_t* refinement;
    alea_nuc_secondary_buffer_t buffer;
} collapse_state_t;

static alea_error_t reaction_activity(const alea_nuc_nuclide_t* nuc,
    const alea_nuc_reaction_t* r, bool* active) {
    if (r->threshold_index < 1 || r->n_energies <= 0 ||
        r->threshold_index-1 > nuc->n_energies-r->n_energies || !r->xs)
        return ALEA_ERR_INVALID_ARG;
    *active = false;
    for (int i = 0; i < r->n_energies; ++i) {
        if (!isfinite(r->xs[i]) || r->xs[i] < 0) return ALEA_ERR_INVALID_ARG;
        if (r->xs[i] > 0) *active = true;
    }
    return ALEA_OK;
}

static alea_error_t validate_neutron_laws(const alea_nuc_reaction_t* r) {
    if (!r->energy) return ALEA_ERR_UNSUPPORTED;
    if (!alea_nuc_validate_angular_internal(r->angular))
        return ALEA_ERR_INVALID_STATE;
    alea_error_t error = alea_nuc_energy_dist_validate(r->energy, NULL);
    if (error != ALEA_OK) return error;
    for (const alea_nuc_energy_dist_t* law = r->energy; law; law = law->next)
        if (law->law == ALEA_NUC_ELAW_DISCRETE_PHOTON)
            return ALEA_ERR_UNSUPPORTED;
    return ALEA_OK;
}

static alea_error_t prepare_inelastic(const alea_nuc_nuclide_t* nuc,
                                      collapse_state_t* state) {
    if (nuc->n_reactions < 0 || (nuc->n_reactions && !nuc->reactions))
        return ALEA_ERR_INVALID_ARG;
    state->count = 0;
    const alea_nuc_reaction_t* aggregate = NULL;
    for (int i = 0; i < nuc->n_reactions; ++i) {
        const alea_nuc_reaction_t* r = &nuc->reactions[i];
        if (r->mt != 4 && (r->mt < 51 || r->mt > 91)) continue;
        bool active;
        alea_error_t error = reaction_activity(nuc, r, &active);
        if (error != ALEA_OK) return error;
        if (!active) continue;
        if (r->mt == 4) {
            if (aggregate) return ALEA_ERR_INVALID_ARG;
            aggregate = r;
            continue;
        }
        for (size_t j = 0; j < state->count; ++j)
            if (state->channels[j]->mt == r->mt) return ALEA_ERR_INVALID_ARG;
        state->channels[state->count++] = r;
    }
    if (!state->count && aggregate) state->channels[state->count++] = aggregate;
    for (size_t i = 0; i < state->count; ++i) {
        const alea_nuc_reaction_t* r = state->channels[i];
        if (r->ty != 1 && r->ty != -1) return ALEA_ERR_UNSUPPORTED;
        alea_error_t error = validate_neutron_laws(r);
        if (error != ALEA_OK) return error;
    }
    return ALEA_OK;
}

/* ENDF MTs that explicitly identify a neutron in the exit channel. */
static bool mt_emits_neutrons(int mt) {
    return mt == 4 || mt == 11 || mt == 16 || mt == 17 ||
        (mt >= 22 && mt <= 25) || (mt >= 28 && mt <= 30) || (mt >= 32 && mt <= 37) ||
        mt == 41 || mt == 42 || mt == 44 || mt == 45 || (mt >= 50 && mt <= 91) ||
        (mt >= 152 && mt <= 154) || (mt >= 156 && mt <= 181) || (mt >= 183 && mt <= 190) ||
        (mt >= 194 && mt <= 196) || (mt >= 198 && mt <= 200) || (mt >= 875 && mt <= 891);
}

static alea_error_t prepare_production(const alea_nuc_nuclide_t* nuc,
                                       collapse_state_t* state) {
    if (nuc->n_reactions < 0 || (nuc->n_reactions && !nuc->reactions))
        return ALEA_ERR_INVALID_ARG;
    size_t count = (size_t)nuc->n_reactions;
    if (count > state->capacity) {
        if (count > SIZE_MAX / sizeof(*state->channels)) return ALEA_ERR_OVERFLOW;
        const alea_nuc_reaction_t** channels = alea_nuc_realloc(
            state->channels, count * sizeof(*channels));
        if (!channels) return ALEA_ERR_OUT_OF_MEMORY;
        state->channels = channels;
        state->capacity = count;
    }
    state->count = 0;
    bool inelastic_partials = false, two_neutron_partials = false;
    /* Select detail channels before considering their aggregate cross sections. */
    for (int aggregate_pass = 0; aggregate_pass < 2; ++aggregate_pass) {
        for (size_t i = 0; i < count; ++i) {
            const alea_nuc_reaction_t* r = &nuc->reactions[i];
            int mt = r->mt;
            bool aggregate = mt == 4 || mt == 16;
            if (aggregate != (aggregate_pass != 0) ||
                (mt == 4 && inelastic_partials) || (mt == 16 && two_neutron_partials))
                continue;
            /* ESZ already supplies total and elastic. Skip derived reaction
             * responses and zero-neutron channels. Fission can never feed this
             * operator, even if its TYR is missing or inconsistent. */
            bool fission = mt == 18 || mt == 19 || mt == 20 || mt == 21 || mt == 38;
            if (mt == 1 || mt == 2 || mt == 3 || mt == 10 || mt == 27 || mt == 101 ||
                (mt >= 201 && mt <= 218) || (mt >= 251 && mt <= 253) ||
                (mt >= 301 && mt <= 450) || mt == 452 || (mt >= 454 && mt <= 459)) continue;
            if (r->ty == 0 && !fission && !mt_emits_neutrons(mt)) continue;
            bool active;
            alea_error_t error = reaction_activity(nuc, r, &active);
            if (error != ALEA_OK) return error;
            if (!active) continue;
            if (fission) return ALEA_ERR_UNSUPPORTED;
            if (mt <= 0 || r->ty == 0) return ALEA_ERR_INVALID_ARG;
            for (size_t j = 0; j < state->count; ++j)
                if (state->channels[j]->mt == mt) return ALEA_ERR_INVALID_ARG;
            double yield;
            error = alea_nuc_mg_yield(nuc, r, nuc->energy[r->threshold_index-1],
                                     &yield, NULL);
            if (error != ALEA_OK) return error;
            error = validate_neutron_laws(r);
            if (error != ALEA_OK) return error;
            state->channels[state->count++] = r;
            if (mt >= 50 && mt <= 91) inelastic_partials = true;
            if (mt >= 875 && mt <= 891) two_neutron_partials = true;
        }
    }
    return ALEA_OK;
}

static alea_error_t nonelastic_at_energy(collapse_state_t* state,
    const alea_nuc_nuclide_t* nuc, const alea_nuc_multigroup_t* grid,
    size_t order, size_t samples, int index, double fraction, double energy, double w,
    double* row, double* excess) {
    size_t groups = grid->n_groups;
    for (size_t j = 0; j < state->count; ++j) {
        const alea_nuc_reaction_t* r = state->channels[j];
        double factor = w * alea_nuc_reaction_xs_at(r, index, fraction);
        if (factor == 0) continue;
        if (excess) {
            double yield;
            alea_error_t error = alea_nuc_mg_yield(nuc, r, energy, &yield, NULL);
            if (error != ALEA_OK) return error;
            if (yield > 1) *excess += factor * (yield-1);
            if (yield == 0) continue;
            factor *= yield;
            if (!isfinite(factor)) return ALEA_ERR_OVERFLOW;
        }
        const alea_nuc_energy_dist_t* law = r->energy;
        if (law->law == ALEA_NUC_ELAW_LEVEL && !law->next) {
            alea_error_t error = angular_at_energy(nuc, r, grid, order,
                                                    energy, factor, row);
            if (error != ALEA_OK) return error;
            continue;
        }
        /* Each quadrature node and reaction gets its own Philox stream. */
        alea_nuc_rng_t rng;
        uint64_t event = state->event++;
        alea_error_t error = alea_nuc_rng_init(&rng, state->seed,
            (uint32_t)(event >> 32), 0, (uint32_t)event, ALEA_NUC_RNG_COLLISION);
        if (error != ALEA_OK) return error;
        /* Count P0 events exactly before scaling. Repeatedly adding a tiny
         * weighted contribution to an elastic row can spoil conservation. */
        size_t entries = (order+1)*groups;
        memset(state->moments, 0, entries*sizeof(double));
        for (size_t s = 0; s < samples; ++s) {
            double out, mu;
            error = alea_nuc_sample_neutron_lab(r, energy, nuc->awr,
                alea_nuc_rng_uniform, &rng, &out, &mu);
            if (error != ALEA_OK) return error;
            if (!isfinite(out) || out < 0 || !isfinite(mu) || fabs(mu) > 1)
                return ALEA_ERR_INVALID_STATE;
            if (out > grid->bounds[0]) continue;
            size_t h = 0, end = groups;
            while (h < end) {
                size_t mid = h + (end-h)/2;
                if (grid->bounds[mid+1] > out) h = mid+1;
                else end = mid;
            }
            if (h == groups) continue;
            double previous = 0, current = 1;
            for (size_t l = 0; l <= order; ++l) {
                state->moments[l*groups+h] += current;
                double next = ((2*l+1)*mu*current - l*previous)/(l+1);
                previous = current;
                current = next;
            }
        }
        for (size_t i = 0; i < entries; ++i)
            row[i] += factor * (state->moments[i] / samples);
    }
    return ALEA_OK;
}

static double spectrum_end(const alea_nuc_multigroup_t* grid, double lower, double end) {
    if (!grid->spectrum) {
        if (lower < E_THERMAL) end = fmin(end, E_THERMAL);
        if (lower < E_FISSION) end = fmin(end, E_FISSION);
    }
    return end;
}

static alea_error_t incident_node(const alea_nuc_multigroup_t* grid,
    double mid, double half, size_t k, double* energy, double* w) {
    static const double nodes[] = {
        0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975362
    };
    static const double weights[] = {
        0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763
    };
    *energy = mid + (k < 4 ? -half : half)*nodes[k%4];
    double spectrum = weight(grid, *energy);
    if (!isfinite(spectrum) || spectrum < 0) return ALEA_ERR_INVALID_ARG;
    *w = half * weights[k%4] * spectrum;
    return ALEA_OK;
}

static alea_error_t accumulate_row(size_t groups, size_t g, size_t order,
    double density, double fluence, double attenuation, double excess_integral,
    const double* row, double* total, double* transfer, double* excess) {
    if (!isfinite(fluence) || !isfinite(attenuation)) return ALEA_ERR_OVERFLOW;
    if (!(fluence > 0)) return ALEA_ERR_INVALID_ARG;
    total[g] += density * (attenuation / fluence);
    if (!isfinite(total[g])) return ALEA_ERR_OVERFLOW;
    if (excess) {
        excess[g] += density * (excess_integral / fluence);
        if (!isfinite(excess[g])) return ALEA_ERR_OVERFLOW;
    }
    for (size_t l = 0; l <= order; ++l) {
        for (size_t h = 0; h < groups; ++h) {
            size_t index = (l*groups + g)*groups + h;
            transfer[index] += density * (row[l*groups + h] / fluence);
            if (!isfinite(transfer[index])) return ALEA_ERR_OVERFLOW;
        }
    }
    return ALEA_OK;
}

static alea_error_t prepare_photoatomic(const alea_nuc_nuclide_t* element,
    const alea_nuc_multigroup_t* grid, collapse_state_t* state) {
    if (!element || element->particle != ALEA_NUC_PARTICLE_PHOTON ||
        grid->bounds[grid->n_groups] <= 0) return ALEA_ERR_INVALID_ARG;
    alea_nuc_capability_report_t report;
    alea_error_t error = alea_nuc_capabilities(element, &report);
    if (error != ALEA_OK) return error;
    const alea_nuc_photon_data_t* ph = element->photon;
    if (ph->n_subshells < 0 || ph->n_subshells > 128 ||
        (ph->n_subshells && !ph->subshells) || ph->n_compton_profiles < 0 ||
        ph->n_compton_shells < 0 || (ph->n_compton_profiles &&
        (!ph->compton_profiles || !ph->compton_shells || !ph->n_compton_shells)))
        return ALEA_ERR_INVALID_ARG;
    const double* logs[] = {ph->ln_sigma_coherent, ph->ln_sigma_incoherent,
                            ph->ln_sigma_photoelectric, ph->ln_sigma_pair};
    for (int i = 0; i < ph->n_energies; ++i) {
        if (!isfinite(ph->ln_energy[i]) || (i && ph->ln_energy[i] < ph->ln_energy[i-1]))
            return ALEA_ERR_INVALID_ARG;
        for (int j = 0; j < 4; ++j)
            if (!isfinite(logs[j][i]) && logs[j][i] != -INFINITY)
                return ALEA_ERR_INVALID_ARG;
    }
    if (grid->bounds[0] > ph->energy[ph->n_energies-1] ||
        grid->bounds[grid->n_groups] < ph->energy[0]) return ALEA_ERR_INVALID_ARG;

    /* The decoder computes a bound for the complete vacancy cascade. Pair
     * annihilation is integrated analytically and needs no particle slots. */
    size_t capacity = 0;
    for (int i = 0; i < ph->n_subshells; ++i) {
        const alea_nuc_atomic_subshell_t* shell = &ph->subshells[i];
        if (!isfinite(shell->binding_energy) || shell->binding_energy < 0 ||
            shell->n_transitions < 0 || (shell->n_transitions && !shell->transitions))
            return ALEA_ERR_INVALID_ARG;
        if (shell->max_relaxation_photons > capacity)
            capacity = shell->max_relaxation_photons;
    }
    if (capacity > state->buffer.capacity) {
        if (capacity > SIZE_MAX/sizeof(*state->buffer.particles)) return ALEA_ERR_OVERFLOW;
        alea_nuc_particle_state_t* particles = alea_nuc_realloc(
            state->buffer.particles, capacity*sizeof(*particles));
        if (!particles) return ALEA_ERR_OUT_OF_MEMORY;
        state->buffer.particles = particles;
        state->buffer.capacity = capacity;
    }
    return ALEA_OK;
}

static double flat_photon_weight(double energy, void* context) {
    (void)energy;
    (void)context;
    return 1.0;
}

static alea_error_t collapse_photoatomic_row(const alea_nuc_nuclide_t* element,
    const alea_nuc_multigroup_t* grid, size_t g, size_t order, size_t subdivisions,
    double density, double* row, double* total, double* transfer,
    collapse_state_t* state, double* excess) {
    const alea_nuc_photon_data_t* ph = element->photon;
    double lower = grid->bounds[g+1], upper = grid->bounds[g];
    double fluence = 0, attenuation = 0, extra = 0;
    memset(row, 0, (order+1)*grid->n_groups*sizeof(double));
    int i = alea_nuc_energy_lookup_trusted(ph->energy, ph->n_energies, lower, NULL);
    while (lower < upper) {
        /* Repeated ACE energies delimit the two sides of an absorption edge. */
        while (i < ph->n_energies && ph->energy[i] <= lower) ++i;
        if (i == ph->n_energies) return ALEA_ERR_INVALID_ARG;
        double end = fmin(upper, ph->energy[i]);
        double threshold = 2*ALEA_NUC_ELECTRON_REST_MEV;
        if (lower < threshold) end = fmin(end, threshold);
        for (int j = 0; j < ph->n_subshells; ++j) {
            double binding = ph->subshells[j].binding_energy;
            if (binding > lower) end = fmin(end, binding);
        }
        double half = (end-lower)/(2.0*subdivisions);
        if (!(half > 0)) return ALEA_ERR_INVALID_ARG;
        for (size_t panel = 0; panel < subdivisions; ++panel) {
            double mid = lower + (2.0*panel+1)*half;
            for (size_t k = 0; k < 8; ++k) {
                double energy, w;
                alea_error_t error = incident_node(grid, mid, half, k, &energy, &w);
                if (error != ALEA_OK) return error;
                if (w == 0) continue;
                fluence += w;
                const double xs[] = {
                    alea_nuc_photon_xs_coherent(element, energy),
                    alea_nuc_photon_xs_incoherent(element, energy),
                    alea_nuc_photon_xs_photoelectric(element, energy),
                    alea_nuc_photon_xs_pair(element, energy)
                };
                double sum = xs[0]+xs[1]+xs[2]+xs[3];
                if (!isfinite(sum)) return ALEA_ERR_OVERFLOW;
                if (!sum) continue;
                if (xs[3] > 0 && energy < threshold) return ALEA_ERR_INVALID_STATE;
                attenuation += w*sum;
                state->buffer.count = 0;
                error = alea_nuc_mg_photoatomic_project(element, energy, xs, grid,
                    order, state->samples, state->seed, state->event++, w,
                    state->moments, row, &extra, &state->buffer);
                if (error != ALEA_OK) return error;
            }
        }
        lower = end;
    }
    return accumulate_row(grid->n_groups, g, order, density, fluence, attenuation,
                          extra, row, total, transfer, excess);
}

/* Subdivide at every cross-section and angular-law knot. Track the next
 * moving low-energy edge of elastic scattering as it crosses group bounds. */
static alea_error_t collapse_scattering_row(const alea_nuc_nuclide_t* nuc,
    const alea_nuc_multigroup_t* grid, size_t g, size_t order, size_t subdivisions,
    double density, double* row, double* total, double* transfer,
    collapse_state_t* state, double* excess) {
    const size_t groups = grid->n_groups;
    const incident_window_t* window = state ? state->window : NULL;
    const double upper = window ? window->high : grid->bounds[g];
    double lower = window ? window->low : grid->bounds[g+1];
    size_t samples = state ? state->samples : 0;
    const production_refinement_t* refinement = state ? state->refinement : NULL;
    if (refinement && g == refinement->group) samples = refinement->samples;
    const alea_nuc_angular_dist_t* angular = nuc->elastic_angular;
    int a = 0;
    if (angular && angular->n_energies > 1)
        a = alea_nuc_energy_lookup_trusted(angular->energy, angular->n_energies,
                                           lower, NULL);
    int i = alea_nuc_energy_lookup_trusted(nuc->energy, nuc->n_energies, lower, NULL);
    double ratio = (nuc->awr - 1) / (nuc->awr + 1);
    double alpha = ratio * ratio;
    size_t edge = groups;
    double fluence = 0, attenuation = 0, excess_integral = 0;
    memset(row, 0, (order+1)*groups*sizeof(*row));
    while (lower < upper) {
        double end = fmin(upper, nuc->energy[i+1]);
        if (angular) {
            while (a < angular->n_energies && angular->energy[a] <= lower) ++a;
            if (a < angular->n_energies) end = fmin(end, angular->energy[a]);
        }
        for (size_t j = 0; state && j < state->count; ++j) {
            const alea_nuc_reaction_t* r = state->channels[j];
            if (excess && (r->ty > 100 || r->ty < -100)) {
                double yield, next_knot;
                alea_error_t error = alea_nuc_mg_yield(nuc, r, lower, &yield, &next_knot);
                if (error != ALEA_OK) return error;
                end = fmin(end, next_knot);
            }
            const alea_nuc_angular_dist_t* law = r->angular;
            if (law && law->n_energies > 1) {
                int k = alea_nuc_energy_lookup_trusted(law->energy, law->n_energies,
                                                        lower, NULL);
                while (k < law->n_energies && law->energy[k] <= lower) ++k;
                if (k < law->n_energies) end = fmin(end, law->energy[k]);
            }
            /* A laboratory level crosses a group boundary discontinuously. */
            if (!r->center_of_mass && r->energy->law == ALEA_NUC_ELAW_LEVEL &&
                !r->energy->next && r->energy->level_Q > 0) {
                size_t lo = 0, hi = groups + 1;
                while (lo < hi) {
                    size_t mid = lo + (hi-lo)/2;
                    double crossing = r->energy->level_A + grid->bounds[mid]/r->energy->level_Q;
                    if (crossing > lower) {
                        end = fmin(end, crossing);
                        lo = mid + 1;
                    } else hi = mid;
                }
            }
        }
        if (alpha > 0) {
            while (edge > g && grid->bounds[edge] / alpha <= lower) --edge;
            if (edge > g) end = fmin(end, grid->bounds[edge] / alpha);
        }
        end = spectrum_end(grid, lower, end);
        double half = (end - lower) / (2.0 * subdivisions);
        if (!(half > 0)) return ALEA_ERR_INVALID_ARG;
        for (size_t panel = 0; panel < subdivisions; ++panel) {
            double mid = lower + (2.0*panel + 1)*half;
            for (size_t k = 0; k < 8; ++k) {
                double energy, w;
                alea_error_t status = incident_node(grid, mid, half, k, &energy, &w);
                if (status != ALEA_OK) return status;
                if (w == 0) continue;
                double f = (energy - nuc->energy[i]) / (nuc->energy[i+1] - nuc->energy[i]);
                double elastic = (1-f)*nuc->sigma_elastic[i] + f*nuc->sigma_elastic[i+1];
                fluence += w;
                attenuation += w*((1-f)*nuc->sigma_total[i] + f*nuc->sigma_total[i+1]);
                if (elastic > 0) {
                    alea_error_t error = angular_at_energy(nuc, NULL, grid,
                        order, energy, w*elastic, row);
                    if (error != ALEA_OK) return error;
                }
                if (state) {
                    alea_error_t error = nonelastic_at_energy(state, nuc, grid, order, samples,
                        i, f, energy, w, row, excess ? &excess_integral : NULL);
                    if (error != ALEA_OK) return error;
                }
            }
        }
        lower = end;
        if (lower == nuc->energy[i+1]) ++i;
    }
    return accumulate_row(groups, g, order, density, fluence, attenuation,
                          excess_integral, row, total, transfer, excess);
}

static alea_error_t validate_elastic_table(const alea_nuc_nuclide_t* nuc,
    const alea_nuc_multigroup_t* grid) {
    if (!nuc || nuc->particle != ALEA_NUC_PARTICLE_NEUTRON ||
        !isfinite(nuc->awr) || nuc->awr <= 0 || nuc->n_energies < 2 ||
        !nuc->energy || !nuc->sigma_total || !nuc->sigma_elastic)
        return ALEA_ERR_INVALID_ARG;
    if (grid->bounds[0] > nuc->energy[nuc->n_energies-1] ||
        grid->bounds[grid->n_groups] < nuc->energy[0]) return ALEA_ERR_INVALID_ARG;
    for (int i = 0; i < nuc->n_energies; ++i) {
        if (!isfinite(nuc->energy[i]) || (i && nuc->energy[i] <= nuc->energy[i-1]) ||
            !isfinite(nuc->sigma_total[i]) || !isfinite(nuc->sigma_elastic[i]) ||
            nuc->sigma_elastic[i] < 0 || nuc->sigma_total[i] < nuc->sigma_elastic[i])
            return ALEA_ERR_INVALID_ARG;
    }
    if (!alea_nuc_validate_angular_internal(nuc->elastic_angular))
        return ALEA_ERR_INVALID_STATE;
    return ALEA_OK;
}

static bool valid_bounds(const alea_nuc_multigroup_t* grid) {
    size_t groups = grid->n_groups;
    for (size_t g = 0; g <= groups; ++g)
        if (!isfinite(grid->bounds[g]) || grid->bounds[g] < 0 ||
            (g && grid->bounds[g] >= grid->bounds[g-1])) return false;
    return true;
}

static alea_error_t collapse_material(const alea_nuc_multigroup_t* grid,
    const alea_nuc_nuclide_t* const* nuclides, const double* number_densities,
    size_t count, size_t order, size_t subdivisions, double* total, double* transfer,
    collapse_state_t* state, double* excess) {
    if (!grid || !grid->bounds || !nuclides || !number_densities || !total || !transfer)
        return ALEA_ERR_NULL_ARG;
    if (grid->n_groups <= 0 || !count || order > 32 || !subdivisions)
        return ALEA_ERR_INVALID_ARG;
    size_t groups = grid->n_groups;
    if (groups > SIZE_MAX / sizeof(double) / (order+1) / groups)
        return ALEA_ERR_OVERFLOW;
    if (!valid_bounds(grid)) return ALEA_ERR_INVALID_ARG;
    const incident_window_t* window = state ? state->window : NULL;
    if (window && (!isfinite(window->low) || !isfinite(window->high) ||
        window->low >= window->high || window->low < grid->bounds[1] ||
        window->high > grid->bounds[0])) return ALEA_ERR_INVALID_ARG;
    const production_refinement_t* refinement = state ? state->refinement : NULL;
    if (refinement && (refinement->group >= groups || !refinement->samples ||
        refinement->samples > UINT32_MAX)) return ALEA_ERR_INVALID_ARG;
    const size_t incident_groups = state && state->first_row_only ? 1 : groups;
    size_t entries = (order+1)*groups*groups;
    double* attenuation = alea_nuc_calloc(groups, sizeof(double));
    double* matrix = alea_nuc_calloc(entries, sizeof(double));
    double* row = alea_nuc_malloc((order+1)*groups*sizeof(double));
    double* production_excess = excess ? alea_nuc_calloc(groups, sizeof(double)) : NULL;
    alea_error_t error = ALEA_ERR_OUT_OF_MEMORY;
    if (!attenuation || !matrix || !row || (excess && !production_excess)) goto done;
    if (state) {
        state->moments = alea_nuc_malloc((order+1)*groups*sizeof(double));
        if (!state->moments) goto done;
    }
    for (size_t i = 0; i < count; ++i) {
        if (!isfinite(number_densities[i]) || number_densities[i] < 0) {
            error = ALEA_ERR_INVALID_ARG;
            goto done;
        }
        bool photon = state && state->photoatomic;
        error = photon ? prepare_photoatomic(nuclides[i], grid, state)
                       : validate_elastic_table(nuclides[i], grid);
        if (error != ALEA_OK) goto done;
        if (number_densities[i] == 0) continue;
        if (state && !photon) {
            error = excess ? prepare_production(nuclides[i], state)
                           : prepare_inelastic(nuclides[i], state);
            if (error != ALEA_OK) goto done;
        }
        for (size_t g = 0; g < incident_groups; ++g) {
            error = (photon ? collapse_photoatomic_row : collapse_scattering_row)(
                nuclides[i], grid, g, order, subdivisions,
                number_densities[i], row, attenuation, matrix, state, production_excess);
            if (error != ALEA_OK) goto done;
        }
    }
    memcpy(total, attenuation, groups*sizeof(double));
    memcpy(transfer, matrix, entries*sizeof(double));
    if (excess) memcpy(excess, production_excess, groups*sizeof(double));
    error = ALEA_OK;
done:
    if (state) {
        free(state->buffer.particles);
        free(state->moments);
    }
    if (excess) free(state->channels);
    free(production_excess);
    free(row);
    free(matrix);
    free(attenuation);
    return error;
}

alea_error_t alea_nuc_mg_elastic_material(const alea_nuc_multigroup_t* grid,
    const alea_nuc_nuclide_t* const* nuclides, const double* number_densities,
    size_t count, size_t order, size_t subdivisions, double* total, double* transfer) {
    return collapse_material(grid, nuclides, number_densities, count, order,
                             subdivisions, total, transfer, NULL, NULL);
}

alea_error_t alea_nuc_mg_scattering_material(const alea_nuc_multigroup_t* grid,
    const alea_nuc_nuclide_t* const* nuclides, const double* number_densities,
    size_t count, size_t order, size_t subdivisions, size_t samples_per_energy,
    uint64_t seed, double* total, double* transfer) {
    if (!samples_per_energy || samples_per_energy > UINT32_MAX)
        return ALEA_ERR_INVALID_ARG;
    const alea_nuc_reaction_t* channels[41];
    collapse_state_t state = {.channels = channels, .samples = samples_per_energy, .seed = seed};
    return collapse_material(grid, nuclides, number_densities, count, order,
                             subdivisions, total, transfer, &state, NULL);
}

static alea_error_t production_material(const alea_nuc_multigroup_t* grid,
    const alea_nuc_nuclide_t* const* nuclides, const double* number_densities,
    size_t count, size_t order, size_t subdivisions, size_t samples_per_energy,
    uint64_t seed, bool first_row_only, const incident_window_t* window,
    const production_refinement_t* refinement, double* total, double* transfer, double* excess) {
    if (!excess) return ALEA_ERR_NULL_ARG;
    if (!samples_per_energy || samples_per_energy > UINT32_MAX)
        return ALEA_ERR_INVALID_ARG;
    collapse_state_t state = {
        .samples = samples_per_energy, .seed = seed, .first_row_only = first_row_only,
        .window = window, .refinement = refinement
    };
    return collapse_material(grid, nuclides, number_densities, count, order,
                             subdivisions, total, transfer, &state, excess);
}

alea_error_t alea_nuc_mg_production_material(const alea_nuc_multigroup_t* grid,
    const alea_nuc_nuclide_t* const* nuclides, const double* number_densities,
    size_t count, size_t order, size_t subdivisions, size_t samples_per_energy,
    uint64_t seed, double* total, double* transfer, double* excess) {
    return production_material(grid, nuclides, number_densities, count, order, subdivisions,
                               samples_per_energy, seed, false, NULL, NULL, total, transfer, excess);
}

alea_error_t alea_nuc_mg_production_refined(const alea_nuc_multigroup_t* grid,
    const alea_nuc_nuclide_t* const* nuclides, const double* number_densities,
    size_t count, size_t order, size_t subdivisions, size_t samples_per_energy,
    uint64_t seed, size_t refined_group, size_t refined_samples,
    double* total, double* transfer, double* excess) {
    const production_refinement_t refinement = {.group = refined_group, .samples = refined_samples};
    return production_material(grid, nuclides, number_densities, count, order, subdivisions,
                               samples_per_energy, seed, false, NULL, &refinement,
                               total, transfer, excess);
}

alea_error_t alea_nuc_mg_production_first_row(const alea_nuc_multigroup_t* grid,
    const alea_nuc_nuclide_t* nuclide, double number_density, size_t order,
    size_t subdivisions, size_t samples_per_energy, uint64_t seed,
    double* total, double* transfer, double* excess) {
    return production_material(grid, &nuclide, &number_density, 1, order, subdivisions,
                               samples_per_energy, seed, true, NULL, NULL, total, transfer, excess);
}

alea_error_t alea_nuc_mg_production_window(const alea_nuc_multigroup_t* grid,
    double low, double high, const alea_nuc_nuclide_t* nuclide, double number_density,
    size_t order, size_t subdivisions, size_t samples_per_energy, uint64_t seed,
    double* total, double* transfer, double* excess) {
    const incident_window_t window = {.low = low, .high = high};
    return production_material(grid, &nuclide, &number_density, 1, order, subdivisions,
                               samples_per_energy, seed, true, &window, NULL, total, transfer, excess);
}

alea_error_t alea_nuc_mg_photon_material(const alea_nuc_multigroup_t* grid,
    const alea_nuc_nuclide_t* const* elements, const double* number_densities,
    size_t count, size_t order, size_t subdivisions, size_t samples_per_energy,
    uint64_t seed, double* total, double* transfer, double* excess) {
    if (!grid || !excess) return ALEA_ERR_NULL_ARG;
    if (!samples_per_energy || samples_per_energy > UINT32_MAX)
        return ALEA_ERR_INVALID_ARG;
    alea_nuc_multigroup_t weighted = *grid;
    if (!weighted.spectrum) weighted.spectrum = flat_photon_weight;
    collapse_state_t state = {.photoatomic = true, .samples = samples_per_energy, .seed = seed};
    return collapse_material(&weighted, elements, number_densities, count, order,
                             subdivisions, total, transfer, &state, excess);
}

static int is_fission_mt(int mt) {
    return mt == 18 || mt == 19 || mt == 20 || mt == 21 || mt == 38;
}

/* A missing parent reaction is indistinguishable from zero in the pointwise
 * lookup. Check the dependencies of yield channels before integration. */
static alea_error_t validate_photon_parent(const alea_nuc_nuclide_t* nuc, int mt) {
    if (mt == 1 || mt == 2 || mt == 3) return ALEA_OK;
    if (mt == 27 || mt == 101) {
        if (!nuc->sigma_abs) return ALEA_ERR_UNSUPPORTED;
        for (int i = 0; i < nuc->n_energies; ++i)
            if (!isfinite(nuc->sigma_abs[i]) || nuc->sigma_abs[i] < 0)
                return ALEA_ERR_INVALID_ARG;
        return ALEA_OK;
    }
    bool found = false;
    for (int i = 0; i < nuc->n_reactions; ++i) {
        const alea_nuc_reaction_t* r = &nuc->reactions[i];
        if (r->mt != mt && !(mt == 4 && r->mt >= 51 && r->mt <= 91) &&
            !(mt == 18 && is_fission_mt(r->mt))) continue;
        if (nuc->mt_to_rxn && r->mt < ALEA_NUC_MT_TABLE_SIZE &&
            nuc->mt_to_rxn[r->mt] != i) return ALEA_ERR_INVALID_ARG;
        bool active;
        alea_error_t error = reaction_activity(nuc, r, &active);
        if (error != ALEA_OK) return error;
        found = true;
    }
    if (nuc->mt_to_rxn && mt < ALEA_NUC_MT_TABLE_SIZE) {
        int i = nuc->mt_to_rxn[mt];
        if (i >= 0 && (i >= nuc->n_reactions || nuc->reactions[i].mt != mt))
            return ALEA_ERR_INVALID_ARG;
    }
    return found ? ALEA_OK : ALEA_ERR_UNSUPPORTED;
}

static double next_incident_knot(const double* x, int n, double lower) {
    int lo = 0, hi = n;
    while (lo < hi) {
        int mid = lo + (hi-lo)/2;
        if (x[mid] <= lower) lo = mid+1;
        else hi = mid;
    }
    return lo < n ? x[lo] : INFINITY;
}

/* A moving line makes a step in the group response at every crossed edge.
 * Search in order of decreasing crossing energy for either sign of slope. */
static double line_panel_end(const alea_nuc_multigroup_t* photons,
    double lower, double end, double incident, double line, double slope) {
    if (slope == 0) return end;
    size_t lo = 0, hi = (size_t)photons->n_groups + 1;
    while (lo < hi) {
        size_t mid = lo + (hi-lo)/2;
        size_t edge = slope > 0 ? mid : photons->n_groups-mid;
        double crossing = incident + (photons->bounds[edge]-line)/slope;
        if (crossing > lower) {
            end = fmin(end, crossing);
            lo = mid+1;
        } else hi = mid;
    }
    return end;
}

static double photon_panel_end(const alea_nuc_photon_production_t* p,
    const alea_nuc_multigroup_t* photons, double lower, double end) {
    if (!p->production_xs)
        end = fmin(end, next_incident_knot(p->energy, p->n_energies, lower));
    if (p->angular)
        end = fmin(end, next_incident_knot(p->angular->energy, p->angular->n_energies, lower));
    for (const alea_nuc_energy_dist_t* law = p->spectrum; law; law = law->next) {
        if (law->next)
            end = fmin(end, next_incident_knot(law->energy, law->n_energies, lower));
        if (law->law == ALEA_NUC_ELAW_DISCRETE_PHOTON && law->discrete_photon_primary == 2) {
            double ratio = law->discrete_photon_awr / (law->discrete_photon_awr + 1);
            end = line_panel_end(photons, lower, end, 0, law->discrete_photon_energy, ratio);
        } else if (law->law == ALEA_NUC_ELAW_LAB_ANGLE_ENERGY) {
            end = fmin(end, next_incident_knot(law->law67.ein, law->law67.n_ein, lower));
        } else if (law->law == ALEA_NUC_ELAW_CONT_TABULAR ||
                   law->law == ALEA_NUC_ELAW_KALBACH || law->law == ALEA_NUC_ELAW_CORRELATED) {
            const double* x = law->tab.ein;
            int n = law->tab.n_ein;
            end = fmin(end, next_incident_knot(x, n, lower));
            if (n < 2 || lower < x[0] || lower >= x[n-1]) continue;
            int i = alea_nuc_energy_lookup_trusted(x, n, lower, NULL);
            int code = alea_nuc_interp_code_for_interval(law->tab.nbt,
                law->tab.interp, law->tab.n_regions, i);
            if (code % 10 == 1) continue;
            for (int j = 0; j < law->tab.n_discrete[i] && j < law->tab.n_discrete[i+1]; ++j) {
                double line = law->tab.eout[i][j];
                double slope = (law->tab.eout[i+1][j]-line)/(x[i+1]-x[i]);
                end = line_panel_end(photons, lower, end, x[i], line, slope);
            }
        }
    }
    return end;
}

typedef struct {
    const alea_nuc_multigroup_t *neutrons, *photons;
    size_t order, subdivisions, samples;
    uint64_t seed, event;
    alea_nuc_prepared_photon_production_t* channels;
    double *scratch, *row, *production, *transfer;
} photon_collapse_t;

static alea_error_t collapse_photon_row(photon_collapse_t* c,
    const alea_nuc_nuclide_t* nuc, size_t g, double density) {
    const alea_nuc_multigroup_t* grid = c->neutrons;
    size_t groups = c->photons->n_groups;
    double lower = grid->bounds[g+1], upper = grid->bounds[g];
    double fluence = 0, production = 0;
    memset(c->row, 0, (c->order+1)*groups*sizeof(double));
    while (lower < upper) {
        double end = spectrum_end(grid, lower, upper);
        end = fmin(end, next_incident_knot(nuc->energy, nuc->n_energies, lower));
        for (int j = 0; j < nuc->n_photon_productions; ++j)
            end = photon_panel_end(c->channels[j].production, c->photons, lower, end);
        double half = (end-lower)/(2.0*c->subdivisions);
        if (!(half > 0)) return ALEA_ERR_INVALID_ARG;
        for (size_t panel = 0; panel < c->subdivisions; ++panel) {
            double mid = lower + (2.0*panel+1)*half;
            for (size_t k = 0; k < 8; ++k) {
                double energy, w;
                alea_error_t error = incident_node(grid, mid, half, k, &energy, &w);
                if (error != ALEA_OK) return error;
                if (!w) continue;
                fluence += w;
                for (int j = 0; j < nuc->n_photon_productions; ++j) {
                    double xs;
                    error = alea_nuc_photon_response_checked(&c->channels[j], energy, &xs);
                    if (error != ALEA_OK) return error;
                    if (!isfinite(xs) || xs < 0) return ALEA_ERR_INVALID_STATE;
                    if (!xs) continue;
                    production += w*xs;
                    error = alea_nuc_mg_photon_project(&c->channels[j], energy,
                        c->photons, c->order, c->samples, c->seed, c->event++,
                        w*xs, c->scratch, c->row);
                    if (error != ALEA_OK) return error;
                }
            }
        }
        lower = end;
    }
    if (!isfinite(fluence) || !isfinite(production)) return ALEA_ERR_OVERFLOW;
    if (!(fluence > 0)) return ALEA_ERR_INVALID_ARG;
    c->production[g] += density*(production/fluence);
    if (!isfinite(c->production[g])) return ALEA_ERR_OVERFLOW;
    for (size_t l = 0; l <= c->order; ++l) {
        for (size_t h = 0; h < groups; ++h) {
            size_t index = (l*grid->n_groups+g)*groups+h;
            c->transfer[index] += density*(c->row[l*groups+h]/fluence);
            if (!isfinite(c->transfer[index])) return ALEA_ERR_OVERFLOW;
        }
    }
    return ALEA_OK;
}

alea_error_t alea_nuc_mg_prompt_photon_material(
    const alea_nuc_multigroup_t* neutron_grid, const alea_nuc_multigroup_t* photon_grid,
    const alea_nuc_nuclide_t* const* nuclides, const double* number_densities,
    size_t count, size_t order, size_t subdivisions, size_t samples_per_energy,
    uint64_t seed, double* production, double* transfer) {
    if (!neutron_grid || !photon_grid || !neutron_grid->bounds || !photon_grid->bounds ||
        !nuclides || !number_densities || !production || !transfer) return ALEA_ERR_NULL_ARG;
    if (!count || order > 32 || !subdivisions || !samples_per_energy ||
        samples_per_energy > UINT32_MAX || neutron_grid->n_groups <= 0 ||
        photon_grid->n_groups <= 0) return ALEA_ERR_INVALID_ARG;
    size_t n = neutron_grid->n_groups, p = photon_grid->n_groups;
    if (p > SIZE_MAX/sizeof(double)/(order+1)/n) return ALEA_ERR_OVERFLOW;
    if (!valid_bounds(neutron_grid) || !valid_bounds(photon_grid)) return ALEA_ERR_INVALID_ARG;
    size_t width = (order+1)*p;
    photon_collapse_t c = {
        .neutrons = neutron_grid, .photons = photon_grid, .order = order,
        .subdivisions = subdivisions, .samples = samples_per_energy, .seed = seed,
        .production = alea_nuc_calloc(n, sizeof(double)),
        .transfer = alea_nuc_calloc(n*width, sizeof(double)),
        .scratch = alea_nuc_malloc(width*sizeof(double)),
        .row = alea_nuc_malloc(width*sizeof(double))
    };
    alea_error_t error = ALEA_ERR_OUT_OF_MEMORY;
    if (!c.production || !c.transfer || !c.scratch || !c.row) goto done;
    for (size_t i = 0; i < count; ++i) {
        const alea_nuc_nuclide_t* nuc = nuclides[i];
        double density = number_densities[i];
        error = ALEA_ERR_INVALID_ARG;
        if (!isfinite(density) || density < 0) goto done;
        if (!density) continue;
        error = validate_elastic_table(nuc, neutron_grid);
        if (error != ALEA_OK) goto done;
        error = ALEA_ERR_INVALID_ARG;
        if (nuc->n_reactions < 0 || (nuc->n_reactions && !nuc->reactions) ||
            nuc->n_photon_productions < 0) goto done;
        if (!nuc->n_photon_productions) { error = ALEA_ERR_UNSUPPORTED; goto done; }
        if (!nuc->photon_productions) goto done;
        c.channels = alea_nuc_calloc(nuc->n_photon_productions, sizeof(*c.channels));
        if (!c.channels) { error = ALEA_ERR_OUT_OF_MEMORY; goto done; }
        for (int j = 0; j < nuc->n_photon_productions; ++j) {
            const alea_nuc_photon_production_t* channel = &nuc->photon_productions[j];
            error = ALEA_ERR_UNSUPPORTED;
            if (channel->mf != 12 && channel->mf != 13 && channel->mf != 16) goto done;
            if (channel->production_xs != (channel->mf == 13)) {
                error = ALEA_ERR_INVALID_ARG;
                goto done;
            }
            error = alea_nuc_energy_dist_validate(channel->spectrum, NULL);
            if (error != ALEA_OK) goto done;
            error = alea_nuc_prepare_photon_production(nuc, channel, &c.channels[j]);
            if (error != ALEA_OK) goto done;
            if (!channel->production_xs) {
                error = validate_photon_parent(nuc, channel->parent_mt);
                if (error != ALEA_OK) goto done;
            }
        }
        for (size_t g = 0; g < n; ++g) {
            error = collapse_photon_row(&c, nuc, g, density);
            if (error != ALEA_OK) goto done;
        }
        free(c.channels);
        c.channels = NULL;
    }
    memcpy(production, c.production, n*sizeof(double));
    memcpy(transfer, c.transfer, n*width*sizeof(double));
    error = ALEA_OK;
done:
    free(c.channels);
    free(c.row);
    free(c.scratch);
    free(c.transfer);
    free(c.production);
    return error;
}

void alea_nuc_mg_set_spectrum(alea_nuc_multigroup_t* mg, alea_nuc_spectrum_fn fn,
                              void* ctx) {
    if (!mg) return;
    mg->spectrum = fn;
    mg->spectrum_ctx = ctx;
}

/**
 * Integrate σ(E) · φ(E) dE over [E_lo, E_hi] on the nuclide grid.
 *
 * Uses trapezoidal rule on the pointwise grid segments that overlap [E_lo, E_hi].
 * Both numerator ∫ σ·φ dE and denominator ∫ φ dE use the same quadrature
 * for consistency.
 *
 * Returns the flux-weighted group average: ∫ σ·φ dE / ∫ φ dE.
 */
static double group_average_xs(const alea_nuc_multigroup_t* mg,
                                const double* egrid, const double* xs,
                                int n, double E_lo, double E_hi) {
    if (E_hi <= E_lo || n <= 0) return 0.0;

    /* Find starting index */
    int i_lo = 0;
    while (i_lo < n - 1 && egrid[i_lo + 1] < E_lo) i_lo++;

    double sum_xs = 0.0;   /* ∫ σ(E)·φ(E) dE */
    double sum_flux = 0.0; /* ∫ φ(E) dE */

    for (int i = i_lo; i < n - 1; i++) {
        if (egrid[i] >= E_hi) break;

        double e0 = egrid[i];
        double e1 = egrid[i + 1];

        /* Clamp to group bounds */
        if (e0 < E_lo) e0 = E_lo;
        if (e1 > E_hi) e1 = E_hi;
        if (e1 <= e0) continue;

        /* Interpolate XS at segment endpoints */
        double dE_grid = egrid[i + 1] - egrid[i];
        double f0 = (dE_grid > 0.0) ? (e0 - egrid[i]) / dE_grid : 0.0;
        double f1 = (dE_grid > 0.0) ? (e1 - egrid[i]) / dE_grid : 0.0;
        double s0 = xs[i] + f0 * (xs[i + 1] - xs[i]);
        double s1 = xs[i] + f1 * (xs[i + 1] - xs[i]);

        double phi0 = weight(mg, e0);
        double phi1 = weight(mg, e1);

        /* Trapezoidal: ∫ σ·φ dE ≈ (σ₀·φ₀ + σ₁·φ₁)/2 · ΔE */
        double de = e1 - e0;
        sum_xs += (s0 * phi0 + s1 * phi1) / 2.0 * de;
        sum_flux += (phi0 + phi1) / 2.0 * de;
    }

    return (sum_flux > 0.0) ? sum_xs / sum_flux : 0.0;
}

/**
 * Compute ∫ ν(E) · σ_f(E) · φ(E) dE / ∫ φ(E) dE over a group.
 *
 * Unlike the single-midpoint approach, this properly integrates the
 * energy-dependent ν̄(E) together with σ_f(E).
 */
static double group_average_nu_sigma_f(const alea_nuc_multigroup_t* mg,
                                        const alea_nuc_nuclide_t* nuc,
                                        const double* fission_xs,
                                        double E_lo, double E_hi) {
    if (E_hi <= E_lo || !fission_xs) return 0.0;

    const double* egrid = nuc->energy;
    int n = nuc->n_energies;

    int i_lo = 0;
    while (i_lo < n - 1 && egrid[i_lo + 1] < E_lo) i_lo++;

    double sum_nusf = 0.0;
    double sum_flux = 0.0;

    for (int i = i_lo; i < n - 1; i++) {
        if (egrid[i] >= E_hi) break;

        double e0 = egrid[i];
        double e1 = egrid[i + 1];
        if (e0 < E_lo) e0 = E_lo;
        if (e1 > E_hi) e1 = E_hi;
        if (e1 <= e0) continue;

        double dE_grid = egrid[i + 1] - egrid[i];
        double f0 = (dE_grid > 0.0) ? (e0 - egrid[i]) / dE_grid : 0.0;
        double f1 = (dE_grid > 0.0) ? (e1 - egrid[i]) / dE_grid : 0.0;
        double sf0 = fission_xs[i] + f0 * (fission_xs[i + 1] - fission_xs[i]);
        double sf1 = fission_xs[i] + f1 * (fission_xs[i + 1] - fission_xs[i]);

        double nu0 = alea_nuc_nu_bar(nuc, e0);
        double nu1 = alea_nuc_nu_bar(nuc, e1);

        double phi0 = weight(mg, e0);
        double phi1 = weight(mg, e1);

        double de = e1 - e0;
        sum_nusf += (nu0 * sf0 * phi0 + nu1 * sf1 * phi1) / 2.0 * de;
        sum_flux += (phi0 + phi1) / 2.0 * de;
    }

    return (sum_flux > 0.0) ? sum_nusf / sum_flux : 0.0;
}

/**
 * Find which group an energy belongs to.
 * Returns -1 if outside the group structure.
 */
static int find_group(const alea_nuc_multigroup_t* mg, double E) {
    if (E >= mg->bounds[0] || E <= mg->bounds[mg->n_groups]) return -1;
    for (int g = 0; g < mg->n_groups; g++) {
        if (E <= mg->bounds[g] && E > mg->bounds[g + 1])
            return g;
    }
    return -1;
}

static int has_total_fission(const alea_nuc_nuclide_t* nuc) {
    for (int r = 0; r < nuc->n_reactions; r++)
        if (nuc->reactions[r].mt == 18 && nuc->reactions[r].xs)
            return 1;
    return 0;
}

static double group_flux_midpoint(const alea_nuc_multigroup_t* mg,
                                  const double* egrid, int n,
                                  double E_lo, double E_hi) {
    double sum = 0.0;
    for (int i = 0; i < n - 1; i++) {
        if (egrid[i + 1] <= E_lo) continue;
        if (egrid[i] >= E_hi) break;
        double e0 = egrid[i] > E_lo ? egrid[i] : E_lo;
        double e1 = egrid[i + 1] < E_hi ? egrid[i + 1] : E_hi;
        if (e1 > e0) sum += weight(mg, 0.5 * (e0 + e1)) * (e1 - e0);
    }
    return sum;
}

static double eval_table(const double* grid, const double* values, int n,
                         double E) {
    if (!grid || !values || n <= 0) return 0.0;
    if (n == 1 || E <= grid[0]) return values[0];
    if (E >= grid[n - 1]) return values[n - 1];
    double f;
    int i = alea_nuc_energy_lookup(grid, n, E, &f);
    return i >= 0 ? values[i] + f * (values[i + 1] - values[i]) : 0.0;
}

/**
 * Build elastic scattering transfer matrix by integrating over
 * incident energies within each group.
 *
 * For elastic scattering off a nucleus with mass ratio A, the outgoing
 * energy range is [αE, E] where α = ((A-1)/(A+1))².
 * Assuming isotropic CM, the transfer probability is uniform in
 * the interval [αE, E].
 *
 * We integrate over the pointwise energy grid within each source group:
 *   σ_s(g→g') = ∫_g σ_el(E) · P(E→g') · φ(E) dE / ∫_g φ(E) dE
 *
 * where P(E→g') = overlap([αE,E], [E'_lo,E'_hi]) / ((1-α)E).
 */
static void build_elastic_scatter(alea_nuc_multigroup_t* mg,
                                   const alea_nuc_nuclide_t* nuc) {
    int G = mg->n_groups;
    double A = nuc->awr;
    double alpha = (A - 1.0) * (A - 1.0) / ((A + 1.0) * (A + 1.0));

    const double* egrid = nuc->energy;
    const double* sigma_el = nuc->sigma_elastic;
    int n = nuc->n_energies;
    if (!sigma_el || n <= 1) return;

    for (int gf = 0; gf < G; gf++) {
        double Eg_hi = mg->bounds[gf];
        double Eg_lo = mg->bounds[gf + 1];

        /* Integrate over pointwise grid within source group */
        int i_lo = 0;
        while (i_lo < n - 1 && egrid[i_lo + 1] < Eg_lo) i_lo++;

        double sum_flux = 0.0;

        for (int i = i_lo; i < n - 1; i++) {
            if (egrid[i] >= Eg_hi) break;

            double e0 = egrid[i];
            double e1 = egrid[i + 1];
            if (e0 < Eg_lo) e0 = Eg_lo;
            if (e1 > Eg_hi) e1 = Eg_hi;
            if (e1 <= e0) continue;

            /* Use midpoint of this sub-interval for the transfer calc */
            double E_mid = 0.5 * (e0 + e1);
            double dE_grid = egrid[i + 1] - egrid[i];
            double f_mid = (dE_grid > 0.0) ? (E_mid - egrid[i]) / dE_grid : 0.0;
            double sig = sigma_el[i] + f_mid * (sigma_el[i + 1] - sigma_el[i]);
            double phi = weight(mg, E_mid);
            double de = e1 - e0;
            double w = sig * phi * de;

            sum_flux += phi * de;

            if (w <= 0.0) continue;

            /* Outgoing energy range for elastic at E_mid */
            double Eout_lo = alpha * E_mid;
            double Eout_hi = E_mid;
            double Eout_range = Eout_hi - Eout_lo;

            if (Eout_range <= 0.0) {
                /* Heavy target: no energy loss */
                mg->scatter[gf * G + gf] += w;
                continue;
            }

            /* Distribute into target groups */
            for (int gt = 0; gt < G; gt++) {
                double Et_hi = mg->bounds[gt];
                double Et_lo = mg->bounds[gt + 1];

                double ov_lo = (Eout_lo > Et_lo) ? Eout_lo : Et_lo;
                double ov_hi = (Eout_hi < Et_hi) ? Eout_hi : Et_hi;

                if (ov_hi > ov_lo) {
                    double frac = (ov_hi - ov_lo) / Eout_range;
                    mg->scatter[gf * G + gt] += w * frac;
                }
            }
        }

        /* Normalize: divide by ∫ φ dE to get group-averaged transfer XS */
        if (sum_flux > 0.0) {
            for (int gt = 0; gt < G; gt++)
                mg->scatter[gf * G + gt] /= sum_flux;
        }
    }
}

/**
 * Add inelastic and (n,Xn) scattering contributions to the transfer matrix.
 *
 * For each non-elastic reaction that produces neutrons:
 * - Inelastic levels (MT 51-90): discrete Q-value determines E_out
 * - (n,2n) MT 16, (n,3n) MT 17, etc.: use Q-value for energy transfer
 *
 * For level scattering (MT 51-90):
 *   E_out = (A/(A+1))² · E_in + Q · A/(A+1)
 *
 * The contribution is weighted by the reaction cross section and
 * neutron yield.
 */
static alea_error_t build_inelastic_scatter(alea_nuc_multigroup_t* mg,
                                             const alea_nuc_nuclide_t* nuc) {
    int G = mg->n_groups;
    double A = nuc->awr;
    const double* egrid = nuc->energy;
    int n = nuc->n_energies;
    double* transfer = alea_nuc_calloc((size_t)G, sizeof(double));
    if (!transfer) return ALEA_ERR_OUT_OF_MEMORY;

    for (int r = 0; r < nuc->n_reactions; r++) {
        const alea_nuc_reaction_t* rxn = &nuc->reactions[r];
        int mt = rxn->mt;

        /* Skip non-scattering reactions */
        alea_nuc_reaction_class_t cls = alea_nuc_reaction_classify(mt);
        if (cls == ALEA_NUC_RXN_ABSORPTION) continue;

        /* Skip fission — handled separately */
        if (is_fission_mt(mt)) continue;

        if (!rxn->xs || rxn->n_energies <= 0) continue;

        int ie_start = rxn->threshold_index - 1;
        double Q = rxn->q_value;
        double yield = 1.0;

        /* Determine neutron yield */
        if (mt == 16) yield = 2.0;       /* (n,2n) */
        else if (mt == 17) yield = 3.0;  /* (n,3n) */
        else if (mt == 24) yield = 2.0;  /* (n,2nα) */
        else if (mt == 25) yield = 3.0;  /* (n,3nα) */
        else if (mt == 37) yield = 4.0;  /* (n,4n) */
        else if (mt == 30) yield = 2.0;  /* (n,2n2α) */

        for (int gf = 0; gf < G; gf++) {
            double Eg_hi = mg->bounds[gf];
            double Eg_lo = mg->bounds[gf + 1];

            int i_start = 0;
            while (i_start < n - 1 && egrid[i_start + 1] < Eg_lo) i_start++;

            double sum_flux = group_flux_midpoint(mg, egrid, n, Eg_lo, Eg_hi);
            memset(transfer, 0, (size_t)G * sizeof(double));

            for (int i = i_start; i < n - 1; i++) {
                if (egrid[i] >= Eg_hi) break;

                double e0 = egrid[i];
                double e1 = egrid[i + 1];
                if (e0 < Eg_lo) e0 = Eg_lo;
                if (e1 > Eg_hi) e1 = Eg_hi;
                if (e1 <= e0) continue;

                double E_mid = 0.5 * (e0 + e1);
                double de = e1 - e0;
                double phi = weight(mg, E_mid);
                /* Get reaction XS at E_mid */
                double dE_grid = egrid[i + 1] - egrid[i];
                double f_mid = (dE_grid > 0.0) ? (E_mid - egrid[i]) / dE_grid : 0.0;
                int ri = i - ie_start;
                double sig = 0.0;
                if (ri >= 0 && ri < rxn->n_energies - 1)
                    sig = rxn->xs[ri] + f_mid * (rxn->xs[ri + 1] - rxn->xs[ri]);
                else if (ri == rxn->n_energies - 1 && ri >= 0)
                    sig = rxn->xs[ri];
                if (sig <= 0.0) continue;

                double w = sig * phi * de * yield;

                /* Determine outgoing energy */
                double E_out;

                /* Level scattering: discrete Q-value */
                if (mt >= 51 && mt <= 90) {
                    /* E_out = ((A/(A+1))^2) * E_in + Q * A/(A+1) */
                    double mass_frac = A / (A + 1.0);
                    E_out = mass_frac * mass_frac * E_mid + Q * mass_frac;
                    if (E_out <= 0.0) continue;

                    int gt = find_group(mg, E_out);
                    if (gt >= 0)
                        transfer[gt] += w;
                } else if (mt == 91) {
                    /* Continuum inelastic — spread over lower groups
                     * Use a simple model: E_out ∈ [0, E_in + Q] uniformly */
                    double E_max = E_mid + Q;
                    if (E_max <= 0.0) continue;
                    double E_min = 0.0;

                    for (int gt = 0; gt < G; gt++) {
                        double Et_hi = mg->bounds[gt];
                        double Et_lo = mg->bounds[gt + 1];
                        double ov_lo = (E_min > Et_lo) ? E_min : Et_lo;
                        double ov_hi = (E_max < Et_hi) ? E_max : Et_hi;
                        if (ov_hi > ov_lo) {
                            double frac = (ov_hi - ov_lo) / (E_max - E_min);
                            transfer[gt] += w * frac;
                        }
                    }
                } else {
                    /* (n,Xn) reactions: approximate E_out per emitted neutron.
                     * Available energy shared equally among emitted neutrons. */
                    E_out = (E_mid + Q) / yield;
                    if (E_out <= 0.0) continue;

                    int gt = find_group(mg, E_out);
                    if (gt >= 0)
                        transfer[gt] += w;
                }
            }

            /* Normalize and add to scatter matrix */
            if (sum_flux > 0.0) {
                for (int gt = 0; gt < G; gt++)
                    mg->scatter[gf * G + gt] += transfer[gt] / sum_flux;
            }
        }
    }

    free(transfer);
    return ALEA_OK;
}

alea_error_t alea_nuc_mg_collapse(alea_nuc_multigroup_t* mg, const alea_nuc_nuclide_t* nuc) {
    if (!mg || !nuc) return ALEA_ERR_NULL_ARG;
    if (nuc->n_energies < 2 || !nuc->energy ||
        !nuc->sigma_total || !nuc->sigma_abs) {
        return ALEA_ERR_INVALID_ARG;
    }
    for (int i = 0; i < nuc->n_energies; i++) {
        if (!isfinite(nuc->energy[i])) return ALEA_ERR_INVALID_ARG;
        if (i > 0 && !(nuc->energy[i] > nuc->energy[i - 1]))
            return ALEA_ERR_INVALID_ARG;
    }

    int G = mg->n_groups;

    /* Build full-grid fission XS once (outside group loop) */
    double* fission_xs = NULL;
    int total_fission = has_total_fission(nuc);
    for (int r = 0; r < nuc->n_reactions; r++) {
        if (is_fission_mt(nuc->reactions[r].mt)) {
            const alea_nuc_reaction_t* rxn = &nuc->reactions[r];
            if (total_fission && rxn->mt != 18) continue;
            if (!rxn->xs || rxn->n_energies <= 0) continue;
            if (!fission_xs) {
                fission_xs = alea_nuc_calloc((size_t)nuc->n_energies, sizeof(double));
                if (!fission_xs) return ALEA_ERR_OUT_OF_MEMORY;
            }
            int ie_start = rxn->threshold_index - 1;
            for (int i = 0; i < rxn->n_energies; i++)
                if (ie_start + i >= 0 && ie_start + i < nuc->n_energies)
                    fission_xs[ie_start + i] += rxn->xs[i];
        }
    }

    for (int g = 0; g < G; g++) {
        double E_hi = mg->bounds[g];
        double E_lo = mg->bounds[g + 1];

        mg->sigma_t[g] = group_average_xs(mg, nuc->energy, nuc->sigma_total,
                                           nuc->n_energies, E_lo, E_hi);
        mg->sigma_a[g] = group_average_xs(mg, nuc->energy, nuc->sigma_abs,
                                           nuc->n_energies, E_lo, E_hi);

        mg->sigma_f[g] = 0.0;
        mg->nu_sigma_f[g] = 0.0;
        if (fission_xs) {
            mg->sigma_f[g] = group_average_xs(mg, nuc->energy, fission_xs,
                                               nuc->n_energies, E_lo, E_hi);
            mg->nu_sigma_f[g] = group_average_nu_sigma_f(mg, nuc, fission_xs,
                                                          E_lo, E_hi);
        }
    }
    free(fission_xs);

    /* Fission spectrum χ: fraction of fission neutrons born in each group.
     * Use Watt spectrum: χ(E) ∝ exp(-E/a) * sinh(√(bE)).
     * Extract a,b from nuclide's fission energy distribution (Law 11)
     * if available; otherwise fall back to U-235 thermal defaults.
     *
     * For energy-dependent chi, we average Watt parameters over the
     * fission source spectrum (groups weighted by nu-sigma-f). */
    {
        double a = WATT_A_DEFAULT, b = WATT_B_DEFAULT;

        /* Try to extract Watt parameters from nuclide's fission reaction */
        for (int r = 0; r < nuc->n_reactions; r++) {
            if (is_fission_mt(nuc->reactions[r].mt)) {
                const alea_nuc_energy_dist_t* ed = nuc->reactions[r].energy;
                while (ed) {
                    if (ed->law == ALEA_NUC_ELAW_WATT && ed->n_temp > 0 &&
                        ed->n_watt_b > 0 && ed->temp_T && ed->temp_C &&
                        ed->temp_energy && ed->watt_b_energy) {
                        /* Average Watt parameters over fission groups */
                        double sum_w = 0.0, sum_a = 0.0, sum_b = 0.0;
                        for (int g = 0; g < G; g++) {
                            double nsf = mg->nu_sigma_f[g];
                            if (nsf <= 0.0) continue;
                            double E_mid = sqrt(mg->bounds[g] * mg->bounds[g + 1]);
                            double a_g = eval_table(ed->temp_energy, ed->temp_T,
                                                    ed->n_temp, E_mid);
                            double b_g = eval_table(ed->watt_b_energy, ed->temp_C,
                                                    ed->n_watt_b, E_mid);
                            if (a_g > 0.0 && b_g > 0.0) {
                                sum_a += a_g * nsf;
                                sum_b += b_g * nsf;
                                sum_w += nsf;
                            }
                        }
                        if (sum_w > 0.0) {
                            a = sum_a / sum_w;
                            b = sum_b / sum_w;
                        }
                        goto watt_found;
                    }
                    ed = ed->next;
                }
                break;
            }
        }
        watt_found: ;

        double chi_sum = 0.0;
        for (int g = 0; g < G; g++) {
            double E_hi = mg->bounds[g];
            double E_lo = mg->bounds[g + 1];
            /* Integrate Watt spectrum over group with midpoint quadrature */
            int npts = 100;
            double sum = 0.0;
            for (int k = 0; k < npts; k++) {
                double E = E_lo + (E_hi - E_lo) * (k + 0.5) / npts;
                if (E > 0.0) {
                    double w = exp(-E / a) * sinh(sqrt(b * E));
                    sum += w;
                }
            }
            mg->chi[g] = sum * (E_hi - E_lo) / npts;
            chi_sum += mg->chi[g];
        }
        if (chi_sum > 0.0) {
            for (int g = 0; g < G; g++)
                mg->chi[g] /= chi_sum;
        }
    }

    /* Scattering matrix: elastic + inelastic + (n,Xn) */
    memset(mg->scatter, 0, (size_t)G * (size_t)G * sizeof(double));
    build_elastic_scatter(mg, nuc);
    alea_error_t scatter_err = build_inelastic_scatter(mg, nuc);
    if (scatter_err != ALEA_OK) return scatter_err;

    /* sigma_s = sum of scatter matrix row (total scattering XS per group) */
    for (int g = 0; g < G; g++) {
        double sum = 0.0;
        for (int gp = 0; gp < G; gp++)
            sum += mg->scatter[g * G + gp];
        mg->sigma_s[g] = sum;
    }

    return ALEA_OK;
}

double alea_nuc_mg_scatter(const alea_nuc_multigroup_t* mg, int g_from, int g_to) {
    if (!mg || g_from < 0 || g_from >= mg->n_groups ||
        g_to < 0 || g_to >= mg->n_groups)
        return 0.0;
    return mg->scatter[g_from * mg->n_groups + g_to];
}

double alea_nuc_mg_scatter_adjoint(const alea_nuc_multigroup_t* mg, int g_from, int g_to) {
    /* Adjoint scattering matrix = transpose of forward */
    return alea_nuc_mg_scatter(mg, g_to, g_from);
}

int alea_nuc_mg_sample_scatter(const alea_nuc_multigroup_t* mg, int g_from,
                           double xi, int adjoint) {
    if (!mg || g_from < 0 || g_from >= mg->n_groups) return -1;

    int G = mg->n_groups;

    /* Build CDF from the row (forward) or column (adjoint) */
    double cum = 0.0;
    for (int g = 0; g < G; g++) {
        double val = adjoint ? mg->scatter[g * G + g_from]
                             : mg->scatter[g_from * G + g];
        cum += val;
    }

    if (cum <= 0.0) return g_from; /* no scattering data */

    /* Sample from CDF */
    double target = xi * cum;
    double running = 0.0;
    for (int g = 0; g < G; g++) {
        double val = adjoint ? mg->scatter[g * G + g_from]
                             : mg->scatter[g_from * G + g];
        running += val;
        if (running >= target)
            return g;
    }

    return G - 1;
}
