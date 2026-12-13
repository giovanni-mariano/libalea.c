// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

/** @file photon_projection.c @brief Project one prompt photon channel. */

#include "nuclear_internal.h"

static size_t photon_group(const alea_nuc_multigroup_t* grid, double energy) {
    size_t groups = grid->n_groups;
    if (energy > grid->bounds[0]) return groups;

    /* A line on a shared edge belongs to the group immediately above it. */
    size_t lo = 0, hi = groups;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (grid->bounds[mid + 1] > energy) lo = mid + 1;
        else hi = mid;
    }
    return lo;
}

static alea_error_t add_moments(double factor, double normalization,
    size_t entries, size_t stride, double* scratch, double* row) {
    /* Stage the complete update before modifying the caller's row. */
    for (size_t i = 0; i < entries; ++i) {
        scratch[i] = row[i * stride] + factor * (scratch[i] / normalization);
        if (!isfinite(scratch[i])) return ALEA_ERR_OVERFLOW;
    }
    for (size_t i = 0; i < entries; ++i)
        row[i * stride] = scratch[i];
    return ALEA_OK;
}

static alea_error_t project_angular(const alea_nuc_angular_dist_t* angular,
    double energy, size_t order, double* moments) {
    double fraction = 0.0;
    int lo = 0;
    if (angular && angular->n_energies > 1)
        lo = alea_nuc_energy_lookup_trusted(angular->energy, angular->n_energies,
                                           energy, &fraction);

    /* Integrate angles in a single artificial bin. Outgoing group selection
     * uses photon energies directly, without squaring a rounded speed. */
    const double unit_bounds[] = {2.0, 0.0};
    memset(moments, 0, (order + 1) * sizeof(*moments));
    for (int k = 0; k < 2; ++k) {
        double mass = k ? fraction : 1.0 - fraction;
        if (mass == 0.0) continue;
        const alea_nuc_angular_point_t* point = angular ? &angular->data[lo + k] : NULL;
        alea_error_t error = alea_nuc_level_project(point, 0.0, 1.0, unit_bounds,
                                                    1, order, mass, moments);
        if (error != ALEA_OK) return error;
    }
    return ALEA_OK;
}

static alea_error_t project_line(const alea_nuc_photon_production_t* production,
    double energy, const alea_nuc_multigroup_t* photons, size_t order,
    double factor, double* scratch, double* row) {
    const alea_nuc_energy_dist_t* law = production->spectrum;
    double line = law->discrete_photon_energy;
    if (law->discrete_photon_primary == 2)
        line += law->discrete_photon_awr / (law->discrete_photon_awr + 1.0) * energy;
    if (!isfinite(line) || line < 0.0) return ALEA_ERR_INVALID_STATE;

    size_t groups = photons->n_groups;
    size_t group = photon_group(photons, line);
    if (group == groups) return ALEA_OK;
    alea_error_t error = project_angular(production->angular, energy, order, scratch);
    if (error != ALEA_OK) return error;
    return add_moments(factor, 1.0, order + 1, groups, scratch, row + group);
}

static alea_error_t project_tabular(const alea_nuc_prepared_photon_production_t* channel,
    double energy, const alea_nuc_multigroup_t* photons, size_t order,
    double factor, double* scratch, double* row) {
    alea_error_t error = alea_nuc_mg_photon_probabilities(channel, energy, photons, scratch);
    if (error != ALEA_OK) return error;

    double moments[33];
    error = project_angular(channel->production->angular, energy, order, moments);
    if (error != ALEA_OK) return error;

    size_t groups = photons->n_groups;
    /* The first block holds the probabilities until degree zero is staged. */
    for (size_t degree = order + 1; degree > 0; --degree) {
        size_t l = degree - 1;
        for (size_t group = 0; group < groups; ++group) {
            size_t i = l * groups + group;
            scratch[i] = row[i] + factor * (scratch[group] * moments[l]);
            if (!isfinite(scratch[i])) return ALEA_ERR_OVERFLOW;
        }
    }
    memcpy(row, scratch, (order + 1) * groups * sizeof(*row));
    return ALEA_OK;
}

alea_error_t alea_nuc_mg_photon_project(
    const alea_nuc_prepared_photon_production_t* channel, double energy,
    const alea_nuc_multigroup_t* photons, size_t order, size_t samples,
    uint64_t seed, uint64_t event, double factor, double* scratch, double* row) {
    if (!samples) return ALEA_ERR_INVALID_ARG;
    if (factor == 0.0) return ALEA_OK;

    const alea_nuc_energy_dist_t* law = channel->production->spectrum;
    if (law->law == ALEA_NUC_ELAW_DISCRETE_PHOTON && !law->next)
        return project_line(channel->production, energy, photons, order,
                            factor, scratch, row);
    if (law->law == ALEA_NUC_ELAW_CONT_TABULAR && !law->next) {
        alea_error_t error = project_tabular(channel, energy, photons, order,
                                            factor, scratch, row);
        if (error != ALEA_ERR_UNSUPPORTED) return error;
    }

    alea_nuc_rng_t rng;
    alea_error_t error = alea_nuc_rng_init(&rng, seed, (uint32_t)(event >> 32),
        0, (uint32_t)event, ALEA_NUC_RNG_COLLISION);
    if (error != ALEA_OK) return error;

    /* For a +z incident direction, the sampled photon's z component is mu. */
    const alea_nuc_particle_state_t incident = {
        .type = ALEA_NUC_PARTICLE_NEUTRON, .energy = energy,
        .direction = {0.0, 0.0, 1.0}, .weight = 1.0
    };
    size_t groups = photons->n_groups;
    size_t entries = (order + 1) * groups;
    memset(scratch, 0, entries * sizeof(*scratch));
    for (size_t s = 0; s < samples; ++s) {
        alea_nuc_particle_state_t photon;
        error = alea_nuc_sample_prepared_photon_production(
            channel, &incident, alea_nuc_rng_uniform, &rng, &photon);
        if (error != ALEA_OK) return error;

        double mu = photon.direction[2];
        if (!isfinite(photon.energy) || photon.energy < 0.0 ||
            !isfinite(mu) || fabs(mu) > 1.0)
            return ALEA_ERR_INVALID_STATE;
        size_t group = photon_group(photons, photon.energy);
        if (group == groups) continue;

        double previous = 0.0, current = 1.0;
        for (size_t l = 0; l <= order; ++l) {
            scratch[l * groups + group] += current;
            double next = ((2 * l + 1) * mu * current - l * previous) / (l + 1);
            previous = current;
            current = next;
        }
    }
    /* Cutoff draws still count in the normalization. */
    return add_moments(factor, (double)samples, entries, 1, scratch, row);
}
