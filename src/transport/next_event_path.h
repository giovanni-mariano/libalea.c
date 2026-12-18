// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

#ifndef ALEA_TRANSPORT_NEXT_EVENT_PATH_H
#define ALEA_TRANSPORT_NEXT_EVENT_PATH_H

#include "alea_transport.h"
#include "rng/alea_rng_distribution.h"

#include <math.h>

static inline double alea_next_event_path_uniform(void* context) {
    double value;
    return alea_rng_event_next_uniform(context, &value) == 0 ? value : NAN;
}

static inline alea_error_t alea_next_event_path_error(alea_error_t fallback) {
    const alea_error_t error = alea_get_last_error();
    return error == ALEA_OK ? fallback : error;
}

/* Trace a straight flight toward a hit at distance cm. The caller supplies a
 * configured, independent navigator and URR RNG. The workspace is scratch.
 * Apply the transport segment distance and event limits to this trace.
 * A hit at a boundary uses the incident cell, before any boundary action. */
static inline alea_error_t alea_next_event_trace(
    alea_ray_navigator_t* nav, const alea_nuc_cell_bindings_t* bindings,
    const alea_transport_options_t* options,
    alea_nuc_evaluation_workspace_t* workspace, alea_rng_event_t* rng,
    const double position[3], const alea_nuc_particle_state_t* particle,
    double distance, double* transmission, alea_nav_location_t* incident) {
    if (!nav || !bindings || !options || !workspace || !rng || !position ||
        !particle || !transmission || !incident)
        return ALEA_ERR_NULL_ARG;
    *transmission = 0.0;
    *incident = (alea_nav_location_t){
        .kind = ALEA_NAV_UNRESOLVED, .cell_id = -1, .cell_index = -1
    };
    if (!(distance > 0.0) || !isfinite(distance) ||
        !(options->max_segment_distance > 0.0) ||
        !isfinite(options->max_segment_distance) ||
        options->max_events_per_history == 0 ||
        (particle->type != ALEA_NUC_PARTICLE_NEUTRON &&
         particle->type != ALEA_NUC_PARTICLE_PHOTON) ||
        !(particle->energy > 0.0) || !isfinite(particle->energy) ||
        !(particle->weight > 0.0) || !isfinite(particle->weight) ||
        !isfinite(particle->time))
        return ALEA_ERR_INVALID_ARG;
    double norm2 = 0.0;
    for (int i = 0; i < 3; ++i) {
        if (!isfinite(position[i])) return ALEA_ERR_INVALID_ARG;
        norm2 += particle->direction[i] * particle->direction[i];
    }
    if (!(fabs(norm2 - 1.0) <= 1e-8)) return ALEA_ERR_INVALID_ARG;

    alea_nav_location_t location;
    alea_clear_error_detail();
    if (alea_ray_navigator_restart(nav, position, particle->direction,
            &location) != 0)
        return alea_next_event_path_error(ALEA_ERR_INVALID_STATE);

    double traveled = 0.0, optical_depth = 0.0, sigma = 0.0;
    int material_cell = -1, material_id = 0;
    alea_rng_event_t material_rng = *rng;
    for (uint32_t count = 0; count < options->max_events_per_history; ++count) {
        if (location.kind == ALEA_NAV_VOID) {
            material_cell = -1;
            sigma = 0.0;
        } else if (location.kind != ALEA_NAV_MATERIAL || location.cell_index < 0) {
            return ALEA_ERR_INVALID_STATE;
        } else if (location.cell_index != material_cell) {
            const alea_nuc_prepared_material_t* prepared =
                alea_nuc_cell_bindings_get(bindings, (size_t)location.cell_index,
                                           particle->type);
            if (!prepared) return ALEA_ERR_NOT_FOUND;
            alea_nuc_evaluation_t evaluation;
            alea_error_t err;
            if (particle->type == ALEA_NUC_PARTICLE_NEUTRON) {
                /* Re-evaluate the cell's density and temperature with the
                 * same draw address for adjacent cells of one material. */
                if (material_cell < 0 || material_id != location.material_id)
                    material_rng = *rng;
                alea_rng_event_t cell_rng = material_rng;
                alea_clear_error_detail();
                err = alea_nuc_evaluate_urr(prepared, particle,
                    alea_next_event_path_uniform, &cell_rng, workspace, &evaluation);
                if (err != ALEA_OK) return alea_next_event_path_error(err);
                if (alea_rng_event_position(&cell_rng) > alea_rng_event_position(rng))
                    *rng = cell_rng;
            } else {
                err = alea_nuc_evaluate(prepared, particle, &evaluation);
                if (err != ALEA_OK) return err;
            }
            sigma = evaluation.macro_total;
            if (!isfinite(sigma) || sigma < 0.0) return ALEA_ERR_INVALID_STATE;
            material_cell = location.cell_index;
            material_id = location.material_id;
        }

        const double remaining = distance - traveled;
        const double step = fmin(remaining, options->max_segment_distance);
        alea_nav_event_t event;
        alea_clear_error_detail();
        if (alea_ray_navigator_advance(nav, INFINITY, step, &event) != 0)
            return alea_next_event_path_error(ALEA_ERR_INVALID_STATE);
        const double next = traveled + event.distance;
        if (!(event.distance > 0.0) || event.distance > step || !(next > traveled))
            return ALEA_ERR_INVALID_STATE;
        optical_depth = fma(sigma, event.distance, optical_depth);

        if (event.distance == remaining || next >= distance) {
            *transmission = exp(-optical_depth);
            *incident = event.before;
            return ALEA_OK;
        }
        if (event.kind == ALEA_NAV_VACUUM || event.kind == ALEA_NAV_BOUNDARY_ACTION)
            return ALEA_OK;
        if (event.kind != ALEA_NAV_BOUNDARY && event.kind != ALEA_NAV_DISTANCE_LIMIT)
            return ALEA_ERR_INVALID_STATE;
        traveled = next;
        location = event.after;
    }
    alea_set_error_detail(ALEA_ERR_OVERFLOW, "next-event path exceeded the transport event limit");
    return ALEA_ERR_OVERFLOW;
}

#endif
