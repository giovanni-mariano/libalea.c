// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

#include "alea_transport.h"
#include "tally_internal.h"
#include "next_event_angle.h"
#include "next_event_path.h"
#include "surface_crossing.h"
#include "raycast/raycast.h"
#include "alea.h"
#include "../rng/alea_rng.h"
#include "../rng/alea_rng_distribution.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NEUTRON_REST_MEV 939.56542052
#define LIGHT_SPEED_CM_S 2.99792458e10
#define DEFAULT_BANK_CAPACITY 1024u
#define TWO_PI 6.28318530717958647693

typedef struct {
    double position[3];
    alea_nuc_particle_state_t particle;
    uint32_t ordinal;
    alea_transport_recovery_seed_t recovery;
} pending_particle_t;

void alea_transport_result_free(alea_transport_result_t* result) {
    if (!result) return;
    free(result->track_length);
    free(result->track_length_squared);
    alea_tally_results_free(result->tallies);
    memset(result, 0, sizeof(*result));
}

static int normalize_direction(double direction[3]) {
    double scale = fmax(fabs(direction[0]),
                        fmax(fabs(direction[1]), fabs(direction[2])));
    if (!isfinite(scale) || scale <= 0.0) return -1;
    double x = direction[0] / scale;
    double y = direction[1] / scale;
    double z = direction[2] / scale;
    double length = sqrt(x*x + y*y + z*z);
    if (!isfinite(length) || length <= 0.0) return -1;
    direction[0] = x / length;
    direction[1] = y / length;
    direction[2] = z / length;
    return 0;
}

static int valid_source(const alea_transport_source_t* source) {
    return source &&
        (source->particle.type == ALEA_NUC_PARTICLE_NEUTRON ||
         source->particle.type == ALEA_NUC_PARTICLE_PHOTON) &&
        isfinite(source->particle.energy) && source->particle.energy > 0.0 &&
        isfinite(source->particle.weight) && source->particle.weight > 0.0 &&
        isfinite(source->particle.time) &&
        isfinite(source->position[0]) &&
        isfinite(source->position[1]) &&
        isfinite(source->position[2]);
}

static double neutron_speed(double energy) {
    const double mass = NEUTRON_REST_MEV;
    return LIGHT_SPEED_CM_S * sqrt(energy * (energy + 2.0 * mass)) /
           (energy + mass);
}

static void configure_navigator(alea_ray_navigator_t* navigator,
    const alea_transport_options_t* options) {
    alea_ray_navigator_set_validation_mode(
        navigator, options->navigation_validation);
    if (options->max_navigation_breakpoints)
        alea_ray_navigator_set_interval_budget(
            navigator, options->max_navigation_breakpoints);
    if (options->boundary_distance_tolerance_is_set)
        alea_ray_navigator_set_boundary_distance_tolerance(
            navigator, options->boundary_distance_tolerance);
}

static alea_error_t score_next_event(alea_tally_results_t* tallies,
    alea_ray_navigator_t* navigator, const alea_nuc_cell_bindings_t* bindings,
    const alea_transport_options_t* options,
    alea_nuc_evaluation_workspace_t* workspace, uint32_t history,
    uint32_t ordinal, uint32_t collision, const double position[3],
    const double incident[3], const alea_nuc_particle_state_t* outgoing) {
    const uint32_t mask = outgoing->type == ALEA_NUC_PARTICLE_PHOTON ?
        ALEA_TALLY_PHOTON : ALEA_TALLY_NEUTRON;
    const double speed = outgoing->type == ALEA_NUC_PARTICLE_PHOTON ?
        LIGHT_SPEED_CM_S : neutron_speed(outgoing->energy);
    double axis[3] = {incident[0], incident[1], incident[2]};
    /* Match the azimuth basis used by alea_nuc_rotate_direction_internal. */
    if (fabs(axis[2]) >= 1.0 - 1e-12) {
        axis[0] = axis[1] = 0.0;
        axis[2] = copysign(1.0, axis[2]);
    }

    const alea_tally_plan_t* plan = options->tally_plan;
    uint64_t entity = alea_rng_transport_entity_id(history, ordinal);
    alea_rng_event_t rng;
    if (alea_rng_event_init(&rng, ALEA_RNG_PHILOX4X32_10, options->seed,
            ALEA_RNG_DOMAIN_TRANSPORT_NEXT_EVENT, entity, collision) != 0)
        return ALEA_ERR_INVALID_STATE;

    for (size_t i = 0; i < alea_tally_plan_count(plan); ++i) {
        const alea_tally_surface_t* disk = alea_tally_next_event_disk(
            plan, i, mask, outgoing->energy);
        if (!disk) continue;

        alea_nuc_particle_state_t ray = *outgoing;
        double uniform, probability;
        if (alea_rng_event_next_uniform(&rng, &uniform) != 0)
            return ALEA_ERR_INVALID_STATE;
        alea_error_t err = alea_next_event_direction(disk, position, axis,
            outgoing->direction, uniform, ray.direction, &probability);
        if (err != ALEA_OK) return err;
        if (probability == 0.0) continue;

        /* Any point on the disk is within center distance + radius. Extend
         * beyond that bound so the hit test sees both ends of a crossing. */
        double center_distance = hypot(hypot(disk->center[0] - position[0],
            disk->center[1] - position[1]), disk->center[2] - position[2]);
        alea_nav_event_t flight = {
            .kind = ALEA_NAV_DISTANCE_LIMIT,
            .distance = 2.0 * (center_distance + disk->radius)
        };
        if (!isfinite(flight.distance)) return ALEA_ERR_OVERFLOW;
        for (int j = 0; j < 3; ++j)
            flight.position[j] = fma(flight.distance, ray.direction[j], position[j]);
        double distance, mu;
        err = alea_surface_hit(disk, position, ray.direction, &flight, &distance, &mu);
        if (err != ALEA_OK) return err;
        if (distance == 0.0 || mu < disk->mu_min) continue;

        if (!(speed > 0.0) || !isfinite(speed)) return ALEA_ERR_INVALID_STATE;
        double hit_time = outgoing->time + distance / speed;
        if (!isfinite(hit_time)) return ALEA_ERR_OVERFLOW;
        double transmission;
        alea_nav_location_t location;
        err = alea_next_event_trace(navigator, bindings, options, workspace,
            &rng, position, &ray, distance, &transmission, &location);
        if (err != ALEA_OK) return err;
        if (transmission == 0.0) continue;
        err = alea_tally_record_next_event(tallies, plan, i, &location,
            outgoing->weight * probability * transmission,
            outgoing->energy, hit_time, mu, mask);
        if (err != ALEA_OK) return err;
    }
    return ALEA_OK;
}

static alea_error_t draw_optical_depth(uint64_t seed, uint32_t history,
                                      uint32_t particle_ordinal,
                                      uint32_t collision_index, double* tau) {
    alea_nuc_rng_t rng;
    alea_error_t err = alea_nuc_rng_init(&rng, seed, history, particle_ordinal,
                                        collision_index, ALEA_NUC_RNG_FLIGHT);
    if (err != ALEA_OK) return err;
    double u = alea_nuc_rng_uniform(&rng);
    if (!isfinite(u) || u < 0.0 || u >= 1.0) return ALEA_ERR_INVALID_STATE;
    *tau = -log1p(-u);
    return isfinite(*tau) && *tau >= 0.0 ? ALEA_OK : ALEA_ERR_INVALID_STATE;
}

/* A white boundary returns a cosine-distributed direction into the incident
 * half-space. Give boundary draws their own address so distance-limit changes
 * and collision sampling cannot alter the reflection sequence. */
static alea_error_t sample_white_direction(
    uint64_t seed, uint32_t history, uint32_t particle_ordinal,
    uint32_t event_index, const double incoming[3], const double normal[3],
    double outgoing[3]) {
    double norm2 = normal[0]*normal[0] + normal[1]*normal[1] +
                   normal[2]*normal[2];
    if (!isfinite(norm2) || norm2 < 0.5 || norm2 > 1.5)
        return ALEA_ERR_INVALID_STATE;
    double dot = incoming[0]*normal[0] + incoming[1]*normal[1] +
                 incoming[2]*normal[2];
    if (!isfinite(dot) || dot == 0.0) return ALEA_ERR_INVALID_STATE;
    double sign = dot > 0.0 ? -1.0 : 1.0;
    double inward[3] = {
        sign*normal[0]/sqrt(norm2), sign*normal[1]/sqrt(norm2),
        sign*normal[2]/sqrt(norm2)
    };
    int axis = fabs(inward[0]) < fabs(inward[1]) ? 0 : 1;
    if (fabs(inward[2]) < fabs(inward[axis])) axis = 2;
    double tangent[3] = {0.0, 0.0, 0.0};
    tangent[axis] = 1.0;
    double projection = inward[axis];
    for (int j = 0; j < 3; ++j) tangent[j] -= projection*inward[j];
    if (normalize_direction(tangent) != 0) return ALEA_ERR_INVALID_STATE;
    double bitangent[3] = {
        inward[1]*tangent[2] - inward[2]*tangent[1],
        inward[2]*tangent[0] - inward[0]*tangent[2],
        inward[0]*tangent[1] - inward[1]*tangent[0]
    };
    double u[2];
    uint64_t entity = alea_rng_transport_entity_id(history, particle_ordinal);
    uint64_t address = (uint64_t)event_index << 32;
    for (int i = 0; i < 2; ++i) {
        if (alea_rng_uniform53_at(ALEA_RNG_PHILOX4X32_10, seed,
            ALEA_RNG_DOMAIN_TRANSPORT_WHITE_BOUNDARY, entity,
            address + 2u*(uint64_t)i, &u[i]) != 0 || !isfinite(u[i]) ||
            u[i] < 0.0 || u[i] >= 1.0) return ALEA_ERR_INVALID_STATE;
    }
    double cosine = sqrt(u[0]);
    double sine = sqrt(1.0 - u[0]);
    double azimuth = TWO_PI*u[1];
    for (int j = 0; j < 3; ++j)
        outgoing[j] = cosine*inward[j] + sine*(cos(azimuth)*tangent[j] +
                                               sin(azimuth)*bitangent[j]);
    return normalize_direction(outgoing) == 0 ? ALEA_OK : ALEA_ERR_INVALID_STATE;
}

static alea_error_t fail_transport(alea_transport_failure_t* failure,
    uint32_t history, uint32_t event_index, const alea_nav_location_t* location,
    const double position[3], double energy, alea_error_t error) {
    if (failure) {
        failure->history_id = history;
        failure->event_index = event_index;
        failure->cell_id = location ? location->cell_id : -1;
        failure->energy = energy;
        failure->error = error;
        memcpy(failure->position, position, sizeof(failure->position));
    }
    alea_set_error_detail(error,
        "transport history %u event %u cell %d at (%.9g, %.9g, %.9g), E=%.9g MeV",
        history, event_index, location ? location->cell_id : -1,
        position[0], position[1], position[2], energy);
    return error;
}

static alea_error_t fail_transport_navigation(
    alea_transport_failure_t* failure, uint32_t history,
    uint32_t event_index, const alea_nav_location_t* location,
    const double position[3], double energy) {
    alea_error_t error = alea_get_last_error();
    if (error == ALEA_OK) error = ALEA_ERR_INVALID_STATE;
    char navigation_detail[256];
    snprintf(navigation_detail, sizeof(navigation_detail), "%s",
             alea_get_error_detail());
    fail_transport(failure, history, event_index, location,
                   position, energy, error);
    alea_set_error_detail(error,
        "transport history %u event %u: %s", history, event_index,
        navigation_detail);
    return error;
}

alea_error_t alea_transport_run_sampled_source(
    alea_system_t* sys, const alea_nuc_cell_bindings_t* bindings,
    alea_transport_source_sampler_fn sampler, void* source_context,
    const alea_transport_options_t* options,
    alea_transport_result_t* output,
    alea_transport_failure_t* failure) {
    if (!output) return ALEA_ERR_NULL_ARG;
    memset(output, 0, sizeof(*output));
    if (failure) memset(failure, 0, sizeof(*failure));
    if (!sys || !bindings || !sampler || !options) return ALEA_ERR_NULL_ARG;
    if (!alea_nuc_cell_bindings_matches_geometry(bindings, sys))
        return ALEA_ERR_INVALID_STATE;
    if (options->tally_plan &&
        !alea_tally_plan_matches_geometry(options->tally_plan, sys))
        return ALEA_ERR_INVALID_STATE;
    if (options->histories == 0 || options->max_events_per_history == 0 ||
        !isfinite(options->max_segment_distance) ||
        options->max_segment_distance <= 0.0 ||
        (options->boundary_distance_tolerance_is_set &&
         (!isfinite(options->boundary_distance_tolerance) ||
          options->boundary_distance_tolerance < 0.0)) ||
        (options->navigation_validation != ALEA_NAV_VALIDATE_STRICT &&
         options->navigation_validation != ALEA_NAV_VALIDATE_FAST &&
         options->navigation_validation != ALEA_NAV_VALIDATE_INTERVAL &&
         options->navigation_validation != ALEA_NAV_VALIDATE_TRANSPORT))
        return ALEA_ERR_INVALID_ARG;
    if (options->histories - 1 > UINT32_MAX - options->history_offset)
        return ALEA_ERR_OVERFLOW;

    const size_t cell_count = alea_cell_count(sys);
    const size_t bank_capacity = options->max_pending_particles ?
        options->max_pending_particles : DEFAULT_BANK_CAPACITY;
    const size_t scratch_capacity = bank_capacity > DEFAULT_BANK_CAPACITY ?
        bank_capacity : DEFAULT_BANK_CAPACITY;
    size_t component_capacity = 0, reaction_capacity = 0;
    for (size_t i = 0; i < cell_count; ++i) {
        const alea_nuc_prepared_material_t* prepared =
            alea_nuc_cell_bindings_get(bindings, i, ALEA_NUC_PARTICLE_NEUTRON);
        if (!prepared) continue;
        size_t components, reactions;
        alea_error_t size_err = alea_nuc_evaluation_workspace_sizes(prepared,
            &components, &reactions);
        if (size_err != ALEA_OK) return size_err;
        if (components > component_capacity) component_capacity = components;
        if (reactions > reaction_capacity) reaction_capacity = reactions;
    }
    if (cell_count > SIZE_MAX / sizeof(double) ||
        bank_capacity > SIZE_MAX / sizeof(pending_particle_t) ||
        scratch_capacity > SIZE_MAX / sizeof(alea_nuc_particle_state_t) ||
        component_capacity > SIZE_MAX / sizeof(alea_nuc_urr_sample_t) ||
        component_capacity > SIZE_MAX / sizeof(double) ||
        reaction_capacity > SIZE_MAX / sizeof(double))
        return ALEA_ERR_OVERFLOW;
    double* path_sum = calloc(cell_count ? cell_count : 1, sizeof(double));
    double* path_sum_squared = calloc(cell_count ? cell_count : 1, sizeof(double));
    double* history_path = calloc(cell_count ? cell_count : 1, sizeof(double));
    pending_particle_t* bank = calloc(bank_capacity, sizeof(*bank));
    alea_nuc_particle_state_t* emitted = calloc(scratch_capacity,
                                                sizeof(*emitted));
    alea_nuc_evaluation_workspace_t workspace = {
        .components = calloc(component_capacity ? component_capacity : 1,
                             sizeof(*workspace.components)),
        .capacity = component_capacity,
        .component_total = calloc(component_capacity ? component_capacity : 1,
                                  sizeof(*workspace.component_total)),
        .component_elastic = calloc(component_capacity ? component_capacity : 1,
                                    sizeof(*workspace.component_elastic)),
        .component_thermal = calloc(component_capacity ? component_capacity : 1,
                                    sizeof(*workspace.component_thermal)),
        .component_rate_capacity = component_capacity,
        .reaction_rates = calloc(reaction_capacity ? reaction_capacity : 1,
                                 sizeof(*workspace.reaction_rates)),
        .reaction_rate_capacity = reaction_capacity
    };
    alea_ray_navigator_t* navigator = alea_ray_navigator_create(sys);
    const bool next_event = options->tally_plan &&
        alea_tally_plan_has_next_event(options->tally_plan);
    alea_ray_navigator_t* next_event_navigator = next_event ?
        alea_ray_navigator_create(sys) : NULL;
    alea_tally_results_t* tallies = options->tally_plan ?
        alea_tally_results_create(options->tally_plan) : NULL;
    if (!path_sum || !path_sum_squared || !history_path || !bank || !emitted ||
        !workspace.components || !workspace.component_total ||
        !workspace.component_elastic || !workspace.component_thermal ||
        !workspace.reaction_rates ||
        !navigator || (next_event && !next_event_navigator) ||
        (options->tally_plan && !tallies)) {
        free(path_sum); free(path_sum_squared); free(history_path);
        free(bank); free(emitted);
        free(workspace.components); free(workspace.component_total);
        free(workspace.component_elastic); free(workspace.component_thermal);
        free(workspace.reaction_rates);
        alea_tally_results_free(tallies);
        alea_ray_navigator_destroy(navigator);
        alea_ray_navigator_destroy(next_event_navigator);
        return ALEA_ERR_OUT_OF_MEMORY;
    }
    configure_navigator(navigator, options);
    if (next_event_navigator) configure_navigator(next_event_navigator, options);
    alea_transport_result_t result = {
        .cell_count = cell_count, .histories = options->histories,
        .track_length = path_sum, .track_length_squared = path_sum_squared,
        .tallies = tallies
    };
    const bool surface_scores = tallies &&
        alea_tally_plan_has_surface_scores(options->tally_plan);
    alea_error_t err = ALEA_OK;
    for (uint64_t local_h = 0; local_h < options->histories; ++local_h) {
        uint32_t h = options->history_offset + (uint32_t)local_h;
        memset(history_path, 0, cell_count * sizeof(double));
        alea_transport_source_t source = {0};
        err = sampler(source_context, options->seed, h, &source);
        if (err != ALEA_OK || !valid_source(&source) ||
            normalize_direction(source.particle.direction) != 0) {
            if (err == ALEA_OK) err = ALEA_ERR_INVALID_ARG;
            fail_transport(failure, h, 0, NULL, source.position,
                           source.particle.energy, err);
            break;
        }
        bank[0].particle = source.particle;
        memcpy(bank[0].position, source.position, sizeof(bank[0].position));
        bank[0].ordinal = 0;
        bank[0].recovery.other = 0;
        size_t bank_count = 1;
        uint64_t next_ordinal = 1;
        uint32_t events = 0;
        alea_nav_location_t last_location = {0};
        double last_position[3];
        memcpy(last_position, source.position, sizeof(last_position));
        double last_energy = source.particle.energy;
        uint32_t last_ordinal = 0;
        while (bank_count && err == ALEA_OK) {
            pending_particle_t current = bank[--bank_count];
            alea_nuc_particle_state_t particle = current.particle;
            const uint32_t particle_ordinal = current.ordinal;
            double position[3];
            memcpy(position, current.position, sizeof(position));
            alea_nav_location_t location;
            if (alea_ray_navigator_restart(navigator, position,
                                           particle.direction, &location) != 0 ||
                (current.recovery.other && alea_nav_resume_recovery(navigator, &current.recovery, &location))) {
                err = fail_transport(failure, h, 0, NULL, position,
                                     particle.energy, ALEA_ERR_INVALID_STATE);
                if (failure) failure->particle_ordinal = particle_ordinal;
                break;
            }
            double remaining_tau = 0.0;
            bool new_flight = true;
            bool new_urr_realization = true;
            bool urr_started = false;
            int urr_material_id = 0;
            uint32_t urr_event = 0;
            uint32_t white_events = 0;
            bool finished = false;
            bool after_action = false;
            uint32_t collisions = 0;
            while (!finished) {
                if (events >= options->max_events_per_history) {
                    err = fail_transport(failure, h, events, &location, position,
                                         particle.energy, ALEA_ERR_OVERFLOW);
                    break;
                }
                ++events;
                if (location.kind != ALEA_NAV_MATERIAL &&
                    location.kind != ALEA_NAV_VOID) {
                    err = fail_transport(failure, h, events, &location, position,
                                         particle.energy, ALEA_ERR_INVALID_STATE);
                    break;
                }
                if (new_flight) {
                    err = draw_optical_depth(options->seed, h, particle_ordinal,
                                             collisions,
                                             &remaining_tau);
                    if (err != ALEA_OK) {
                        err = fail_transport(failure, h, events, &location,
                                             position, particle.energy, err);
                        break;
                    }
                    new_flight = false;
                    new_urr_realization = true;
                }
                alea_nuc_evaluation_t evaluation;
                double sigma = 0.0;
                if (location.kind == ALEA_NAV_MATERIAL) {
                    if (location.cell_index < 0 ||
                        (size_t)location.cell_index >= cell_count) {
                        err = ALEA_ERR_INVALID_STATE;
                    } else {
                        const alea_nuc_prepared_material_t* prepared =
                            alea_nuc_cell_bindings_get(bindings,
                                (size_t)location.cell_index,
                                particle.type);
                        if (!prepared) err = ALEA_ERR_NOT_FOUND;
                        else if (particle.type == ALEA_NUC_PARTICLE_NEUTRON) {
                            if (new_urr_realization ||
                                location.material_id != urr_material_id) {
                                /* Reuse the event's quantiles across adjacent
                                 * cells of one material and one flight. The
                                 * address counts material/flight realizations,
                                 * not geometry-boundary events. */
                                if (urr_started && urr_event == UINT32_MAX)
                                    err = ALEA_ERR_OVERFLOW;
                                else if (urr_started) ++urr_event;
                                urr_started = true;
                                urr_material_id = location.material_id;
                                new_urr_realization = false;
                            }
                            alea_nuc_rng_t urr_rng;
                            if (err == ALEA_OK)
                                err = alea_nuc_rng_init(&urr_rng, options->seed,
                                    h, particle_ordinal, urr_event,
                                    ALEA_NUC_RNG_URR);
                            if (err == ALEA_OK)
                                err = alea_nuc_evaluate_urr(prepared, &particle,
                                    alea_nuc_rng_uniform, &urr_rng, &workspace,
                                    &evaluation);
                        } else err = alea_nuc_evaluate(prepared, &particle,
                            &evaluation);
                        if (err == ALEA_OK) sigma = evaluation.macro_total;
                    }
                    if (err != ALEA_OK || sigma < 0.0 || !isfinite(sigma)) {
                        err = fail_transport(failure, h, events, &location,
                            position, particle.energy,
                            err == ALEA_OK ? ALEA_ERR_INVALID_STATE : err);
                        break;
                    }
                } else new_urr_realization = true;

                bool collision_now = location.kind == ALEA_NAV_MATERIAL &&
                                     sigma > 0.0 && remaining_tau == 0.0;
                alea_nav_event_t event = {0};
                if (collision_now) {
                    event.kind = ALEA_NAV_COLLISION;
                    event.before = location;
                    event.after = location;
                    memcpy(event.position, position, sizeof(position));
                } else {
                    double distance = sigma > 0.0 ? remaining_tau / sigma : INFINITY;
                    /* A subnormal distance below representable ray progress is
                     * an immediate collision in this material. */
                    if (sigma > 0.0 && distance == 0.0) {
                        event.kind = ALEA_NAV_COLLISION;
                        event.before = location;
                        event.after = location;
                        memcpy(event.position, position, sizeof(position));
                    } else if (!(distance > 0.0) && isfinite(distance)) {
                        err = fail_transport(failure, h, events, &location, position,
                                             particle.energy, ALEA_ERR_INVALID_STATE);
                        break;
                    } else if (alea_ray_navigator_advance(navigator, distance,
                            options->max_segment_distance, &event) != 0) {
                        err = fail_transport_navigation(failure, h, events,
                            &location, position, particle.energy);
                        break;
                    }
                }
                if (!isfinite(event.distance) || event.distance < 0.0) {
                    err = fail_transport(failure, h, events, &location, position,
                                         particle.energy, ALEA_ERR_INVALID_STATE);
                    break;
                }
                if (event.distance > 0.0) {
                    double speed = particle.type == ALEA_NUC_PARTICLE_PHOTON ?
                        LIGHT_SPEED_CM_S : neutron_speed(particle.energy);
                    if (!(speed > 0.0) || !isfinite(speed)) {
                        err = fail_transport(failure, h, events, &location, position,
                                             particle.energy, ALEA_ERR_INVALID_STATE);
                        break;
                    }
                    uint32_t particle_mask =
                        particle.type == ALEA_NUC_PARTICLE_PHOTON ?
                            ALEA_TALLY_PHOTON : ALEA_TALLY_NEUTRON;
                    if (tallies && alea_tally_plan_has_track_scores(
                            options->tally_plan)) {
                        err = alea_tally_record_track(tallies,
                            options->tally_plan, &location, position,
                            particle.direction, event.distance, particle.weight,
                            particle.energy, particle.time, speed,
                            particle_mask,
                            location.kind == ALEA_NAV_MATERIAL ?
                                &evaluation : NULL);
                        if (err != ALEA_OK) {
                            err = fail_transport(failure, h, events, &location,
                                position, particle.energy, err);
                            break;
                        }
                    }
                    if (surface_scores) {
                        err = alea_tally_record_surfaces_ex(tallies,
                            options->tally_plan, &location, position,
                            particle.direction, &event, particle.weight,
                            particle.energy, particle.time, speed, particle_mask,
                            particle_ordinal != 0 || collisions != 0, after_action);
                        if (err != ALEA_OK) {
                            err = fail_transport(failure, h, events, &location,
                                position, particle.energy, err);
                            break;
                        }
                    }
                    if (particle.type == ALEA_NUC_PARTICLE_NEUTRON &&
                        location.cell_index >= 0 &&
                        (size_t)location.cell_index < cell_count) {
                        size_t cell = (size_t)location.cell_index;
                        history_path[cell] += particle.weight * event.distance;
                        if (!isfinite(history_path[cell])) {
                            err = fail_transport(failure, h, events, &location,
                                position, particle.energy, ALEA_ERR_OVERFLOW);
                            break;
                        }
                    }
                    particle.time += event.distance / speed;
                    if (!isfinite(particle.time)) {
                        err = fail_transport(failure, h, events, &location, position,
                                             particle.energy, ALEA_ERR_OVERFLOW);
                        break;
                    }
                    remaining_tau = fmax(0.0, remaining_tau - sigma * event.distance);
                }
                memcpy(position, event.position, sizeof(position));
                if (event.kind == ALEA_NAV_COLLISION) {
                    after_action = false;
                    err = alea_nuc_evaluation_update_incident(&evaluation, &particle);
                    if (err != ALEA_OK) {
                        err = fail_transport(failure, h, events, &location,
                                             position, particle.energy, err);
                        break;
                    }
                    alea_nuc_rng_t rng;
                    err = alea_nuc_rng_init(&rng, options->seed, h,
                                            particle_ordinal, collisions,
                                            ALEA_NUC_RNG_COLLISION);
                    alea_nuc_collision_result_t collision;
                    alea_nuc_secondary_buffer_t secondaries = {
                        emitted, scratch_capacity, 0
                    };
                    if (err == ALEA_OK)
                        err = alea_nuc_collide_with_secondaries(&evaluation,
                            alea_nuc_rng_uniform, &rng, &secondaries, &collision);
                    if (err != ALEA_OK) {
                        /* The kernel reports insufficient secondary slots as
                         * OUT_OF_MEMORY; transport uses a bounded scratch. */
                        if (err == ALEA_ERR_OUT_OF_MEMORY) err = ALEA_ERR_OVERFLOW;
                        err = fail_transport(failure, h, events, &location,
                                             position, particle.energy, err);
                        break;
                    }
                    if (tallies && (alea_tally_plan_has_collision_scores(
                            options->tally_plan) ||
                        (particle.type == ALEA_NUC_PARTICLE_PHOTON &&
                         alea_tally_plan_has_deposition_scores(
                             options->tally_plan)))) {
                        int target_zaid = 0;
                        if (alea_tally_plan_needs_target(options->tally_plan)) {
                            err = alea_nuc_evaluation_component_zaid(&evaluation,
                                collision.component_index, &target_zaid);
                            if (err != ALEA_OK) {
                                err = fail_transport(failure, h, events, &location,
                                    position, particle.energy, err);
                                break;
                            }
                        }
                        uint32_t particle_mask =
                            particle.type == ALEA_NUC_PARTICLE_PHOTON ?
                                ALEA_TALLY_PHOTON : ALEA_TALLY_NEUTRON;
                        if (alea_tally_plan_has_collision_scores(
                                options->tally_plan))
                            err = alea_tally_record_collision(tallies,
                                options->tally_plan, &location, position,
                                particle.weight, particle.energy, particle.time,
                                particle_mask, collision.mt, target_zaid);
                        if (err == ALEA_OK &&
                            particle.type == ALEA_NUC_PARTICLE_PHOTON &&
                            alea_tally_plan_has_deposition_scores(
                                options->tally_plan)) {
                            err = collision.deposition_available ?
                                alea_tally_record_deposition(tallies,
                                    options->tally_plan, &location, position,
                                    particle.weight, particle.energy,
                                    particle.time, particle_mask,
                                    collision.mt, target_zaid,
                                    collision.local_energy_deposition) :
                                ALEA_ERR_UNSUPPORTED;
                        }
                        if (err != ALEA_OK) {
                            err = fail_transport(failure, h, events, &location,
                                position, particle.energy, err);
                            break;
                        }
                    }
                    result.collisions++;
                    if (particle.type == ALEA_NUC_PARTICLE_PHOTON)
                        result.photon_collisions++;
                    if (collisions == UINT32_MAX) {
                        err = fail_transport(failure, h, events, &location,
                                             position, particle.energy, ALEA_ERR_OVERFLOW);
                        break;
                    }
                    collisions++;
                    if (collision.n_emitted != secondaries.count ||
                        secondaries.count > bank_capacity - bank_count ||
                        next_ordinal + secondaries.count > UINT32_MAX) {
                        err = fail_transport(failure, h, events, &location,
                            position, particle.energy, ALEA_ERR_OVERFLOW);
                        break;
                    }
                    for (size_t i = 0; i < secondaries.count; ++i) {
                        if ((emitted[i].type != ALEA_NUC_PARTICLE_NEUTRON &&
                             emitted[i].type != ALEA_NUC_PARTICLE_PHOTON) ||
                            !isfinite(emitted[i].energy) ||
                            emitted[i].energy <= 0.0 ||
                            !isfinite(emitted[i].time) ||
                            !isfinite(emitted[i].weight) ||
                            emitted[i].weight <= 0.0 ||
                            normalize_direction(emitted[i].direction) != 0) {
                            err = fail_transport(failure, h, events, &location,
                                position, particle.energy, ALEA_ERR_UNSUPPORTED);
                            break;
                        }
                    }
                    if (err != ALEA_OK) break;
                    double incident[3];
                    memcpy(incident, particle.direction, sizeof(incident));
                    for (size_t i = 0; i < secondaries.count; ++i) {
                        pending_particle_t* child = &bank[bank_count++];
                        alea_nav_get_recovery_seed(navigator, &child->recovery);
                        child->particle = emitted[i];
                        memcpy(child->position, position, sizeof(position));
                        child->ordinal = (uint32_t)next_ordinal++;
                        /* A child's birth flight precedes its own collisions. */
                        if (next_event) {
                            err = score_next_event(tallies, next_event_navigator,
                                bindings, options, &workspace, h, child->ordinal,
                                0, position, incident, &child->particle);
                            if (err != ALEA_OK) {
                                err = fail_transport(failure, h, events, &location,
                                    position, child->particle.energy, err);
                                break;
                            }
                        }
                        if (emitted[i].type == ALEA_NUC_PARTICLE_PHOTON)
                            result.emitted_photons++;
                        else result.emitted_neutrons++;
                    }
                    if (err != ALEA_OK) break;
                    if (collision.outcome == ALEA_NUC_OUTCOME_ABSORBED) {
                        result.absorbed++;
                        if (particle.type == ALEA_NUC_PARTICLE_PHOTON)
                            result.photon_absorbed++;
                        finished = true;
                    } else if (collision.outcome == ALEA_NUC_OUTCOME_SCATTERED) {
                        particle = collision.outgoing;
                        if (!isfinite(particle.energy) || particle.energy <= 0.0 ||
                            !isfinite(particle.time) ||
                            normalize_direction(particle.direction) != 0) {
                            err = fail_transport(failure, h, events, &location,
                                position, particle.energy, ALEA_ERR_INVALID_STATE);
                            break;
                        }
                        if (next_event) {
                            err = score_next_event(tallies, next_event_navigator,
                                bindings, options, &workspace, h, particle_ordinal,
                                collisions, position, incident, &particle);
                            if (err != ALEA_OK) {
                                err = fail_transport(failure, h, events, &location,
                                    position, particle.energy, err);
                                break;
                            }
                        }
                        if (alea_ray_navigator_set_direction(navigator,
                                particle.direction) != 0) {
                            err = fail_transport(failure, h, events, &location,
                                position, particle.energy, ALEA_ERR_INVALID_STATE);
                            break;
                        }
                        new_flight = true;
                    } else if (collision.outcome == ALEA_NUC_OUTCOME_REPLACED) {
                        result.replaced++;
                        if (particle.type == ALEA_NUC_PARTICLE_PHOTON)
                            result.photon_replaced++;
                        finished = true;
                    } else {
                        err = fail_transport(failure, h, events, &location,
                                             position, particle.energy,
                                             ALEA_ERR_UNSUPPORTED);
                        break;
                    }
                } else if (event.kind == ALEA_NAV_VACUUM) {
                    result.leaked++;
                    if (particle.type == ALEA_NUC_PARTICLE_PHOTON)
                        result.photon_leaked++;
                    finished = true;
                } else if (event.kind == ALEA_NAV_BOUNDARY) {
                    result.boundary_crossings++;
                    location = event.after;
                } else if (event.kind == ALEA_NAV_BOUNDARY_ACTION &&
                           event.boundary_type == ALEA_BOUNDARY_REFLECTIVE) {
                    double norm2 = event.normal[0]*event.normal[0] +
                                   event.normal[1]*event.normal[1] +
                                   event.normal[2]*event.normal[2];
                    if (!isfinite(norm2) || norm2 < 0.5 || norm2 > 1.5) {
                        err = fail_transport(failure, h, events, &location,
                                             position, particle.energy,
                                             ALEA_ERR_INVALID_STATE);
                        break;
                    }
                    double dot = particle.direction[0]*event.normal[0] +
                                 particle.direction[1]*event.normal[1] +
                                 particle.direction[2]*event.normal[2];
                    for (int j = 0; j < 3; ++j)
                        particle.direction[j] -= 2.0 * dot * event.normal[j] / norm2;
                    if (alea_ray_navigator_reflect_specular(navigator) != 0) {
                        err = fail_transport(failure, h, events, &location,
                                             position, particle.energy,
                                             ALEA_ERR_INVALID_STATE);
                        break;
                    }
                    result.reflections++;
                    after_action = true;
                } else if (event.kind == ALEA_NAV_BOUNDARY_ACTION &&
                           event.boundary_type == ALEA_BOUNDARY_WHITE) {
                    double reflected[3];
                    err = white_events == UINT32_MAX ? ALEA_ERR_OVERFLOW :
                        sample_white_direction(options->seed, h,
                            particle_ordinal, white_events++, particle.direction,
                            event.normal, reflected);
                    if (err == ALEA_OK) {
                        memcpy(particle.direction, reflected, sizeof(reflected));
                        if (alea_ray_navigator_set_direction(navigator,
                            reflected) != 0) err = ALEA_ERR_INVALID_STATE;
                    }
                    if (err != ALEA_OK) {
                        err = fail_transport(failure, h, events, &location,
                            position, particle.energy, err);
                        break;
                    }
                    result.reflections++;
                    after_action = true;
                } else if (event.kind == ALEA_NAV_BOUNDARY_ACTION &&
                           event.boundary_type == ALEA_BOUNDARY_PERIODIC) {
                    if (alea_ray_navigator_apply_periodic(navigator, position,
                                                          &location) != 0) {
                        err = fail_transport_navigation(failure, h, events,
                            &location, position, particle.energy);
                        break;
                    }
                    result.boundary_crossings++;
                    result.periodic_crossings++;
                    after_action = true;
                } else if (event.kind == ALEA_NAV_DISTANCE_LIMIT) {
                    /* Continue with the same optical-depth draw. */
                } else {
                    err = fail_transport(failure, h, events, &location,
                                         position, particle.energy,
                                         ALEA_ERR_UNSUPPORTED);
                    break;
                }
            }
            if (err != ALEA_OK && failure)
                failure->particle_ordinal = particle_ordinal;
            last_location = location;
            memcpy(last_position, position, sizeof(last_position));
            last_energy = particle.energy;
            last_ordinal = particle_ordinal;
        }
        if (err != ALEA_OK) break;
        for (size_t i = 0; i < cell_count; ++i) {
            path_sum[i] += history_path[i];
            path_sum_squared[i] += history_path[i] * history_path[i];
            if (!isfinite(path_sum[i]) || !isfinite(path_sum_squared[i])) {
                err = fail_transport(failure, h, events, &last_location,
                                     last_position, last_energy,
                                     ALEA_ERR_OVERFLOW);
                if (failure) failure->particle_ordinal = last_ordinal;
                break;
            }
        }
        if (err != ALEA_OK) break;
        if (tallies) {
            err = alea_tally_commit_history(tallies);
            if (err != ALEA_OK) {
                err = fail_transport(failure, h, events, &last_location,
                    last_position, last_energy, err);
                if (failure) failure->particle_ordinal = last_ordinal;
                break;
            }
        }
    }
    alea_ray_navigator_recovery_stats(navigator, &result.recovery);
    alea_ray_navigator_destroy(navigator);
    alea_ray_navigator_destroy(next_event_navigator);
    free(history_path);
    free(bank);
    free(emitted);
    free(workspace.components);
    free(workspace.component_total);
    free(workspace.component_elastic);
    free(workspace.component_thermal);
    free(workspace.reaction_rates);
    if (err != ALEA_OK) {
        alea_transport_result_free(&result);
        return err;
    }
    alea_tally_results_finalize(tallies);
    *output = result;
    return ALEA_OK;
}

static alea_error_t sample_fixed_source(void* context, uint64_t seed,
    uint32_t history_id, alea_transport_source_t* output) {
    (void)seed;
    (void)history_id;
    *output = *(const alea_transport_source_t*)context;
    return ALEA_OK;
}

alea_error_t alea_transport_run_fixed_source(
    alea_system_t* sys, const alea_nuc_cell_bindings_t* bindings,
    const alea_transport_source_t* source,
    const alea_transport_options_t* options,
    alea_transport_result_t* output,
    alea_transport_failure_t* failure) {
    if (!output) return ALEA_ERR_NULL_ARG;
    if (!source) {
        memset(output, 0, sizeof(*output));
        if (failure) memset(failure, 0, sizeof(*failure));
        return ALEA_ERR_NULL_ARG;
    }
    if (!valid_source(source)) {
        memset(output, 0, sizeof(*output));
        if (failure) memset(failure, 0, sizeof(*failure));
        return ALEA_ERR_INVALID_ARG;
    }
    return alea_transport_run_sampled_source(sys, bindings,
        sample_fixed_source, (void*)source, options, output, failure);
}

alea_error_t alea_transport_run_fixed_neutron(
    alea_system_t* sys, const alea_nuc_cell_bindings_t* bindings,
    const alea_transport_source_t* source,
    const alea_transport_options_t* options,
    alea_transport_result_t* output,
    alea_transport_failure_t* failure) {
    if (!output) return ALEA_ERR_NULL_ARG;
    if (!source || source->particle.type != ALEA_NUC_PARTICLE_NEUTRON) {
        memset(output, 0, sizeof(*output));
        if (failure) memset(failure, 0, sizeof(*failure));
        return source ? ALEA_ERR_INVALID_ARG : ALEA_ERR_NULL_ARG;
    }
    return alea_transport_run_fixed_source(sys, bindings, source, options,
                                           output, failure);
}
