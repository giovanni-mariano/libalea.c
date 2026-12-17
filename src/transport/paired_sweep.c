// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "paired_sweep.h"
#include "characteristic.h"
#include "characteristic_product.h"
#include "random_ray_basis.h"

#include <math.h>
#include <stdlib.h>

typedef struct {
    double incoming;
    double source;
} forward_segment_t;

static alea_error_t pair_group(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, size_t begin, size_t end, size_t g,
    const double* basis, size_t moments, size_t stride, const double* forward_source,
    const double* adjoint_source, double multiplier, const double* direction,
    forward_segment_t* forward, const alea_contributon_scores_t* scores,
    alea_plane_replay_t replay) {
    double incoming = 0;
    for (size_t j = begin; j < end; ++j) {
        if ((j - begin) % 256 == 0 && alea_interrupted()) return ALEA_ERR_INTERRUPTED;
        const size_t r = tracks->region_indices[j];
        const double* total = problem->materials[r].total;
        const double sigma = total ? total[g] : 0;
        const double length = tracks->lengths[j];

        const double source = alea_rr_directional(forward_source + r*stride, basis, moments);
        if (!isfinite(source)) return ALEA_ERR_OVERFLOW;
        forward[j - begin] = (forward_segment_t){incoming, source};
        incoming = alea_characteristic_integrate(incoming, source, sigma, length).outgoing;
        if (!isfinite(incoming)) return ALEA_ERR_OVERFLOW;
    }

    /* Adjoint inflow is at the forward segment exit. Reuse the physical
     * direction's basis so odd moments have the same sign in both sweeps. */
    incoming = 0;
    for (size_t j = end; j > begin;) {
        if ((end - j) % 256 == 0 && alea_interrupted()) return ALEA_ERR_INTERRUPTED;
        --j;
        const size_t r = tracks->region_indices[j];
        const size_t index = r*problem->n_groups + g;
        const double* total = problem->materials[r].total;
        const double sigma = total ? total[g] : 0;
        const double length = tracks->lengths[j];
        const double source = alea_rr_directional(adjoint_source + r*stride, basis, moments);
        if (!isfinite(source)) return ALEA_ERR_OVERFLOW;
        const forward_segment_t entry = forward[j - begin];
        if (scores->scalar || scores->tallies.current) {
            const double product = alea_characteristic_product(entry.incoming, entry.source,
                incoming, source, sigma, length);
            const alea_error_t error = alea_score_contributon_segment(scores, index, direction,
                tracks->weight * (multiplier * product));
            if (error != ALEA_OK) return error;
        }
        if (replay.remaining) {
            const long double start = replay.end - length;
            const alea_plane_hit_t* hit;
            while ((hit = alea_plane_segment_hit(&replay, start)) != NULL) {
                const double f = alea_characteristic_integrate(entry.incoming, entry.source,
                    sigma, alea_plane_leg(hit->distance - start, length)).outgoing;
                const double a = alea_characteristic_integrate(incoming, source, sigma,
                    alea_plane_leg(replay.end - hit->distance, length)).outgoing;
                const alea_error_t error = alea_score_contributon_bin(
                    scores->plane_crossings + hit->plane*scores->groups + g,
                    hit->positive, f, a, tracks->weight, multiplier);
                if (error != ALEA_OK) return error;
            }
            replay.end = start;
        }
        incoming = alea_characteristic_integrate(incoming, source, sigma, length).outgoing;
        if (!isfinite(incoming)) return ALEA_ERR_OVERFLOW;
        if (scores->tallies.surface_count && j > begin) {
            const alea_error_t error = alea_score_contributon_crossing(scores, g,
                tracks->region_indices[j-1], r, entry.incoming, incoming, tracks->weight, multiplier);
            if (error != ALEA_OK) return error;
        }
    }
    return ALEA_OK;
}

/* A failed replay can leave partial scores. */
alea_error_t alea_rr_pair_scores_layout(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, const alea_rr_layout_t* layout,
    const double* forward_source, const double* adjoint_source,
    const alea_contributon_scores_t* scores) {
    if (!layout->stride || problem->region_count > SIZE_MAX / sizeof(double) / layout->stride)
        return ALEA_ERR_OVERFLOW;
    if ((problem->order || scores->tallies.current || scores->plane_count) && !tracks->directions)
        return ALEA_ERR_NULL_ARG;
    if (scores->plane_count && !tracks->origins) return ALEA_ERR_NULL_ARG;
    const size_t groups = problem->n_groups;
    /* The track builder has already validated the ranges and region IDs. */
    size_t max_segments = 0;
    for (size_t ray = 0; ray < tracks->ray_count; ++ray) {
        size_t count = tracks->offsets[ray+1] - tracks->offsets[ray];
        if (count > max_segments) max_segments = count;
    }
    if (max_segments > SIZE_MAX / sizeof(forward_segment_t) ||
        scores->plane_count > SIZE_MAX / sizeof(alea_plane_hit_t)) return ALEA_ERR_OVERFLOW;
    forward_segment_t* forward = malloc(max_segments * sizeof(*forward));
    if (!forward) return ALEA_ERR_OUT_OF_MEMORY;
    alea_plane_hit_t* hits = scores->plane_count ? malloc(scores->plane_count*sizeof(*hits)) : NULL;
    if (scores->plane_count && !hits) {
        free(forward);
        return ALEA_ERR_OUT_OF_MEMORY;
    }

    double basis[(ALEA_RANDOM_RAY_MAX_ORDER+1)*(ALEA_RANDOM_RAY_MAX_ORDER+1)];
    basis[0] = 1;
    alea_error_t error = ALEA_OK;
    for (size_t ray = 0; ray < tracks->ray_count; ++ray) {
        if (alea_interrupted()) {
            error = ALEA_ERR_INTERRUPTED;
            goto done;
        }
        const size_t begin = tracks->offsets[ray], end = tracks->offsets[ray+1];
        if (begin == end) continue;
        const double multiplier = alea_rr_ray_multiplier(tracks, ray);
        if (!(multiplier > 0) || !isfinite(multiplier)) {
            error = ALEA_ERR_INVALID_ARG;
            goto done;
        }
        const double* direction = tracks->directions ? tracks->directions + 3*ray : NULL;
        if (problem->order) alea_rr_basis(direction, problem->order, basis);
        alea_plane_replay_t replay = {0};
        if (hits) {
            long double length = 0;
            for (size_t j = begin; j < end; ++j) length += tracks->lengths[j];
            replay = alea_contributon_plane_hits(scores->planes, scores->plane_count,
                tracks->origins + 3*ray, direction, length, false, hits);
        }
        for (size_t g = 0; g < groups; ++g) {
            const size_t offset = alea_rr_offset(layout, g);
            error = pair_group(tracks, problem, begin, end, g, basis,
                alea_rr_moments(layout, g), layout->stride, forward_source + offset,
                adjoint_source + offset, multiplier, direction, forward, scores, replay);
            if (error != ALEA_OK) goto done;
        }
    }
done:
    free(hits);
    free(forward);
    return error;
}

alea_error_t alea_rr_pair_scores(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, const double* forward_source,
    const double* adjoint_source, const alea_contributon_scores_t* scores) {
    const alea_rr_layout_t layout = alea_rr_layout(problem, NULL);
    return alea_rr_pair_scores_layout(tracks, problem, &layout, forward_source, adjoint_source, scores);
}

alea_error_t alea_rr_pair(const alea_rr_tracks_t* tracks,
    const alea_random_ray_problem_t* problem, const double* forward_source,
    const double* adjoint_source, double* contribution) {
    const alea_contributon_scores_t scores = {.scalar = contribution};
    return alea_rr_pair_scores(tracks, problem, forward_source, adjoint_source, &scores);
}
