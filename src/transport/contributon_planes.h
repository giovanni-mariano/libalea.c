// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#ifndef ALEA_CONTRIBUTON_PLANES_H
#define ALEA_CONTRIBUTON_PLANES_H

#include "alea_diagnostics.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>

typedef struct {
    double center[3], radius;
    long double normal[3];
} alea_prepared_plane_t;

typedef struct {
    long double distance;
    size_t plane;
    bool positive;
} alea_plane_hit_t;

typedef struct {
    const alea_plane_hit_t* hits;
    size_t remaining;
    long double end;
} alea_plane_replay_t;

static inline bool alea_prepare_contributon_plane(const alea_contributon_plane_t* plane,
    alea_prepared_plane_t* prepared) {
    if (!isfinite(plane->radius) || plane->radius < 0) return false;
    double scale = 0;
    for (size_t axis = 0; axis < 3; ++axis) {
        if (!isfinite(plane->center[axis]) || !isfinite(plane->normal[axis])) return false;
        scale = fmax(scale, fabs(plane->normal[axis]));
    }
    if (scale == 0) return false;
    for (size_t axis = 0; axis < 3; ++axis) {
        prepared->center[axis] = plane->center[axis];
        prepared->normal[axis] = (long double)plane->normal[axis] / scale;
    }
    const long double* n = prepared->normal;
    const long double norm = sqrtl(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);
    for (size_t axis = 0; axis < 3; ++axis) prepared->normal[axis] /= norm;
    prepared->radius = plane->radius;
    return true;
}

static inline long double alea_plane_dot(const long double vector[3], const long double normal[3]) {
    const long double x = vector[0]*normal[0], y = vector[1]*normal[1], z = vector[2]*normal[2];
    const long double dot = (x+y)+z;
    const long double roundoff = 4*LDBL_EPSILON*(fabsl(x)+fabsl(y)+fabsl(z));
    return fabsl(dot) <= roundoff ? 0 : dot;
}

static inline int alea_plane_hit_order(const void* a, const void* b) {
    const alea_plane_hit_t* x = a;
    const alea_plane_hit_t* y = b;
    return (x->distance > y->distance) - (x->distance < y->distance);
}

/* Find each geometric hit once and order it for backward segment replay. */
static inline alea_plane_replay_t alea_contributon_plane_hits(const alea_prepared_plane_t* planes,
    size_t count, const double origin[3], const double direction[3], long double length,
    bool reverse, alea_plane_hit_t* hits) {
    const long double d[3] = {direction[0], direction[1], direction[2]};
    const long double end_guard = 8*DBL_EPSILON*length;
    size_t used = 0;
    for (size_t i = 0; i < count; ++i) {
        const alea_prepared_plane_t* plane = &planes[i];
        const long double cosine = alea_plane_dot(d, plane->normal);
        if (cosine == 0) continue;
        const long double offset[3] = {
            (long double)plane->center[0] - origin[0], (long double)plane->center[1] - origin[1],
            (long double)plane->center[2] - origin[2]
        };
        const long double numerator = alea_plane_dot(offset, plane->normal);
        const long double t = numerator / cosine;
        if (!(t > 0 && length - t > end_guard)) continue;
        /* Launch coordinates are rounded doubles. In particular, an oblique
         * aperture sample can be a few ulps off the plane of the disk. Use
         * the projected coordinate uncertainty at the endpoints. */
        long double position_guard = 0;
        for (size_t axis = 0; axis < 3; ++axis) {
            const long double scale = fmaxl(fabsl(origin[axis]), fabsl(plane->center[axis]));
            position_guard += (4*DBL_EPSILON*fabsl(plane->normal[axis])) * scale;
        }
        if (fabsl(numerator) <= position_guard || fabsl(cosine)*(length - t) <= position_guard)
            continue;
        if (plane->radius > 0) {
            const long double x = fmal(t,d[0],-offset[0]), y = fmal(t,d[1],-offset[1]);
            const long double z = fmal(t,d[2],-offset[2]);
            const long double radius = hypotl(hypotl(x,y),z);
            if (!(radius - plane->radius <= 4*LDBL_EPSILON*plane->radius)) continue;
        }
        hits[used++] = (alea_plane_hit_t){.distance = t, .plane = i, .positive = (cosine > 0) != reverse};
    }
    if (used > 1) qsort(hits, used, sizeof(*hits), alea_plane_hit_order);
    return (alea_plane_replay_t){.hits = hits, .remaining = used, .end = length};
}

/* Half-open ownership assigns an exact boundary hit to the segment
 * reached first during backward replay. */
static inline const alea_plane_hit_t* alea_plane_segment_hit(alea_plane_replay_t* replay,
    long double start) {
    if (!replay->remaining || replay->hits[replay->remaining-1].distance < start) return NULL;
    return &replay->hits[--replay->remaining];
}

static inline double alea_plane_leg(long double distance, double length) {
    return (double)fminl(length, fmaxl(0, distance));
}

#endif
