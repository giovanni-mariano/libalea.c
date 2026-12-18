// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#ifndef ALEA_TRANSPORT_SURFACE_CROSSING_H
#define ALEA_TRANSPORT_SURFACE_CROSSING_H

#include "alea_raycast.h"
#include "alea_tally.h"
#include <float.h>
#include <math.h>

/* A power-of-two scale avoids overflow and preserves parallelism before
 * forming the rectangle's cross products. */
static inline bool alea_surface_scale(const double input[3], long double out[3]) {
    double largest = 0.0;
    for (int i = 0; i < 3; ++i) {
        if (!isfinite(input[i])) return false;
        largest = fmax(largest, fabs(input[i]));
    }
    if (largest == 0.0) return false;
    int exponent;
    frexp(largest, &exponent);
    for (int i = 0; i < 3; ++i) out[i] = scalbnl(input[i], -exponent);
    return true;
}

static inline long double alea_surface_norm(const long double v[3]) {
    return hypotl(hypotl(v[0], v[1]), v[2]);
}

static inline void alea_surface_cross(const long double a[3],
    const long double b[3], long double out[3]) {
    out[0] = a[1]*b[2] - a[2]*b[1];
    out[1] = a[2]*b[0] - a[0]*b[2];
    out[2] = a[0]*b[1] - a[1]*b[0];
}

static inline long double alea_surface_dot(const long double a[3],
    const long double b[3]) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

static inline bool alea_surface_unit(long double v[3]) {
    const long double largest = fmaxl(fabsl(v[0]), fmaxl(fabsl(v[1]), fabsl(v[2])));
    if (!(largest > 0.0L) || !isfinite(largest)) return false;
    /* A cross product can be tiny even with scaled operands. Rescale it
     * before squaring so normalization also works with double range. */
    int exponent;
    frexpl(largest, &exponent);
    for (int i = 0; i < 3; ++i) v[i] = scalbnl(v[i], -exponent);
    const long double length = sqrtl(alea_surface_dot(v, v));
    if (!(length > 0.0L) || !isfinite(length)) return false;
    for (int i = 0; i < 3; ++i) v[i] /= length;
    return true;
}

/* A cancellation bound for rounded double components. Scaling with the
 * products leaves tiny non-cancelling projections distinguishable. */
static inline long double alea_surface_signed_dot(const long double a[3],
    const long double b[3]) {
    const long double x = a[0]*b[0], y = a[1]*b[1], z = a[2]*b[2];
    const long double dot = x + y + z;
    const long double tol = 4*DBL_EPSILON;
    const long double guard = tol*fabsl(x) + tol*fabsl(y) + tol*fabsl(z);
    return fabsl(dot) <= guard ? 0.0L : dot;
}

static inline long double alea_surface_side(const double point[3],
    const double center[3], const long double offset[3], const long double normal[3]) {
    /* Axis-aligned planes can order two coordinates directly, including
     * adjacent representable values. For a tilted plane, allow projected
     * coordinate roundoff: 4 eps * sum_i |n_i| max(|point_i|, |center_i|).
     * The factor allows for successive direction, distance and position
     * rounding during navigation.
     * Using the normal component weights avoids a guard proportional to
     * large coordinates along the plane. The same point receives the same
     * classification as the end of one flight and the start of the next. */
    int components = 0;
    long double guard = 0.0L;
    for (int i = 0; i < 3; ++i) {
        if (normal[i] == 0.0L) continue;
        ++components;
        guard += (4*DBL_EPSILON*fabsl(normal[i])) * fmax(fabs(point[i]), fabs(center[i]));
    }
    const long double dot = alea_surface_dot(offset, normal);
    if (components == 1) return dot;
    return fabsl(dot) <= guard ? 0.0L : dot;
}

static inline alea_error_t alea_surface_prepare(const alea_system_t* sys,
    alea_tally_surface_t* surface) {
    if (!sys || !surface) return ALEA_ERR_NULL_ARG;
    switch (surface->shape) {
    case ALEA_TALLY_BOUNDARY:
        return surface->surface_id > 0 && alea_surface_find(sys, surface->surface_id) >= 0
            ? ALEA_OK : ALEA_ERR_INVALID_ARG;
    case ALEA_TALLY_DISK:
        if (!(surface->radius > 0.0) || !isfinite(surface->radius))
            return ALEA_ERR_INVALID_ARG;
        break;
    case ALEA_TALLY_RECTANGLE:
        if (!(surface->half_width > 0.0) || !isfinite(surface->half_width) ||
            !(surface->half_height > 0.0) || !isfinite(surface->half_height))
            return ALEA_ERR_INVALID_ARG;
        break;
    case ALEA_TALLY_PLANE:
        break;
    default:
        return ALEA_ERR_INVALID_ARG;
    }
    for (int i = 0; i < 3; ++i)
        if (!isfinite(surface->center[i])) return ALEA_ERR_INVALID_ARG;
    long double normal[3];
    if (!alea_surface_scale(surface->normal, normal)) return ALEA_ERR_INVALID_ARG;

    long double projected[3];
    if (surface->shape == ALEA_TALLY_RECTANGLE) {
        long double axis[3], transverse[3];
        if (!alea_surface_scale(surface->axis_u, axis)) return ALEA_ERR_INVALID_ARG;
        alea_surface_cross(normal, axis, transverse);
        if (!alea_surface_unit(transverse)) return ALEA_ERR_INVALID_ARG;
        alea_surface_cross(transverse, normal, projected);
        if (!alea_surface_unit(projected)) return ALEA_ERR_INVALID_ARG;
        for (int i = 0; i < 3; ++i)
            surface->axis_u[i] = (double)projected[i];
    }
    if (!alea_surface_unit(normal)) return ALEA_ERR_INVALID_ARG;
    for (int i = 0; i < 3; ++i) surface->normal[i] = (double)normal[i];
    return ALEA_OK;
}

/* Recover the cosine between rounded unit vectors. In particular a
 * collinear hit can reach the inclusive upper mu edge exactly. */
static inline double alea_surface_cosine(const long double dir[3],
    const long double normal[3], long double dot) {
    long double cross[3];
    alea_surface_cross(dir, normal, cross);
    return (double)(fabsl(dot) / sqrtl(dot*dot + alea_surface_dot(cross, cross)));
}

/* The incident direction is a unit world vector. Prepared geometry is
 * immutable. An unscored flight returns zero for both outputs. */
static inline alea_error_t alea_surface_hit(const alea_tally_surface_t* surface,
    const double start[3], const double direction[3], const alea_nav_event_t* event,
    double* distance, double* mu) {
    if (!surface || !start || !direction || !event || !distance || !mu)
        return ALEA_ERR_NULL_ARG;
    *distance = 0.0;
    *mu = 0.0;
    if (!isfinite(event->distance) || event->distance < 0.0)
        return ALEA_ERR_INVALID_STATE;
    if (event->distance == 0.0) return ALEA_OK;

    const long double dir[3] = {direction[0], direction[1], direction[2]};
    if (surface->shape == ALEA_TALLY_BOUNDARY) {
        if (event->surface_id <= 0 || event->surface_id != surface->surface_id ||
            (event->kind != ALEA_NAV_BOUNDARY && event->kind != ALEA_NAV_BOUNDARY_ACTION &&
             event->kind != ALEA_NAV_VACUUM)) return ALEA_OK;
        long double normal[3];
        if (!alea_surface_scale(event->normal, normal)) return ALEA_ERR_INVALID_STATE;
        *mu = alea_surface_cosine(dir, normal, alea_surface_dot(dir, normal));
        *distance = event->distance;
        return ALEA_OK;
    }

    const long double normal[3] = {surface->normal[0], surface->normal[1], surface->normal[2]};
    const long double incidence = -alea_surface_signed_dot(dir, normal);
    if (!(incidence > 0.0L)) return ALEA_OK;

    long double offset[3], endpoint[3];
    for (int i = 0; i < 3; ++i) {
        offset[i] = (long double)start[i] - surface->center[i];
        endpoint[i] = (long double)event->position[i] - surface->center[i];
        if (!isfinite(offset[i]) || !isfinite(endpoint[i])) return ALEA_ERR_OVERFLOW;
    }
    /* A rounded navigator endpoint is also the next flight's start. Apply
     * the same side test at both points to assign the crossing to (start,end]. */
    const long double from = alea_surface_side(start, surface->center, offset, normal);
    const long double to = alea_surface_side(event->position, surface->center, endpoint, normal);
    if (!(from > 0.0L) || !(to <= 0.0L)) return ALEA_OK;

    const long double hit = to == 0.0L ? event->distance :
        fminl(event->distance, from / incidence);
    if (surface->shape != ALEA_TALLY_PLANE) {
        long double point[3];
        for (int i = 0; i < 3; ++i)
            point[i] = hit == event->distance ? endpoint[i] : fmal(hit, dir[i], offset[i]);
        /* Permit rounding of the incoming double coordinates and basis at
         * an aperture edge, independent of the overall flight length. */
        const long double tol = 4*DBL_EPSILON;
        if (surface->shape == ALEA_TALLY_DISK) {
            if (alea_surface_norm(point) - surface->radius > tol*surface->radius)
                return ALEA_OK;
        } else {
            const long double u[3] = {surface->axis_u[0], surface->axis_u[1], surface->axis_u[2]};
            long double v[3];
            alea_surface_cross(normal, u, v);
            if (fabsl(alea_surface_dot(point, u)) - surface->half_width > tol*surface->half_width ||
                fabsl(alea_surface_dot(point, v)) - surface->half_height > tol*surface->half_height)
                return ALEA_OK;
        }
    }
    *distance = (double)hit;
    if (*distance > 0.0) *mu = alea_surface_cosine(dir, normal, incidence);
    return ALEA_OK;
}

#endif
