// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#ifndef ALEA_TRANSPORT_NEXT_EVENT_ANGLE_H
#define ALEA_TRANSPORT_NEXT_EVENT_ANGLE_H

#include "surface_crossing.h"
#include "util/math.h"

/* Find the half-width of the supported azimuth interval. For a partial
 * interval, binormal points along incident cross (center - position). */
static inline long double alea_next_event_half_width(
    const long double offset[3], long double radius, const long double axis[3],
    long double cosine, long double sine, long double binormal[3]) {
    const long double scale = fmaxl(fabsl(offset[0]),
        fmaxl(fabsl(offset[1]), fabsl(offset[2])));
    if (scale == 0.0L || !isfinite(scale)) return M_PI;

    long double center[3];
    for (int i = 0; i < 3; ++i) center[i] = offset[i] / scale;
    const long double distance = sqrtl(alea_surface_dot(center, center));
    /* Enlarge the radius for coordinate arithmetic and the disk-edge
     * tolerance before the square root, which is sensitive near ratio 1. */
    const long double ratio = ((radius / scale) / distance) * (1.0L + 8 * DBL_EPSILON);
    if (ratio >= 1.0L) return M_PI;
    for (int i = 0; i < 3; ++i) center[i] /= distance;

    alea_surface_cross(axis, center, binormal);
    const long double center_transverse = alea_surface_norm(binormal);
    const long double center_axial = alea_surface_dot(axis, center);
    const long double length = hypotl(center_axial, center_transverse);
    const long double center_cosine = center_axial / length;
    const long double center_sine = center_transverse / length;

    /* Outside the sphere, a ray intersects it if its angle to center is
     * at most asin(ratio). Use the equivalent unit-vector chord to avoid
     * subtracting nearly equal cosines. Pad the chord for rounding of
     * the directions and azimuth frame. */
    const long double guard = 32 * DBL_EPSILON;
    const long double cone_cosine = sqrtl((1.0L - ratio) * (1.0L + ratio));
    const long double chord = ratio * sqrtl(2.0L / (1.0L + cone_cosine)) + guard;
    const long double closest = hypotl(cosine - center_cosine, sine - center_sine);
    if (closest > chord) return 0.0L;

    /* The squared chord varies as closest^2 + span * sin(phi/2)^2.
     * This is cos(phi) >= 1 - 2*gap/span, evaluated without forming
     * that cosine so the width remains resolved for narrow intervals. */
    const long double gap = (chord - closest) * (chord + closest);
    const long double span = 4.0L * sine * center_sine;
    if (gap <= 0.0L || gap >= span || center_sine <= guard || sine <= guard)
        return M_PI;
    return 2.0L * atan2l(sqrtl(gap), sqrtl(span - gap));
}

/* Preserve the sampled polar angle relative to the incident direction.
 * The input directions are unit vectors and uniform is in [0,1).
 * Probability is the retained fraction of a full azimuth turn. A zero
 * fraction skips the ray. Otherwise use alea_surface_hit for the disk. */
static inline alea_error_t alea_next_event_direction(
    const alea_tally_surface_t* disk, const double position[3],
    const double incident[3], const double outgoing[3], double uniform,
    double direction[3], double* probability) {
    if (!disk || !position || !incident || !outgoing || !direction || !probability)
        return ALEA_ERR_NULL_ARG;
    if (disk->shape != ALEA_TALLY_DISK || !isfinite(disk->radius) ||
        !(disk->radius > 0.0) || !(uniform >= 0.0 && uniform < 1.0))
        return ALEA_ERR_INVALID_ARG;

    long double offset[3], axis[3], sample[3];
    for (int i = 0; i < 3; ++i) {
        if (!isfinite(position[i]) || !isfinite(disk->center[i]) ||
            !isfinite(incident[i]) || !isfinite(outgoing[i]))
            return ALEA_ERR_INVALID_ARG;
        offset[i] = (long double)disk->center[i] - position[i];
        axis[i] = incident[i];
        sample[i] = outgoing[i];
    }
    long double cross[3];
    alea_surface_cross(axis, sample, cross);
    const long double transverse = alea_surface_norm(cross);
    const long double axial = alea_surface_dot(axis, sample);
    const long double length = hypotl(axial, transverse);
    if (!(length > 0.0L) || !isfinite(length) || !alea_surface_unit(axis))
        return ALEA_ERR_INVALID_ARG;
    /* The cross product retains the sine even if the cosine rounds to ±1. */
    const long double cosine = axial / length;
    const long double sine = transverse / length;

    long double binormal[3];
    const long double width = alea_next_event_half_width(offset, disk->radius,
        axis, cosine, sine, binormal);
    if (width > 0.0L && sine > 0.0L) {
        if (width == M_PI) {
            /* Build any azimuth frame from the least aligned coordinate axis. */
            int least = 0;
            for (int i = 1; i < 3; ++i)
                if (fabsl(axis[i]) < fabsl(axis[least])) least = i;
            const long double reference[3] = {least == 0, least == 1, least == 2};
            alea_surface_cross(axis, reference, binormal);
        }
        long double tangent[3];
        /* Rebuild the binormal after projecting the tangent into the
         * transverse plane. Near the axis the first cross product can
         * carry significant relative error along the axis. */
        alea_surface_cross(binormal, axis, tangent);
        alea_surface_unit(tangent);
        alea_surface_cross(axis, tangent, binormal);
        const long double phi = (2.0L * uniform - 1.0L) * width;
        const long double x = sine * cosl(phi), y = sine * sinl(phi);
        for (int i = 0; i < 3; ++i)
            sample[i] = cosine * axis[i] + (x * tangent[i] + y * binormal[i]);
    }
    alea_surface_unit(sample);
    for (int i = 0; i < 3; ++i) direction[i] = (double)sample[i];
    *probability = (double)(width / M_PI);
    return ALEA_OK;
}

#endif
