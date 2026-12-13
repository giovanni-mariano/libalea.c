// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#ifndef ALEA_APERTURE_QUADRATURE_H
#define ALEA_APERTURE_QUADRATURE_H

#include "alea_diagnostics.h"
#include "util/math.h"

#include <stdint.h>

typedef struct {
    vec3 center, normal, tangent, bitangent;
    double radius, mu_min, mu_span, measure_factor;
    size_t radial_bins, disk_azimuths, cosine_bins, direction_azimuths;
    size_t ray_count;
} alea_aperture_rule_t;

static inline alea_error_t alea_aperture_rule_init(
    const alea_aperture_t* aperture, alea_aperture_rule_t* rule) {
    if (!aperture || !rule) return ALEA_ERR_NULL_ARG;
    if (!isfinite(aperture->radius) || aperture->radius <= 0.0 ||
        !isfinite(aperture->mu_min) || aperture->mu_min < 0.0 ||
        aperture->mu_min >= 1.0 || !aperture->radial_bins ||
        !aperture->disk_azimuths || !aperture->cosine_bins ||
        !aperture->direction_azimuths)
        return ALEA_ERR_INVALID_ARG;

    for (size_t axis = 0; axis < 3; ++axis) {
        if (!isfinite(aperture->center[axis]) || !isfinite(aperture->normal[axis]))
            return ALEA_ERR_INVALID_ARG;
    }
    const double* n = aperture->normal;
    const double scale = fmax(fabs(n[0]), fmax(fabs(n[1]), fabs(n[2])));
    if (scale == 0.0) return ALEA_ERR_INVALID_ARG;

    if (aperture->radial_bins > SIZE_MAX / aperture->disk_azimuths ||
        aperture->cosine_bins > SIZE_MAX / aperture->direction_azimuths)
        return ALEA_ERR_OVERFLOW;
    const size_t disk_count = aperture->radial_bins * aperture->disk_azimuths;
    const size_t direction_count = aperture->cosine_bins * aperture->direction_azimuths;
    if (disk_count > SIZE_MAX / direction_count) return ALEA_ERR_OVERFLOW;
    const size_t ray_count = disk_count * direction_count;

    const double radius = aperture->radius;
    const double mu_min = aperture->mu_min;
    const double mu_span = 1.0 - mu_min;
    /* dA*dOmega/(4*pi) = radius^2 * measure_factor. Apply the angular
     * factor and midpoint cosine before squaring can overflow. */
    const double measure_factor = (0.5 * M_PI) * mu_span / (double)ray_count;
    const double last_fraction = ((double)(aperture->cosine_bins - 1) + 0.5) /
                                 (double)aperture->cosine_bins;
    const double max_mu = mu_min + mu_span * last_fraction;
    if (!isfinite(radius * (radius * (measure_factor * max_mu))))
        return ALEA_ERR_OVERFLOW;

    /* Scaling before normalization supports any finite nonzero normal.
     * Project the least aligned coordinate axis into the aperture plane. */
    const vec3 normal = vec3_normalize(vec3_make(n[0] / scale, n[1] / scale,
                                                n[2] / scale));
    size_t axis = fabs(normal.x) <= fabs(normal.y) ? 0 : 1;
    if (fabs(normal.z) < fmin(fabs(normal.x), fabs(normal.y))) axis = 2;
    const vec3 reference = vec3_make(axis == 0, axis == 1, axis == 2);
    const vec3 tangent = vec3_normalize(vec3_sub(
        reference, vec3_scale(normal, vec3_dot(reference, normal))));

    *rule = (alea_aperture_rule_t){
        .center = vec3_make(aperture->center[0], aperture->center[1], aperture->center[2]),
        .normal = normal,
        .tangent = tangent,
        .bitangent = vec3_cross(normal, tangent),
        .radius = radius,
        .mu_min = mu_min,
        .mu_span = mu_span,
        .measure_factor = measure_factor,
        .radial_bins = aperture->radial_bins,
        .disk_azimuths = aperture->disk_azimuths,
        .cosine_bins = aperture->cosine_bins,
        .direction_azimuths = aperture->direction_azimuths,
        .ray_count = ray_count,
    };
    return ALEA_OK;
}

/* Requires a successfully initialized rule and index < ray_count. Direction
 * azimuth varies fastest, followed by cosine, disk azimuth and squared radius.
 * Origins are in cm, directions are scene-facing, and weights are in cm^2. */
static inline double alea_aperture_ray(const alea_aperture_rule_t* rule,
    size_t index, double origin[3], double direction[3]) {
    const size_t direction_azimuth = index % rule->direction_azimuths;
    index /= rule->direction_azimuths;
    const size_t cosine_bin = index % rule->cosine_bins;
    index /= rule->cosine_bins;
    const size_t disk_azimuth = index % rule->disk_azimuths;
    const size_t radial_bin = index / rule->disk_azimuths;

    const double two_pi = 2.0 * M_PI;
    const double disk_angle = two_pi * (((double)disk_azimuth + 0.5) /
                                        (double)rule->disk_azimuths);
    const double radius = rule->radius * sqrt(((double)radial_bin + 0.5) /
                                              (double)rule->radial_bins);
    const vec3 position = vec3_add(rule->center, vec3_add(
        vec3_scale(rule->tangent, radius * cos(disk_angle)),
        vec3_scale(rule->bitangent, radius * sin(disk_angle))));

    const double angle = two_pi * (((double)direction_azimuth + 0.5) /
                                    (double)rule->direction_azimuths);
    const double mu_fraction = ((double)cosine_bin + 0.5) / (double)rule->cosine_bins;
    const double mu = rule->mu_min + rule->mu_span * mu_fraction;
    /* Preserve the transverse component even when a narrow cone rounds mu to 1. */
    const double gap_fraction = ((double)(rule->cosine_bins - 1 - cosine_bin) + 0.5) /
                                 (double)rule->cosine_bins;
    const double sin_theta = sqrt((rule->mu_span * gap_fraction) * (1.0 + mu));
    const vec3 omega = vec3_add(vec3_scale(rule->normal, mu), vec3_add(
        vec3_scale(rule->tangent, sin_theta * cos(angle)),
        vec3_scale(rule->bitangent, sin_theta * sin(angle))));

    origin[0] = position.x;
    origin[1] = position.y;
    origin[2] = position.z;
    direction[0] = omega.x;
    direction[1] = omega.y;
    direction[2] = omega.z;
    return rule->radius * (rule->radius * (rule->measure_factor * mu));
}

#endif
