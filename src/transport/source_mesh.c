// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "coupled_internal.h"

#include <float.h>
#include <math.h>
#include <stdint.h>

static alea_error_t emit_length(alea_mg_emit_fn emit, void* context,
                                size_t region, long double length) {
    if (!(length > 0) || length > DBL_MAX) return ALEA_ERR_OVERFLOW;
    const double value = (double)length;
    if (value == 0) return ALEA_ERR_OVERFLOW;
    return emit(context, region, value);
}

static size_t coordinate_bin(const alea_mg_source_mesh_t* mesh,
                             long double coordinate, int higher_on_equal) {
    size_t low = 0, high = mesh->cut_count;
    while (low < high) {
        const size_t mid = low + (high - low) / 2;
        const long double cut = mesh->cuts[mid];
        if (cut < coordinate || (higher_on_equal && cut == coordinate))
            low = mid + 1;
        else
            high = mid;
    }
    return low;
}

typedef struct {
    long double value;
    long double residual;
} mesh_offset_t;

static mesh_offset_t mesh_offset(long double origin, long double center) {
    /* Keep the low bits for cancellation in the ray position or cross product. */
    const long double value = origin - center;
    const long double center_part = origin - value;
    const long double residual = (origin - (value + center_part)) + (center_part - center);
    return (mesh_offset_t){value, residual};
}

static long double relative_coordinate(mesh_offset_t offset, long double direction, long double t) {
    return fmal(direction, t, offset.value) + offset.residual;
}

static alea_error_t split_planes(const alea_mg_source_mesh_t* mesh, size_t first,
                                 const double origin[3], const double direction[3],
                                 double start, double end, alea_mg_emit_fn emit,
                                 void* context) {
    const size_t axis = mesh->kind - ALEA_MG_MESH_X;
    const long double velocity = direction[axis];
    const mesh_offset_t offset = mesh_offset(origin[axis], mesh->center[axis]);
    const long double entry = relative_coordinate(offset, velocity, start);
    if (!isfinite(entry)) return ALEA_ERR_OVERFLOW;
    const int ascending = velocity > 0;
    size_t bin = coordinate_bin(mesh, entry, velocity >= 0);
    if (velocity == 0) return emit_length(emit, context, first + bin, (long double)end - start);

    const long double exit = relative_coordinate(offset, velocity, end);
    if (!isfinite(exit)) return ALEA_ERR_OVERFLOW;
    long double previous = entry;
    while (ascending ? bin < mesh->cut_count : bin > 0) {
        const long double cut = mesh->cuts[ascending ? bin : bin - 1];
        if (ascending ? cut >= exit : cut <= exit) break;
        const alea_error_t error = emit_length(emit, context, first + bin, (cut - previous) / velocity);
        if (error != ALEA_OK) return error;
        previous = cut;
        if (ascending) ++bin;
        else --bin;
    }
    const long double remaining = previous == entry ? (long double)end - start : (exit - previous) / velocity;
    return emit_length(emit, context, first + bin, remaining);
}

static long double difference_of_products(long double a, long double b,
                                          long double c, long double d) {
    const long double product = c * d;
    return fmal(a, b, -product) + fmal(-c, d, product);
}

static long double cross_component(mesh_offset_t a, long double b, mesh_offset_t c, long double d) {
    return difference_of_products(a.value, b, c.value, d) +
           difference_of_products(a.residual, b, c.residual, d);
}

static long double half_chord(long double radius, long double impact) {
    if (impact == 0) return radius;
    const long double square = (radius - impact) * (radius + impact);
    if (isnormal(square)) return sqrtl(square);
    return sqrtl(radius - impact) * sqrtl(radius) * sqrtl(1 + impact / radius);
}

/* Cuts at or below the impact radius have no positive-length interior. The
   remaining half chords grow monotonically with their cut radius. */
static size_t radial_entry_bin(const alea_mg_source_mesh_t* mesh, size_t low,
                               long double impact, long double entry) {
    size_t high = mesh->cut_count;
    const long double distance = fabsl(entry);
    while (low < high) {
        const size_t mid = low + (high - low) / 2;
        const long double half = half_chord(mesh->cuts[mid], impact);
        if (half < distance || (entry >= 0 && half == distance))
            low = mid + 1;
        else
            high = mid;
    }
    return low;
}

static alea_error_t split_radial(const alea_mg_source_mesh_t* mesh, size_t first,
                                 const double origin[3], const double direction[3],
                                 double start, double end, alea_mg_emit_fn emit,
                                 void* context) {
    const size_t dimensions = mesh->kind == ALEA_MG_MESH_SPHERE ? 3 : 2;
    const long double velocity[3] = {direction[0], direction[1], dimensions == 3 ? direction[2] : 0};
    const long double speed = hypotl(hypotl(velocity[0], velocity[1]), velocity[2]);
    mesh_offset_t offset[3] = {0};
    long double entry = 0, exit = 0;
    for (size_t axis = 0; axis < dimensions; ++axis) {
        offset[axis] = mesh_offset(origin[axis], mesh->center[axis]);
        if (speed == 0) continue;
        const long double unit = velocity[axis] / speed;
        entry = fmal(relative_coordinate(offset[axis], velocity[axis], start), unit, entry);
        exit = fmal(relative_coordinate(offset[axis], velocity[axis], end), unit, exit);
    }
    if (speed == 0) {
        const long double radius = hypotl(offset[0].value, offset[1].value);
        if (!isfinite(radius)) return ALEA_ERR_OVERFLOW;
        const size_t bin = coordinate_bin(mesh, radius, 1);
        return emit_length(emit, context, first + bin, (long double)end - start);
    }

    /* The perpendicular offset is invariant along the ray. Use the original
       coordinates to keep rounding in the endpoint evaluation out of it. */
    const long double cross_x = cross_component(offset[1], velocity[2], offset[2], velocity[1]);
    const long double cross_y = cross_component(offset[2], velocity[0], offset[0], velocity[2]);
    const long double cross_z = cross_component(offset[0], velocity[1], offset[1], velocity[0]);
    const long double impact = hypotl(hypotl(cross_x, cross_y), cross_z) / speed;
    if (!isfinite(entry) || !isfinite(exit) || !isfinite(impact) || exit < entry)
        return ALEA_ERR_OVERFLOW;

    const size_t inner = coordinate_bin(mesh, impact, 1);
    size_t bin = radial_entry_bin(mesh, inner, impact, entry);
    int inward = entry < 0;
    long double previous = entry;
    long double previous_radius = 0;
    for (;;) {
        if (bin == inner) inward = 0;
        if (!inward && bin == mesh->cut_count) break;
        const long double radius = mesh->cuts[inward ? bin - 1 : bin];
        const long double half = half_chord(radius, impact);
        const long double crossing = inward ? -half : half;
        if (crossing >= exit) break;

        long double distance = crossing - previous;
        if (previous_radius > 0 && (inward || previous > 0)) {
            /* Rationalize the difference of two roots on the same side of
               closest approach to retain the width of adjacent cuts. */
            const long double outer_radius = inward ? previous_radius : radius;
            const long double inner_radius = inward ? radius : previous_radius;
            const long double ratio = (1 + inner_radius / outer_radius)
                                      / (half / outer_radius + fabsl(previous) / outer_radius);
            distance = (outer_radius - inner_radius) * ratio;
        }
        const alea_error_t error = emit_length(emit, context, first + bin, distance / speed);
        if (error != ALEA_OK) return error;
        previous = crossing;
        previous_radius = radius;
        if (inward) --bin;
        else ++bin;
    }
    const long double remaining = previous_radius == 0 ? (long double)end - start : (exit - previous) / speed;
    return emit_length(emit, context, first + bin, remaining);
}

alea_error_t alea_mg_split(const alea_mg_source_mesh_t* mesh, size_t first,
                           const double origin[3], const double direction[3],
                           double start, double end, alea_mg_emit_fn emit, void* context) {
    if (!mesh || mesh->cut_count == 0)
        return emit_length(emit, context, first, (long double)end - start);
    if (mesh->cut_count > SIZE_MAX - first) return ALEA_ERR_OVERFLOW;
    if (mesh->kind >= ALEA_MG_MESH_X && mesh->kind <= ALEA_MG_MESH_Z)
        return split_planes(mesh, first, origin, direction, start, end, emit, context);
    return split_radial(mesh, first, origin, direction, start, end, emit, context);
}
