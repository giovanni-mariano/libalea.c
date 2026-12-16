// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "mg_sphere.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>

static const long double mg_sphere_pi = 3.1415926535897932384626433832795L;

typedef struct { long double x, y, z; } mg_sphere_vec_t;
typedef struct { long double mean, m2; } mg_sphere_stats_t;
typedef struct {
    long double source_cdf, outgoing, track;
    mg_sphere_stats_t stats;
} mg_sphere_bin_t;

static long double mg_sphere_dot(mg_sphere_vec_t a, mg_sphere_vec_t b) {
    return a.x*b.x + a.y*b.y + a.z*b.z;
}

static mg_sphere_vec_t mg_sphere_cross(mg_sphere_vec_t a, mg_sphere_vec_t b) {
    return (mg_sphere_vec_t){a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z,
                             a.x*b.y - a.y*b.x};
}

static mg_sphere_vec_t mg_sphere_move(mg_sphere_vec_t pos, long double t,
                                      mg_sphere_vec_t dir) {
    return (mg_sphere_vec_t){pos.x + t*dir.x, pos.y + t*dir.y, pos.z + t*dir.z};
}

static mg_sphere_vec_t mg_sphere_unit(mg_sphere_vec_t a) {
    return mg_sphere_move((mg_sphere_vec_t){0}, 1.0L/sqrtl(mg_sphere_dot(a, a)), a);
}

/* SplitMix64, with a uniform variate strictly between zero and one. */
static double mg_sphere_uniform(uint64_t* state) {
    uint64_t z = (*state += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    z ^= z >> 31;
    return ((double)(z >> 12) + 0.5) / 4503599627370496.0;
}

static mg_sphere_vec_t mg_sphere_polar(double mu, uint64_t* rng) {
    const double phi = (double)(2*mg_sphere_pi) * mg_sphere_uniform(rng);
    const long double sin_theta = sqrtl((1.0L - mu)*(1.0L + mu));
    return mg_sphere_unit((mg_sphere_vec_t){sin_theta*cos(phi), sin_theta*sin(phi), mu});
}

static mg_sphere_vec_t mg_sphere_scatter(mg_sphere_vec_t dir, double slope,
                                         uint64_t* rng) {
    if (slope == 0.0) return mg_sphere_polar(2*mg_sphere_uniform(rng) - 1, rng);

    double mu;
    do {
        mu = 2*mg_sphere_uniform(rng) - 1;
    } while (mg_sphere_uniform(rng)*(1 + fabs(slope)) > 1 + slope*mu);

    const mg_sphere_vec_t local = mg_sphere_polar(mu, rng);
    const mg_sphere_vec_t axis = fabsl(dir.z) < 0.9L ? (mg_sphere_vec_t){0, 0, 1}
                                                    : (mg_sphere_vec_t){1, 0, 0};
    const mg_sphere_vec_t u = mg_sphere_unit(mg_sphere_cross(axis, dir));
    const mg_sphere_vec_t v = mg_sphere_cross(dir, u);
    return mg_sphere_unit(mg_sphere_move(mg_sphere_move(
        mg_sphere_move((mg_sphere_vec_t){0}, local.z, dir), local.x, u), local.y, v));
}

static long double mg_sphere_inner(const mg_sphere_problem_t* p, size_t shell) {
    return shell ? p->radii[shell - 1] : 0.0L;
}

static long double mg_sphere_volume(const mg_sphere_problem_t* p, size_t shell) {
    const long double lo = mg_sphere_inner(p, shell), hi = p->radii[shell];
    return (4*mg_sphere_pi/3)*(hi - lo)*(hi*hi + hi*lo + lo*lo);
}

static alea_error_t mg_sphere_prepare(const mg_sphere_problem_t* p,
                                      mg_sphere_bin_t* bins, long double* strength) {
    const size_t groups = p->groups;
    for (size_t g = 0; g < groups; ++g) {
        if (!isfinite(p->response[g]) || p->response[g] < 0.0) return ALEA_ERR_INVALID_ARG;
    }
    for (size_t s = 0; s < p->shells; ++s) {
        if (!isfinite(p->radii[s]) || p->radii[s] <= mg_sphere_inner(p, s))
            return ALEA_ERR_INVALID_ARG;
        const long double volume = mg_sphere_volume(p, s);
        if (!isfinite(volume) || volume <= 0.0L) return ALEA_ERR_INVALID_ARG;

        const alea_mg_material_t* m = &p->materials[s];
        if ((m->total == NULL) != (m->transfer == NULL)) return ALEA_ERR_INVALID_ARG;
        for (size_t g = 0; g < groups; ++g) {
            const size_t i = s*groups + g;
            const double density = p->source[i];
            if (!isfinite(density) || density < 0.0) return ALEA_ERR_INVALID_ARG;
            *strength += volume*density;
            bins[i].source_cdf = *strength;
            if (!m->total) continue;

            const double total = m->total[g];
            if (!isfinite(total) || total < 0.0) return ALEA_ERR_INVALID_ARG;
            for (size_t out = 0; out < groups; ++out) {
                const size_t j = g*groups + out;
                const double p0 = m->transfer[j];
                if (!isfinite(p0) || p0 < 0.0) return ALEA_ERR_INVALID_ARG;
                if (p->order) {
                    const double p1 = m->transfer[groups*groups + j];
                    if (!isfinite(p1) || fma(3.0, fabs(p1), -p0) > 0.0)
                        return ALEA_ERR_INVALID_ARG;
                }
                bins[i].outgoing += p0;
            }
            if (!isfinite(bins[i].outgoing) || (total == 0.0 && bins[i].outgoing > 0.0L))
                return ALEA_ERR_INVALID_ARG;
        }
    }
    return isfinite(*strength) ? ALEA_OK : ALEA_ERR_OVERFLOW;
}

static long double mg_sphere_chord_half(long double radius, long double impact) {
    return sqrtl(fmaxl(0.0L, (radius - impact)*(radius + impact)));
}

/* Use one ray origin per flight. Cross a shell at its exact ray parameter
 * and carry the unspent optical depth through the interface. */
static long double mg_sphere_flight(const mg_sphere_problem_t* p, mg_sphere_bin_t* bins,
                                    mg_sphere_vec_t pos, mg_sphere_vec_t dir, size_t group,
                                    size_t* shell, long double weight, long double depth) {
    const long double closest = -mg_sphere_dot(pos, dir);
    const mg_sphere_vec_t cross = mg_sphere_cross(pos, dir);
    const long double impact = sqrtl(mg_sphere_dot(cross, cross));
    long double start = 0.0L;
    for (;;) {
        size_t next = *shell + 1;
        long double end = closest + mg_sphere_chord_half(p->radii[*shell], impact);
        const long double inner = mg_sphere_inner(p, *shell);
        if (start < closest && impact < inner) {
            end = closest - mg_sphere_chord_half(inner, impact);
            next = *shell - 1;
        }
        const double* total = p->materials[*shell].total;
        const double sigma = total ? total[group] : 0.0;
        const long double length = fmaxl(0.0L, end - start);
        const long double optical = sigma*length;
        mg_sphere_bin_t* bin = &bins[*shell*p->groups + group];
        if (depth < optical) {
            const long double traveled = depth/sigma;
            bin->track += weight*traveled;
            return start + traveled;
        }
        bin->track += weight*length;
        if (next == p->shells) return INFINITY;
        depth -= optical;
        start = fmaxl(start, end);
        *shell = next;
    }
}

static int mg_sphere_hit(const mg_sphere_problem_t* p, mg_sphere_vec_t normal,
                          mg_sphere_vec_t pos, mg_sphere_vec_t dir, long double flight) {
    const long double cosine = -mg_sphere_dot(dir, normal);
    if (cosine <= 0.0L || cosine < p->aperture.mu_min) return 0;

    const double* center = p->aperture.center;
    const mg_sphere_vec_t offset = {pos.x - center[0], pos.y - center[1], pos.z - center[2]};
    const long double distance = mg_sphere_dot(offset, normal)/cosine;
    if (distance <= 0.0L || distance > flight || distance > p->max_distance) return 0;

    const mg_sphere_vec_t point = mg_sphere_move(offset, distance, dir);
    const long double radius = p->aperture.radius;
    return mg_sphere_dot(point, point) <= radius*radius;
}

static long double mg_sphere_draw(long double sum, uint64_t* rng) {
    const long double draw = sum*mg_sphere_uniform(rng);
    return draw < sum ? draw : nextafterl(sum, 0.0L);
}

static alea_error_t mg_sphere_history(const mg_sphere_problem_t* p, mg_sphere_bin_t* bins,
                                      long double strength, mg_sphere_vec_t normal,
                                      uint64_t* rng, long double counts[2]) {
    const long double birth = mg_sphere_draw(strength, rng);
    size_t lo = 0, hi = p->shells*p->groups;
    while (lo < hi) {
        const size_t mid = lo + (hi - lo)/2;
        if (birth < bins[mid].source_cdf) hi = mid;
        else lo = mid + 1;
    }
    const size_t groups = p->groups;
    size_t shell = lo/groups, group = lo%groups;
    const long double outer = p->radii[shell], ratio = mg_sphere_inner(p, shell)/outer;
    const long double u = mg_sphere_uniform(rng);
    const long double r = outer*cbrtl(u + (1.0L - u)*ratio*ratio*ratio);
    mg_sphere_vec_t pos = mg_sphere_move((mg_sphere_vec_t){0}, r,
        mg_sphere_polar(2*mg_sphere_uniform(rng) - 1, rng));
    mg_sphere_vec_t dir = mg_sphere_polar(2*mg_sphere_uniform(rng) - 1, rng);
    long double weight = 1.0L;
    size_t collisions = 0;

    for (;;) {
        const long double distance = mg_sphere_flight(p, bins, pos, dir, group, &shell,
            weight, -log(mg_sphere_uniform(rng)));
        /* Following escape the ray can still cross a disk in exterior vacuum. */
        if (mg_sphere_hit(p, normal, pos, dir, distance))
            counts[collisions > 0] += weight*p->response[group];
        /* In binary64 x87 emulation LDBL_MAX can round to infinity, so
         * check the escape sentinel explicitly. */
        if (distance == INFINITY || !isfinite(distance)) return ALEA_OK;
        if (collisions == p->max_collisions) return ALEA_ERR_INVALID_STATE;
        ++collisions;

        const long double outgoing = bins[shell*groups + group].outgoing;
        if (outgoing == 0.0L) return ALEA_OK;
        const alea_mg_material_t* m = &p->materials[shell];
        weight *= outgoing/m->total[group];
        if (!isfinite(weight)) return ALEA_ERR_OVERFLOW;

        const long double pick = mg_sphere_draw(outgoing, rng);
        const size_t row = group*groups;
        long double cumulative = 0.0L;
        for (group = 0; group < groups; ++group) {
            cumulative += m->transfer[row + group];
            if (pick < cumulative) break;
        }
        const size_t j = row + group;
        const double slope = p->order ? 3*(m->transfer[groups*groups + j]/m->transfer[j]) : 0.0;
        pos = mg_sphere_move(pos, distance, dir);
        dir = mg_sphere_scatter(dir, slope, rng);
    }
}

static void mg_sphere_update(mg_sphere_stats_t* stats, size_t n, long double value) {
    const long double delta = value - stats->mean;
    stats->mean += delta/n;
    stats->m2 += delta*(value - stats->mean);
}

static alea_error_t mg_sphere_estimate(mg_sphere_stats_t stats, size_t n,
                                      long double scale, mg_estimate_t* estimate) {
    const long double mean = stats.mean*scale;
    const long double stderr_mean = n > 1 ? sqrtl((stats.m2/(n - 1))/n)*scale : NAN;
    if (!isfinite(mean) || mean > DBL_MAX ||
        (n > 1 && (!isfinite(stderr_mean) || stderr_mean > DBL_MAX))) return ALEA_ERR_OVERFLOW;
    *estimate = (mg_estimate_t){(double)mean, (double)stderr_mean};
    return ALEA_OK;
}

alea_error_t mg_sphere_run(const mg_sphere_problem_t* p, mg_estimate_t* flux, mg_rates_t* rates) {
    if (!p || !flux || !rates || !p->radii || !p->materials || !p->source || !p->response)
        return ALEA_ERR_NULL_ARG;
    if (!p->shells || !p->groups || !p->histories || p->order > 1 ||
        p->shells > SIZE_MAX/sizeof(mg_sphere_bin_t)/p->groups ||
        p->groups > SIZE_MAX/sizeof(double)/(p->order + 1)/p->groups ||
        !isfinite(p->max_distance) || p->max_distance <= 0.0) return ALEA_ERR_INVALID_ARG;

    const alea_aperture_t* a = &p->aperture;
    if (!isfinite(a->radius) || a->radius <= 0.0 ||
        !isfinite(a->mu_min) || a->mu_min < 0.0 || a->mu_min >= 1.0) return ALEA_ERR_INVALID_ARG;
    double normal_scale = 0.0;
    for (size_t k = 0; k < 3; ++k) {
        if (!isfinite(a->center[k]) || !isfinite(a->normal[k])) return ALEA_ERR_INVALID_ARG;
        normal_scale = fmax(normal_scale, fabs(a->normal[k]));
    }
    if (normal_scale == 0.0) return ALEA_ERR_INVALID_ARG;
    const mg_sphere_vec_t normal = mg_sphere_unit((mg_sphere_vec_t){
        (long double)a->normal[0]/normal_scale, (long double)a->normal[1]/normal_scale,
        (long double)a->normal[2]/normal_scale});

    const size_t count = p->shells*p->groups;
    mg_sphere_bin_t* bins = calloc(count, sizeof(*bins));
    if (!bins) return ALEA_ERR_OUT_OF_MEMORY;
    long double strength = 0.0L;
    alea_error_t err = mg_sphere_prepare(p, bins, &strength);
    mg_sphere_stats_t stats[3] = {{0}};
    uint64_t rng = p->seed;
    if (strength > 0.0L) {
        for (size_t h = 0; err == ALEA_OK && h < p->histories; ++h) {
            long double scores[2] = {0};
            err = mg_sphere_history(p, bins, strength, normal, &rng, scores);
            mg_sphere_update(&stats[0], h + 1, scores[0]);
            mg_sphere_update(&stats[1], h + 1, scores[1]);
            mg_sphere_update(&stats[2], h + 1, scores[0] + scores[1]);
            for (size_t i = 0; i < count; ++i) {
                mg_sphere_update(&bins[i].stats, h + 1, bins[i].track);
                bins[i].track = 0.0L;
            }
        }
    }

    mg_estimate_t* components[] = {&rates->direct, &rates->collided, &rates->total};
    for (size_t i = 0; err == ALEA_OK && i < 3; ++i)
        err = mg_sphere_estimate(stats[i], p->histories, strength, components[i]);
    for (size_t s = 0; err == ALEA_OK && s < p->shells; ++s) {
        const long double scale = strength/mg_sphere_volume(p, s);
        for (size_t g = 0; err == ALEA_OK && g < p->groups; ++g) {
            const size_t i = s*p->groups + g;
            err = mg_sphere_estimate(bins[i].stats, p->histories, scale, &flux[i]);
        }
    }
    free(bins);
    return err;
}
