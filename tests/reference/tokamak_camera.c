// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "tokamak_camera.h"

#include <math.h>

static const double pi = 3.14159265358979323846;

typedef struct { double x, y, z; } cam_vec_t;
typedef struct { double lo, hi; } cam_interval_t;
typedef struct { double mean, m2; } cam_stats_t;

static cam_vec_t difference(cam_vec_t end, cam_vec_t start) {
    return (cam_vec_t){end.x - start.x, end.y - start.y, end.z - start.z};
}

static double norm_squared(cam_vec_t v) {
    return v.x*v.x + v.y*v.y + v.z*v.z;
}

/* SplitMix64 with a uniform variate strictly between zero and one. */
static double uniform(uint64_t* state) {
    uint64_t z = (*state += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    z ^= z >> 31;
    return ((double)(z >> 12) + 0.5) * 0x1p-52;
}

static cam_vec_t source_point(uint64_t* rng) {
    double rho, z;
    /* A uniform semicircle proposal needs the cylindrical Jacobian rho. */
    do {
        const double r = CAM_MINOR*sqrt(uniform(rng));
        const double angle = pi*uniform(rng);
        rho = CAM_MAJOR + r*cos(angle);
        z = r*sin(angle);
    } while ((CAM_MAJOR + CAM_MINOR)*uniform(rng) > rho);

    const double phi = 2*pi*uniform(rng);
    return (cam_vec_t){rho*cos(phi), rho*sin(phi), z};
}

static cam_vec_t disk_point(size_t channel, uint64_t* rng) {
    const double r = CAM_DISK*sqrt(uniform(rng));
    const double angle = 2*pi*uniform(rng);
    const double center = channel == CAM_UPPER ? CAM_OFFSET : -CAM_OFFSET;
    return (cam_vec_t){CAM_X, r*cos(angle), center + r*sin(angle)};
}

static int clip_axis(cam_interval_t* segment, double start, double delta,
                     double lo, double hi) {
    if (delta == 0.0) return start >= lo && start <= hi;

    const double a = (lo - start)/delta;
    const double b = (hi - start)/delta;
    segment->lo = fmax(segment->lo, fmin(a, b));
    segment->hi = fmin(segment->hi, fmax(a, b));
    return segment->lo < segment->hi;
}

static int inside_bore(double y, double z) {
    return y*y + z*z < CAM_BORE*CAM_BORE;
}

/* A segment is start + t*delta for t in [0,1]. Project onto the yz plane
 * and intersect its line with a bore circle centered at (0, center). */
static cam_interval_t bore_interval(cam_vec_t start, cam_vec_t delta, double center) {
    const double y = start.y, z = start.z - center;
    const double a = delta.y*delta.y + delta.z*delta.z;
    if (a == 0.0) return (cam_interval_t){0.0, inside_bore(y, z) ? 1.0 : 0.0};

    const double cross = y*delta.z - z*delta.y;
    const double radius_term = a*(CAM_BORE*CAM_BORE), cross_squared = cross*cross;
    if (cross_squared >= radius_term) return (cam_interval_t){0.0, 0.0};

    const double projection = -(y*delta.y + z*delta.z);
    const double half_chord = sqrt(radius_term - cross_squared);
    return (cam_interval_t){(projection - half_chord)/a, (projection + half_chord)/a};
}

static double overlap(cam_interval_t a, cam_interval_t b) {
    return fmax(0.0, fmin(a.hi, b.hi) - fmax(a.lo, b.lo));
}

static void segment_lengths(cam_vec_t start, cam_vec_t delta, double distance,
                            double lengths[2]) {
    lengths[0] = lengths[1] = 0.0;
    cam_interval_t box = {0.0, 1.0};
    if (!clip_axis(&box, start.x, delta.x, CAM_INNER, CAM_OUTER) ||
        !clip_axis(&box, start.y, delta.y, -CAM_Y, CAM_Y) ||
        !clip_axis(&box, start.z, delta.z, -CAM_Z, CAM_Z)) return;

    const cam_interval_t upper = bore_interval(start, delta, CAM_OFFSET);
    const cam_interval_t lower = bore_interval(start, delta, -CAM_OFFSET);
    const double faces[] = {CAM_INNER, CAM_JOINT, CAM_OUTER};
    for (size_t m = 0; m < 2; ++m) {
        /* A segment lying in the joint plane belongs to the outer box. */
        if (m == 0 && delta.x == 0.0 && start.x == CAM_JOINT) continue;
        cam_interval_t slab = box;
        if (!clip_axis(&slab, start.x, delta.x, faces[m], faces[m + 1])) continue;
        const double solid = slab.hi - slab.lo - overlap(slab, upper) - overlap(slab, lower);
        lengths[m] = distance*fmax(0.0, solid);
    }
}

/* Private entry point for the unit test of the analytic intersections. */
void cam_reference_segment_lengths(const double start[3], const double end[3], double lengths[2]);

void cam_reference_segment_lengths(const double start[3], const double end[3], double lengths[2]) {
    const cam_vec_t a = {start[0], start[1], start[2]};
    const cam_vec_t b = {end[0], end[1], end[2]};
    const cam_vec_t delta = difference(b, a);
    segment_lengths(a, delta, sqrt(norm_squared(delta)), lengths);
}

static double optical_depth(const double lengths[2], size_t bin) {
    return lengths[0]*cam_data[0].total[bin] + lengths[1]*cam_data[1].total[bin];
}

static double direct_score(cam_vec_t source, cam_vec_t disk) {
    const cam_vec_t delta = difference(disk, source);
    const double r2 = norm_squared(delta);
    const double r = sqrt(r2);
    const double cosine = delta.x/r;
    if (cosine < CAM_MU || r > CAM_FLIGHT) return 0.0;

    double lengths[2];
    segment_lengths(source, delta, r, lengths);
    const double area = pi*CAM_DISK*CAM_DISK;
    return area*cosine/(4*pi*r2)*exp(-optical_depth(lengths, CAM_FAST));
}

static void secondary_scores(cam_vec_t source, cam_vec_t disk, uint64_t* rng,
                             double scores[CAM_BINS]) {
    const double cosine = CAM_MU + (1 - CAM_MU)*uniform(rng);
    const double azimuth = 2*pi*uniform(rng);
    const double sine = sqrt((1 - cosine)*(1 + cosine));
    const cam_vec_t backward = {-cosine, sine*cos(azimuth), sine*sin(azimuth)};

    const double lo = (CAM_X - CAM_OUTER)/cosine;
    const double hi = fmin(CAM_FLIGHT, (CAM_X - CAM_INNER)/cosine);
    if (lo >= hi) return;
    const double s = lo + (hi - lo)*uniform(rng);
    const cam_vec_t collision = {disk.x + s*backward.x, disk.y + s*backward.y,
                                  disk.z + s*backward.z};
    if (fabs(collision.y) > CAM_Y || fabs(collision.z) > CAM_Z ||
        inside_bore(collision.y, collision.z - CAM_OFFSET) ||
        inside_bore(collision.y, collision.z + CAM_OFFSET)) return;

    const size_t material = collision.x < CAM_JOINT ? 0 : 1;
    const cam_vec_t incident = difference(collision, source);
    const double d2 = norm_squared(incident);
    double in_lengths[2], out_lengths[2];
    segment_lengths(source, incident, sqrt(d2), in_lengths);
    segment_lengths(disk, difference(collision, disk), s, out_lengths);

    /* Each history samples the normalized source volume once. The incident
     * scalar flux kernel is integrated over all incoming directions. The
     * backward ray samples disk area, cone solid angle, and distance. */
    const double flux = exp(-optical_depth(in_lengths, CAM_FAST))/(4*pi*d2);
    const double area = pi*CAM_DISK*CAM_DISK;
    const double cone = 2*pi*(1 - CAM_MU);
    const double weight = flux*(hi - lo)*area*cosine*cone/(4*pi);
    scores[CAM_SLOW] = weight*cam_data[material].slow*exp(-optical_depth(out_lengths, CAM_SLOW));
    scores[CAM_GAMMA] = weight*cam_data[material].gamma*exp(-optical_depth(out_lengths, CAM_GAMMA));
}

int cam_reference(size_t histories, uint64_t seed, cam_reference_t* result) {
    if (!histories || !result) return -1;

    uint64_t rng = seed;
    cam_stats_t stats[CAM_CHANNELS][CAM_BINS] = {0};
    for (size_t h = 0; h < histories; ++h) {
        const cam_vec_t source = source_point(&rng);
        for (size_t channel = 0; channel < CAM_CHANNELS; ++channel) {
            const cam_vec_t disk = disk_point(channel, &rng);
            double scores[CAM_BINS] = {0};
            scores[CAM_FAST] = direct_score(source, disk);
            secondary_scores(source, disk, &rng, scores);
            for (size_t bin = 0; bin < CAM_BINS; ++bin) {
                cam_stats_t* value = &stats[channel][bin];
                const double change = scores[bin] - value->mean;
                value->mean += change/(h + 1);
                value->m2 += change*(scores[bin] - value->mean);
            }
        }
    }

    for (size_t channel = 0; channel < CAM_CHANNELS; ++channel) {
        for (size_t bin = 0; bin < CAM_BINS; ++bin) {
            const cam_stats_t value = stats[channel][bin];
            result->bin[channel][bin] = (cam_estimate_t){
                value.mean, histories > 1 ? sqrt(value.m2/(histories - 1)/histories) : NAN
            };
        }
    }
    return 0;
}
