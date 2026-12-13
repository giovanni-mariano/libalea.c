// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "nuclear_internal.h"
#include <math.h>

enum { ELASTIC_MAX_ORDER = 32 };

typedef struct {
    long double energy;
    long double offset;
    long double twice_cm_speed;
    long double energy_span;
    const double* bounds;
    size_t groups;
    size_t order;
    double weight;
    double* row;
} elastic_projection_t;

/* Positive nodes and weights of the 32-point Gauss-Legendre rule. */
static const double gauss_rule[][2] = {
    {0.048307665687738316, 0.096540088514727801},
    {0.14447196158279649,  0.095638720079274859},
    {0.23928736225213707,  0.093844399080804566},
    {0.33186860228212765,  0.091173878695763885},
    {0.42135127613063535,  0.087652093004403811},
    {0.50689990893222939,  0.083311924226946755},
    {0.58771575724076233,  0.078193895787070306},
    {0.66304426693021520,  0.072345794108848506},
    {0.73218211874028968,  0.065822222776361847},
    {0.79448379596794241,  0.058684093478535547},
    {0.84936761373256997,  0.050998059262376176},
    {0.89632115576605212,  0.042835898022226681},
    {0.93490607593773969,  0.034273862913021433},
    {0.96476225558750643,  0.025392065309262059},
    {0.98561151154526834,  0.016274394730905671},
    {0.99726386184948156,  0.007018610009470097},
};

/* x = (1 + mu_cm)/2. The outgoing energy ratio is affine in x. Use
 * the backward endpoint near zero energy and the forward endpoint near E. */
static long double energy_ratio(const elastic_projection_t* p, long double x) {
    return x < 0.5L ? p->offset * p->offset + p->energy_span * x
                    : 1.0L - p->energy_span * (1.0L - x);
}

static long double edge_coordinate(const elastic_projection_t* p, double edge) {
    if (edge >= p->energy) return 1.0L;
    long double loss = (p->energy - edge) / p->energy;
    if (loss < 0.5L) return 1.0L - loss / p->energy_span;
    return (edge / p->energy - p->offset * p->offset) / p->energy_span;
}

/* Groups include their lower edge. The highest group also includes its
 * upper edge, which the caller checks when scoring atoms. */
static size_t outgoing_group(const elastic_projection_t* p, double energy) {
    size_t lo = 0, hi = p->groups;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (p->bounds[mid + 1] > energy) lo = mid + 1;
        else hi = mid;
    }
    return lo;
}

static void add_higher_moments(size_t order, double mu, double weight,
                               double* moments) {
    if (order == 0) return;
    double previous = 1.0, current = mu;
    moments[1] += weight * current;
    for (size_t l = 2; l <= order; l++) {
        double next = ((2.0 * l - 1.0) * mu * current -
                       (l - 1.0) * previous) / l;
        moments[l] += weight * next;
        previous = current;
        current = next;
    }
}

static void add_atom(const elastic_projection_t* p, long double x, double mass) {
    long double ratio = energy_ratio(p, x);
    double energy = (double)(p->energy * ratio);
    if (energy > p->bounds[0]) return;
    size_t group = outgoing_group(p, energy);
    if (group == p->groups) return;

    /* A stopped neutron has no scattering direction. Use the same forward
     * fallback as the stationary-target collision sampler. */
    double mu = ratio == 0.0L ? 1.0 :
        (double)((p->offset + p->twice_cm_speed * x) / sqrtl(ratio));
    double moments[ELASTIC_MAX_ORDER + 1] = {p->weight * mass};
    add_higher_moments(p->order, fmax(-1.0, fmin(1.0, mu)),
                       moments[0], moments);
    for (size_t l = 0; l <= p->order; l++)
        p->row[l * p->groups + group] += moments[l];
}

/* Integrate a portion of one angular bin in one outgoing group. Density
 * endpoints refer to the normalized bin coordinate, whose mean density
 * over the full bin is one. */
static void integrate_span(const elastic_projection_t* p, size_t group,
                           long double lo, long double hi, double scaled_mass,
                           double density_lo, double density_hi) {
    p->row[group] += scaled_mass * (0.5 * (density_lo + density_hi));
    if (p->order == 0) return;

    double speed_lo = (double)sqrtl(energy_ratio(p, lo));
    double speed_hi = (double)sqrtl(energy_ratio(p, hi));
    double speed_sum = speed_lo + speed_hi;
    double speed_width = (double)(p->energy_span * (hi - lo) / speed_sum);
    double moments[ELASTIC_MAX_ORDER + 1] = {0.0};

    /* Integrate in outgoing speed. For hydrogen mu_lab is the speed ratio,
     * making the transformed integrand polynomial. Otherwise keep each
     * panel's speed ratio <= 2 to resolve the inverse-speed term near A=1. */
    double panel_start = 0.0;
    while (panel_start < 1.0) {
        double panel_end = p->offset == 0.0L ? 1.0 :
            fmin(1.0, 2.0 * panel_start + speed_lo / speed_width);
        double half = 0.5 * (panel_end - panel_start);
        double center = panel_start + half;
        for (size_t i = 0; i < sizeof(gauss_rule) / sizeof(gauss_rule[0]); i++) {
            for (int sign = -1; sign <= 1; sign += 2) {
                double f = center + sign * half * gauss_rule[i][0];
                double speed = speed_lo + f * speed_width;
                /* The CM coordinate is affine in speed squared. Factoring
                 * differences of squares gives the fraction and Jacobian. */
                double angular_f = f * (speed + speed_lo) / speed_sum;
                double density = density_lo + angular_f * (density_hi - density_lo);
                double x = (double)lo + angular_f * (double)(hi - lo);
                double mu = p->offset == 0.0L ? speed :
                    ((double)p->offset + (double)p->twice_cm_speed * x) / speed;
                double w = half * gauss_rule[i][1] * (2.0 * speed / speed_sum) * density;
                add_higher_moments(p->order, fmax(-1.0, fmin(1.0, mu)), w, moments);
            }
        }
        panel_start = panel_end;
    }
    for (size_t l = 1; l <= p->order; l++)
        p->row[l * p->groups + group] += scaled_mass * moments[l];
}

static void add_bin(const elastic_projection_t* p, double mu_lo, double mu_hi,
                    double mass, double skew) {
    if (mass == 0.0) return;
    long double a = 0.5L * (1.0L + mu_lo);
    long double b = 0.5L * (1.0L + mu_hi);
    if (b <= a) {
        add_atom(p, b, mass);
        return;
    }

    /* Locate the upper end once, then visit only groups crossed by this bin. */
    long double width = b - a;
    size_t group = outgoing_group(p, (double)(p->energy * energy_ratio(p, b)));
    long double hi = fminl(b, edge_coordinate(p, p->bounds[group]));
    for (; group < p->groups && hi > a; group++) {
        long double edge = edge_coordinate(p, p->bounds[group + 1]);
        long double lo = fmaxl(a, edge);
        if (lo < hi) {
            double density_lo = 1.0 + skew * (2.0 * (double)((lo - a) / width) - 1.0);
            double density_hi = 1.0 + skew * (2.0 * (double)((hi - a) / width) - 1.0);
            double scaled_mass = p->weight * mass * (double)((hi - lo) / width);
            integrate_span(p, group, lo, hi, scaled_mass, density_lo, density_hi);
        }
        hi = fminl(hi, edge);
    }
}

alea_error_t alea_nuc_elastic_project(const alea_nuc_angular_point_t* point,
    double awr, double energy, const double* bounds, size_t groups,
    size_t order, double weight, double* row) {
    if (weight == 0.0 || groups == 0) return ALEA_OK;

    long double denominator = 1.0L + awr;
    long double cm_speed = awr / denominator;
    elastic_projection_t projection = {
        .energy = energy,
        .offset = (1.0L - awr) / denominator,
        .twice_cm_speed = 2.0L * cm_speed,
        .energy_span = 4.0L * cm_speed / denominator,
        .bounds = bounds,
        .groups = groups,
        .order = order,
        .weight = weight,
        .row = row,
    };

    if (!point || point->type == ALEA_NUC_ANG_ISOTROPIC) {
        add_bin(&projection, -1.0, 1.0, 1.0, 0.0);
    } else if (point->type == ALEA_NUC_ANG_EQUIPROBABLE) {
        for (int i = 0; i < point->n_cosines - 1; i++)
            add_bin(&projection, point->cosine[i], point->cosine[i + 1], 1.0 / 32.0, 0.0);
    } else {
        double cumulative = 0.0;
        for (int i = 0; i < point->n_cosines - 1; i++) {
            /* The CDF sets bin probabilities. The PDF sets the shape
             * within each bin, including when ACE rounding affects its area. */
            double next = i + 2 == point->n_cosines ? 1.0 :
                fmin(1.0, fmax(0.0, point->cdf[i + 1]));
            double skew = 0.0;
            if (point->interpolation == 2) {
                double scale = fmax(point->pdf[i], point->pdf[i + 1]);
                if (scale > 0.0) {
                    double left = point->pdf[i] / scale;
                    double right = point->pdf[i + 1] / scale;
                    skew = (right - left) / (right + left);
                }
            }
            add_bin(&projection, point->cosine[i], point->cosine[i + 1],
                    next - cumulative, skew);
            cumulative = next;
        }
    }
    return ALEA_OK;
}
