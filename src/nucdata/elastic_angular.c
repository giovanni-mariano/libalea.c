// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "nuclear_internal.h"
#include <float.h>
#include <math.h>

enum { ANGULAR_MAX_ORDER = 32 };

typedef struct {
    long double energy;
    long double offset;
    long double twice_cm_speed;
    long double energy_span;
    long double major_speed;
    long double minor_speed;
    long double cross_term;
    bool level;
    bool lab;
    size_t fixed_group;
    const double* bounds;
    size_t groups;
    size_t order;
    double weight;
    double* row;
} angular_projection_t;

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
static long double energy_ratio(const angular_projection_t* p, long double x) {
    return x < 0.5L ? p->offset * p->offset + p->energy_span * x
                    : 1.0L - p->energy_span * (1.0L - x);
}

/* Subtract the edge first, then add the larger correction first so that a
 * cancellation cannot hide the smaller correction. For comparable speeds
 * near mu = -1, use the squared backward speed instead. */
static long double level_energy_difference(const angular_projection_t* p,
                                           double edge, double mu) {
    if (mu < -0.5 && p->minor_speed >= 0.5L * p->major_speed) {
        long double backward = p->major_speed - p->minor_speed;
        return fmal(p->cross_term, 1.0L + mu, fmal(backward, backward, -edge));
    }
    long double difference = fmal(p->major_speed, p->major_speed, -edge);
    if (fabsl(p->cross_term * mu) < p->minor_speed * p->minor_speed) {
        difference = fmal(p->minor_speed, p->minor_speed, difference);
        return fmal(p->cross_term, mu, difference);
    }
    difference = fmal(p->cross_term, mu, difference);
    return fmal(p->minor_speed, p->minor_speed, difference);
}

/* Add a term to a floating-point expansion, retaining each sum's rounding
 * error in order of increasing magnitude. Its last term determines the sign. */
static void add_energy_term(long double* terms, size_t* count, long double term) {
    size_t kept = 0;
    for (size_t i = 0; i < *count; i++) {
        long double sum = term + terms[i];
        long double part = sum - term;
        long double error = (term - (sum - part)) + (terms[i] - part);
        if (error != 0.0L) terms[kept++] = error;
        term = sum;
    }
    terms[kept++] = term;
    *count = kept;
}

static void add_energy_product(long double* terms, size_t* count,
                               long double a, long double b) {
    long double product = a * b;
    add_energy_term(terms, count, fmal(a, b, -product));
    add_energy_term(terms, count, product);
}

static long double compare_level_energy(const angular_projection_t* p,
                                       double edge, double mu) {
    long double delta = level_energy_difference(p, edge, mu);
    if (p->cross_term == 0.0L ||
        fabsl(delta) > 8.0L * LDBL_EPSILON * fmaxl(p->energy, edge)) return delta;

    /* A close comparison needs the residuals of the two squares, the two
     * parts of the rounded cross term times mu, and the edge itself. */
    long double terms[9] = {-edge};
    size_t count = 1;
    long double cross_error = fmal(2.0L * p->major_speed, p->minor_speed, -p->cross_term);
    add_energy_product(terms, &count, p->major_speed, p->major_speed);
    add_energy_product(terms, &count, p->minor_speed, p->minor_speed);
    add_energy_product(terms, &count, p->cross_term, mu);
    add_energy_product(terms, &count, cross_error, mu);
    return terms[count - 1];
}

static long double edge_coordinate(const angular_projection_t* p, double edge) {
    if (p->level) {
        if (edge < 0.5L * p->energy && p->minor_speed >= 0.5L * p->major_speed)
            return -level_energy_difference(p, edge, -1.0) / (2.0L * p->cross_term);
        return 0.5L - level_energy_difference(p, edge, 0.0) / (2.0L * p->cross_term);
    }
    if (edge >= p->energy) return 1.0L;
    long double loss = (p->energy - edge) / p->energy;
    if (loss < 0.5L) return 1.0L - loss / p->energy_span;
    return (edge / p->energy - p->offset * p->offset) / p->energy_span;
}

/* Groups include their lower edge and the highest group includes its upper
 * edge. Continuous bins can start above the highest edge and be clipped. */
static size_t outgoing_group(const angular_projection_t* p, double mu, long double x,
                             bool atom) {
    double energy = p->level ? 0.0 : (double)(p->energy * energy_ratio(p, x));
    if (atom && (p->level ? compare_level_energy(p, p->bounds[0], mu) > 0.0L
                          : energy > p->bounds[0])) return p->groups;
    size_t lo = 0, hi = p->groups;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        bool below = p->level ? compare_level_energy(p, p->bounds[mid + 1], mu) < 0.0L
                              : energy < p->bounds[mid + 1];
        if (below) lo = mid + 1;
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

static void add_atom(const angular_projection_t* p, double mu, long double x, double mass) {
    size_t group = outgoing_group(p, mu, x, true);
    if (group == p->groups) return;

    /* A stopped neutron has no scattering direction. Use the same forward
     * fallback as the stationary-target collision sampler. */
    long double ratio = energy_ratio(p, x);
    mu = ratio == 0.0L ? 1.0 :
         (double)((p->offset + p->twice_cm_speed * x) / sqrtl(ratio));
    double moments[ANGULAR_MAX_ORDER + 1] = {p->weight * mass};
    add_higher_moments(p->order, fmax(-1.0, fmin(1.0, mu)),
                       moments[0], moments);
    for (size_t l = 0; l <= p->order; l++)
        p->row[l * p->groups + group] += moments[l];
}

/* Integrate a portion of one angular bin in one outgoing group. Density
 * endpoints refer to the normalized bin coordinate, whose mean density
 * over the full bin is one. */
static void integrate_span(const angular_projection_t* p, size_t group,
                           long double lo, long double hi, double scaled_mass,
                           double density_lo, double density_hi) {
    p->row[group] += scaled_mass * (0.5 * (density_lo + density_hi));
    if (p->order == 0) return;

    double speed_lo = (double)sqrtl(energy_ratio(p, lo));
    double speed_hi = (double)sqrtl(energy_ratio(p, hi));
    double speed_sum = speed_lo + speed_hi;
    double speed_width = (double)(p->energy_span * (hi - lo) / speed_sum);
    double moments[ANGULAR_MAX_ORDER + 1] = {0.0};

    /* Integrate in outgoing speed. For equal CM and translation speeds,
     * mu_lab is the speed ratio and the transformed integrand is polynomial.
     * Otherwise keep each panel's speed ratio <= 2 to resolve the inverse-speed term. */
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

static void add_lab_bin(const angular_projection_t* p, double mu_lo, double mu_hi,
                        double mass, double skew) {
    double moments[ANGULAR_MAX_ORDER + 1] = {1.0};
    if (p->order > 0 && mu_lo == mu_hi) {
        add_higher_moments(p->order, mu_hi, 1.0, moments);
    } else if (p->order > 0) {
        for (size_t i = 0; i < sizeof(gauss_rule) / sizeof(gauss_rule[0]); i++) {
            for (int sign = -1; sign <= 1; sign += 2) {
                double node = sign * gauss_rule[i][0];
                double mu = mu_lo + 0.5 * (1.0 + node) * (mu_hi - mu_lo);
                double w = 0.5 * gauss_rule[i][1] * (1.0 + skew * node);
                add_higher_moments(p->order, mu, w, moments);
            }
        }
    }
    double scaled_mass = p->weight * mass;
    for (size_t l = 0; l <= p->order; l++)
        p->row[l * p->groups + p->fixed_group] += scaled_mass * moments[l];
}

static void add_bin(const angular_projection_t* p, double mu_lo, double mu_hi,
                    double mass, double skew) {
    if (mass == 0.0) return;
    if (p->lab) {
        add_lab_bin(p, mu_lo, mu_hi, mass, skew);
        return;
    }
    long double a = 0.5L * (1.0L + mu_lo);
    long double b = 0.5L * (1.0L + mu_hi);
    if (b <= a) {
        add_atom(p, mu_hi, b, mass);
        return;
    }

    /* Locate the upper end once, then visit only groups crossed by this bin. */
    long double width = b - a;
    size_t group = outgoing_group(p, mu_hi, b, false);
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

static void project_angular_law(const alea_nuc_angular_point_t* point,
                                const angular_projection_t* p) {
    if (!point || point->type == ALEA_NUC_ANG_ISOTROPIC) {
        add_bin(p, -1.0, 1.0, 1.0, 0.0);
    } else if (point->type == ALEA_NUC_ANG_EQUIPROBABLE) {
        for (int i = 0; i < point->n_cosines - 1; i++)
            add_bin(p, point->cosine[i], point->cosine[i + 1], 1.0 / 32.0, 0.0);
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
            add_bin(p, point->cosine[i], point->cosine[i + 1],
                    next - cumulative, skew);
            cumulative = next;
        }
    }
}

alea_error_t alea_nuc_elastic_project(const alea_nuc_angular_point_t* point,
    double awr, double energy, const double* bounds, size_t groups,
    size_t order, double weight, double* row) {
    if (weight == 0.0 || groups == 0) return ALEA_OK;

    long double denominator = 1.0L + awr;
    long double cm_speed = awr / denominator;
    angular_projection_t projection = {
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
    project_angular_law(point, &projection);
    return ALEA_OK;
}

alea_error_t alea_nuc_level_project(const alea_nuc_angular_point_t* point,
    double translation, double outgoing, const double* bounds, size_t groups,
    size_t order, double weight, double* row) {
    if (weight == 0.0 || groups == 0) return ALEA_OK;

    long double sum = (long double)translation + outgoing;
    angular_projection_t projection = {
        .energy = sum * sum,
        .major_speed = fmax(translation, outgoing),
        .minor_speed = fmin(translation, outgoing),
        .cross_term = 2.0L * translation * outgoing,
        .level = true,
        .lab = translation == 0.0,
        .bounds = bounds,
        .groups = groups,
        .order = order,
        .weight = weight,
        .row = row,
    };
    if (translation == 0.0 || outgoing == 0.0) {
        size_t group = outgoing_group(&projection, 0.0, 0.0L, true);
        if (group == groups) return ALEA_OK;
        if (projection.lab) {
            projection.fixed_group = group;
            project_angular_law(point, &projection);
        } else {
            /* With zero CM speed, only the forward translation remains. */
            for (size_t l = 0; l <= order; l++) row[l * groups + group] += weight;
        }
        return ALEA_OK;
    }

    /* Normalize the CM kinematics as in the elastic projection. */
    projection.offset = ((long double)translation - outgoing) / sum;
    projection.twice_cm_speed = 2.0L * outgoing / sum;
    projection.energy_span = 2.0L * projection.cross_term / projection.energy;
    project_angular_law(point, &projection);
    return ALEA_OK;
}
