// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "../reference/mg_sphere.h"

/* In the reference this is one homogeneous sphere. In Random Ray only
 * the approximation to the collision source changes with shell count.
 * No neutron scattering, so every collided count is a secondary photon. */
enum { fine = 10, repeats = 4 };
static const double radius = 2, cutoff = 1.1;
static const alea_aperture_t aperture = {
    .center = {0,0,0}, .normal = {1,0,0}, .radius = .85, .mu_min = .15,
    .radial_bins = 10, .disk_azimuths = 4, .cosine_bins = 12, .direction_azimuths = 16
};
static const double response[] = {1,1};

typedef struct {
    double direct, gamma, total, neutron_flux, photon_flux;
} scores_t;

static void random_ray(size_t shells, uint64_t seed, int overlay, scores_t* out) {
    alea_system_t* sys = alea_create();
    ASSERT(sys);
    int material = alea_add_material(sys, 1);
    ASSERT(material >= 0);
    int inner = -1;
    double cuts[fine], volumes[fine], source[2*fine] = {0}, previous = 0;
    size_t map[fine] = {0};
    for (size_t i = 0; i < shells; ++i) {
        double r = radius*(i+1)/shells;
        cuts[i] = r;
        if (!overlay || i+1 == shells) {
            int outer = alea_sphere_surface(sys, (int)i+1, 0, 0, 0, r);
            ASSERT(outer >= 0);
            alea_node_id_t region = alea_halfspace(sys, outer, -1);
            if (inner >= 0)
                region = alea_intersection(sys, region, alea_halfspace(sys, inner, 1));
            ASSERT_EQ(alea_add_cell(sys, (int)i+1, region, material, -1, 0), overlay ? 0 : i);
            inner = outer;
        }
        double enclosed = 4*acos(-1.0)*r*r*r/3;
        volumes[i] = enclosed - previous;
        previous = enclosed;
        source[2*i] = 1;
    }
    const alea_mg_coupled_material_t blocks = {
        .neutron = {(double[]){.9}, (double[]){0}},
        .photon = {(double[]){.6}, (double[]){.24}},
        .prompt_production = (double[]){1.2}, .prompt_transfer = (double[]){1.08}
    };
    alea_mg_coupled_t* model = NULL;
    if (overlay) {
        const alea_mg_source_mesh_t mesh = {
            .kind = ALEA_MG_MESH_SPHERE, .cut_count = shells-1, .cuts = cuts
        };
        ASSERT_EQ(alea_mg_coupled_create_meshed(1, 1, 0, &blocks, 1, map, &mesh, 1, &model),
                  ALEA_OK);
    } else {
        ASSERT_EQ(alea_mg_coupled_create(1, 1, 0, &blocks, 1, map, shells, &model), ALEA_OK);
    }
    ASSERT_EQ(alea_mg_coupled_region_count(model), shells);
    const alea_coupled_detector_t detector = {
        .aperture = aperture, .max_distance = cutoff, .volumes = volumes, .response = response
    };
    const alea_random_ray_options_t options = {
        .radius = radius, .seed = seed, .ray_count = 8192,
        .max_iterations = 100, .tolerance = 1e-10
    };
    double direct[2*fine], scattered[2*fine], product[2*fine], births;
    alea_detector_result_t result;
    ASSERT_EQ(alea_detector_response_coupled(sys, model, &detector, source, &options,
        direct, scattered, product, &result, &births), ALEA_OK);
    ASSERT(result.forward.converged && result.adjoint.converged);
    double flux[2*fine], sampled[fine];
    alea_random_ray_result_t report;
    ASSERT_EQ(alea_random_ray_coupled(sys, model, source, 0, &options,
        flux, sampled, &report, &births), ALEA_OK);
    ASSERT(report.converged);
    *out = (scores_t){.total = result.rate};
    for (size_t i = 0; i < shells; ++i) {
        out->direct += volumes[i]*direct[2*i];
        out->gamma += volumes[i]*scattered[2*i];
        out->neutron_flux += volumes[i]*flux[2*i]/previous;
        out->photon_flux += volumes[i]*flux[2*i+1]/previous;
    }
    ASSERT_EQ(alea_cell_count(sys), overlay ? 1 : shells);
    alea_mg_coupled_destroy(model);
    alea_destroy(sys);
    ASSERT_NEAR(out->direct + out->gamma, out->total, 1e-9);
}

/* Independent chord replicates measure sampling noise. The extra 1% is
 * an explicit allowance for the piecewise constant source and quadrature. */
static void compare(const char* label, mg_estimate_t mc, const double rr[repeats],
                    double radial) {
    double mean = 0, ss = 0;
    for (int i = 0; i < repeats; ++i) mean += rr[i]/repeats;
    for (int i = 0; i < repeats; ++i) ss += (rr[i]-mean)*(rr[i]-mean);
    double se = sqrt(ss/(repeats*(repeats-1)));
    printf("\n    %-14s MC %.6f +/- %.6f   RR %.6f +/- %.6f", label,
           mc.mean, mc.stderr_mean, mean, se);
    ASSERT(isfinite(mean) && isfinite(se) && isfinite(mc.mean) && mc.mean > 0);
    ASSERT(mc.stderr_mean > 0 && mc.stderr_mean < .02*mc.mean);
    ASSERT(se < .01*mean);
    /* Independent radial quadrature, rounded to five decimal places.
     * Allow 1e-4 absolute for quadrature and rounding. */
    ASSERT_NEAR(mc.mean, radial, 5*mc.stderr_mean + 1e-4);
    ASSERT_NEAR(mean, radial, 5*se + .01*radial);
    ASSERT_NEAR(mean, mc.mean, 5*hypot(se, mc.stderr_mean) + .01*mc.mean);
}

TEST(mg_independent_sphere_transport) {
    const alea_mg_material_t packed = {
        .total = (double[]){.9,.6}, .transfer = (double[]){0,1.08,0,.24}
    };
    const mg_sphere_problem_t problem = {
        .shells = 1, .groups = 2, .radii = &radius, .materials = &packed,
        .source = (double[]){1,0}, .aperture = aperture, .max_distance = cutoff,
        .response = response, .seed = 88421, .histories = 1000000, .max_collisions = 128
    };
    mg_estimate_t flux[2];
    mg_rates_t rates;
    ASSERT_EQ(mg_sphere_run(&problem, flux, &rates), ALEA_OK);

    /* Each accepted backward flight remains in the source over the entire
     * cutoff. The disk current integrates to area*(1-mu_min^2)/4. */
    const double exact = acos(-1.0)*aperture.radius*aperture.radius*
        (1-aperture.mu_min*aperture.mu_min)/4*(-expm1(-.9*cutoff))/.9;
    ASSERT_NEAR(rates.direct.mean, exact, 5*rates.direct.stderr_mean);
    ASSERT_NEAR(rates.direct.mean + rates.collided.mean, rates.total.mean, 1e-10);

    double n[repeats], p[repeats], gamma[repeats], total[repeats];
    double coarse = 0, refined = 0;
    for (int i = 0; i < repeats; ++i) {
        scores_t a, b;
        random_ray(1, 3001+i, 0, &a);
        random_ray(fine, 3001+i, 1, &b);
        if (!i) {
            scores_t csg;
            random_ray(fine, 3001+i, 0, &csg);
            if (alea_test_current_failed) return;
            ASSERT_NEAR(b.gamma, csg.gamma, 1e-10);
            ASSERT_NEAR(b.total, csg.total, 1e-10);
            ASSERT_NEAR(b.neutron_flux, csg.neutron_flux, 1e-10);
            ASSERT_NEAR(b.photon_flux, csg.photon_flux, 1e-10);
        }
        if (alea_test_current_failed) return;
        ASSERT_NEAR(a.direct, exact, 1e-11);
        ASSERT_NEAR(b.direct, exact, 1e-11);
        coarse += a.gamma/repeats;
        refined += b.gamma/repeats;
        n[i] = b.neutron_flux;
        p[i] = b.photon_flux;
        gamma[i] = b.gamma;
        total[i] = b.total;
    }
    printf("\n    direct MC %.6f +/- %.6f   exact %.6f   coarse gamma %.6f",
           rates.direct.mean, rates.direct.stderr_mean, exact, coarse);
    /* Reproduce these targets with python3 tests/reference/radial_check.py. */
    compare("neutron flux", flux[0], n, .71061);
    compare("photon flux", flux[1], p, .89267);
    compare("gamma rate", rates.collided, gamma, .56312);
    compare("total rate", rates.total, total, .95042);
    printf("\n");
    ASSERT(fabs(refined-rates.collided.mean) < fabs(coarse-rates.collided.mean));
}

TEST(mg_reference_signed_prompt_p1) {
    /* One neutron collision produces a freely streaming photon. With the
     * neutron along z, incoming chord half-length h, the collision density
     * is 1-exp(-(z+h)). The photon exit distance is an even function of
     * direction minus r dot omega. Changing mean cosine from +a to -a
     * therefore increases the expected path by 2*a*z per conversion.
     * Integrating z over the chord gives h-1+(h+1)*exp(-2*h). */
    const double a = .3;
    const double integral = radius*radius*radius/3 - radius*radius/2
        + .5*(1 - (radius+1)*(radius+1)*exp(-2*radius));
    const double expected = 3*a*integral/(radius*radius*radius);
    mg_estimate_t photon[2];
    for (int i = 0; i < 2; ++i) {
        const alea_mg_material_t packed = {
            .total = (double[]){1,0},
            .transfer = (double[]){0,1,0,0, 0,i ? -a : a,0,0}
        };
        const mg_sphere_problem_t problem = {
            .shells = 1, .groups = 2, .order = 1, .radii = &radius,
            .materials = &packed, .source = (double[]){1,0},
            .aperture = aperture, .max_distance = cutoff, .response = response,
            .seed = 98123+i, .histories = 200000, .max_collisions = 10
        };
        mg_estimate_t flux[2];
        mg_rates_t rates;
        ASSERT_EQ(mg_sphere_run(&problem, flux, &rates), ALEA_OK);
        photon[i] = flux[1];
    }
    const double se = hypot(photon[0].stderr_mean, photon[1].stderr_mean);
    ASSERT(se > 0 && se < expected/10);
    ASSERT(isfinite(photon[0].mean) && isfinite(photon[1].mean));
    ASSERT_NEAR(photon[1].mean - photon[0].mean, expected, 5*se);
}

TEST(mg_reference_prompt_group_branching) {
    /* Split the same secondary population between two identical photon
     * groups. Their fluxes must follow the production ratio. */
    const alea_mg_material_t packed = {
        .total = (double[]){1,0,0},
        .transfer = (double[]){0,.3,.9, 0,0,0, 0,0,0}
    };
    const mg_sphere_problem_t problem = {
        .shells = 1, .groups = 3, .radii = &radius, .materials = &packed,
        .source = (double[]){1,0,0}, .aperture = aperture, .max_distance = cutoff,
        .response = (double[]){0,1,1}, .seed = 427, .histories = 100000, .max_collisions = 1
    };
    mg_estimate_t flux[3];
    mg_rates_t rates;
    ASSERT_EQ(mg_sphere_run(&problem, flux, &rates), ALEA_OK);
    ASSERT(rates.direct.mean == 0 && rates.collided.mean > 0);
    ASSERT(flux[1].mean > 0 && flux[2].mean > 0);
    /* The two track scores are mutually exclusive within each history. */
    const double covariance = -flux[1].mean*flux[2].mean/(problem.histories-1);
    const double a = 3*flux[1].stderr_mean, b = flux[2].stderr_mean;
    ASSERT_NEAR(3*flux[1].mean, flux[2].mean, 5*sqrt(a*a + b*b - 6*covariance));
}

TEST_MAIN()
