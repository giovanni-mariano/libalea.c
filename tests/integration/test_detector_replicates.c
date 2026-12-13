// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_diagnostics.h"

enum { samples = 8, entries = 4, profiles_count = 3 };
static const double density[profiles_count*entries] = {
    1, .2, .5, .15,
    .4, 0, 1, 0,
    0, 0, 0, 0
};
static const alea_random_ray_options_t options = {
    .radius = 2, .seed = UINT64_MAX-3, .ray_count = 256,
    .max_iterations = 100, .tolerance = 1e-12
};

typedef struct {
    alea_system_t* sys;
    alea_mg_coupled_t* model;
    double volumes[2], response[2];
    alea_coupled_detector_t detector;
} fixture_t;

static void setup(fixture_t* f) {
    f->sys = alea_create();
    ASSERT(f->sys);
    int sphere = alea_sphere_surface(f->sys, 1, 0, 0, 0, 2);
    int material = alea_add_material(f->sys, 1);
    ASSERT(sphere >= 0 && material >= 0);
    ASSERT_EQ(alea_add_cell(f->sys, 41, alea_halfspace(f->sys, sphere, -1), material, -1, 0), 0);
    const alea_mg_coupled_material_t blocks = {
        .neutron = {(double[]){.8}, (double[]){.3,.09}},
        .photon = {(double[]){.5}, (double[]){.2,-.04}},
        .prompt_production = (double[]){.9}, .prompt_transfer = (double[]){.7,.1}
    };
    const alea_mg_source_mesh_t mesh = {
        .kind = ALEA_MG_MESH_X, .cut_count = 1, .cuts = (double[]){0}
    };
    const size_t map = 0;
    ASSERT_EQ(alea_mg_coupled_create_meshed(1, 1, 1, &blocks, 1, &map, &mesh, 1, &f->model),
              ALEA_OK);
    f->volumes[0] = f->volumes[1] = 16*acos(-1.0)/3;
    f->response[0] = .25;
    f->response[1] = 1;
    f->detector = (alea_coupled_detector_t){
        .aperture = {{-.7,0,0}, {1,0,0}, .12,.8,2,4,4,6},
        .max_distance = 1.8, .volumes = f->volumes, .response = f->response
    };
}

static void cleanup(fixture_t* f) {
    alea_mg_coupled_destroy(f->model);
    alea_destroy(f->sys);
}

/* Independent two-pass statistics on the individual calls. */
static void check_estimate(alea_rr_estimate_t value, const double* observations) {
    double mean = 0, sum = 0;
    for (int i = 0; i < samples; ++i) mean += observations[i]/samples;
    for (int i = 0; i < samples; ++i) {
        double delta = observations[i] - mean;
        sum += delta*delta;
    }
    ASSERT(isfinite(value.mean) && isfinite(value.standard_error));
    ASSERT_NEAR(value.mean, mean, 1e-13*fabs(mean));
    ASSERT_NEAR(value.standard_error, sqrt(sum/(samples*(samples-1))), 1e-13*fabs(mean));
}

TEST(detector_replicates_preserve_profile_covariance) {
    fixture_t f;
    setup(&f);
    if (alea_test_current_failed) return;
    double direct[entries];
    alea_rr_estimate_t row[entries], product[entries], rates[profiles_count];
    const alea_detector_profiles_t profiles = {profiles_count, density, rates};
    alea_detector_replicates_t result;
    ASSERT_EQ(alea_detector_response_replicates(f.sys, f.model, &f.detector, density,
        &options, samples, direct, row, product, &profiles, &result), ALEA_OK);
    ASSERT_EQ(result.completed, samples);
    ASSERT(result.last.forward.converged && result.last.adjoint.converged);
    ASSERT(result.rate.standard_error > 0 && result.multiplication.standard_error > 0);
    double forward[samples], mult[samples], folded[profiles_count][samples] = {{0}};
    double scattered[entries][samples], contribution[entries][samples];
    for (int i = 0; i < samples; ++i) {
        alea_random_ray_options_t run = options;
        run.seed += i;
        double d[entries], s[entries], c[entries], other_mult;
        alea_detector_result_t one;
        ASSERT_EQ(alea_detector_response_coupled(f.sys, f.model, &f.detector, density,
            &run, d, s, c, &one, &mult[i]), ALEA_OK);
        ASSERT(one.forward.converged && one.adjoint.converged);
        forward[i] = one.rate;
        for (int j = 0; j < entries; ++j) {
            ASSERT(d[j] == direct[j]);
            scattered[j][i] = s[j];
            contribution[j][i] = c[j];
            for (int p = 0; p < profiles_count; ++p)
                folded[p][i] += (d[j]+s[j])*density[p*entries+j]*f.volumes[j/2];
        }
        /* Verify that a different primary source gives the same count
         * rate as reusing this replicate's adjoint Green row. */
        ASSERT_EQ(alea_detector_response_coupled(f.sys, f.model, &f.detector, density+entries,
            &run, d, s, c, &one, &other_mult), ALEA_OK);
        ASSERT(one.forward.converged && one.adjoint.converged);
        ASSERT_NEAR(folded[1][i], one.rate, 1e-13);
    }
    ASSERT(result.last.rate == forward[samples-1]);
    check_estimate(result.rate, forward);
    check_estimate(result.multiplication, mult);
    double independent = 0;
    for (int j = 0; j < entries; ++j) {
        check_estimate(row[j], scattered[j]);
        check_estimate(product[j], contribution[j]);
        independent = hypot(independent, density[j]*f.volumes[j/2]*row[j].standard_error);
    }
    for (int p = 0; p < profiles_count; ++p) check_estimate(rates[p], folded[p]);
    ASSERT_NEAR(rates[0].mean, result.rate.mean, 1e-13);
    ASSERT_NEAR(rates[0].standard_error, result.rate.standard_error, 1e-13);
    ASSERT(fabs(independent-rates[0].standard_error) > .01*rates[0].standard_error);
    ASSERT(rates[2].mean == 0 && rates[2].standard_error == 0);
    cleanup(&f);
}

TEST(detector_replicates_invalid_or_incomplete_series) {
    fixture_t f;
    setup(&f);
    if (alea_test_current_failed) return;
    double direct[entries];
    alea_rr_estimate_t row[entries], product[entries], rate;
    alea_detector_replicates_t result;
    alea_random_ray_options_t run = options;
    ASSERT_EQ(alea_detector_response_replicates(f.sys, f.model, &f.detector, density,
        &run, 1, direct, row, product, NULL, &result), ALEA_ERR_INVALID_ARG);
    double extra[] = {1,0,NAN,0};
    alea_detector_profiles_t profiles = {1, extra, &rate};
    ASSERT_EQ(alea_detector_response_replicates(f.sys, f.model, &f.detector, density,
        &run, 2, direct, row, product, &profiles, &result), ALEA_ERR_INVALID_ARG);
    extra[2] = 0;
    profiles.count = SIZE_MAX;
    ASSERT_EQ(alea_detector_response_replicates(f.sys, f.model, &f.detector, density,
        &run, 2, direct, row, product, &profiles, &result), ALEA_ERR_OVERFLOW);
    profiles.count = 1;
    run.max_iterations = 1;
    ASSERT_EQ(alea_detector_response_replicates(f.sys, f.model, &f.detector, density,
        &run, 2, direct, row, product, &profiles, &result), ALEA_ERR_INVALID_STATE);
    ASSERT(!result.last.forward.converged && result.completed == 0);
    alea_interrupt();
    alea_error_t error = alea_detector_response_replicates(f.sys, f.model, &f.detector,
        density, &options, 2, direct, row, product, NULL, &result);
    alea_clear_interrupt();
    ASSERT_EQ(error, ALEA_ERR_INTERRUPTED);
    ASSERT_EQ(result.completed, 0);

    /* A single chord does not always hit both halves. Start on a seed
     * that succeeds, and require the first miss to abort the series. */
    run = options;
    run.ray_count = 1;
    for (run.seed = 0; run.seed < 64; ++run.seed) {
        double s[entries], c[entries], mult;
        alea_detector_result_t one;
        if (alea_detector_response_coupled(f.sys, f.model, &f.detector, density, &run,
            direct, s, c, &one, &mult) == ALEA_OK && one.forward.converged &&
            one.adjoint.converged) break;
    }
    ASSERT(run.seed < 64);
    ASSERT_EQ(alea_detector_response_replicates(f.sys, f.model, &f.detector, density,
        &run, 64, direct, row, product, &profiles, &result), ALEA_ERR_INVALID_STATE);
    ASSERT(result.completed > 0 && result.completed < 64);
    ASSERT(result.rate.mean == 0 && result.multiplication.mean == 0);
    ASSERT(rate.mean == 0 && rate.standard_error == 0);
    for (int j = 0; j < entries; ++j) {
        ASSERT(direct[j] == 0 && row[j].mean == 0 && product[j].mean == 0);
        ASSERT(row[j].standard_error == 0 && product[j].standard_error == 0);
    }
    cleanup(&f);
}

TEST(detector_replicates_green_row_independent_of_primary_emission) {
    fixture_t f;
    setup(&f);
    if (alea_test_current_failed) return;
    double direct[entries];
    alea_rr_estimate_t row[entries], product[entries], folded;
    alea_detector_replicates_t result;
    const alea_detector_profiles_t profiles = {1, density, &folded};
    const double empty[entries] = {0};
    ASSERT_EQ(alea_detector_response_replicates(f.sys, f.model, &f.detector, empty,
        &options, 3, direct, row, product, &profiles, &result), ALEA_OK);
    ASSERT(result.rate.mean == 0 && result.rate.standard_error == 0);
    ASSERT(folded.mean > 0 && folded.standard_error > 0);
    for (size_t j = 0; j < entries; ++j) {
        ASSERT(product[j].mean == 0 && product[j].standard_error == 0);
        ASSERT(row[j].mean > 0 && row[j].standard_error > 0);
    }
    ASSERT_EQ(alea_detector_response_replicates(f.sys, f.model, &f.detector, density,
        &options, 3, direct, row, product, NULL, &result), ALEA_OK);
    ASSERT_NEAR(result.rate.mean, folded.mean, 1e-13);
    ASSERT_NEAR(result.rate.standard_error, folded.standard_error, 1e-13);
    cleanup(&f);
}

TEST_MAIN()
