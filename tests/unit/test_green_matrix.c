// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea_diagnostics.h"
#include "util/compat.h"

#include <float.h>

/* Fixture encoded independently with little-endian uint64 and binary64. */
static const unsigned char golden[] = {
    0x41,0x4c,0x45,0x41,0x47,0x52,0x4e,0x31,
    0x01,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
    0x01,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
    0x01,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
    0x01,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
    0x01,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
    0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,
    0x07,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
    0x7b,0x22,0x78,0x22,0x3a,0x31,0x7d,0x00,
    0x00,0x00,0x00,0x00,0x00,0xe0,0x3f,0x00,
    0x00,0x00,0x00,0x00,0x00,0x00,0xc0,0x00,
    0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
    0x00,0x00,0x00,0x00,0x00,0x0a,0x40,0x00,
    0x00,0x00,0x00,0x00,0x00,0x00,0x80,0x36,
    0x09,0x98,0x25,0x0d,0x64,0xfd,0xc2,
};

static const alea_green_matrix_t single = {
    .detector_count = 1, .region_count = 1, .neutron_groups = 1, .photon_groups = 1,
    .sample_count = 1, .first_seed = UINT64_MAX, .metadata = "{\"x\":1}",
    .volumes = (const double[]){.5}, .direct = (const double[]){-2,0},
    .scattered = (const double[]){3.25,-0.0}
};

static void check_file_bytes(const char* path, const unsigned char* expected, size_t count) {
    FILE* file = fopen(path, "rb");
    ASSERT(file);
    for (size_t i = 0; i < count; ++i) ASSERT_EQ(fgetc(file), expected[i]);
    ASSERT_EQ(fgetc(file), EOF);
    ASSERT_EQ(ferror(file), 0);
    ASSERT_EQ(fclose(file), 0);
}

TEST(green_matrix_wire_layout_and_single_sample) {
    char path[4096];
    FILE* file = alea_tmpfile(path);
    ASSERT(file);
    ASSERT_EQ(fclose(file), 0);
    ASSERT_EQ(alea_green_matrix_write(path, &single), ALEA_OK);
    check_file_bytes(path, golden, sizeof(golden));
    if (alea_test_current_failed) return;

    alea_green_matrix_t* matrix = NULL;
    ASSERT_EQ(alea_green_matrix_read(path, sizeof(golden), &matrix), ALEA_OK);
    ASSERT(matrix);
    ASSERT_EQ(matrix->detector_count, 1);
    ASSERT_EQ(matrix->region_count, 1);
    ASSERT_EQ(matrix->neutron_groups, 1);
    ASSERT_EQ(matrix->photon_groups, 1);
    ASSERT_EQ(matrix->sample_count, 1);
    ASSERT(matrix->first_seed == UINT64_MAX);
    ASSERT_STR_EQ(matrix->metadata, single.metadata);
    ASSERT_EQ(memcmp(matrix->volumes, single.volumes, sizeof(double)), 0);
    ASSERT_EQ(memcmp(matrix->direct, single.direct, 2*sizeof(double)), 0);
    ASSERT_EQ(memcmp(matrix->scattered, single.scattered, 2*sizeof(double)), 0);
    ASSERT(signbit(matrix->scattered[1]));
    alea_rr_estimate_t estimate;
    ASSERT_EQ(alea_green_matrix_fold(matrix, (double[]){4,0}, 1, &estimate), ALEA_OK);
    ASSERT(isfinite(estimate.mean));
    ASSERT_NEAR(estimate.mean, 2.5, 0);
    ASSERT(isnan(estimate.standard_error));
    alea_green_matrix_destroy(matrix);
    alea_green_matrix_destroy(NULL);
    ASSERT_EQ(remove(path), 0);
}

TEST(green_matrix_folds_profiles_within_each_chord_set) {
    const alea_green_matrix_t m = {
        .detector_count = 2, .region_count = 2, .neutron_groups = 1, .photon_groups = 1,
        .sample_count = 3, .first_seed = UINT64_MAX-1, .metadata = "{\"unit\":\"\xc2\xb5\"}",
        .volumes = (double[]){2,3, 1,4},
        .direct = (double[]){1,0,0,2, 0,1,1,0},
        .scattered = (double[]){1,0,-1,0, -2,1,0,0,
                                2,0,-2,0, 0,2,0,0,
                                3,0,-3,0, 2,3,0,0}
    };
    char path[4096];
    FILE* file = alea_tmpfile(path);
    ASSERT(file);
    ASSERT_EQ(fclose(file), 0);
    ASSERT_EQ(alea_green_matrix_write(path, &m), ALEA_OK);
    alea_green_matrix_t* read = NULL;
    ASSERT_EQ(alea_green_matrix_read(path, 0, &read), ALEA_OK);
    ASSERT(read);
    ASSERT_EQ(read->sample_count, 3);
    ASSERT(read->first_seed == UINT64_MAX-1);
    ASSERT_STR_EQ(read->metadata, m.metadata);
    ASSERT_EQ(memcmp(read->volumes, m.volumes, 4*sizeof(double)), 0);
    ASSERT_EQ(memcmp(read->direct, m.direct, 8*sizeof(double)), 0);
    ASSERT_EQ(memcmp(read->scattered, m.scattered, 24*sizeof(double)), 0);

    /* For the first profile the first tally's scattered terms cancel in
     * every sample, even though their marginal variances are nonzero. */
    const double profiles[] = {3,0,2,1, 1,2,0,0};
    alea_rr_estimate_t rates[4];
    ASSERT_EQ(alea_green_matrix_fold(read, profiles, 2, rates), ALEA_OK);
    const double means[] = {12, 8, 6, 6};
    const double errors[] = {0, sqrt(12), sqrt(4./3), sqrt(16./3)};
    for (size_t i = 0; i < 4; ++i) {
        ASSERT(isfinite(rates[i].mean) && isfinite(rates[i].standard_error));
        ASSERT_NEAR(rates[i].mean, means[i], 1e-14);
        ASSERT_NEAR(rates[i].standard_error, errors[i], 1e-14);
    }
    alea_green_matrix_destroy(read);
    ASSERT_EQ(remove(path), 0);
}

static void write_fixture(const char* path, const unsigned char* payload, size_t length) {
    FILE* file = fopen(path, "wb");
    ASSERT(file);
    ASSERT_EQ(fwrite(payload, 1, length, file), length);
    ASSERT_EQ(fclose(file), 0);
}

static void refresh_checksum(unsigned char* bytes, size_t length) {
    uint64_t hash = UINT64_C(0xcbf29ce484222325);
    for (size_t i = 0; i < length - 8; ++i) hash = (hash ^ bytes[i])*UINT64_C(0x100000001b3);
    for (unsigned i = 0; i < 8; ++i) bytes[length - 8 + i] = (unsigned char)(hash >> (8*i));
}

static void expect_read_failure(const char* path, size_t limit, alea_error_t expected) {
    /* Check that even a caller's non-NULL previous pointer is cleared. */
    alea_green_matrix_t placeholder, *out = &placeholder;
    ASSERT_EQ(alea_green_matrix_read(path, limit, &out), expected);
    ASSERT_NULL(out);
}

TEST(green_matrix_rejects_bad_headers_payloads_and_lengths) {
    char path[4096];
    FILE* file = alea_tmpfile(path);
    ASSERT(file);
    ASSERT_EQ(fclose(file), 0);
    write_fixture(path, golden, sizeof(golden));
    if (alea_test_current_failed) return;
    expect_read_failure(path, sizeof(golden)-1, ALEA_ERR_OVERFLOW);
    if (alea_test_current_failed) return;

    /* Each of these files has a correctly recomputed checksum. */
    const struct { size_t offset; unsigned char value; } invalid[] = {
        {7, '2'},    /* unrecognized version */
        {8, 0},      /* zero tally count */
        {56, 0},     /* empty metadata */
        {56, 8},     /* declared size differs from file length */
        {65, 0},     /* embedded NUL in metadata */
        {78, 0xbf}   /* negative volume */
    };
    unsigned char bytes[sizeof(golden)+1];
    for (size_t i = 0; i < sizeof(invalid)/sizeof(*invalid); ++i) {
        memcpy(bytes, golden, sizeof(golden));
        bytes[invalid[i].offset] = invalid[i].value;
        refresh_checksum(bytes, sizeof(golden));
        write_fixture(path, bytes, sizeof(golden));
        if (alea_test_current_failed) return;
        expect_read_failure(path, 0, ALEA_ERR_PARSE_ERROR);
        if (alea_test_current_failed) return;
    }
    memcpy(bytes, golden, sizeof(golden));
    bytes[85] = 0xf8; /* NaN direct coefficient */
    bytes[86] = 0x7f;
    refresh_checksum(bytes, sizeof(golden));
    write_fixture(path, bytes, sizeof(golden));
    expect_read_failure(path, 0, ALEA_ERR_PARSE_ERROR);
    if (alea_test_current_failed) return;

    memcpy(bytes, golden, sizeof(golden));
    memset(bytes + 8, 0xff, 8);
    refresh_checksum(bytes, sizeof(golden));
    write_fixture(path, bytes, sizeof(golden));
    expect_read_failure(path, 0, ALEA_ERR_OVERFLOW);
    if (alea_test_current_failed) return;

    memcpy(bytes, golden, sizeof(golden));
    bytes[sizeof(golden)-1] ^= 0x40;
    write_fixture(path, bytes, sizeof(golden));
    expect_read_failure(path, 0, ALEA_ERR_PARSE_ERROR);
    if (alea_test_current_failed) return;

    memcpy(bytes, golden, sizeof(golden));
    bytes[sizeof(golden)] = 0;
    const size_t wrong_lengths[] = {1, 63, sizeof(golden)-1, sizeof(bytes)};
    for (size_t i = 0; i < sizeof(wrong_lengths)/sizeof(*wrong_lengths); ++i) {
        write_fixture(path, bytes, wrong_lengths[i]);
        if (alea_test_current_failed) return;
        expect_read_failure(path, 0, ALEA_ERR_PARSE_ERROR);
        if (alea_test_current_failed) return;
    }
    ASSERT_EQ(remove(path), 0);
    expect_read_failure(path, 0, ALEA_ERR_FILE_NOT_FOUND);
}

TEST(green_matrix_validates_before_overwriting) {
    char path[4096];
    FILE* file = alea_tmpfile(path);
    ASSERT(file);
    ASSERT_EQ(fclose(file), 0);
    write_fixture(path, golden, sizeof(golden));
    if (alea_test_current_failed) return;
    alea_green_matrix_t invalid = single;
    invalid.metadata = NULL;
    ASSERT_EQ(alea_green_matrix_write(path, &invalid), ALEA_ERR_NULL_ARG);
    invalid.metadata = "";
    ASSERT_EQ(alea_green_matrix_write(path, &invalid), ALEA_ERR_INVALID_ARG);
    invalid = single;
    invalid.sample_count = 0;
    ASSERT_EQ(alea_green_matrix_write(path, &invalid), ALEA_ERR_INVALID_ARG);
    invalid.sample_count = SIZE_MAX;
    ASSERT_EQ(alea_green_matrix_write(path, &invalid), ALEA_ERR_OVERFLOW);
    invalid = single;
    invalid.neutron_groups = SIZE_MAX;
    ASSERT_EQ(alea_green_matrix_write(path, &invalid), ALEA_ERR_OVERFLOW);
    invalid = single;
    invalid.volumes = (double[]){-1};
    ASSERT_EQ(alea_green_matrix_write(path, &invalid), ALEA_ERR_INVALID_ARG);
    invalid.volumes = (double[]){NAN};
    ASSERT_EQ(alea_green_matrix_write(path, &invalid), ALEA_ERR_INVALID_ARG);
    invalid = single;
    invalid.direct = (double[]){0, INFINITY};
    ASSERT_EQ(alea_green_matrix_write(path, &invalid), ALEA_ERR_INVALID_ARG);
    invalid = single;
    invalid.scattered = (double[]){NAN, 1};
    ASSERT_EQ(alea_green_matrix_write(path, &invalid), ALEA_ERR_INVALID_ARG);
    check_file_bytes(path, golden, sizeof(golden));
    if (alea_test_current_failed) return;

    char bad_path[4096];
    const int written = snprintf(bad_path, sizeof(bad_path), "%s/green.grn", path);
    ASSERT(written > 0 && (size_t)written < sizeof(bad_path));
    ASSERT_EQ(alea_green_matrix_write(bad_path, &single), ALEA_ERR_FILE_WRITE);
    ASSERT_EQ(alea_green_matrix_write(".", &single), ALEA_ERR_FILE_WRITE);
    alea_dir_t* directory = alea_dir_open(".");
    ASSERT(directory);
    alea_dir_close(directory);
    ASSERT_EQ(alea_green_matrix_write("", &single), ALEA_ERR_INVALID_ARG);
    expect_read_failure(NULL, 0, ALEA_ERR_NULL_ARG);
    expect_read_failure("", 0, ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_green_matrix_read(path, 0, NULL), ALEA_ERR_NULL_ARG);
    ASSERT_EQ(remove(path), 0);
}

TEST(green_matrix_fold_rejects_invalid_densities_and_zero_volume_emission) {
    alea_green_matrix_t matrix = single;
    alea_rr_estimate_t rates[2];
    ASSERT_EQ(alea_green_matrix_fold(&matrix, (double[]){1,0}, 0, rates), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_green_matrix_fold(&matrix, (double[]){1,0}, SIZE_MAX, rates), ALEA_ERR_OVERFLOW);
    ASSERT_EQ(alea_green_matrix_fold(&matrix, NULL, 1, rates), ALEA_ERR_NULL_ARG);
    ASSERT_EQ(alea_green_matrix_fold(&matrix, (double[]){-1,0}, 1, rates), ALEA_ERR_INVALID_ARG);
    ASSERT_EQ(alea_green_matrix_fold(&matrix, (double[]){1,0, NAN,0}, 2, rates), ALEA_ERR_INVALID_ARG);
    ASSERT(rates[0].mean == 0 && rates[1].mean == 0);

    const double volumes[] = {1,0}, rows[] = {1,0,0,0};
    matrix.detector_count = 2;
    matrix.volumes = volumes;
    matrix.direct = matrix.scattered = rows;
    ASSERT_EQ(alea_green_matrix_fold(&matrix, (double[]){1,0}, 1, rates), ALEA_ERR_INVALID_ARG);
    ASSERT(rates[0].mean == 0 && rates[1].mean == 0);
    ASSERT_EQ(alea_green_matrix_fold(&matrix, (double[]){0,0}, 1, rates), ALEA_OK);
    ASSERT(rates[0].mean == 0 && rates[1].mean == 0);
    ASSERT(isnan(rates[0].standard_error) && isnan(rates[1].standard_error));

    matrix = single;
    matrix.direct = (double[]){DBL_MAX,0};
    ASSERT_EQ(alea_green_matrix_fold(&matrix, (double[]){DBL_MAX,0}, 1, rates), ALEA_ERR_OVERFLOW);
    matrix.scattered = (double[]){-DBL_MAX,0};
    ASSERT_EQ(alea_green_matrix_fold(&matrix, (double[]){DBL_MAX,0}, 1, rates), ALEA_OK);
    ASSERT(rates[0].mean == 0 && isnan(rates[0].standard_error));
    union { double input[2]; alea_rr_estimate_t output; } shared = {.input = {1,0}};
    ASSERT_EQ(alea_green_matrix_fold(&matrix, shared.input, 1, &shared.output), ALEA_ERR_INVALID_ARG);
}

TEST_MAIN()
