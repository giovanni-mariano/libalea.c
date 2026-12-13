// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

#ifndef _WIN32
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#ifndef _FILE_OFFSET_BITS
#define _FILE_OFFSET_BITS 64
#endif
#endif

#include "replicate_stats.h"
#include "util/compat.h"

#include <errno.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { wire_word = 8, header_words = 8, header_bytes = wire_word * header_words };
static const char green_magic[wire_word] = "ALEAGRN1";
static const uint64_t fnv_offset = UINT64_C(14695981039346656037);
static const uint64_t binary64_exponent = UINT64_C(0x7ff0000000000000);

typedef struct {
    size_t groups, profile_entries, volume_entries, direct_entries, scattered_entries, value_bytes;
} green_layout_t;

typedef struct {
    FILE* file;
    uint64_t checksum;
} green_io_t;

typedef struct {
    alea_green_matrix_t matrix;
    double values[];
} owned_green_matrix_t;

static alea_error_t matrix_layout(const alea_green_matrix_t* m, green_layout_t* layout) {
    if (!m->detector_count || !m->region_count || !m->neutron_groups ||
        !m->photon_groups || !m->sample_count)
        return ALEA_ERR_INVALID_ARG;
    if (m->neutron_groups > SIZE_MAX - m->photon_groups) return ALEA_ERR_OVERFLOW;
    const size_t groups = m->neutron_groups + m->photon_groups;
    if (m->region_count > SIZE_MAX / groups) return ALEA_ERR_OVERFLOW;
    const size_t profile = m->region_count * groups;
    if (m->detector_count > SIZE_MAX / profile) return ALEA_ERR_OVERFLOW;
    const size_t direct = m->detector_count * profile;
    const size_t volumes = m->detector_count * m->region_count;
    const size_t value_width = sizeof(double) > wire_word ? sizeof(double) : wire_word;
    const size_t max_entries = SIZE_MAX / value_width;
    if (direct > max_entries || volumes > max_entries - direct ||
        m->sample_count > (max_entries - direct - volumes) / direct)
        return ALEA_ERR_OVERFLOW;
    const size_t scattered = m->sample_count * direct;
    *layout = (green_layout_t){groups, profile, volumes, direct, scattered,
                              (volumes + direct + scattered) * wire_word};
    return ALEA_OK;
}

static alea_error_t file_size(const green_layout_t* layout, size_t metadata_bytes, size_t* bytes) {
    if (!metadata_bytes) return ALEA_ERR_INVALID_ARG;
    const size_t framing = header_bytes + wire_word;
    if (metadata_bytes > SIZE_MAX - framing ||
        layout->value_bytes > SIZE_MAX - framing - metadata_bytes)
        return ALEA_ERR_OVERFLOW;
    *bytes = framing + metadata_bytes + layout->value_bytes;
    return ALEA_OK;
}

static bool supported_binary64(void) {
    if (CHAR_BIT != 8 || sizeof(double) != wire_word || FLT_RADIX != 2 ||
        DBL_MANT_DIG != 53 || DBL_MAX_EXP != 1024 || DBL_MIN_EXP != -1021)
        return false;
    const double one = 1;
    uint64_t bits;
    memcpy(&bits, &one, sizeof(bits));
    return bits == UINT64_C(0x3ff0000000000000);
}

static void pack_word(unsigned char dst[wire_word], uint64_t value) {
    for (size_t i = 0; i < wire_word; ++i) dst[i] = (unsigned char)(value >> (8*i));
}

static uint64_t unpack_word(const unsigned char src[wire_word]) {
    uint64_t value = 0;
    for (size_t i = 0; i < wire_word; ++i) value |= (uint64_t)src[i] << (8*i);
    return value;
}

static void hash_bytes(green_io_t* io, const void* data, size_t bytes) {
    const unsigned char* input = data;
    uint64_t hash = io->checksum;
    for (size_t i = 0; i < bytes; ++i) hash = (hash ^ input[i]) * UINT64_C(1099511628211);
    io->checksum = hash;
}

static bool write_bytes(green_io_t* io, const void* data, size_t bytes) {
    if (fwrite(data, 1, bytes, io->file) != bytes) return false;
    hash_bytes(io, data, bytes);
    return true;
}

static alea_error_t read_bytes(green_io_t* io, void* data, size_t bytes) {
    if (fread(data, 1, bytes, io->file) != bytes)
        return ferror(io->file) ? ALEA_ERR_FILE_READ : ALEA_ERR_PARSE_ERROR;
    hash_bytes(io, data, bytes);
    return ALEA_OK;
}

static bool valid_values(const double* values, size_t count, bool volumes) {
    for (size_t i = 0; i < count; ++i)
        if (!isfinite(values[i]) || (volumes && values[i] < 0)) return false;
    return true;
}

static bool write_values(green_io_t* io, const double* values, size_t count) {
    unsigned char buffer[8192];
    for (size_t offset = 0; offset < count;) {
        const size_t remaining = count - offset, capacity = sizeof(buffer) / wire_word;
        const size_t block = remaining < capacity ? remaining : capacity;
        for (size_t i = 0; i < block; ++i) {
            uint64_t bits;
            memcpy(&bits, values + offset + i, sizeof(bits));
            pack_word(buffer + i*wire_word, bits);
        }
        if (!write_bytes(io, buffer, block*wire_word)) return false;
        offset += block;
    }
    return true;
}

alea_error_t alea_green_matrix_write(const char* path, const alea_green_matrix_t* matrix) {
    if (!path || !matrix || !matrix->metadata || !matrix->volumes ||
        !matrix->direct || !matrix->scattered)
        return ALEA_ERR_NULL_ARG;
    if (!path[0]) return ALEA_ERR_INVALID_ARG;
    if (!supported_binary64()) return ALEA_ERR_UNSUPPORTED;
    green_layout_t layout;
    alea_error_t error = matrix_layout(matrix, &layout);
    if (error != ALEA_OK) return error;
    const size_t metadata_bytes = strlen(matrix->metadata);
    size_t total_bytes;
    error = file_size(&layout, metadata_bytes, &total_bytes);
    if (error != ALEA_OK) return error;
    if (!valid_values(matrix->volumes, layout.volume_entries, true) ||
        !valid_values(matrix->direct, layout.direct_entries, false) ||
        !valid_values(matrix->scattered, layout.scattered_entries, false))
        return ALEA_ERR_INVALID_ARG;

    char temporary[4096];
    FILE* file = alea_sibling_tmpfile(path, temporary, sizeof(temporary));
    if (!file) return ALEA_ERR_FILE_WRITE;
    green_io_t io = {file, fnv_offset};
    const uint64_t words[] = {matrix->detector_count, matrix->region_count,
        matrix->neutron_groups, matrix->photon_groups, matrix->sample_count,
        matrix->first_seed, metadata_bytes};
    unsigned char header[header_bytes];
    memcpy(header, green_magic, sizeof(green_magic));
    for (size_t i = 0; i < header_words - 1; ++i) pack_word(header + (i+1)*wire_word, words[i]);
    bool written = write_bytes(&io, header, sizeof(header)) &&
        write_bytes(&io, matrix->metadata, metadata_bytes) &&
        write_values(&io, matrix->volumes, layout.volume_entries) &&
        write_values(&io, matrix->direct, layout.direct_entries) &&
        write_values(&io, matrix->scattered, layout.scattered_entries);
    if (written) {
        unsigned char trailer[wire_word];
        pack_word(trailer, io.checksum);
        written = fwrite(trailer, 1, sizeof(trailer), file) == sizeof(trailer);
    }
    if (fclose(file) != 0) written = false;
    if (written && alea_replace_file(temporary, path) == 0) return ALEA_OK;
    remove(temporary);
    return ALEA_ERR_FILE_WRITE;
}

static alea_error_t read_file_size(FILE* file, size_t max_bytes, size_t* file_bytes) {
#ifdef _WIN32
    if (_fseeki64(file, 0, SEEK_END) != 0) return ALEA_ERR_FILE_READ;
    const int64_t end = _ftelli64(file);
    if (end < 0 || _fseeki64(file, 0, SEEK_SET) != 0) return ALEA_ERR_FILE_READ;
#else
    if (fseeko(file, 0, SEEK_END) != 0) return ALEA_ERR_FILE_READ;
    const off_t end = ftello(file);
    if (end < 0 || fseeko(file, 0, SEEK_SET) != 0) return ALEA_ERR_FILE_READ;
#endif
    const uintmax_t limit = max_bytes ? max_bytes : UINT64_C(2147483648);
    if ((uintmax_t)end > limit || (uintmax_t)end > SIZE_MAX) return ALEA_ERR_OVERFLOW;
    *file_bytes = (size_t)end;
    return ALEA_OK;
}

static alea_error_t read_values(green_io_t* io, double* values, size_t count, bool volumes) {
    unsigned char buffer[8192];
    for (size_t offset = 0; offset < count;) {
        const size_t remaining = count - offset, capacity = sizeof(buffer) / wire_word;
        const size_t block = remaining < capacity ? remaining : capacity;
        const alea_error_t error = read_bytes(io, buffer, block*wire_word);
        if (error != ALEA_OK) return error;
        for (size_t i = 0; i < block; ++i) {
            const uint64_t bits = unpack_word(buffer + i*wire_word);
            if ((bits & binary64_exponent) == binary64_exponent ||
                (volumes && bits > (UINT64_C(1) << 63)))
                return ALEA_ERR_PARSE_ERROR;
            memcpy(values + offset + i, &bits, sizeof(bits));
        }
        offset += block;
    }
    return ALEA_OK;
}

static alea_error_t read_payload(green_io_t* io, size_t actual_bytes, alea_green_matrix_t** out) {
    unsigned char header[header_bytes];
    alea_error_t error = read_bytes(io, header, sizeof(header));
    if (error != ALEA_OK) return error;
    if (memcmp(header, green_magic, sizeof(green_magic))) return ALEA_ERR_PARSE_ERROR;
    uint64_t words[header_words - 1];
    for (size_t i = 0; i < header_words - 1; ++i)
        words[i] = unpack_word(header + (i+1)*wire_word);
    for (size_t i = 0; i < 5; ++i)
        if (words[i] > SIZE_MAX) return ALEA_ERR_OVERFLOW;
    if (words[6] > SIZE_MAX) return ALEA_ERR_OVERFLOW;
    const size_t metadata_bytes = (size_t)words[6];
    alea_green_matrix_t m = {
        .detector_count = (size_t)words[0], .region_count = (size_t)words[1],
        .neutron_groups = (size_t)words[2], .photon_groups = (size_t)words[3],
        .sample_count = (size_t)words[4], .first_seed = words[5]
    };
    green_layout_t layout;
    error = matrix_layout(&m, &layout);
    if (error != ALEA_OK) return error == ALEA_ERR_INVALID_ARG ? ALEA_ERR_PARSE_ERROR : error;
    size_t expected_bytes;
    error = file_size(&layout, metadata_bytes, &expected_bytes);
    if (error != ALEA_OK) return error == ALEA_ERR_INVALID_ARG ? ALEA_ERR_PARSE_ERROR : error;
    if (actual_bytes != expected_bytes) return ALEA_ERR_PARSE_ERROR;
    if (metadata_bytes > SIZE_MAX - sizeof(owned_green_matrix_t) - 1 ||
        layout.value_bytes > SIZE_MAX - sizeof(owned_green_matrix_t) - 1 - metadata_bytes)
        return ALEA_ERR_OVERFLOW;

    owned_green_matrix_t* owned = malloc(sizeof(*owned) + layout.value_bytes + metadata_bytes + 1);
    if (!owned) return ALEA_ERR_OUT_OF_MEMORY;
    double* volumes = owned->values;
    double* direct = volumes + layout.volume_entries;
    double* scattered = direct + layout.direct_entries;
    char* metadata = (char*)(scattered + layout.scattered_entries);
    error = read_bytes(io, metadata, metadata_bytes);
    if (error != ALEA_OK) goto done;
    if (memchr(metadata, 0, metadata_bytes)) {
        error = ALEA_ERR_PARSE_ERROR;
        goto done;
    }
    metadata[metadata_bytes] = '\0';
    error = read_values(io, volumes, layout.volume_entries, true);
    if (error != ALEA_OK) goto done;
    error = read_values(io, direct, layout.direct_entries, false);
    if (error != ALEA_OK) goto done;
    error = read_values(io, scattered, layout.scattered_entries, false);
    if (error != ALEA_OK) goto done;

    unsigned char trailer[wire_word];
    if (fread(trailer, 1, sizeof(trailer), io->file) != sizeof(trailer)) {
        error = ferror(io->file) ? ALEA_ERR_FILE_READ : ALEA_ERR_PARSE_ERROR;
        goto done;
    }
    if (unpack_word(trailer) != io->checksum || fgetc(io->file) != EOF) {
        error = ALEA_ERR_PARSE_ERROR;
        goto done;
    }
    if (ferror(io->file)) {
        error = ALEA_ERR_FILE_READ;
        goto done;
    }
    m.metadata = metadata;
    m.volumes = volumes;
    m.direct = direct;
    m.scattered = scattered;
    owned->matrix = m;
    *out = &owned->matrix;
    return ALEA_OK;
done:
    free(owned);
    return error;
}

alea_error_t alea_green_matrix_read(const char* path, size_t max_bytes, alea_green_matrix_t** out) {
    if (!out) return ALEA_ERR_NULL_ARG;
    *out = NULL;
    if (!path) return ALEA_ERR_NULL_ARG;
    if (!path[0]) return ALEA_ERR_INVALID_ARG;
    if (!supported_binary64()) return ALEA_ERR_UNSUPPORTED;
    FILE* file = fopen(path, "rb");
    if (!file) return errno == ENOENT ? ALEA_ERR_FILE_NOT_FOUND : ALEA_ERR_FILE_READ;
    green_io_t io = {file, fnv_offset};
    size_t actual_bytes;
    alea_error_t error = read_file_size(file, max_bytes, &actual_bytes);
    if (error == ALEA_OK) error = read_payload(&io, actual_bytes, out);
    if (fclose(file) != 0 && error == ALEA_OK) {
        alea_green_matrix_destroy(*out);
        *out = NULL;
        error = ALEA_ERR_FILE_READ;
    }
    return error;
}

void alea_green_matrix_destroy(alea_green_matrix_t* matrix) {
    free((owned_green_matrix_t*)matrix);
}

static bool overlaps(const void* a, size_t size_a, const void* b, size_t size_b) {
    const uintptr_t x = (uintptr_t)a, y = (uintptr_t)b;
    return x <= y ? y - x < size_a : x - y < size_b;
}

alea_error_t alea_green_matrix_fold(const alea_green_matrix_t* matrix, const double* density,
    size_t profile_count, alea_rr_estimate_t* rates) {
    if (!matrix || !density || !rates || !matrix->volumes || !matrix->direct || !matrix->scattered)
        return ALEA_ERR_NULL_ARG;
    if (!profile_count) return ALEA_ERR_INVALID_ARG;
    green_layout_t layout;
    alea_error_t error = matrix_layout(matrix, &layout);
    if (error != ALEA_OK) return error;
    if (profile_count > SIZE_MAX / sizeof(double) / layout.profile_entries ||
        profile_count > SIZE_MAX / sizeof(*rates) / matrix->detector_count)
        return ALEA_ERR_OVERFLOW;
    const size_t rate_bytes = profile_count * matrix->detector_count * sizeof(*rates);
    if (overlaps(rates, rate_bytes, density, profile_count*layout.profile_entries*sizeof(*density)) ||
        overlaps(rates, rate_bytes, matrix, sizeof(*matrix)) ||
        overlaps(rates, rate_bytes, matrix->volumes, layout.volume_entries*sizeof(double)) ||
        overlaps(rates, rate_bytes, matrix->direct, layout.direct_entries*sizeof(double)) ||
        overlaps(rates, rate_bytes, matrix->scattered, layout.scattered_entries*sizeof(double)))
        return ALEA_ERR_INVALID_ARG;

    for (size_t p = 0; p < profile_count; ++p) {
        const double* profile = density + p*layout.profile_entries;
        for (size_t t = 0; t < matrix->detector_count; ++t) {
            const double* volumes = matrix->volumes + t*matrix->region_count;
            const size_t offset = t*layout.profile_entries;
            alea_rr_estimate_t estimate = {0};
            for (size_t s = 0; s < matrix->sample_count; ++s) {
                double rate;
                error = alea_rr_fold_profile(matrix->region_count, layout.groups, volumes, profile,
                    matrix->direct + offset, matrix->scattered + s*layout.direct_entries + offset, &rate);
                if (error != ALEA_OK) goto failed;
                error = alea_rr_update_estimate(&estimate, s+1, rate);
                if (error != ALEA_OK) goto failed;
            }
            if (matrix->sample_count == 1) estimate.standard_error = NAN;
            rates[p*matrix->detector_count + t] = estimate;
        }
    }
    return ALEA_OK;
failed:
    memset(rates, 0, rate_bytes);
    return error;
}
