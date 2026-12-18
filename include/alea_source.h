// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

/** @file alea_source.h
 * Prepared primary sources for fixed-source transport and data-free previews.
 */
#ifndef ALEA_SOURCE_H
#define ALEA_SOURCE_H

#include "alea_transport.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct alea_source alea_source_t;

typedef enum {
    ALEA_SOURCE_POINT, ALEA_SOURCE_BOX, ALEA_SOURCE_LINE,
    ALEA_SOURCE_SPHERE, ALEA_SOURCE_CYLINDER, ALEA_SOURCE_TOKAMAK_RZ,
    ALEA_SOURCE_CARTESIAN_MESH,
    ALEA_SOURCE_TORUS /* uniform circular torus centered at the origin about z */
} alea_source_space_t;
typedef enum { ALEA_SOURCE_MESH_DENSITY, ALEA_SOURCE_MESH_STRENGTH }
    alea_source_mesh_values_t;
typedef enum {
    ALEA_SOURCE_MONODIRECTIONAL, ALEA_SOURCE_ISOTROPIC,
    ALEA_SOURCE_CONE, ALEA_SOURCE_COSINE, ALEA_SOURCE_TABULATED_MU,
    ALEA_SOURCE_RADIAL
}
    alea_source_angle_t;
typedef enum { ALEA_SOURCE_PDF_HISTOGRAM, ALEA_SOURCE_PDF_LINEAR }
    alea_source_pdf_t;
typedef enum {
    ALEA_SOURCE_ENERGY_MONO, ALEA_SOURCE_ENERGY_LINES,
    ALEA_SOURCE_ENERGY_TABULATED
}
    alea_source_energy_t;

typedef struct {
    alea_nuc_particle_t particle;
    alea_source_space_t space;
    alea_source_angle_t angle;
    double position[3]; /* point, cm */
    double lower[3];    /* box, cm */
    double upper[3];    /* box, cm */
    double start[3];    /* line endpoint, cm */
    double end[3];      /* line endpoint, cm */
    double center[3];   /* spherical volume center, cm */
    double base[3];     /* cylindrical volume base center, cm */
    double axis[3];     /* cylinder base-to-top vector, cm */
    const double* r_edges; /* tokamak R edges, cm; strictly increasing >= 0 */
    size_t r_edge_count;
    const double* z_edges; /* tokamak Z edges, cm; strictly increasing */
    size_t z_edge_count;
    const double* rz_emissivity; /* (R bin, Z bin), R-major, per cm^3 */
    double phi_min; /* tokamak toroidal sector, radians */
    double phi_max; /* > phi_min, span <= 2*pi; both zero means full torus */
    const double* mesh_edges[3]; /* x,y,z edges in cm, each increasing */
    size_t mesh_edge_count[3];
    const double* mesh_values; /* (x bin,y bin,z bin), z fastest */
    alea_source_mesh_values_t mesh_value_mode; /* density/cm^3 or voxel strength */
    double inner_radius; /* shell inner radius (zero for full volume), or torus minor radius, cm */
    double outer_radius; /* shell outer radius, or torus major radius, cm */
    double direction[3]; /* mono direction or cone/cosine/tabulated axis */
    double cone_half_angle; /* cone half-angle in radians, [0, pi] */
    const double* angle_mu; /* tabulated polar cosine coordinates, [-1, 1] */
    const double* angle_pdf; /* density per unit mu; copied at preparation */
    size_t angle_count; /* tabulated coordinates and densities */
    alea_source_pdf_t angle_interpolation; /* histogram or linear */
    double angle_origin[3]; /* radial direction origin, cm */
    int radial_inward; /* radial: point toward origin when nonzero */
    double energy; /* constant MeV; positive */
    alea_source_energy_t energy_type; /* zero: mono */
    const double* energy_values; /* lines: energies; tabulated: MeV knots */
    const double* energy_weights; /* lines: masses; tabulated: density/MeV */
    size_t energy_count; /* lines: >=1; tabulated: >=2 */
    alea_source_pdf_t energy_interpolation; /* tabulated: histogram or linear */
    double time;   /* constant seconds */
    double weight; /* positive; one for an unbiased physical source */
} alea_source_spec_t;

/** Validate and copy a source. No geometry or nuclear data is required.
 * An accepted source owns its description and may be reused across runs. */
alea_error_t alea_source_prepare(const alea_source_spec_t* spec,
                                 alea_source_t** output);
/** Prepare a physically isotropic source with optional angular importance
 * sampling toward a sphere. The center and positive radius are finite in cm.
 * Outside the sphere, fraction in [0, 1) selects a uniform solid-angle cone
 * toward the sphere and the remaining probability selects isotropic emission.
 * Both branches use the full mixture density to correct the particle weight.
 * Fraction zero and positions inside or on the sphere use ordinary isotropic
 * sampling. Unrepresentable cones or weights return ALEA_ERR_OVERFLOW during
 * preparation for a point source or when sampling an extended source. */
alea_error_t alea_source_prepare_sphere_bias(const alea_source_spec_t* spec,
    const double center[3], double radius, double fraction,
    alea_source_t** output);
/** Build a weighted source mixture. On success the mixture takes ownership of
 * all distinct component handles; on failure the caller retains them.
 * Strengths are nonnegative physical rates or relative intensities, not
 * particle weights. At least one strength must be positive. */
alea_error_t alea_source_mixture_prepare(alea_source_t* const* components,
    const double* strengths, size_t count, alea_source_t** output);
void alea_source_free(alea_source_t* source);
uint32_t alea_source_particle_mask(const alea_source_t* source);
/** Integrated tokamak or Cartesian-mesh emission strength. Units follow the
 * input (e.g. particles/s when density is particles/cm^3/s or voxel strengths
 * are particles/s). Returns INVALID_ARG for other source types. */
alea_error_t alea_source_integrated_emissivity(const alea_source_t* source,
                                               double* output);

/** Sample a global history ID. Seed/history identity is shared with transport.
 * This function also has the signature of alea_transport_source_sampler_fn. */
alea_error_t alea_source_sample(void* source, uint64_t seed,
                                uint32_t history_id,
                                alea_transport_source_t* output);

/** Sample consecutive global history IDs into caller-owned storage. */
alea_error_t alea_source_sample_batch(const alea_source_t* source,
    uint64_t seed, uint32_t history_offset, uint32_t count,
    alea_transport_source_t* output);

#ifdef __cplusplus
}
#endif

#endif
