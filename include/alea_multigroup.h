// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

/** @file alea_multigroup.h
 * Material data shared by forward and adjoint multigroup transport.
 */
#ifndef ALEA_MULTIGROUP_H
#define ALEA_MULTIGROUP_H

#include "alea_nucdata.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    const double* total;    /* G macroscopic totals, 1/cm */
    const double* transfer; /* G*G forward expected production, 1/cm;
                             * transfer[incoming*G + outgoing] */
} alea_mg_material_t;

/** Combine already collapsed neutron nuclides into macroscopic cell data.
 * All inputs must use identical descending group bounds. Number densities
 * are atoms/(barn cm); nuclide group cross sections are barns. Fission data
 * are rejected because the current collapse does not include fission in its
 * production matrix. Thermal and angular approximations of the supplied
 * collapsed data remain in effect.
 *
 * The caller owns total[G] and transfer[G*G], which are overwritten only on
 * success. Set an alea_mg_material_t to these arrays for transport. */
alea_error_t alea_mg_neutron_material_build(
    const alea_nuc_multigroup_t* const* nuclides,
    const double* number_densities, size_t nuclide_count,
    size_t groups, double* total, double* transfer);

/** Forward neutron and photon diagonal blocks and prompt neutron-induced
 * photon production, all in 1/cm. Existing constructors use the same order L
 * for each block. The configured constructor accepts a separate L for each
 * block. For N neutron and P photon groups, the diagonal inputs are total[G] and
 * transfer[L+1][G][G] for G=N or P, with incoming group first. Optional
 * neutron_excess[N] and photon_excess[P] default to zero. Provide both
 * prompt_production[N] before cutoff and prompt_transfer[L+1][N][P], or
 * neither to disable coupling. Use the same group edges and incident
 * weighting across blocks. There is no photon-to-neutron feedback.
 */
typedef struct {
    alea_mg_material_t neutron, photon;
    const double *neutron_excess, *photon_excess;
    const double *prompt_production, *prompt_transfer;
} alea_mg_coupled_material_t;

typedef struct alea_mg_coupled alea_mg_coupled_t;

typedef enum {
    ALEA_MG_SOLVER_CLASSIC = 0,
    ALEA_MG_SOLVER_COMPACT = 1,
    ALEA_MG_SOLVER_AUTO = 2
} alea_mg_solver_t;

typedef struct {
    size_t neutron_order, photon_order, prompt_order;
    alea_mg_solver_t solver;
} alea_mg_angular_config_t;

/** Copy and validate all blocks for repeated solves. Each region in cell
 * index order selects one material by zero-based index, or SIZE_MAX for
 * vacuum. Regions sharing an index share the copied transfer matrix.
 * On success the caller owns *out and may release the input arrays.
 * On failure *out is NULL. Destroying a NULL model is safe. */
alea_error_t alea_mg_coupled_create(size_t neutron_groups, size_t photon_groups,
    size_t order, const alea_mg_coupled_material_t* materials, size_t material_count,
    const size_t* region_material, size_t region_count, alea_mg_coupled_t** out);
void alea_mg_coupled_destroy(alea_mg_coupled_t* model);

/** Configure stratified Random Ray chord sampling for a coupled model.
 * The focus center and radius are in global cm, and fraction is strictly
 * between zero and one. The center is copied. Each solve requires at least
 * two chords and a focus sphere contained in the outer sampling sphere.
 * Of N chords, floor(N * fraction) target the focus, clamped to [1, N-1].
 * The others sample the whole sphere. All chords extend to the outer
 * boundary. The solver applies the sampling correction to volumes, flux
 * integrals and detector scores. Keep the focus fixed for a forward and
 * adjoint pair. Excessive focusing can leave other regions unsampled.
 * Pass a NULL center and zero radius and fraction to restore uniform
 * sampling. Configure the model before solving and synchronize mutations
 * with all solves that use it. */
alea_error_t alea_mg_coupled_set_ray_focus(alea_mg_coupled_t* model,
    const double center[3], double radius, double fraction);

/** Local source coordinates in cm. X, Y and Z use the corresponding
 * Cartesian coordinate relative to center. SPHERE uses distance to center.
 * CYLINDER_Z uses distance to the z-parallel axis through center. */
typedef enum {
    ALEA_MG_MESH_X, ALEA_MG_MESH_Y, ALEA_MG_MESH_Z,
    ALEA_MG_MESH_SPHERE, ALEA_MG_MESH_CYLINDER_Z
} alea_mg_mesh_kind_t;

typedef struct {
    alea_mg_mesh_kind_t kind;
    double center[3];
    size_t cut_count;
    const double* cuts;
} alea_mg_source_mesh_t;

/** Create a coupled model with an independent subdivision of each CSG cell.
 * Supply one material index (SIZE_MAX for void) and one mesh per cell in
 * cell index order. Zero cuts leaves a cell intact. Otherwise provide finite
 * center coordinates and strictly increasing cuts in cm, positive for radii.
 * Each cell contributes cut_count+1 regions in order of increasing coordinate.
 * A point on a cut belongs to the higher bin. The cell clips the outer bins.
 * Arrays are copied. Materials are shared across regions of the same cell.
 *
 * Size all coupled solver arrays by the returned model's region count.
 * Supply physical volumes of the clipped regions to detector calls. Choose
 * cuts inside the cell. An empty or unsampled region fails the solve with
 * ALEA_ERR_INVALID_STATE. This constructor does not modify the CSG system.
 */
alea_error_t alea_mg_coupled_create_meshed(size_t neutron_groups, size_t photon_groups,
    size_t order, const alea_mg_coupled_material_t* materials, size_t material_count,
    const size_t* cell_material, const alea_mg_source_mesh_t* meshes,
    size_t cell_count, alea_mg_coupled_t** out);

typedef struct {
    double lo[3], hi[3];
    size_t cut_count[3];
    const double* cuts[3];
    int remainder;
} alea_mg_refinement_box_t;

/** Create a coupled model with one mesh and one refinement box per cell.
 * A box with zero bounds, cut counts and remainder keeps the original mesh.
 * An active box requires a zero-cut mesh and uses global coordinates in cm.
 * The box is half-open [lo, hi) on each axis, with finite lo < hi.
 * Supply strictly increasing cuts strictly between lo and hi on each axis.
 * Inputs are copied. CSG clips the bins, numbered in cell index order,
 * with x outermost, then y, and z varying fastest.
 * With remainder = 1, all parts of the cell outside the box share one final
 * region. With remainder = 0, the box must cover the cell. A track segment
 * outside that coverage fails the solve with ALEA_ERR_INVALID_STATE, apart
 * from numerical roundoff at CSG endpoints.
 * As with create_meshed, size arrays by region count and supply physical
 * volumes of the clipped regions to detector calls. */
alea_error_t alea_mg_coupled_create_refined(size_t neutron_groups, size_t photon_groups,
    size_t order, const alea_mg_coupled_material_t* materials, size_t material_count,
    const size_t* cell_material, const alea_mg_source_mesh_t* meshes,
    const alea_mg_refinement_box_t* boxes, size_t cell_count, alea_mg_coupled_t** out);

/** Create a coupled model with independent transfer orders in [0, 32].
 * Each input block supplies exactly its configured order plus one planes.
 * The copied matrices are padded with zeros through the largest order.
 * Classic uses that largest basis for both species. Compact stores each
 * species' moments through the larger of its scattering and prompt orders.
 * Auto chooses Compact when it reduces the number of stored moments.
 * Per-region moments are ordered by neutron groups, then photon groups.
 * Meshes and boxes may each be NULL to omit that subdivision. With both
 * present, active boxes require zero mesh cuts in their cells.
 * On success the caller owns *out and may release the input arrays.
 * On failure *out is NULL. */
alea_error_t alea_mg_coupled_create_configured(size_t neutron_groups, size_t photon_groups,
    const alea_mg_angular_config_t* config,
    const alea_mg_coupled_material_t* materials, size_t material_count,
    const size_t* cell_material, const alea_mg_source_mesh_t* meshes,
    const alea_mg_refinement_box_t* boxes, size_t cell_count, alea_mg_coupled_t** out);

size_t alea_mg_coupled_region_count(const alea_mg_coupled_t* model);

/** Return the resolved solver, or Classic for a NULL model. */
alea_mg_solver_t alea_mg_coupled_solver(const alea_mg_coupled_t* model);

/** Return the stored harmonic coefficients per region, or zero for NULL. */
size_t alea_mg_coupled_moments_per_region(const alea_mg_coupled_t* model);

#ifdef __cplusplus
}
#endif

#endif
