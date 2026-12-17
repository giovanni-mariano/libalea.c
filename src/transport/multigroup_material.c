// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

#include "alea_multigroup.h"
#include "coupled_internal.h"
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

alea_error_t alea_mg_neutron_material_build(
    const alea_nuc_multigroup_t* const* nuclides,
    const double* number_densities, size_t nuclide_count,
    size_t groups, double* total, double* transfer) {
    if (!nuclides || !number_densities || !total || !transfer)
        return ALEA_ERR_NULL_ARG;
    if (!nuclide_count || !groups || groups > INT32_MAX ||
        groups > SIZE_MAX/groups)
        return ALEA_ERR_INVALID_ARG;
    const alea_nuc_multigroup_t* reference = nuclides[0];
    if (!reference || reference->n_groups != (int)groups ||
        !reference->bounds) return ALEA_ERR_INVALID_ARG;
    for (size_t g = 0; g <= groups; ++g) {
        if (!isfinite(reference->bounds[g]) || reference->bounds[g] < 0.0 ||
            (g && reference->bounds[g - 1] <= reference->bounds[g]))
            return ALEA_ERR_INVALID_ARG;
    }
    for (size_t i = 0; i < nuclide_count; ++i) {
        const alea_nuc_multigroup_t* mg = nuclides[i];
        if (!mg || mg->n_groups != (int)groups || !mg->bounds ||
            !mg->sigma_t || !mg->sigma_f || !mg->nu_sigma_f || !mg->scatter ||
            !isfinite(number_densities[i]) || number_densities[i] < 0.0)
            return ALEA_ERR_INVALID_ARG;
        for (size_t g = 0; g <= groups; ++g)
            if (mg->bounds[g] != reference->bounds[g])
                return ALEA_ERR_INVALID_ARG;
        for (size_t g = 0; g < groups; ++g) {
            if (!isfinite(mg->sigma_t[g]) || mg->sigma_t[g] < 0.0 ||
                !isfinite(mg->sigma_f[g]) || mg->sigma_f[g] < 0.0 ||
                !isfinite(mg->nu_sigma_f[g]) || mg->nu_sigma_f[g] < 0.0)
                return ALEA_ERR_INVALID_ARG;
            if (mg->sigma_f[g] > 0.0 || mg->nu_sigma_f[g] > 0.0)
                return ALEA_ERR_UNSUPPORTED;
            for (size_t h = 0; h < groups; ++h) {
                double xs = mg->scatter[g*groups + h];
                if (!isfinite(xs) || xs < 0.0 ||
                    (mg->sigma_t[g] == 0.0 && xs > 0.0))
                    return ALEA_ERR_INVALID_ARG;
            }
        }
    }
    size_t matrix_size = groups*groups;
    if (groups > SIZE_MAX - matrix_size ||
        groups + matrix_size > SIZE_MAX/sizeof(double))
        return ALEA_ERR_OVERFLOW;
    double* scratch = calloc(groups + matrix_size, sizeof(double));
    if (!scratch) return ALEA_ERR_OUT_OF_MEMORY;
    double* sum_total = scratch;
    double* sum_transfer = scratch + groups;
    alea_error_t err = ALEA_OK;
    for (size_t i = 0; i < nuclide_count; ++i) {
        const alea_nuc_multigroup_t* mg = nuclides[i];
        double density = number_densities[i];
        for (size_t g = 0; g < groups; ++g) {
            sum_total[g] += density * mg->sigma_t[g];
            if (!isfinite(sum_total[g])) { err = ALEA_ERR_OVERFLOW; break; }
        }
        if (err != ALEA_OK) break;
        for (size_t j = 0; j < matrix_size; ++j) {
            sum_transfer[j] += density * mg->scatter[j];
            if (!isfinite(sum_transfer[j])) { err = ALEA_ERR_OVERFLOW; break; }
        }
        if (err != ALEA_OK) break;
    }
    if (err == ALEA_OK) {
        memcpy(total, sum_total, groups*sizeof(double));
        memcpy(transfer, sum_transfer, matrix_size*sizeof(double));
    }
    free(scratch);
    return err;
}

static double optional_coefficient(const double* coefficients, size_t group) {
    return coefficients ? coefficients[group] : 0.0;
}

static bool pack_transfer_row(const double* input, size_t input_plane,
    double* packed, size_t packed_plane, size_t columns, size_t order,
    double limit, double* combined_sum) {
    double sum = 0.0;
    for (size_t h = 0; h < columns; ++h) {
        double p0 = input[h];
        if (!isfinite(p0) || p0 < 0.0) return false;
        sum += p0;
        *combined_sum += p0;
        packed[h] = p0;
    }
    if (!isfinite(*combined_sum) ||
        (sum > limit && (limit == 0.0 || (sum - limit)/limit > 1e-13)))
        return false;

    for (size_t l = 1; l <= order; ++l) {
        for (size_t h = 0; h < columns; ++h) {
            double moment = input[l*input_plane + h];
            if (!isfinite(moment) || fabs(moment) > input[h]) return false;
            packed[l*packed_plane + h] = moment;
        }
    }
    return true;
}

static bool pack_coupled_material(const alea_mg_coupled_t* model,
    const alea_mg_angular_config_t* config, const alea_mg_coupled_material_t* material,
    double* storage) {
    if (!material->neutron.total || !material->neutron.transfer ||
        !material->photon.total || !material->photon.transfer ||
        (material->prompt_production == NULL) != (material->prompt_transfer == NULL))
        return false;

    size_t neutrons = model->neutron_groups;
    size_t photons = model->photon_groups;
    size_t groups = neutrons + photons;
    size_t plane = groups*groups;
    double* transfer = storage + groups;
    for (size_t g = 0; g < groups; ++g) {
        bool neutron = g < neutrons;
        const alea_mg_material_t* diagonal = neutron ? &material->neutron : &material->photon;
        size_t first = neutron ? 0 : neutrons;
        size_t width = neutron ? neutrons : photons;
        size_t order = neutron ? config->neutron_order : config->photon_order;
        size_t incident = g - first;
        double total = diagonal->total[incident];
        double extra = optional_coefficient(neutron ? material->neutron_excess :
            material->photon_excess, incident);
        double production = neutron ? optional_coefficient(material->prompt_production, incident) : 0.0;
        if (!isfinite(total) || total < 0.0 || !isfinite(extra) || extra < 0.0 ||
            !isfinite(production) || production < 0.0 ||
            (total == 0.0 && (extra > 0.0 || production > 0.0)))
            return false;

        /* The packed excess is used with the total during the coupled solve. */
        if (!isfinite(total + (extra + production))) return false;
        storage[g] = total;
        double row_sum = 0.0;
        double* packed_row = transfer + g*groups;
        if (!pack_transfer_row(diagonal->transfer + incident*width, width*width,
                packed_row + first, plane, width, order, total + extra, &row_sum))
            return false;
        if (neutron && material->prompt_transfer &&
            !pack_transfer_row(material->prompt_transfer + incident*photons, neutrons*photons,
                packed_row + neutrons, plane, photons, config->prompt_order, production, &row_sum))
            return false;
    }
    return true;
}

static alea_error_t coupled_dimensions(size_t neutron_groups, size_t photon_groups,
    size_t order, size_t material_count, size_t region_count, size_t* material_values) {
    if (!neutron_groups || !photon_groups || order > 32 || !region_count)
        return ALEA_ERR_INVALID_ARG;

    if (neutron_groups > SIZE_MAX - photon_groups) return ALEA_ERR_OVERFLOW;
    size_t groups = neutron_groups + photon_groups;
    size_t max_values = SIZE_MAX/sizeof(double);
    if (groups > max_values || groups > (max_values - groups)/groups/(order + 1) ||
        region_count > max_values/groups || region_count > SIZE_MAX/sizeof(alea_mg_material_t) ||
        region_count > SIZE_MAX/sizeof(size_t) || material_count > SIZE_MAX/sizeof(alea_mg_coupled_material_t))
        return ALEA_ERR_OVERFLOW;
    size_t values = groups + (order + 1)*groups*groups;
    if (material_count > max_values/values) return ALEA_ERR_OVERFLOW;
    if (material_values) *material_values = values;
    return ALEA_OK;
}

static size_t larger_order(size_t a, size_t b) {
    return a > b ? a : b;
}

static alea_error_t create_coupled(size_t neutron_groups, size_t photon_groups, size_t order,
    const alea_mg_angular_config_t* config, const alea_mg_coupled_material_t* materials,
    size_t material_count, const size_t* region_material, size_t region_count,
    alea_mg_coupled_t** out) {
    size_t material_values;
    alea_error_t err = coupled_dimensions(neutron_groups, photon_groups, order,
        material_count, region_count, &material_values);
    if (err != ALEA_OK) return err;
    size_t groups = neutron_groups + photon_groups;

    for (size_t r = 0; r < region_count; ++r) {
        size_t index = region_material[r];
        if (index != SIZE_MAX && index >= material_count) return ALEA_ERR_INVALID_ARG;
    }

    alea_mg_coupled_t* model = calloc(1, sizeof(*model));
    if (!model) return ALEA_ERR_OUT_OF_MEMORY;
    model->neutron_groups = neutron_groups;
    model->photon_groups = photon_groups;
    model->order = order;
    size_t neutron_order = larger_order(config->neutron_order, config->prompt_order);
    size_t photon_order = larger_order(config->photon_order, config->prompt_order);
    model->solver = config->solver;
    if (model->solver == ALEA_MG_SOLVER_AUTO)
        model->solver = neutron_order != photon_order ? ALEA_MG_SOLVER_COMPACT : ALEA_MG_SOLVER_CLASSIC;
    if (model->solver == ALEA_MG_SOLVER_CLASSIC)
        neutron_order = photon_order = order;
    model->neutron_moments = (neutron_order + 1)*(neutron_order + 1);
    model->photon_moments = (photon_order + 1)*(photon_order + 1);
    model->region_count = region_count;
    model->cell_count = region_count;
    model->regions = calloc(region_count, sizeof(*model->regions));
    model->excess = calloc(region_count*groups, sizeof(*model->excess));
    if (material_count)
        model->storage = calloc(material_count*material_values, sizeof(*model->storage));
    if (!model->regions || !model->excess || (material_count && !model->storage)) {
        alea_mg_coupled_destroy(model);
        return ALEA_ERR_OUT_OF_MEMORY;
    }

    for (size_t m = 0; m < material_count; ++m) {
        if (!pack_coupled_material(model, config, &materials[m], model->storage + m*material_values)) {
            alea_mg_coupled_destroy(model);
            return ALEA_ERR_INVALID_ARG;
        }
    }
    for (size_t r = 0; r < region_count; ++r) {
        size_t index = region_material[r];
        if (index == SIZE_MAX) continue;
        const double* total = model->storage + index*material_values;
        model->regions[r] = (alea_mg_material_t){.total = total, .transfer = total + groups};
        const alea_mg_coupled_material_t* material = &materials[index];
        double* excess = model->excess + r*groups;
        for (size_t g = 0; g < neutron_groups; ++g)
            excess[g] = optional_coefficient(material->neutron_excess, g) +
                optional_coefficient(material->prompt_production, g);
        if (material->photon_excess)
            memcpy(excess + neutron_groups, material->photon_excess, photon_groups*sizeof(*excess));
    }

    *out = model;
    return ALEA_OK;
}

static bool valid_source_mesh(const alea_mg_source_mesh_t* mesh) {
    if (!mesh->cut_count) return true;
    if (!mesh->cuts || !isfinite(mesh->center[0]) || !isfinite(mesh->center[1]) ||
        !isfinite(mesh->center[2]))
        return false;

    switch (mesh->kind) {
    case ALEA_MG_MESH_X:
    case ALEA_MG_MESH_Y:
    case ALEA_MG_MESH_Z:
        break;
    case ALEA_MG_MESH_SPHERE:
    case ALEA_MG_MESH_CYLINDER_Z:
        if (!(mesh->cuts[0] > 0.0)) return false;
        break;
    default:
        return false;
    }

    for (size_t i = 0; i < mesh->cut_count; ++i) {
        if (!isfinite(mesh->cuts[i]) || (i && mesh->cuts[i] <= mesh->cuts[i - 1]))
            return false;
    }
    return true;
}

static bool active_box(const alea_mg_refinement_box_t* box) {
    for (size_t axis = 0; axis < 3; ++axis)
        if (box->lo[axis] != 0 || box->hi[axis] != 0 || box->cut_count[axis]) return true;
    return box->remainder != 0;
}

static bool valid_refinement_box(const alea_mg_refinement_box_t* box) {
    if (box->remainder != 0 && box->remainder != 1) return false;
    for (size_t axis = 0; axis < 3; ++axis) {
        double previous = box->lo[axis], hi = box->hi[axis];
        if (!isfinite(previous) || !isfinite(hi) || !(previous < hi) ||
            (box->cut_count[axis] && !box->cuts[axis]))
            return false;
        for (size_t i = 0; i < box->cut_count[axis]; ++i) {
            double cut = box->cuts[axis][i];
            if (!(previous < cut && cut < hi)) return false;
            previous = cut;
        }
    }
    return true;
}

static bool add_cuts(size_t* total, size_t count) {
    if (count > SIZE_MAX/sizeof(double) - *total) return false;
    *total += count;
    return true;
}

static const double* copy_cuts(double* storage, size_t* offset, const double* cuts, size_t count) {
    double* destination = storage + *offset;
    memcpy(destination, cuts, count*sizeof(*destination));
    *offset += count;
    return destination;
}

static alea_error_t create_partitioned(size_t neutron_groups, size_t photon_groups, size_t order,
    const alea_mg_angular_config_t* config, const alea_mg_coupled_material_t* materials,
    size_t material_count, const size_t* cell_material, const alea_mg_source_mesh_t* meshes,
    const alea_mg_refinement_box_t* boxes, size_t cell_count, alea_mg_coupled_t** out) {
    alea_error_t err = coupled_dimensions(neutron_groups, photon_groups, order,
        material_count, cell_count, NULL);
    if (err != ALEA_OK) return err;
    if (cell_count > SIZE_MAX/sizeof(*meshes) || (boxes && cell_count > SIZE_MAX/sizeof(*boxes)))
        return ALEA_ERR_OVERFLOW;

    const alea_mg_source_mesh_t unsplit = {0};
    size_t region_count = 0, cut_count = 0;
    for (size_t c = 0; c < cell_count; ++c) {
        const alea_mg_source_mesh_t* mesh = meshes ? &meshes[c] : &unsplit;
        size_t count;
        if (boxes && active_box(&boxes[c])) {
            if (mesh->cut_count) return ALEA_ERR_INVALID_ARG;
            if (!alea_mg_box_region_count(&boxes[c], &count)) return ALEA_ERR_OVERFLOW;
            for (size_t axis = 0; axis < 3; ++axis)
                if (!add_cuts(&cut_count, boxes[c].cut_count[axis])) return ALEA_ERR_OVERFLOW;
        } else {
            if (!add_cuts(&cut_count, mesh->cut_count)) return ALEA_ERR_OVERFLOW;
            count = mesh->cut_count + 1;
        }
        if (count > SIZE_MAX - region_count) return ALEA_ERR_OVERFLOW;
        region_count += count;
    }
    err = coupled_dimensions(neutron_groups, photon_groups, order,
        material_count, region_count, NULL);
    if (err != ALEA_OK) return err;

    for (size_t c = 0; c < cell_count; ++c) {
        size_t index = cell_material[c];
        if (index != SIZE_MAX && index >= material_count) return ALEA_ERR_INVALID_ARG;
        if (boxes && active_box(&boxes[c])) {
            if (!valid_refinement_box(&boxes[c])) return ALEA_ERR_INVALID_ARG;
        } else if (meshes && !valid_source_mesh(&meshes[c])) {
            return ALEA_ERR_INVALID_ARG;
        }
    }

    size_t* region_material = malloc(region_count*sizeof(*region_material));
    size_t* first_region = malloc(cell_count*sizeof(*first_region));
    if (!region_material || !first_region) {
        free(first_region);
        free(region_material);
        return ALEA_ERR_OUT_OF_MEMORY;
    }
    size_t region = 0;
    for (size_t c = 0; c < cell_count; ++c) {
        size_t count = meshes ? meshes[c].cut_count + 1 : 1;
        if (boxes && active_box(&boxes[c])) alea_mg_box_region_count(&boxes[c], &count);
        first_region[c] = region;
        for (size_t i = 0; i < count; ++i)
            region_material[region++] = cell_material[c];
    }

    alea_mg_coupled_t* model;
    err = create_coupled(neutron_groups, photon_groups, order, config, materials,
        material_count, region_material, region_count, &model);
    free(region_material);
    if (err != ALEA_OK) {
        free(first_region);
        return err;
    }

    /* A zero-cut mesh maps an unsplit cell through first_region after any earlier splits. */
    model->meshes = calloc(cell_count, sizeof(*model->meshes));
    model->first_region = first_region;
    if (boxes) model->boxes = calloc(cell_count, sizeof(*model->boxes));
    if (cut_count) model->cuts = malloc(cut_count*sizeof(*model->cuts));
    if (!model->meshes || (boxes && !model->boxes) || (cut_count && !model->cuts)) {
        alea_mg_coupled_destroy(model);
        return ALEA_ERR_OUT_OF_MEMORY;
    }
    model->cell_count = cell_count;
    size_t offset = 0;
    for (size_t c = 0; c < cell_count; ++c) {
        if (boxes && active_box(&boxes[c])) {
            model->boxes[c] = boxes[c];
            for (size_t axis = 0; axis < 3; ++axis) {
                size_t count = boxes[c].cut_count[axis];
                model->boxes[c].cuts[axis] = count
                    ? copy_cuts(model->cuts, &offset, boxes[c].cuts[axis], count) : NULL;
            }
        } else if (meshes && meshes[c].cut_count) {
            model->meshes[c] = meshes[c];
            model->meshes[c].cuts = copy_cuts(model->cuts, &offset, meshes[c].cuts, meshes[c].cut_count);
        }
    }
    *out = model;
    return ALEA_OK;
}

alea_error_t alea_mg_coupled_create_configured(size_t neutron_groups, size_t photon_groups,
    const alea_mg_angular_config_t* config,
    const alea_mg_coupled_material_t* materials, size_t material_count,
    const size_t* cell_material, const alea_mg_source_mesh_t* meshes,
    const alea_mg_refinement_box_t* boxes, size_t cell_count, alea_mg_coupled_t** out) {
    if (!out) return ALEA_ERR_NULL_ARG;
    *out = NULL;
    if (!config || !cell_material || (material_count && !materials)) return ALEA_ERR_NULL_ARG;
    if (config->solver != ALEA_MG_SOLVER_CLASSIC && config->solver != ALEA_MG_SOLVER_COMPACT &&
        config->solver != ALEA_MG_SOLVER_AUTO) return ALEA_ERR_INVALID_ARG;

    size_t order = larger_order(config->prompt_order,
        larger_order(config->neutron_order, config->photon_order));
    if (meshes || boxes)
        return create_partitioned(neutron_groups, photon_groups, order, config, materials,
            material_count, cell_material, meshes, boxes, cell_count, out);
    return create_coupled(neutron_groups, photon_groups, order, config, materials,
        material_count, cell_material, cell_count, out);
}

alea_error_t alea_mg_coupled_create(size_t neutron_groups, size_t photon_groups,
    size_t order, const alea_mg_coupled_material_t* materials, size_t material_count,
    const size_t* region_material, size_t region_count, alea_mg_coupled_t** out) {
    const alea_mg_angular_config_t config = {order, order, order, ALEA_MG_SOLVER_CLASSIC};
    return alea_mg_coupled_create_configured(neutron_groups, photon_groups, &config, materials,
        material_count, region_material, NULL, NULL, region_count, out);
}

alea_error_t alea_mg_coupled_create_meshed(size_t neutron_groups, size_t photon_groups,
    size_t order, const alea_mg_coupled_material_t* materials, size_t material_count,
    const size_t* cell_material, const alea_mg_source_mesh_t* meshes,
    size_t cell_count, alea_mg_coupled_t** out) {
    if (!meshes) {
        if (out) *out = NULL;
        return ALEA_ERR_NULL_ARG;
    }
    const alea_mg_angular_config_t config = {order, order, order, ALEA_MG_SOLVER_CLASSIC};
    return alea_mg_coupled_create_configured(neutron_groups, photon_groups, &config, materials,
        material_count, cell_material, meshes, NULL, cell_count, out);
}

alea_error_t alea_mg_coupled_create_refined(size_t neutron_groups, size_t photon_groups,
    size_t order, const alea_mg_coupled_material_t* materials, size_t material_count,
    const size_t* cell_material, const alea_mg_source_mesh_t* meshes,
    const alea_mg_refinement_box_t* boxes, size_t cell_count, alea_mg_coupled_t** out) {
    if (!meshes || !boxes) {
        if (out) *out = NULL;
        return ALEA_ERR_NULL_ARG;
    }
    const alea_mg_angular_config_t config = {order, order, order, ALEA_MG_SOLVER_CLASSIC};
    return alea_mg_coupled_create_configured(neutron_groups, photon_groups, &config, materials,
        material_count, cell_material, meshes, boxes, cell_count, out);
}

size_t alea_mg_coupled_region_count(const alea_mg_coupled_t* model) {
    return model ? model->region_count : 0;
}

alea_mg_solver_t alea_mg_coupled_solver(const alea_mg_coupled_t* model) {
    return model ? model->solver : ALEA_MG_SOLVER_CLASSIC;
}

size_t alea_mg_coupled_moments_per_region(const alea_mg_coupled_t* model) {
    return model ? model->neutron_groups*model->neutron_moments +
        model->photon_groups*model->photon_moments : 0;
}

alea_error_t alea_mg_coupled_set_ray_focus(alea_mg_coupled_t* model,
    const double center[3], double radius, double fraction) {
    if (!model) return ALEA_ERR_NULL_ARG;
    if (!center) {
        if (radius != 0 || fraction != 0) return ALEA_ERR_INVALID_ARG;
        model->ray_focus = (alea_mg_ray_focus_t){0};
        return ALEA_OK;
    }
    if (!(radius > 0) || !isfinite(radius) || !(fraction > 0 && fraction < 1))
        return ALEA_ERR_INVALID_ARG;
    for (size_t axis = 0; axis < 3; ++axis)
        if (!isfinite(center[axis])) return ALEA_ERR_INVALID_ARG;
    model->ray_focus = (alea_mg_ray_focus_t){{center[0], center[1], center[2]}, radius, fraction};
    return ALEA_OK;
}

void alea_mg_coupled_destroy(alea_mg_coupled_t* model) {
    if (!model) return;
    free(model->boxes);
    free(model->cuts);
    free(model->first_region);
    free(model->meshes);
    free(model->storage);
    free(model->excess);
    free(model->regions);
    free(model);
}
