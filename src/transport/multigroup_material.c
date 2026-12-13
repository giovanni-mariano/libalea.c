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
    const alea_mg_coupled_material_t* material, double* storage) {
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
                packed_row + first, plane, width, model->order, total + extra, &row_sum))
            return false;
        if (neutron && material->prompt_transfer &&
            !pack_transfer_row(material->prompt_transfer + incident*photons, neutrons*photons,
                packed_row + neutrons, plane, photons, model->order, production, &row_sum))
            return false;
    }
    return true;
}

alea_error_t alea_mg_coupled_create(size_t neutron_groups, size_t photon_groups,
    size_t order, const alea_mg_coupled_material_t* materials, size_t material_count,
    const size_t* region_material, size_t region_count, alea_mg_coupled_t** out) {
    if (!out) return ALEA_ERR_NULL_ARG;
    *out = NULL;
    if (!region_material || (material_count && !materials)) return ALEA_ERR_NULL_ARG;
    if (!neutron_groups || !photon_groups || order > 32 || !region_count)
        return ALEA_ERR_INVALID_ARG;

    if (neutron_groups > SIZE_MAX - photon_groups) return ALEA_ERR_OVERFLOW;
    size_t groups = neutron_groups + photon_groups;
    size_t max_values = SIZE_MAX/sizeof(double);
    if (groups > max_values || groups > (max_values - groups)/groups/(order + 1) ||
        region_count > max_values/groups || region_count > SIZE_MAX/sizeof(alea_mg_material_t) ||
        region_count > SIZE_MAX/sizeof(*region_material) || material_count > SIZE_MAX/sizeof(*materials))
        return ALEA_ERR_OVERFLOW;
    size_t material_values = groups + (order + 1)*groups*groups;
    if (material_count > max_values/material_values) return ALEA_ERR_OVERFLOW;

    for (size_t r = 0; r < region_count; ++r) {
        size_t index = region_material[r];
        if (index != SIZE_MAX && index >= material_count) return ALEA_ERR_INVALID_ARG;
    }

    alea_mg_coupled_t* model = calloc(1, sizeof(*model));
    if (!model) return ALEA_ERR_OUT_OF_MEMORY;
    model->neutron_groups = neutron_groups;
    model->photon_groups = photon_groups;
    model->order = order;
    model->region_count = region_count;
    model->regions = calloc(region_count, sizeof(*model->regions));
    model->excess = calloc(region_count*groups, sizeof(*model->excess));
    if (material_count)
        model->storage = calloc(material_count*material_values, sizeof(*model->storage));
    if (!model->regions || !model->excess || (material_count && !model->storage)) {
        alea_mg_coupled_destroy(model);
        return ALEA_ERR_OUT_OF_MEMORY;
    }

    for (size_t m = 0; m < material_count; ++m) {
        if (!pack_coupled_material(model, &materials[m], model->storage + m*material_values)) {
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

void alea_mg_coupled_destroy(alea_mg_coupled_t* model) {
    if (!model) return;
    free(model->storage);
    free(model->excess);
    free(model->regions);
    free(model);
}
