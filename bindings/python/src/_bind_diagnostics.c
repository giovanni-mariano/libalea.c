// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0

/* Included by pyalea_binding.c. */

#include "alea_diagnostics.h"

static int diag_error(const char* operation, alea_error_t status) {
    if (status == ALEA_ERR_OUT_OF_MEMORY) PyErr_NoMemory();
    else if (status == ALEA_ERR_INTERRUPTED) PyErr_SetNone(PyExc_KeyboardInterrupt);
    else {
        PyObject* exception = status == ALEA_ERR_OVERFLOW ? PyExc_OverflowError :
            status == ALEA_ERR_INVALID_ARG || status == ALEA_ERR_NULL_ARG ? PyExc_ValueError :
            PyExc_RuntimeError;
        PyErr_Format(exception, "%s: %s", operation, alea_error_string(status));
    }
    return -1;
}

static PyObject* diag_field(PyObject* fields, const char* key, bool required) {
    PyObject* item = PyDict_GetItemString(fields, key);
    if (!item && required) PyErr_SetString(PyExc_KeyError, key);
    return item;
}

static PyObject* diag_dict(PyObject* item, const char* name) {
    if (!item) return NULL;
    if (!PyDict_Check(item)) {
        PyErr_Format(PyExc_TypeError, "%s must be a dict", name);
        return NULL;
    }
    /* NumPy conversion and Python numeric protocols can run Python code. */
    return PyDict_Copy(item);
}

static PyObject* diag_sequence(PyObject* item, const char* name) {
    if (!item) return NULL;
    if (PyList_Check(item)) return PyList_AsTuple(item);
    if (PyTuple_Check(item)) return Py_NewRef(item);
    PyErr_Format(PyExc_TypeError, "%s must be a list or tuple", name);
    return NULL;
}

static int diag_unsigned(PyObject* item, const char* name, uint64_t limit, uint64_t* value) {
    if (PyBool_Check(item)) {
        PyErr_Format(PyExc_TypeError, "%s must be an integer", name);
        return -1;
    }
    PyObject* index = PyNumber_Index(item);
    if (!index) return -1;
    const unsigned long long parsed = PyLong_AsUnsignedLongLong(index);
    Py_DECREF(index);
    if (PyErr_Occurred()) return -1;
    if (parsed > limit) {
        PyErr_Format(PyExc_OverflowError, "%s is too large", name);
        return -1;
    }
    *value = (uint64_t)parsed;
    return 0;
}

static int diag_size(PyObject* fields, const char* key, bool required, bool positive, size_t* value) {
    PyObject* item = diag_field(fields, key, required);
    if (!item) return required ? -1 : 0;
    uint64_t parsed;
    if (diag_unsigned(item, key, SIZE_MAX, &parsed) < 0) return -1;
    if (positive && !parsed) {
        PyErr_Format(PyExc_ValueError, "%s must be positive", key);
        return -1;
    }
    *value = (size_t)parsed;
    return 0;
}

static int diag_double(PyObject* fields, const char* key, bool required, double* value) {
    PyObject* item = diag_field(fields, key, required);
    if (!item) return required ? -1 : 0;
    const double parsed = PyFloat_AsDouble(item);
    if (PyErr_Occurred()) return -1;
    if (!isfinite(parsed)) {
        PyErr_Format(PyExc_ValueError, "%s must be finite", key);
        return -1;
    }
    *value = parsed;
    return 0;
}

static int diag_flag(PyObject* fields, const char* name, bool* flag) {
    PyObject* item = diag_field(fields, name, false);
    if (!item) return 0;
    if (!PyBool_Check(item)) {
        PyErr_Format(PyExc_TypeError, "%s must be bool", name);
        return -1;
    }
    *flag = item == Py_True;
    return 0;
}

static int diag_name(PyObject* item, const char* key, const char* const* names, size_t count) {
    if (!item) return -1;
    if (!PyUnicode_Check(item)) {
        PyErr_Format(PyExc_TypeError, "%s must be a string", key);
        return -1;
    }
    for (size_t i = 0; i < count; ++i) {
        if (PyUnicode_CompareWithASCIIString(item, names[i]) == 0) return (int)i;
        if (PyErr_Occurred()) return -1;
    }
    PyErr_Format(PyExc_ValueError, "unsupported %s: %R", key, item);
    return -1;
}

static const char* const diag_solver_names[] = {"classic", "compact", "auto"};

static int diag_order(PyObject* fields, const char* key, bool required, size_t* order) {
    if (diag_size(fields, key, required, false, order) < 0) return -1;
    if (*order > ALEA_RANDOM_RAY_MAX_ORDER) {
        PyErr_Format(PyExc_ValueError, "%s must be at most %d", key, ALEA_RANDOM_RAY_MAX_ORDER);
        return -1;
    }
    return 0;
}

static int diag_angular(PyObject* config, PyObject* options, alea_mg_angular_config_t* angular,
    size_t* order, bool* report_storage) {
    PyObject* solver = options ? diag_field(options, "solver", false) : NULL;
    angular->solver = ALEA_MG_SOLVER_CLASSIC;
    if (solver) {
        const int parsed = diag_name(solver, "solver", diag_solver_names,
                                     sizeof(diag_solver_names)/sizeof(*diag_solver_names));
        if (parsed < 0) return -1;
        angular->solver = (alea_mg_solver_t)parsed;
    }
    PyObject* item = diag_field(config, "angular_orders", false);
    *report_storage = solver || item;
    if (!item) {
        if (diag_order(config, "order", false, order) < 0) return -1;
        angular->neutron_order = angular->photon_order = angular->prompt_order = *order;
        return 0;
    }

    PyObject* orders = diag_dict(item, "angular_orders");
    if (!orders) return -1;
    const int status = diag_order(orders, "neutron", true, &angular->neutron_order) < 0 ||
        diag_order(orders, "photon", true, &angular->photon_order) < 0 ||
        diag_order(orders, "prompt", true, &angular->prompt_order) < 0 ? -1 : 0;
    Py_DECREF(orders);
    if (status < 0) return -1;

    *order = angular->neutron_order;
    if (angular->photon_order > *order) *order = angular->photon_order;
    if (angular->prompt_order > *order) *order = angular->prompt_order;
    if (diag_field(config, "order", false)) {
        size_t common_order;
        if (diag_order(config, "order", true, &common_order) < 0) return -1;
        if (common_order != *order) {
            PyErr_SetString(PyExc_ValueError, "order must equal the maximum of angular_orders");
            return -1;
        }
    }
    return 0;
}

static void* diag_alloc(size_t count, size_t size) {
    if (count > SIZE_MAX / size) {
        PyErr_SetString(PyExc_OverflowError, "diagnostics allocation is too large");
        return NULL;
    }
    void* data = PyMem_Calloc(count, size);
    if (!data) PyErr_NoMemory();
    return data;
}

static int diag_shape(PyArrayObject* array, const char* key, int rank, const size_t* shape) {
    if (PyArray_NDIM(array) != rank) {
        PyErr_Format(PyExc_ValueError, "%s must have %d dimensions", key, rank);
        return -1;
    }
    for (int i = 0; i < rank; ++i) {
        if (shape[i] != SIZE_MAX && (size_t)PyArray_DIM(array, i) != shape[i]) {
            PyErr_Format(PyExc_ValueError, "%s has incorrect size on axis %d (expected %zu)",
                key, i, shape[i]);
            return -1;
        }
    }
    return 0;
}

/* Return a native, independent NumPy snapshot. SIZE_MAX is a wildcard
 * dimension. The private copy also protects data during GIL-free transport. */
static PyArrayObject* diag_array(PyObject* item, const char* key, int rank, const size_t* shape) {
    if (!item) return NULL;
    /* Reject an already-known mismatch before materializing a strided view. */
    if (PyArray_Check(item) && diag_shape((PyArrayObject*)item, key, rank, shape) < 0) return NULL;
    PyArrayObject* array = (PyArrayObject*)PyArray_FROM_OTF(
        item, NPY_FLOAT64, NPY_ARRAY_CARRAY_RO | NPY_ARRAY_ENSUREARRAY | NPY_ARRAY_ENSURECOPY);
    if (!array) return NULL;
    if (diag_shape(array, key, rank, shape) < 0) {
        Py_DECREF(array);
        return NULL;
    }
    const double* data = PyArray_DATA(array);
    for (npy_intp i = 0; i < PyArray_SIZE(array); ++i) {
        if (!isfinite(data[i])) {
            PyErr_Format(PyExc_ValueError, "%s must contain finite values", key);
            Py_DECREF(array);
            return NULL;
        }
    }
    return array;
}

static int diag_vector(PyObject* fields, const char* key, bool required, double out[3]) {
    PyObject* item = diag_field(fields, key, required);
    if (!item) return required ? -1 : 0;
    PyArrayObject* array = diag_array(item, key, 1, (size_t[]){3});
    if (!array) return -1;
    memcpy(out, PyArray_DATA(array), 3*sizeof(double));
    Py_DECREF(array);
    return 0;
}

/* Keep the array alive for the lifetime of the C pointers that use it. */
static int diag_values(PyObject* fields, const char* key, bool required, int rank,
    const size_t* shape, PyObject* keep, const double** values, size_t* length) {
    PyObject* item = diag_field(fields, key, required);
    if (!item) return required ? -1 : 0;
    PyArrayObject* array = diag_array(item, key, rank, shape);
    if (!array) return -1;
    const int status = PyList_Append(keep, (PyObject*)array);
    if (status == 0) {
        *values = PyArray_DATA(array);
        if (length) *length = (size_t)PyArray_DIM(array, 0);
    }
    Py_DECREF(array);
    return status;
}

static int diag_material(PyObject* item, size_t n, size_t p, const alea_mg_angular_config_t* angular,
    PyObject* keep, alea_mg_coupled_material_t* material) {
    PyObject* fields = diag_dict(item, "material");
    if (!fields) return -1;
    int status = -1;
    const size_t ns[] = {n}, ps[] = {p};
    const size_t nn[] = {angular->neutron_order+1,n,n}, pp[] = {angular->photon_order+1,p,p};
    const size_t np[] = {angular->prompt_order+1,n,p};
    if (diag_values(fields, "neutron_total", true, 1, ns, keep, &material->neutron.total, NULL) < 0 ||
        diag_values(fields, "photon_total", true, 1, ps, keep, &material->photon.total, NULL) < 0 ||
        diag_values(fields, "neutron_transfer", true, 3, nn, keep, &material->neutron.transfer, NULL) < 0 ||
        diag_values(fields, "photon_transfer", true, 3, pp, keep, &material->photon.transfer, NULL) < 0 ||
        diag_values(fields, "neutron_excess", false, 1, ns, keep, &material->neutron_excess, NULL) < 0 ||
        diag_values(fields, "photon_excess", false, 1, ps, keep, &material->photon_excess, NULL) < 0 ||
        diag_values(fields, "prompt_production", false, 1, ns, keep, &material->prompt_production, NULL) < 0 ||
        diag_values(fields, "prompt_transfer", false, 3, np, keep, &material->prompt_transfer, NULL) < 0)
        goto done;
    if (!!material->prompt_production != !!material->prompt_transfer) {
        PyErr_SetString(PyExc_ValueError, "prompt_production and prompt_transfer must be supplied together");
        goto done;
    }
    status = 0;
done:
    Py_DECREF(fields);
    return status;
}

static int diag_refinement_box(PyObject* fields, PyObject* keep, alea_mg_refinement_box_t* box) {
    bool remainder = false;
    if (diag_vector(fields, "lo", true, box->lo) < 0 ||
        diag_vector(fields, "hi", true, box->hi) < 0 ||
        diag_flag(fields, "remainder", &remainder) < 0)
        return -1;
    box->remainder = remainder;

    /* All-zero bounds can otherwise turn an explicit box into the native
     * inactive sentinel. The constructor checks the other bounds and cuts. */
    if (box->lo[0] == 0 && box->lo[1] == 0 && box->lo[2] == 0 &&
        box->hi[0] == 0 && box->hi[1] == 0 && box->hi[2] == 0) {
        PyErr_SetString(PyExc_ValueError, "box bounds cannot all be zero");
        return -1;
    }

    PyObject* cuts = diag_sequence(diag_field(fields, "cuts", true), "box cuts");
    if (!cuts) return -1;
    int status = -1;
    if (PyTuple_GET_SIZE(cuts) != 3) {
        PyErr_SetString(PyExc_ValueError, "box cuts must contain one entry per axis");
        goto done;
    }
    static const char* const axes[] = {"box x cuts", "box y cuts", "box z cuts"};
    for (size_t axis = 0; axis < 3; ++axis) {
        PyArrayObject* array = diag_array(PyTuple_GET_ITEM(cuts, (Py_ssize_t)axis),
            axes[axis], 1, (size_t[]){SIZE_MAX});
        if (!array) goto done;
        const int kept = PyList_Append(keep, (PyObject*)array);
        if (kept == 0) {
            box->cuts[axis] = PyArray_DATA(array);
            box->cut_count[axis] = (size_t)PyArray_DIM(array, 0);
        }
        Py_DECREF(array);
        if (kept < 0) goto done;
    }
    status = 0;
done:
    Py_DECREF(cuts);
    return status;
}

/* A successful box parse returns 1. Legacy meshes and None return 0. */
static int diag_mesh(PyObject* item, PyObject* keep, alea_mg_source_mesh_t* mesh,
    alea_mg_refinement_box_t* box) {
    if (item == Py_None) return 0;
    PyObject* fields = diag_dict(item, "mesh");
    if (!fields) return -1;
    static const char* const kinds[] = {"x", "y", "z", "sphere", "cylinder_z", "box"};
    static const alea_mg_mesh_kind_t values[] = {
        ALEA_MG_MESH_X, ALEA_MG_MESH_Y, ALEA_MG_MESH_Z, ALEA_MG_MESH_SPHERE, ALEA_MG_MESH_CYLINDER_Z
    };
    const int kind = diag_name(diag_field(fields, "kind", true), "mesh kind", kinds, sizeof(kinds)/sizeof(*kinds));
    int status = -1;
    if (kind == (int)(sizeof(values)/sizeof(*values))) {
        if (diag_refinement_box(fields, keep, box) == 0) status = 1;
    } else if (kind >= 0 && diag_vector(fields, "center", false, mesh->center) == 0 &&
        diag_values(fields, "cuts", true, 1, (size_t[]){SIZE_MAX}, keep, &mesh->cuts, &mesh->cut_count) == 0) {
        mesh->kind = values[kind];
        status = 0;
    }
    Py_DECREF(fields);
    return status;
}

static alea_mg_coupled_t* diag_model(PyObject* config, size_t cells, size_t n, size_t p,
    const alea_mg_angular_config_t* angular) {
    PyObject *materials = NULL, *map = NULL, *meshes = NULL, *keep = NULL;
    alea_mg_coupled_material_t* blocks = NULL;
    alea_mg_source_mesh_t* mesh_data = NULL;
    alea_mg_refinement_box_t* box_data = NULL;
    size_t* cell_material = NULL;
    alea_mg_coupled_t* model = NULL;

    materials = diag_sequence(diag_field(config, "materials", true), "materials");
    if (!materials) goto done;
    map = diag_sequence(diag_field(config, "cell_material", true), "cell_material");
    if (!map) goto done;
    if ((size_t)PyTuple_GET_SIZE(map) != cells) {
        PyErr_SetString(PyExc_ValueError, "cell_material must contain one index per system cell");
        goto done;
    }
    PyObject* mesh_config = diag_field(config, "meshes", false);
    if (mesh_config) {
        meshes = diag_sequence(mesh_config, "meshes");
        if (!meshes) goto done;
        if ((size_t)PyTuple_GET_SIZE(meshes) != cells) {
            PyErr_SetString(PyExc_ValueError, "meshes must contain one entry per system cell");
            goto done;
        }
        mesh_data = diag_alloc(cells, sizeof(*mesh_data));
        if (!mesh_data) goto done;
    }
    const Py_ssize_t material_count = PyTuple_GET_SIZE(materials);
    if (material_count) {
        blocks = diag_alloc((size_t)material_count, sizeof(*blocks));
        if (!blocks) goto done;
    }
    cell_material = diag_alloc(cells, sizeof(*cell_material));
    if (!cell_material) goto done;
    keep = PyList_New(0);
    if (!keep) goto done;
    for (size_t i = 0; i < cells; ++i) {
        PyObject* item = PyTuple_GET_ITEM(map, (Py_ssize_t)i);
        if (PyBool_Check(item)) {
            PyErr_SetString(PyExc_TypeError, "cell_material entries must be integers");
            goto done;
        }
        PyObject* index = PyNumber_Index(item);
        if (!index) goto done;
        int overflow;
        const long long value = PyLong_AsLongLongAndOverflow(index, &overflow);
        Py_DECREF(index);
        if (PyErr_Occurred()) goto done;
        if (overflow || value < -1 || value >= material_count) {
            PyErr_Format(PyExc_ValueError, "cell_material[%zu] must be -1 or a valid material index", i);
            goto done;
        }
        cell_material[i] = value == -1 ? SIZE_MAX : (size_t)value;
        if (meshes) {
            alea_mg_refinement_box_t box = {0};
            const int parsed = diag_mesh(PyTuple_GET_ITEM(meshes, (Py_ssize_t)i), keep, &mesh_data[i], &box);
            if (parsed < 0) goto done;
            if (parsed) {
                if (!box_data) box_data = diag_alloc(cells, sizeof(*box_data));
                if (!box_data) goto done;
                box_data[i] = box;
            }
        }
    }
    for (Py_ssize_t i = 0; i < material_count; ++i)
        if (diag_material(PyTuple_GET_ITEM(materials, i), n, p, angular, keep, &blocks[i]) < 0) goto done;
    const alea_error_t status = alea_mg_coupled_create_configured(n, p, angular, blocks,
        (size_t)material_count, cell_material, mesh_data, box_data, cells, &model);
    if (status != ALEA_OK) diag_error("invalid coupled model", status);
done:
    PyMem_Free(cell_material);
    PyMem_Free(blocks);
    PyMem_Free(mesh_data);
    PyMem_Free(box_data);
    Py_XDECREF(keep);
    Py_XDECREF(meshes);
    Py_XDECREF(map);
    Py_XDECREF(materials);
    return model;
}

typedef struct {
    alea_rr_mode_t mode;
    bool contribution, current;
    alea_random_ray_options_t options;
    const double* source;
    size_t detector_count, surface_count;
    alea_coupled_detector_t* detectors;
    signed char* sides;
    alea_contributon_plane_t* planes;
} diag_request_t;

typedef struct {
    double *rates, *direct, *scattered, *contribution, *current, *crossing_data;
    alea_contributon_crossing_t* crossings;
    alea_detector_result_t* reports;
    double multiplication;
} diag_outputs_t;

static int diag_controls(PyObject* config, PyObject* options, diag_request_t* request) {
    static const char* const modes[] = {"forward", "adjoint", "combined"};
    PyObject* mode = diag_field(config, "mode", false);
    request->mode = ALEA_RR_COMBINED;
    if (mode) {
        const int parsed = diag_name(mode, "mode", modes, sizeof(modes)/sizeof(*modes));
        if (parsed < 0) return -1;
        request->mode = (alea_rr_mode_t)parsed;
    }
    if (diag_flag(config, "contribution", &request->contribution) < 0 ||
        diag_flag(config, "current", &request->current) < 0) return -1;
    const bool sides = diag_field(config, "sides", false) != NULL;
    const bool planes = diag_field(config, "planes", false) != NULL;
    if (request->mode != ALEA_RR_COMBINED && (request->contribution || request->current || sides || planes)) {
        PyErr_SetString(PyExc_ValueError, "contribution, current, sides and planes require combined mode");
        return -1;
    }
    if (planes && (sides || request->current)) {
        PyErr_SetString(PyExc_ValueError, "planes cannot be combined with sides or current");
        return -1;
    }
    alea_random_ray_options_t* out = &request->options;
    PyObject* seed = diag_field(options, "seed", true);
    int status = -1;
    if (seed && diag_unsigned(seed, "seed", UINT64_MAX, &out->seed) == 0 &&
        diag_vector(options, "center", false, out->center) == 0 &&
        diag_double(options, "radius", true, &out->radius) == 0 &&
        diag_size(options, "ray_count", true, true, &out->ray_count) == 0 &&
        diag_size(options, "max_iterations", true, true, &out->max_iterations) == 0 &&
        diag_double(options, "tolerance", true, &out->tolerance) == 0) {
        if (!(out->radius > 0) || !(out->tolerance > 0 && out->tolerance < 1))
            PyErr_SetString(PyExc_ValueError, "options.radius must be positive and options.tolerance must be in (0, 1)");
        else status = 0;
    }
    return status;
}

static int diag_focus(PyObject* config, alea_mg_coupled_t* model) {
    PyObject* item = diag_field(config, "focus", false);
    if (!item) return 0;
    PyObject* fields = diag_dict(item, "focus");
    if (!fields) return -1;
    double center[3], radius, fraction;
    int status = -1;
    if (diag_vector(fields, "center", true, center) == 0 &&
        diag_double(fields, "radius", true, &radius) == 0 &&
        diag_double(fields, "fraction", true, &fraction) == 0) {
        const alea_error_t error = alea_mg_coupled_set_ray_focus(model, center, radius, fraction);
        status = error == ALEA_OK ? 0 : diag_error("invalid focus", error);
    }
    Py_DECREF(fields);
    return status;
}

static int diag_detector(PyObject* item, size_t regions, size_t groups, bool green, PyObject* keep,
    alea_coupled_detector_t* detector) {
    PyObject* fields = diag_dict(item, "detector");
    if (!fields) return -1;
    alea_aperture_t* aperture = &detector->aperture;
    int status = -1;
    if (diag_vector(fields, "center", true, aperture->center) < 0 ||
        diag_vector(fields, "normal", true, aperture->normal) < 0 ||
        diag_double(fields, "radius", true, &aperture->radius) < 0 ||
        diag_double(fields, "mu_min", true, &aperture->mu_min) < 0 ||
        diag_size(fields, "radial_bins", true, true, &aperture->radial_bins) < 0 ||
        diag_size(fields, "disk_azimuths", true, true, &aperture->disk_azimuths) < 0 ||
        diag_size(fields, "cosine_bins", true, true, &aperture->cosine_bins) < 0 ||
        diag_size(fields, "direction_azimuths", true, true, &aperture->direction_azimuths) < 0 ||
        diag_double(fields, "max_distance", true, &detector->max_distance) < 0 ||
        diag_values(fields, "response", true, 1, (size_t[]){groups}, keep, &detector->response, NULL) < 0)
        goto done;
    if ((green || diag_field(fields, "volumes", false) != Py_None) &&
        diag_values(fields, "volumes", green, 1, (size_t[]){regions}, keep, &detector->volumes, NULL) < 0)
        goto done;
    status = 0;
done:
    Py_DECREF(fields);
    return status;
}

static int diag_detectors(PyObject* config, size_t regions, size_t groups, bool green, PyObject* keep,
    diag_request_t* request) {
    PyObject* detectors = diag_sequence(diag_field(config, "detectors", true), "detectors");
    if (!detectors) return -1;
    request->detector_count = (size_t)PyTuple_GET_SIZE(detectors);
    if (!request->detector_count) {
        Py_DECREF(detectors);
        PyErr_SetString(PyExc_ValueError, "detectors must contain at least one detector");
        return -1;
    }
    request->detectors = diag_alloc(request->detector_count, sizeof(*request->detectors));
    int status = request->detectors ? 0 : -1;
    for (size_t i = 0; status == 0 && i < request->detector_count; ++i)
        status = diag_detector(PyTuple_GET_ITEM(detectors, (Py_ssize_t)i), regions, groups,
            green, keep, &request->detectors[i]);
    Py_DECREF(detectors);
    return status;
}

static int diag_sides(PyObject* item, size_t regions, diag_request_t* request) {
    PyArrayObject* array = diag_array(item, "sides", 2, (size_t[]){SIZE_MAX,regions});
    if (!array) return -1;
    request->surface_count = (size_t)PyArray_DIM(array, 0);
    if (!request->surface_count) {
        Py_DECREF(array);
        PyErr_SetString(PyExc_ValueError, "sides must contain at least one surface");
        return -1;
    }
    const size_t count = (size_t)PyArray_SIZE(array);
    request->sides = diag_alloc(count, sizeof(*request->sides));
    if (!request->sides) {
        Py_DECREF(array);
        return -1;
    }
    const double* input = PyArray_DATA(array);
    for (size_t i = 0; i < count; ++i) {
        if (input[i] != -1 && input[i] != 0 && input[i] != 1) {
            Py_DECREF(array);
            PyErr_SetString(PyExc_ValueError, "sides values must be -1, 0 or 1");
            return -1;
        }
        request->sides[i] = (signed char)input[i];
    }
    Py_DECREF(array);
    return 0;
}

static int diag_plane(PyObject* item, alea_contributon_plane_t* plane) {
    PyObject* fields = diag_dict(item, "plane");
    if (!fields) return -1;
    const int status = diag_vector(fields, "center", true, plane->center) < 0 ||
        diag_vector(fields, "normal", true, plane->normal) < 0 ||
        diag_double(fields, "radius", false, &plane->radius) < 0 ? -1 : 0;
    Py_DECREF(fields);
    return status;
}

static int diag_planes(PyObject* item, diag_request_t* request) {
    PyObject* planes = diag_sequence(item, "planes");
    if (!planes) return -1;
    request->surface_count = (size_t)PyTuple_GET_SIZE(planes);
    if (!request->surface_count) {
        Py_DECREF(planes);
        PyErr_SetString(PyExc_ValueError, "planes must contain at least one plane");
        return -1;
    }
    request->planes = diag_alloc(request->surface_count, sizeof(*request->planes));
    int status = request->planes ? 0 : -1;
    for (size_t i = 0; status == 0 && i < request->surface_count; ++i)
        status = diag_plane(PyTuple_GET_ITEM(planes, (Py_ssize_t)i), &request->planes[i]);
    Py_DECREF(planes);
    return status;
}

static int diag_run_inputs(PyObject* config, size_t regions, size_t groups, PyObject* keep,
    diag_request_t* request) {
    if (diag_detectors(config, regions, groups, request->mode != ALEA_RR_FORWARD, keep, request) < 0)
        return -1;
    if (request->mode != ALEA_RR_ADJOINT &&
        diag_values(config, "source", true, 2, (size_t[]){regions,groups}, keep, &request->source, NULL) < 0)
        return -1;
    PyObject* sides = diag_field(config, "sides", false);
    PyObject* planes = diag_field(config, "planes", false);
    if (sides) return diag_sides(sides, regions, request);
    if (planes) return diag_planes(planes, request);
    return 0;
}

static PyArrayObject* diag_new_array(const char* key, int rank, const size_t* shape) {
    npy_intp dims[4];
    size_t bytes = sizeof(double);
    for (int i = 0; i < rank; ++i) {
        if (shape[i] > (size_t)NPY_MAX_INTP / bytes) {
            PyErr_Format(PyExc_OverflowError, "%s is too large for NumPy", key);
            return NULL;
        }
        dims[i] = (npy_intp)shape[i];
        bytes *= shape[i];
    }
    return (PyArrayObject*)PyArray_SimpleNew(rank, dims, NPY_FLOAT64);
}

static int diag_output_array(PyObject* result, const char* key, int rank, const size_t* shape,
    double** data) {
    PyArrayObject* array = diag_new_array(key, rank, shape);
    if (!array) return -1;
    *data = PyArray_DATA(array);
    return dict_set_new(result, key, (PyObject*)array);
}

static int diag_allocate_outputs(PyObject* result, const diag_request_t* request,
    size_t regions, size_t groups, diag_outputs_t* out) {
    const size_t t = request->detector_count, surfaces = request->surface_count;
    const size_t row[] = {t,regions,groups};
    if (request->mode != ALEA_RR_ADJOINT &&
        diag_output_array(result, "rates", 1, &t, &out->rates) < 0) return -1;
    if (request->mode != ALEA_RR_FORWARD &&
        (diag_output_array(result, "direct", 3, row, &out->direct) < 0 ||
         diag_output_array(result, "scattered", 3, row, &out->scattered) < 0)) return -1;
    if (request->contribution &&
        diag_output_array(result, "contribution", 3, row, &out->contribution) < 0) return -1;
    if (request->current &&
        diag_output_array(result, "current", 4, (size_t[]){t,regions,groups,3}, &out->current) < 0) return -1;
    if (surfaces) {
        if (diag_output_array(result, "crossings", 4, (size_t[]){t,surfaces,groups,2},
                              &out->crossing_data) < 0) return -1;
        out->crossings = diag_alloc(t*surfaces*groups, sizeof(*out->crossings));
        if (!out->crossings) return -1;
    }
    out->reports = diag_alloc(t, sizeof(*out->reports));
    return out->reports ? 0 : -1;
}

static alea_error_t diag_solve(alea_system_t* system, const alea_mg_coupled_t* model,
    const diag_request_t* request, diag_outputs_t* out) {
    const size_t count = request->detector_count;
    if (request->planes)
        return alea_detector_response_planes(system, model, request->detectors, count,
            request->source, &request->options, out->direct, out->scattered, out->contribution,
            out->reports, &out->multiplication, request->planes, request->surface_count, out->crossings);
    if (request->sides || request->current) {
        const alea_contributon_tallies_t tallies = {
            .current = out->current, .surface_count = request->surface_count,
            .sides = request->sides, .crossings = out->crossings
        };
        return alea_detector_response_currents(system, model, request->detectors, count,
            request->source, &request->options, out->direct, out->scattered, out->contribution,
            out->reports, &out->multiplication, &tallies);
    }
    return alea_detector_response_many(system, model, request->mode, request->detectors, count,
        request->source, &request->options, out->direct, out->scattered, out->contribution,
        out->reports, &out->multiplication);
}

static PyObject* diag_report(const alea_random_ray_result_t* report, bool selected) {
    if (!selected) return Py_NewRef(Py_None);
    return Py_BuildValue("{s:O,s:K,s:d,s:d,s:d,s:d}",
        "converged", report->converged ? Py_True : Py_False,
        "iterations", (unsigned long long)report->iterations, "residual", report->residual,
        "emission", report->emission, "absorption", report->absorption, "leakage", report->leakage);
}

static int diag_finish(PyObject* result, const diag_request_t* request,
    const diag_outputs_t* out, size_t groups) {
    const bool forward = request->mode != ALEA_RR_ADJOINT, adjoint = request->mode != ALEA_RR_FORWARD;
    const size_t count = request->detector_count;
    for (size_t i = 0; i < count; ++i) {
        const alea_detector_result_t* r = &out->reports[i];
        if (forward && !r->forward.converged) {
            PyErr_Format(PyExc_RuntimeError, "detector_response forward solve did not converge after %zu iterations",
                         r->forward.iterations);
            return -1;
        }
        if (adjoint && !r->adjoint.converged) {
            PyErr_Format(PyExc_RuntimeError,
                "detector_response adjoint solve for detector %zu did not converge after %zu iterations",
                i, r->adjoint.iterations);
            return -1;
        }
    }
    PyObject* reports = PyList_New((Py_ssize_t)count);
    if (!reports) return -1;
    for (size_t i = 0; i < count; ++i) {
        const alea_detector_result_t* r = &out->reports[i];
        PyObject* entry = PyDict_New();
        if (!entry || dict_set_new(entry, "forward", diag_report(&r->forward, forward)) < 0 ||
            dict_set_new(entry, "adjoint", diag_report(&r->adjoint, adjoint)) < 0) {
            Py_XDECREF(entry);
            Py_DECREF(reports);
            return -1;
        }
        if (forward) out->rates[i] = r->rate;
        PyList_SET_ITEM(reports, (Py_ssize_t)i, entry);
    }
    if (out->crossings) {
        const size_t pairs = count*request->surface_count*groups;
        for (size_t i = 0; i < pairs; ++i) {
            out->crossing_data[2*i] = out->crossings[i].positive;
            out->crossing_data[2*i+1] = out->crossings[i].negative;
        }
    }
    if (dict_set_new(result, "reports", reports) < 0) return -1;
    return forward ? dict_set_new(result, "multiplication", PyFloat_FromDouble(out->multiplication)) : 0;
}

static PyObject* diag_response(PyAleaSystemObject* system, PyObject* input, bool direct_only) {
    const char* operation = direct_only ? "direct_green" : "detector_response";
    if (!system->sys) {
        PyErr_SetString(PyExc_RuntimeError, "system must be initialized");
        return NULL;
    }
    const size_t cells = alea_cell_count(system->sys);
    if (!cells) {
        PyErr_SetString(PyExc_ValueError, "system must contain at least one cell");
        return NULL;
    }

    PyObject *config = NULL, *options = NULL, *keep = NULL, *result = NULL;
    alea_system_t* snapshot = NULL;
    alea_mg_coupled_t* model = NULL;
    diag_request_t request = {0};
    diag_outputs_t out = {0};
    alea_mg_angular_config_t angular = {0};
    size_t n, p, order = 0;
    bool report_storage, success = false;
    /* A reference to System alone cannot protect its native pointer from
     * reinitialization while a conversion or the native solver runs. */
    snapshot = alea_clone(system->sys);
    if (!snapshot) {
        PyErr_Format(PyExc_RuntimeError, "%s could not copy the system", operation);
        goto done;
    }
    config = PyDict_Copy(input);
    if (!config) goto done;
    PyObject* options_input = diag_field(config, "options", !direct_only);
    if (!direct_only || (options_input && PyDict_Check(options_input))) {
        options = diag_dict(options_input, "options");
        if (!options) goto done;
    }
    if (diag_angular(config, options, &angular, &order, &report_storage) < 0 ||
        diag_size(config, "neutron_groups", true, true, &n) < 0 ||
        diag_size(config, "photon_groups", true, true, &p) < 0 ||
        (!direct_only && diag_controls(config, options, &request) < 0))
        goto done;
    if (n > (size_t)NPY_MAX_INTP || p > (size_t)NPY_MAX_INTP - n) {
        PyErr_SetString(PyExc_OverflowError, "total group count is too large");
        goto done;
    }
    const size_t groups = n+p;
    if (groups > SIZE_MAX / sizeof(double) / groups / (order+1)) {
        PyErr_SetString(PyExc_OverflowError, "transfer matrix is too large");
        goto done;
    }
    model = diag_model(config, cells, n, p, &angular);
    if (!model || (!direct_only && diag_focus(config, model) < 0)) goto done;
    const size_t regions = alea_mg_coupled_region_count(model);
    keep = PyList_New(0);
    if (!keep) goto done;
    if (direct_only) {
        if (diag_detectors(config, regions, groups, true, keep, &request) < 0) goto done;
        PyArrayObject* direct = diag_new_array("direct", 3,
            (size_t[]){request.detector_count,regions,groups});
        if (!direct) goto done;
        result = (PyObject*)direct;
        out.direct = PyArray_DATA(direct);
    } else {
        if (diag_run_inputs(config, regions, groups, keep, &request) < 0) goto done;
        result = PyDict_New();
        if (!result || diag_allocate_outputs(result, &request, regions, groups, &out) < 0) goto done;
    }

    alea_error_t status;
    sighandler_func old_sigint = install_sigint();
    Py_BEGIN_ALLOW_THREADS
    status = direct_only
        ? alea_direct_green_many(snapshot, model, request.detectors, request.detector_count, out.direct)
        : diag_solve(snapshot, model, &request, &out);
    Py_END_ALLOW_THREADS
    if (restore_sigint(old_sigint)) goto done;
    if (status != ALEA_OK) {
        diag_error(direct_only ? "direct_green failed" : "detector_response failed", status);
        goto done;
    }
    if (!direct_only) {
        if (diag_finish(result, &request, &out, groups) < 0) goto done;
        if (report_storage) {
            const alea_mg_solver_t solver = alea_mg_coupled_solver(model);
            if (dict_set_new(result, "solver", PyUnicode_FromString(diag_solver_names[solver])) < 0 ||
                dict_set_new(result, "moments_per_region",
                    PyLong_FromSize_t(alea_mg_coupled_moments_per_region(model))) < 0) goto done;
        }
    }
    success = true;
done:
    if (model) alea_mg_coupled_destroy(model);
    if (snapshot) alea_destroy(snapshot);
    PyMem_Free(out.reports);
    PyMem_Free(out.crossings);
    PyMem_Free(request.planes);
    PyMem_Free(request.sides);
    PyMem_Free(request.detectors);
    Py_XDECREF(keep);
    Py_XDECREF(options);
    Py_XDECREF(config);
    if (!success) Py_CLEAR(result);
    return result;
}

static PyObject* mod_detector_response(PyObject* module, PyObject* args, PyObject* kwds) {
    (void)module;
    static char* keywords[] = {"system", "config", NULL};
    PyAleaSystemObject* system;
    PyObject* input;
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "O!O!:detector_response", keywords,
        &PyAleaSystemType, &system, &PyDict_Type, &input)) return NULL;
    return diag_response(system, input, false);
}

static PyObject* mod_direct_green(PyObject* module, PyObject* args, PyObject* kwds) {
    (void)module;
    static char* keywords[] = {"system", "config", NULL};
    PyAleaSystemObject* system;
    PyObject* input;
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "O!O!:direct_green", keywords,
        &PyAleaSystemType, &system, &PyDict_Type, &input)) return NULL;
    return diag_response(system, input, true);
}
