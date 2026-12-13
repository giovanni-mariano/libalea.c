// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

/* Included by pyalea_binding.c after _bind_transport.c. */

#include "alea_diagnostics.h"

typedef struct {
    alea_green_matrix_t matrix;
    PyObject* fields;
    PyArrayObject *direct, *scattered, *volumes;
} gm_input_t;

static void gm_clear_input(gm_input_t* input) {
    Py_XDECREF(input->direct);
    Py_XDECREF(input->scattered);
    Py_XDECREF(input->volumes);
    Py_XDECREF(input->fields);
}

static PyObject* gm_error(const char* operation, alea_error_t status) {
    PyObject* exception = PyExc_RuntimeError;
    switch (status) {
        case ALEA_ERR_OUT_OF_MEMORY:
            return PyErr_NoMemory();
        case ALEA_ERR_FILE_NOT_FOUND:
            exception = PyExc_FileNotFoundError;
            break;
        case ALEA_ERR_FILE_READ:
        case ALEA_ERR_FILE_WRITE:
            exception = PyExc_OSError;
            break;
        case ALEA_ERR_INVALID_ARG:
        case ALEA_ERR_PARSE_ERROR:
            exception = PyExc_ValueError;
            break;
        case ALEA_ERR_OVERFLOW:
            exception = PyExc_OverflowError;
            break;
        default:
            break;
    }
    return PyErr_Format(exception, "%s failed: %s", operation, alea_error_string(status));
}

static PyObject* gm_required_field(PyObject* fields, const char* key) {
    PyObject* item = PyDict_GetItemString(fields, key);
    if (!item) PyErr_SetString(PyExc_KeyError, key);
    return item;
}

static int gm_unsigned(PyObject* item, unsigned long long limit, const char* name,
                       unsigned long long* value) {
    if (!item) return -1;
    PyObject* index = PyNumber_Index(item);
    if (!index) return -1;
    const unsigned long long parsed = PyLong_AsUnsignedLongLong(index);
    Py_DECREF(index);
    if (PyErr_Occurred()) return -1;
    if (parsed > limit) {
        PyErr_Format(PyExc_OverflowError, "%s is too large", name);
        return -1;
    }
    *value = parsed;
    return 0;
}

static PyArrayObject* gm_array(PyObject* item, int rank, const char* name) {
    if (!item) return NULL;
    PyArrayObject* array = (PyArrayObject*)PyArray_FROM_OTF(
        item, NPY_FLOAT64, NPY_ARRAY_CARRAY_RO | NPY_ARRAY_ENSUREARRAY);
    if (!array) return NULL;
    if (PyArray_NDIM(array) != rank) {
        Py_DECREF(array);
        PyErr_Format(PyExc_ValueError, "%s must have %d dimensions", name, rank);
        return NULL;
    }

    /* A view keeps its own shape and dtype if a later conversion calls Python. */
    PyObject* view = PyArray_View(array, NULL, &PyArray_Type);
    Py_DECREF(array);
    return (PyArrayObject*)view;
}

static int gm_parse_matrix(PyObject* matrix, int require_metadata, gm_input_t* input) {
    /* Array and integer conversions can invoke Python and mutate the source dict. */
    PyObject* fields = input->fields = PyDict_Copy(matrix);
    if (!fields) return -1;

    unsigned long long neutrons, photons, seed;
    if (gm_unsigned(gm_required_field(fields, "neutron_groups"), SIZE_MAX,
                    "neutron_groups", &neutrons) < 0 ||
        gm_unsigned(gm_required_field(fields, "photon_groups"), SIZE_MAX,
                    "photon_groups", &photons) < 0 ||
        gm_unsigned(gm_required_field(fields, "first_seed"), UINT64_MAX,
                    "first_seed", &seed) < 0)
        return -1;
    if (!neutrons || !photons) {
        PyErr_SetString(PyExc_ValueError, "neutron_groups and photon_groups must be positive");
        return -1;
    }
    if (neutrons > SIZE_MAX - photons) {
        PyErr_SetString(PyExc_OverflowError, "total group count is too large");
        return -1;
    }

    const char* metadata = NULL;
    if (require_metadata) {
        PyObject* item = gm_required_field(fields, "metadata");
        if (!item) return -1;
        Py_ssize_t length;
        metadata = PyUnicode_AsUTF8AndSize(item, &length);
        if (!metadata) return -1;
        if (!length || memchr(metadata, '\0', (size_t)length)) {
            PyErr_SetString(PyExc_ValueError, "metadata must be nonempty and contain no NUL bytes");
            return -1;
        }
    }

    input->direct = gm_array(gm_required_field(fields, "direct"), 3, "direct");
    if (!input->direct) return -1;
    input->scattered = gm_array(gm_required_field(fields, "scattered"), 4, "scattered");
    if (!input->scattered) return -1;
    input->volumes = gm_array(gm_required_field(fields, "volumes"), 2, "volumes");
    if (!input->volumes) return -1;

    const npy_intp* direct = PyArray_DIMS(input->direct);
    const npy_intp* scattered = PyArray_DIMS(input->scattered);
    const npy_intp* volumes = PyArray_DIMS(input->volumes);
    if (!direct[0] || !direct[1] || (size_t)direct[2] != neutrons + photons) {
        PyErr_SetString(PyExc_ValueError, "direct must have shape [T, R, neutron_groups + photon_groups] with positive T and R");
        return -1;
    }
    if (!scattered[0] || scattered[1] != direct[0] ||
        scattered[2] != direct[1] || scattered[3] != direct[2]) {
        PyErr_SetString(PyExc_ValueError, "scattered must have shape [S, T, R, G] with positive S and T, R, G matching direct");
        return -1;
    }
    if (volumes[0] != direct[0] || volumes[1] != direct[1]) {
        PyErr_SetString(PyExc_ValueError, "volumes must have shape [T, R] matching direct");
        return -1;
    }

    input->matrix = (alea_green_matrix_t){
        .detector_count = (size_t)direct[0],
        .region_count = (size_t)direct[1],
        .neutron_groups = (size_t)neutrons,
        .photon_groups = (size_t)photons,
        .sample_count = (size_t)scattered[0],
        .first_seed = (uint64_t)seed,
        .metadata = metadata,
        .volumes = PyArray_DATA(input->volumes),
        .direct = PyArray_DATA(input->direct),
        .scattered = PyArray_DATA(input->scattered),
    };
    return 0;
}

static PyObject* gm_copy_array(const double* data, int rank, const size_t* shape) {
    npy_intp dims[4];
    size_t bytes = sizeof(double);
    for (int i = 0; i < rank; ++i) {
        if (shape[i] > (size_t)NPY_MAX_INTP / bytes) {
            PyErr_SetString(PyExc_OverflowError, "Green matrix array is too large for NumPy");
            return NULL;
        }
        dims[i] = (npy_intp)shape[i];
        bytes *= shape[i];
    }
    PyArrayObject* array = (PyArrayObject*)PyArray_SimpleNew(rank, dims, NPY_FLOAT64);
    if (!array) return NULL;
    memcpy(PyArray_DATA(array), data, bytes);
    return (PyObject*)array;
}

static PyObject* gm_read_result(const alea_green_matrix_t* matrix) {
    const size_t t = matrix->detector_count, r = matrix->region_count;
    const size_t g = matrix->neutron_groups + matrix->photon_groups;
    const size_t direct[] = {t, r, g};
    const size_t scattered[] = {matrix->sample_count, t, r, g};
    const size_t volumes[] = {t, r};
    PyObject* result = PyDict_New();
    if (!result) return NULL;
    if (dict_set_new(result, "metadata", PyUnicode_FromString(matrix->metadata)) < 0 ||
        dict_set_new(result, "neutron_groups", PyLong_FromSize_t(matrix->neutron_groups)) < 0 ||
        dict_set_new(result, "photon_groups", PyLong_FromSize_t(matrix->photon_groups)) < 0 ||
        dict_set_new(result, "first_seed", PyLong_FromUnsignedLongLong(matrix->first_seed)) < 0 ||
        dict_set_new(result, "direct", gm_copy_array(matrix->direct, 3, direct)) < 0 ||
        dict_set_new(result, "scattered", gm_copy_array(matrix->scattered, 4, scattered)) < 0 ||
        dict_set_new(result, "volumes", gm_copy_array(matrix->volumes, 2, volumes)) < 0) {
        Py_DECREF(result);
        return NULL;
    }
    return result;
}

static PyObject* mod_green_matrix_read(PyObject* module, PyObject* args, PyObject* kwds) {
    static char* keywords[] = {"path", "max_bytes", NULL};
    PyObject *path, *max_bytes = NULL;
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "O&|O:green_matrix_read", keywords,
                                    PyUnicode_FSConverter, &path, &max_bytes))
        return NULL;
    unsigned long long limit = 0;
    if (max_bytes && gm_unsigned(max_bytes, SIZE_MAX, "max_bytes", &limit) < 0) {
        Py_DECREF(path);
        return NULL;
    }
    const char* filename = PyBytes_AS_STRING(path);
    alea_green_matrix_t* matrix = NULL;
    alea_error_t status;
    Py_BEGIN_ALLOW_THREADS
    status = alea_green_matrix_read(filename, (size_t)limit, &matrix);
    Py_END_ALLOW_THREADS
    Py_DECREF(path);
    if (status != ALEA_OK) return gm_error("green_matrix_read", status);
    PyObject* result = gm_read_result(matrix);
    alea_green_matrix_destroy(matrix);
    return result;
}

static PyObject* mod_green_matrix_write(PyObject* module, PyObject* args, PyObject* kwds) {
    static char* keywords[] = {"path", "matrix", NULL};
    PyObject *path, *matrix;
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "O&O!:green_matrix_write", keywords,
                                    PyUnicode_FSConverter, &path, &PyDict_Type, &matrix))
        return NULL;
    gm_input_t input = {0};
    PyObject* result = NULL;
    if (gm_parse_matrix(matrix, 1, &input) == 0) {
        /* Conversion can reuse mutable NumPy buffers. Keep the GIL during use. */
        const alea_error_t status = alea_green_matrix_write(PyBytes_AS_STRING(path), &input.matrix);
        result = status == ALEA_OK ? Py_NewRef(Py_None) : gm_error("green_matrix_write", status);
    }
    gm_clear_input(&input);
    Py_DECREF(path);
    return result;
}

static PyObject* gm_fold_result(const alea_green_matrix_t* matrix, PyArrayObject* density) {
    const npy_intp* shape = PyArray_DIMS(density);
    if (!shape[0] || (size_t)shape[1] != matrix->region_count ||
        (size_t)shape[2] != matrix->neutron_groups + matrix->photon_groups) {
        PyErr_SetString(PyExc_ValueError, "density must have shape [profile_count, R, G] with positive profile_count and R, G matching direct");
        return NULL;
    }

    const size_t profiles = (size_t)shape[0], tallies = matrix->detector_count;
    if (profiles > SIZE_MAX / sizeof(alea_rr_estimate_t) / tallies ||
        profiles > (size_t)NPY_MAX_INTP / sizeof(double) / tallies) {
        PyErr_SetString(PyExc_OverflowError, "Green matrix fold result is too large");
        return NULL;
    }
    const size_t count = profiles * tallies;
    alea_rr_estimate_t* rates = PyMem_Malloc(count * sizeof(*rates));
    if (!rates) return PyErr_NoMemory();
    const alea_error_t status = alea_green_matrix_fold(matrix, PyArray_DATA(density), profiles, rates);
    PyObject* result = NULL;
    if (status == ALEA_OK) {
        npy_intp dims[] = {shape[0], (npy_intp)tallies};
        PyArrayObject* mean = (PyArrayObject*)PyArray_SimpleNew(2, dims, NPY_FLOAT64);
        PyArrayObject* error = NULL;
        if (mean) error = (PyArrayObject*)PyArray_SimpleNew(2, dims, NPY_FLOAT64);
        if (error) {
            double* means = PyArray_DATA(mean);
            double* errors = PyArray_DATA(error);
            for (size_t i = 0; i < count; ++i) {
                means[i] = rates[i].mean;
                errors[i] = rates[i].standard_error;
            }
            result = Py_BuildValue("{s:O,s:O}", "mean", mean, "standard_error", error);
        }
        Py_XDECREF(mean);
        Py_XDECREF(error);
    } else {
        result = gm_error("green_matrix_fold", status);
    }
    PyMem_Free(rates);
    return result;
}

static PyObject* mod_green_matrix_fold(PyObject* module, PyObject* args, PyObject* kwds) {
    static char* keywords[] = {"matrix", "density", NULL};
    PyObject *matrix, *density;
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "O!O:green_matrix_fold", keywords,
                                    &PyDict_Type, &matrix, &density))
        return NULL;
    PyArrayObject* profiles = gm_array(density, 3, "density");
    if (!profiles) return NULL;
    gm_input_t input = {0};
    /* Keep the GIL while folding from potentially shared NumPy buffers. */
    PyObject* result = gm_parse_matrix(matrix, 0, &input) == 0
        ? gm_fold_result(&input.matrix, profiles) : NULL;
    gm_clear_input(&input);
    Py_DECREF(profiles);
    return result;
}
