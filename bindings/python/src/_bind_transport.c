// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

/* Included by pyalea_binding.c after _bind_nucdata.c. */

static int tr_number(PyObject* dict, const char* key, double* value) {
    PyObject* item = PyDict_GetItemString(dict, key);
    if (!item) return 0;
    *value = PyFloat_AsDouble(item);
    return PyErr_Occurred() ? -1 : 0;
}

static int tr_uint(PyObject* dict, const char* key, unsigned long long* value) {
    PyObject* item = PyDict_GetItemString(dict, key);
    if (!item) return 0;
    *value = PyLong_AsUnsignedLongLong(item);
    return PyErr_Occurred() ? -1 : 0;
}

static int tr_vec3(PyObject* dict, const char* key, double out[3], int required) {
    PyObject* item = PyDict_GetItemString(dict, key);
    if (!item) {
        if (!required) return 0;
        PyErr_Format(PyExc_ValueError, "missing %s", key);
        return -1;
    }
    PyObject* seq = PySequence_Fast(item, "expected a three-element sequence");
    if (!seq) return -1;
    if (PySequence_Fast_GET_SIZE(seq) != 3) {
        PyErr_Format(PyExc_ValueError, "%s must have three elements", key);
        Py_DECREF(seq);
        return -1;
    }
    for (int i = 0; i < 3; ++i) {
        out[i] = PyFloat_AsDouble(PySequence_Fast_GET_ITEM(seq, i));
        if (PyErr_Occurred()) { Py_DECREF(seq); return -1; }
    }
    Py_DECREF(seq);
    return 0;
}

static int tr_name(PyObject* dict, const char* key, const char* const* names,
                   int count, int fallback) {
    PyObject* item = PyDict_GetItemString(dict, key);
    if (!item) return fallback;
    const char* name = PyUnicode_AsUTF8(item);
    if (!name) return -1;
    for (int i = 0; i < count; ++i)
        if (strcmp(name, names[i]) == 0) return i;
    PyErr_Format(PyExc_ValueError, "unknown %s: %s", key, name);
    return -1;
}

/* Results are freed after conversion. Copy into NumPy-owned buffers so the
 * arrays remain valid independently of the native transport result. */
static PyObject* tr_array_copy(const void* data, size_t count, int typenum) {
    if (count > (size_t)NPY_MAX_INTP) {
        PyErr_SetString(PyExc_OverflowError, "transport result is too large for NumPy");
        return NULL;
    }
    npy_intp dimensions[1] = {(npy_intp)count};
    PyArrayObject* array = (PyArrayObject*)PyArray_SimpleNew(1, dimensions, typenum);
    if (!array) return NULL;
    if (count > 0) {
        if (!data) {
            Py_DECREF(array);
            PyErr_SetString(PyExc_RuntimeError, "missing transport result data");
            return NULL;
        }
        memcpy(PyArray_DATA(array), data, PyArray_NBYTES(array));
    }
    return (PyObject*)array;
}

static PyObject* tr_floats(const double* data, size_t count) {
    return tr_array_copy(data, count, NPY_FLOAT64);
}

static PyObject* tr_ints(const int* data, size_t count) {
    if (!data) Py_RETURN_NONE;
    return tr_array_copy(data, count, NPY_INT);
}

static const char* const tr_scores[] = {
    "track_length", "collision", "reaction_event", "reaction_rate",
    "heating", "local_deposition", "surface_current"
};
static const char* const tr_domains[] = {"cell", "universe", "mesh", "surface"};
static const char* const tr_particles[] = {"neutron", "photon", "all"};
static const char* const tr_surface_shapes[] = {"plane", "disk", "rectangle", "boundary"};
static const char* const tr_surface_histories[] = {"all", "uncollided", "collided"};

typedef struct {
    PyObject_HEAD
    alea_source_t* source;
} PyAleaSourceObject;

static PyTypeObject PyAleaSourceType;

static int tr_source_spec(PyObject* config, alea_source_spec_t* spec) {
    if (!PyDict_Check(config)) {
        PyErr_SetString(PyExc_TypeError, "source description must be a dict");
        return -1;
    }
    memset(spec, 0, sizeof(*spec));
    spec->weight = 1.0;
    int particle = tr_name(config, "particle", tr_particles, 2, 0);
    if (particle < 0) return -1;
    spec->particle = (alea_nuc_particle_t)particle;
    PyObject* space = PyDict_GetItemString(config, "space");
    PyObject* angle = PyDict_GetItemString(config, "angle");
    if (!space || !angle || !PyDict_Check(space) || !PyDict_Check(angle)) {
        PyErr_SetString(PyExc_ValueError, "space and angle must both be dicts");
        return -1;
    }
    if (PyDict_GetItemString(config, "kind") ||
        PyDict_GetItemString(config, "position") ||
        PyDict_GetItemString(config, "direction") ||
        PyDict_GetItemString(config, "sphere_bias") ||
        PyDict_GetItemString(config, "lower") ||
        PyDict_GetItemString(config, "upper")) {
        PyErr_SetString(PyExc_ValueError,
            "put spatial and angular fields inside space and angle");
        return -1;
    }
    static const char* const spaces[] = {
        "point", "box", "line", "sphere", "cylinder", "tokamak_rz",
        "cartesian_mesh", "torus"
    };
    static const char* const angles[] = {
        "monodirectional", "isotropic", "cone", "cosine", "tabulated_mu", "radial"
    };
    int spatial = tr_name(space, "type", spaces, sizeof(spaces)/sizeof(spaces[0]), -1);
    int angular = tr_name(angle, "type", angles, 6, -1);
    if (spatial < 0 || angular < 0) {
        if (!PyErr_Occurred()) PyErr_SetString(PyExc_ValueError, "space and angle require type");
        return -1;
    }
    spec->space = (alea_source_space_t)spatial;
    spec->angle = (alea_source_angle_t)angular;
    if (spatial == 0) {
        if (tr_vec3(space, "position", spec->position, 1) < 0) return -1;
    } else if (spatial == 1) {
        if (tr_vec3(space, "lower", spec->lower, 1) < 0 ||
            tr_vec3(space, "upper", spec->upper, 1) < 0) return -1;
    } else if (spatial == 2) {
        if (tr_vec3(space, "start", spec->start, 1) < 0 ||
            tr_vec3(space, "end", spec->end, 1) < 0) return -1;
    } else if (spatial == 5) {
        if (tr_number(space, "phi_min", &spec->phi_min) < 0 ||
            tr_number(space, "phi_max", &spec->phi_max) < 0) return -1;
    } else if (spatial == 6) {
        static const char* const modes[] = {"density", "strength"};
        int mode = tr_name(space, "value_mode", modes, 2, -1);
        if (mode < 0) {
            if (!PyErr_Occurred()) PyErr_SetString(PyExc_ValueError,
                "cartesian_mesh requires value_mode");
            return -1;
        }
        spec->mesh_value_mode = (alea_source_mesh_values_t)mode;
    } else if (spatial == ALEA_SOURCE_TORUS) {
        PyObject* major = PyDict_GetItemString(space, "major_radius");
        PyObject* minor = PyDict_GetItemString(space, "minor_radius");
        if (!major || !minor) {
            PyErr_SetString(PyExc_ValueError, "torus requires major_radius and minor_radius in cm");
            return -1;
        }
        spec->outer_radius = PyFloat_AsDouble(major);
        if (PyErr_Occurred()) return -1;
        spec->inner_radius = PyFloat_AsDouble(minor);
        if (PyErr_Occurred()) return -1;
    } else {
        if (spatial == 3) {
            if (tr_vec3(space, "center", spec->center, 1) < 0) return -1;
        } else if (tr_vec3(space, "base", spec->base, 1) < 0 ||
                   tr_vec3(space, "axis", spec->axis, 1) < 0) return -1;
        PyObject* radius = PyDict_GetItemString(space, "outer_radius");
        if (!radius) { PyErr_SetString(PyExc_ValueError, "volume source requires outer_radius"); return -1; }
        spec->outer_radius = PyFloat_AsDouble(radius);
        if (PyErr_Occurred() ||
            tr_number(space, "inner_radius", &spec->inner_radius) < 0) return -1;
    }
    if ((angular == 0 || angular == 2 || angular == 3 || angular == 4) &&
        tr_vec3(angle, "direction", spec->direction, 1) < 0)
        return -1;
    if (angular == 2) {
        PyObject* width = PyDict_GetItemString(angle, "half_angle");
        if (!width) { PyErr_SetString(PyExc_ValueError, "cone requires half_angle in radians"); return -1; }
        spec->cone_half_angle = PyFloat_AsDouble(width);
        if (PyErr_Occurred()) return -1;
    } else if (angular == 4) {
        static const char* const interpolation[] = {"histogram", "linear"};
        int mode = tr_name(angle, "interpolation", interpolation, 2, -1);
        if (mode < 0) {
            if (!PyErr_Occurred()) PyErr_SetString(PyExc_ValueError, "tabulated_mu requires interpolation");
            return -1;
        }
        spec->angle_interpolation = (alea_source_pdf_t)mode;
    } else if (angular == 5) {
        if (tr_vec3(angle, "origin", spec->angle_origin, 1) < 0) return -1;
        PyObject* inward = PyDict_GetItemString(angle, "inward");
        if (inward) {
            spec->radial_inward = PyObject_IsTrue(inward);
            if (spec->radial_inward < 0) return -1;
        }
    }
    PyObject* energy = PyDict_GetItemString(config, "energy");
    if (!energy) { PyErr_SetString(PyExc_ValueError, "source requires energy in MeV"); return -1; }
    if (PyDict_Check(energy)) {
        static const char* const types[] = {"mono", "lines", "tabulated"};
        int energy_type = tr_name(energy, "type", types, 3, -1);
        if (energy_type < 0) {
            if (!PyErr_Occurred()) PyErr_SetString(PyExc_ValueError, "energy requires type");
            return -1;
        }
        spec->energy_type = (alea_source_energy_t)energy_type;
        if (energy_type == 0) {
            PyObject* value = PyDict_GetItemString(energy, "value");
            if (!value) { PyErr_SetString(PyExc_ValueError, "mono energy requires value"); return -1; }
            spec->energy = PyFloat_AsDouble(value);
        } else if (energy_type == 2) {
            static const char* const modes[] = {"histogram", "linear"};
            int mode = tr_name(energy, "interpolation", modes, 2, -1);
            if (mode < 0) {
                if (!PyErr_Occurred()) PyErr_SetString(PyExc_ValueError,
                    "tabulated energy requires interpolation");
                return -1;
            }
            spec->energy_interpolation = (alea_source_pdf_t)mode;
        }
    } else spec->energy = PyFloat_AsDouble(energy);
    if (PyErr_Occurred()) return -1;
    PyObject* time = PyDict_GetItemString(config, "time");
    if (time) {
        if (PyDict_Check(time)) {
            static const char* const types[] = {"constant"};
            if (tr_name(time, "type", types, 1, -1) < 0) {
                if (!PyErr_Occurred()) PyErr_SetString(PyExc_ValueError, "time requires type");
                return -1;
            }
            PyObject* value = PyDict_GetItemString(time, "value");
            if (!value) { PyErr_SetString(PyExc_ValueError, "constant time requires value"); return -1; }
            spec->time = PyFloat_AsDouble(value);
        } else spec->time = PyFloat_AsDouble(time);
        if (PyErr_Occurred()) return -1;
    }
    return tr_number(config, "weight", &spec->weight);
}

static int tr_edge_array(PyObject* raw, const char* name,
                         double** output, size_t* count) {
    if (!raw) {
        PyErr_Format(PyExc_ValueError, "source grid requires %s", name);
        return -1;
    }
    PyObject* seq = PySequence_Fast(raw, "grid edges must be a sequence");
    if (!seq) return -1;
    Py_ssize_t size = PySequence_Fast_GET_SIZE(seq);
    if (size < 2 || (size_t)size > UINT32_MAX) {
        PyErr_Format(PyExc_ValueError, "%s needs at least two edges", name);
        Py_DECREF(seq); return -1;
    }
    double* values = PyMem_New(double, size);
    if (!values) { PyErr_NoMemory(); Py_DECREF(seq); return -1; }
    for (Py_ssize_t i = 0; i < size; ++i) {
        values[i] = PyFloat_AsDouble(PySequence_Fast_GET_ITEM(seq, i));
        if (PyErr_Occurred()) {
            PyMem_Free(values); Py_DECREF(seq); return -1;
        }
    }
    Py_DECREF(seq);
    *output = values;
    *count = (size_t)size;
    return 0;
}

static int tr_tokamak_arrays(PyObject* space, alea_source_spec_t* spec,
                             double** r_edges, double** z_edges,
                             double** emissivity) {
    if (tr_edge_array(PyDict_GetItemString(space, "r_edges"), "r_edges",
                      r_edges, &spec->r_edge_count) < 0 ||
        tr_edge_array(PyDict_GetItemString(space, "z_edges"), "z_edges",
                      z_edges, &spec->z_edge_count) < 0) return -1;
    size_t nr = spec->r_edge_count - 1, nz = spec->z_edge_count - 1;
    if (nr > SIZE_MAX / nz || nr*nz > UINT32_MAX ||
        nr*nz > SIZE_MAX / sizeof(double)) {
        PyErr_SetString(PyExc_OverflowError, "tokamak_rz grid is too large");
        return -1;
    }
    PyObject* raw = PyDict_GetItemString(space, "emissivity");
    if (!raw) {
        PyErr_SetString(PyExc_ValueError, "tokamak_rz requires emissivity");
        return -1;
    }
    PyObject* rows = PySequence_Fast(raw, "emissivity must be a 2D sequence");
    if (!rows) return -1;
    if (PySequence_Fast_GET_SIZE(rows) != (Py_ssize_t)nr) {
        PyErr_SetString(PyExc_ValueError, "emissivity must have one row per R bin");
        Py_DECREF(rows); return -1;
    }
    *emissivity = PyMem_New(double, nr*nz);
    if (!*emissivity) { PyErr_NoMemory(); Py_DECREF(rows); return -1; }
    for (size_t ir = 0; ir < nr; ++ir) {
        PyObject* row = PySequence_Fast(PySequence_Fast_GET_ITEM(rows, ir),
                                        "emissivity row must be a sequence");
        if (!row) { Py_DECREF(rows); return -1; }
        if (PySequence_Fast_GET_SIZE(row) != (Py_ssize_t)nz) {
            PyErr_SetString(PyExc_ValueError, "emissivity row needs one value per Z bin");
            Py_DECREF(row); Py_DECREF(rows); return -1;
        }
        for (size_t iz = 0; iz < nz; ++iz) {
            (*emissivity)[ir*nz + iz] =
                PyFloat_AsDouble(PySequence_Fast_GET_ITEM(row, iz));
            if (PyErr_Occurred()) { Py_DECREF(row); Py_DECREF(rows); return -1; }
        }
        Py_DECREF(row);
    }
    Py_DECREF(rows);
    spec->r_edges = *r_edges;
    spec->z_edges = *z_edges;
    spec->rz_emissivity = *emissivity;
    return 0;
}

static int tr_mesh_arrays(PyObject* space, alea_source_spec_t* spec,
                          double* edges[3], double** values) {
    const char* names[3] = {"x_edges", "y_edges", "z_edges"};
    size_t bins[3];
    size_t count = 1;
    for (int axis = 0; axis < 3; ++axis) {
        if (tr_edge_array(PyDict_GetItemString(space, names[axis]), names[axis],
                          &edges[axis], &spec->mesh_edge_count[axis]) < 0)
            return -1;
        bins[axis] = spec->mesh_edge_count[axis] - 1;
        if (count > UINT32_MAX / bins[axis] ||
            count > (SIZE_MAX / sizeof(double)) / bins[axis]) {
            PyErr_SetString(PyExc_OverflowError, "cartesian_mesh is too large");
            return -1;
        }
        count *= bins[axis];
    }
    PyObject* raw = PyDict_GetItemString(space, "values");
    if (!raw) {
        PyErr_SetString(PyExc_ValueError, "cartesian_mesh requires values");
        return -1;
    }
    PyObject* x_rows = PySequence_Fast(raw, "mesh values must be a 3D sequence");
    if (!x_rows) return -1;
    if (PySequence_Fast_GET_SIZE(x_rows) != (Py_ssize_t)bins[0]) {
        PyErr_SetString(PyExc_ValueError, "mesh values need one slab per X bin");
        Py_DECREF(x_rows); return -1;
    }
    *values = PyMem_New(double, count);
    if (!*values) { PyErr_NoMemory(); Py_DECREF(x_rows); return -1; }
    for (size_t ix = 0; ix < bins[0]; ++ix) {
        PyObject* y_rows = PySequence_Fast(PySequence_Fast_GET_ITEM(x_rows, ix),
                                           "mesh slab must be a sequence");
        if (!y_rows) { Py_DECREF(x_rows); return -1; }
        if (PySequence_Fast_GET_SIZE(y_rows) != (Py_ssize_t)bins[1]) {
            PyErr_SetString(PyExc_ValueError, "mesh slab needs one row per Y bin");
            Py_DECREF(y_rows); Py_DECREF(x_rows); return -1;
        }
        for (size_t iy = 0; iy < bins[1]; ++iy) {
            PyObject* row = PySequence_Fast(PySequence_Fast_GET_ITEM(y_rows, iy),
                                             "mesh row must be a sequence");
            if (!row) { Py_DECREF(y_rows); Py_DECREF(x_rows); return -1; }
            if (PySequence_Fast_GET_SIZE(row) != (Py_ssize_t)bins[2]) {
                PyErr_SetString(PyExc_ValueError, "mesh row needs one value per Z bin");
                Py_DECREF(row); Py_DECREF(y_rows); Py_DECREF(x_rows); return -1;
            }
            for (size_t iz = 0; iz < bins[2]; ++iz) {
                (*values)[(ix*bins[1] + iy)*bins[2] + iz] =
                    PyFloat_AsDouble(PySequence_Fast_GET_ITEM(row, iz));
                if (PyErr_Occurred()) {
                    Py_DECREF(row); Py_DECREF(y_rows); Py_DECREF(x_rows);
                    return -1;
                }
            }
            Py_DECREF(row);
        }
        Py_DECREF(y_rows);
    }
    Py_DECREF(x_rows);
    for (int axis = 0; axis < 3; ++axis) spec->mesh_edges[axis] = edges[axis];
    spec->mesh_values = *values;
    return 0;
}

static int tr_sphere_bias(PyObject* bias, alea_source_angle_t angle,
                          double center[3], double* radius, double* fraction) {
    if (angle != ALEA_SOURCE_ISOTROPIC) {
        PyErr_SetString(PyExc_ValueError, "sphere_bias requires an isotropic angle");
        return -1;
    }
    if (!PyDict_Check(bias)) {
        PyErr_SetString(PyExc_TypeError, "sphere_bias must be a dict");
        return -1;
    }
    PyObject* point = PyDict_GetItemString(bias, "center");
    if (!point || !PyDict_GetItemString(bias, "radius") ||
        !PyDict_GetItemString(bias, "fraction")) {
        PyErr_SetString(PyExc_ValueError, "sphere_bias requires center, radius and fraction");
        return -1;
    }
    if (!PySequence_Check(point) || PyUnicode_Check(point) ||
        PyBytes_Check(point) || PyByteArray_Check(point)) {
        PyErr_SetString(PyExc_TypeError, "sphere_bias center must be a three-element sequence");
        return -1;
    }
    if (tr_vec3(bias, "center", center, 1) < 0 ||
        tr_number(bias, "radius", radius) < 0 ||
        tr_number(bias, "fraction", fraction) < 0) return -1;
    return 0;
}

static alea_source_t* tr_prepare_single_source(PyObject* config) {
    alea_source_spec_t spec;
    if (tr_source_spec(config, &spec) < 0) return NULL;
    PyObject* angle = PyDict_GetItemString(config, "angle");
    PyObject* bias = PyDict_GetItemString(angle, "sphere_bias");
    int biased = bias != NULL;
    double bias_center[3], bias_radius = 0.0, bias_fraction = 0.0;
    if (biased && tr_sphere_bias(bias, spec.angle, bias_center,
                                 &bias_radius, &bias_fraction) < 0) return NULL;
    double *values = NULL, *weights = NULL;
    double *angle_mu = NULL, *angle_pdf = NULL;
    double *r_edges = NULL, *z_edges = NULL, *emissivity = NULL;
    double *mesh_edges[3] = {NULL, NULL, NULL}, *mesh_values = NULL;
    if (spec.angle == ALEA_SOURCE_TABULATED_MU) {
        PyObject* raw_mu = PyDict_GetItemString(angle, "mu");
        PyObject* raw_pdf = PyDict_GetItemString(angle, "pdf");
        if (!raw_mu || !raw_pdf) {
            PyErr_SetString(PyExc_ValueError, "tabulated_mu requires mu and pdf");
            return NULL;
        }
        PyObject* mu_seq = PySequence_Fast(raw_mu, "mu must be a sequence");
        if (!mu_seq) return NULL;
        PyObject* pdf_seq = PySequence_Fast(raw_pdf, "pdf must be a sequence");
        if (!pdf_seq) { Py_DECREF(mu_seq); return NULL; }
        Py_ssize_t count = PySequence_Fast_GET_SIZE(mu_seq);
        if (count < 2 || count != PySequence_Fast_GET_SIZE(pdf_seq) ||
            (size_t)count > UINT32_MAX) {
            PyErr_SetString(PyExc_ValueError, "tabulated_mu needs equal arrays of at least two entries");
            Py_DECREF(mu_seq); Py_DECREF(pdf_seq); return NULL;
        }
        angle_mu = PyMem_New(double, count);
        angle_pdf = PyMem_New(double, count);
        if (!angle_mu || !angle_pdf) {
            PyErr_NoMemory();
            Py_DECREF(mu_seq); Py_DECREF(pdf_seq);
            PyMem_Free(angle_mu); PyMem_Free(angle_pdf); return NULL;
        }
        for (Py_ssize_t i = 0; i < count; ++i) {
            angle_mu[i] = PyFloat_AsDouble(PySequence_Fast_GET_ITEM(mu_seq, i));
            if (!PyErr_Occurred())
                angle_pdf[i] = PyFloat_AsDouble(PySequence_Fast_GET_ITEM(pdf_seq, i));
            if (PyErr_Occurred()) {
                Py_DECREF(mu_seq); Py_DECREF(pdf_seq);
                PyMem_Free(angle_mu); PyMem_Free(angle_pdf); return NULL;
            }
        }
        Py_DECREF(mu_seq); Py_DECREF(pdf_seq);
        spec.angle_mu = angle_mu;
        spec.angle_pdf = angle_pdf;
        spec.angle_count = (size_t)count;
    }
    if (spec.energy_type != ALEA_SOURCE_ENERGY_MONO) {
        PyObject* energy = PyDict_GetItemString(config, "energy");
        PyObject* raw_values = PyDict_GetItemString(energy, "values");
        PyObject* raw_weights = PyDict_GetItemString(energy,
            spec.energy_type == ALEA_SOURCE_ENERGY_LINES ? "weights" : "pdf");
        if (!raw_values || !raw_weights) {
            PyErr_SetString(PyExc_ValueError,
                "energy distribution requires values and weights or pdf");
            PyMem_Free(angle_mu); PyMem_Free(angle_pdf);
            return NULL;
        }
        PyObject* value_seq = PySequence_Fast(raw_values, "energy values must be a sequence");
        if (!value_seq) { PyMem_Free(angle_mu); PyMem_Free(angle_pdf); return NULL; }
        PyObject* weight_seq = PySequence_Fast(raw_weights, "energy weights must be a sequence");
        if (!weight_seq) { Py_DECREF(value_seq); PyMem_Free(angle_mu); PyMem_Free(angle_pdf); return NULL; }
        Py_ssize_t count = PySequence_Fast_GET_SIZE(value_seq);
        if (count < (spec.energy_type == ALEA_SOURCE_ENERGY_LINES ? 1 : 2) ||
            count != PySequence_Fast_GET_SIZE(weight_seq) ||
            (size_t)count > UINT32_MAX) {
            PyErr_SetString(PyExc_ValueError, "energy arrays have invalid lengths");
            Py_DECREF(value_seq); Py_DECREF(weight_seq);
            PyMem_Free(angle_mu); PyMem_Free(angle_pdf); return NULL;
        }
        values = PyMem_New(double, count);
        weights = PyMem_New(double, count);
        if (!values || !weights) {
            PyErr_NoMemory();
            Py_DECREF(value_seq); Py_DECREF(weight_seq);
            PyMem_Free(values); PyMem_Free(weights);
            PyMem_Free(angle_mu); PyMem_Free(angle_pdf); return NULL;
        }
        for (Py_ssize_t i = 0; i < count; ++i) {
            values[i] = PyFloat_AsDouble(PySequence_Fast_GET_ITEM(value_seq, i));
            if (!PyErr_Occurred())
                weights[i] = PyFloat_AsDouble(PySequence_Fast_GET_ITEM(weight_seq, i));
            if (PyErr_Occurred()) {
                Py_DECREF(value_seq); Py_DECREF(weight_seq);
                PyMem_Free(values); PyMem_Free(weights);
                PyMem_Free(angle_mu); PyMem_Free(angle_pdf); return NULL;
            }
        }
        Py_DECREF(value_seq); Py_DECREF(weight_seq);
        spec.energy_values = values;
        spec.energy_weights = weights;
        spec.energy_count = (size_t)count;
    }
    if (spec.space == ALEA_SOURCE_TOKAMAK_RZ) {
        if (tr_tokamak_arrays(PyDict_GetItemString(config, "space"), &spec,
                              &r_edges, &z_edges, &emissivity) < 0) {
            PyMem_Free(values); PyMem_Free(weights);
            PyMem_Free(angle_mu); PyMem_Free(angle_pdf);
            PyMem_Free(r_edges); PyMem_Free(z_edges); PyMem_Free(emissivity);
            return NULL;
        }
    } else if (spec.space == ALEA_SOURCE_CARTESIAN_MESH) {
        if (tr_mesh_arrays(PyDict_GetItemString(config, "space"), &spec,
                           mesh_edges, &mesh_values) < 0) {
            PyMem_Free(values); PyMem_Free(weights);
            PyMem_Free(angle_mu); PyMem_Free(angle_pdf);
            for (int axis = 0; axis < 3; ++axis) PyMem_Free(mesh_edges[axis]);
            PyMem_Free(mesh_values);
            return NULL;
        }
    }
    alea_source_t* source = NULL;
    alea_error_t err = biased
        ? alea_source_prepare_sphere_bias(&spec, bias_center, bias_radius, bias_fraction, &source)
        : alea_source_prepare(&spec, &source);
    PyMem_Free(values);
    PyMem_Free(weights);
    PyMem_Free(angle_mu);
    PyMem_Free(angle_pdf);
    PyMem_Free(r_edges);
    PyMem_Free(z_edges);
    PyMem_Free(emissivity);
    for (int axis = 0; axis < 3; ++axis) PyMem_Free(mesh_edges[axis]);
    PyMem_Free(mesh_values);
    if (err != ALEA_OK) PyErr_Format(PyExc_ValueError,
        "invalid source: %s", alea_error_string(err));
    return source;
}

static alea_source_t* tr_prepare_source_depth(PyObject* config, unsigned depth);

static alea_source_t* tr_prepare_mixture(PyObject* config, unsigned depth) {
    PyObject* raw = PyDict_GetItemString(config, "components");
    if (!raw) {
        PyErr_SetString(PyExc_ValueError, "mixture requires components");
        return NULL;
    }
    PyObject* seq = PySequence_Fast(raw, "components must be a sequence");
    if (!seq) return NULL;
    Py_ssize_t count = PySequence_Fast_GET_SIZE(seq);
    if (count <= 0 || (size_t)count > UINT32_MAX) {
        PyErr_SetString(PyExc_ValueError, "mixture needs at least one component");
        Py_DECREF(seq); return NULL;
    }
    alea_source_t** components = PyMem_New(alea_source_t*, count);
    double* strengths = PyMem_New(double, count);
    if (!components || !strengths) {
        PyErr_NoMemory(); Py_DECREF(seq);
        PyMem_Free(components); PyMem_Free(strengths); return NULL;
    }
    memset(components, 0, (size_t)count*sizeof(*components));
    alea_source_t* mixture = NULL;
    for (Py_ssize_t i = 0; i < count; ++i) {
        PyObject* component = PySequence_Fast_GET_ITEM(seq, i);
        if (!PyDict_Check(component)) {
            PyErr_SetString(PyExc_TypeError, "mixture component must be a dict");
            goto mixture_done;
        }
        PyObject* strength = PyDict_GetItemString(component, "strength");
        PyObject* description = PyDict_GetItemString(component, "source");
        if (!strength || !description) {
            PyErr_SetString(PyExc_ValueError, "mixture component requires strength and source");
            goto mixture_done;
        }
        strengths[i] = PyFloat_AsDouble(strength);
        if (PyErr_Occurred()) goto mixture_done;
        components[i] = tr_prepare_source_depth(description, depth + 1);
        if (!components[i]) goto mixture_done;
    }
    alea_error_t err = alea_source_mixture_prepare(components, strengths,
                                                  (size_t)count, &mixture);
    if (err != ALEA_OK) PyErr_Format(PyExc_ValueError,
        "invalid source mixture: %s", alea_error_string(err));
    else memset(components, 0, (size_t)count*sizeof(*components));
mixture_done:
    for (Py_ssize_t i = 0; i < count; ++i)
        alea_source_free(components[i]);
    PyMem_Free(components);
    PyMem_Free(strengths);
    Py_DECREF(seq);
    return mixture;
}

static alea_source_t* tr_prepare_source_depth(PyObject* config, unsigned depth) {
    if (depth > 8) {
        PyErr_SetString(PyExc_ValueError, "source mixtures are nested too deeply");
        return NULL;
    }
    if (!PyDict_Check(config)) {
        PyErr_SetString(PyExc_TypeError, "source description must be a dict");
        return NULL;
    }
    PyObject* type = PyDict_GetItemString(config, "type");
    if (type) {
        const char* name = PyUnicode_AsUTF8(type);
        if (!name) return NULL;
        if (strcmp(name, "mixture") != 0) {
            PyErr_SetString(PyExc_ValueError, "unknown source type");
            return NULL;
        }
        return tr_prepare_mixture(config, depth);
    }
    return tr_prepare_single_source(config);
}

static alea_source_t* tr_prepare_source(PyObject* config) {
    return tr_prepare_source_depth(config, 0);
}

static PyObject* tr_source_new(PyTypeObject* type, PyObject* args, PyObject* kwds) {
    (void)args; (void)kwds;
    PyAleaSourceObject* self = (PyAleaSourceObject*)type->tp_alloc(type, 0);
    if (self) self->source = NULL;
    return (PyObject*)self;
}

static int tr_source_init(PyAleaSourceObject* self, PyObject* args, PyObject* kwds) {
    static char* names[] = {"config", NULL};
    PyObject* config;
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "O!", names, &PyDict_Type, &config)) return -1;
    if (self->source) { PyErr_SetString(PyExc_RuntimeError, "Source is already prepared"); return -1; }
    self->source = tr_prepare_source(config);
    return self->source ? 0 : -1;
}

static void tr_source_dealloc(PyAleaSourceObject* self) {
    alea_source_free(self->source);
    Py_TYPE(self)->tp_free((PyObject*)self);
}

static PyObject* tr_source_integrated_emissivity(PyAleaSourceObject* self,
                                                  void* closure) {
    (void)closure;
    double value;
    if (alea_source_integrated_emissivity(self->source, &value) != ALEA_OK)
        Py_RETURN_NONE;
    return PyFloat_FromDouble(value);
}

static PyGetSetDef tr_source_getset[] = {
    {"integrated_emissivity", (getter)tr_source_integrated_emissivity,
     NULL, "Integrated tokamak or Cartesian-mesh emission strength, or None.", NULL},
    {NULL}
};

static PyTypeObject PyAleaSourceType = {
    PyVarObject_HEAD_INIT(NULL, 0)
    .tp_name = "pyalea._alea.Source",
    .tp_doc = PyDoc_STR("Prepared primary source; does not load nuclear data."),
    .tp_basicsize = sizeof(PyAleaSourceObject),
    .tp_flags = Py_TPFLAGS_DEFAULT,
    .tp_new = tr_source_new,
    .tp_init = (initproc)tr_source_init,
    .tp_dealloc = (destructor)tr_source_dealloc,
    .tp_getset = tr_source_getset,
};

static PyObject* mod_sample_source(PyObject* module, PyObject* args, PyObject* kwds) {
    (void)module;
    static char* names[] = {"source", "histories", "seed", "history_offset", NULL};
    PyObject* input;
    unsigned int count = 1, offset = 0;
    unsigned long long seed = 1;
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "O|IKI", names,
        &input, &count, &seed, &offset)) return NULL;
    if (count && count - 1 > UINT32_MAX - offset) {
        PyErr_SetString(PyExc_OverflowError, "history range exceeds uint32"); return NULL;
    }
    alea_source_t* owned = NULL;
    const alea_source_t* source;
    if (PyObject_TypeCheck(input, &PyAleaSourceType))
        source = ((PyAleaSourceObject*)input)->source;
    else if (PyDict_Check(input)) source = owned = tr_prepare_source(input);
    else { PyErr_SetString(PyExc_TypeError, "source must be Source or dict"); return NULL; }
    if (!source) return NULL;
    npy_intp vector_dims[2] = {(npy_intp)count, 3};
    npy_intp scalar_dims[1] = {(npy_intp)count};
    PyArrayObject* position = (PyArrayObject*)PyArray_SimpleNew(2, vector_dims, NPY_FLOAT64);
    PyArrayObject* direction = (PyArrayObject*)PyArray_SimpleNew(2, vector_dims, NPY_FLOAT64);
    PyArrayObject* energy = (PyArrayObject*)PyArray_SimpleNew(1, scalar_dims, NPY_FLOAT64);
    PyArrayObject* time = (PyArrayObject*)PyArray_SimpleNew(1, scalar_dims, NPY_FLOAT64);
    PyArrayObject* weight = (PyArrayObject*)PyArray_SimpleNew(1, scalar_dims, NPY_FLOAT64);
    PyArrayObject* particle = (PyArrayObject*)PyArray_SimpleNew(1, scalar_dims, NPY_INT32);
    PyArrayObject* history_id = (PyArrayObject*)PyArray_SimpleNew(1, scalar_dims, NPY_UINT32);
    if (!position || !direction || !energy || !time || !weight ||
        !particle || !history_id) goto preview_fail;
    alea_error_t err = ALEA_OK;
    sighandler_func old = install_sigint();
    Py_BEGIN_ALLOW_THREADS
    for (uint32_t i = 0; i < count; ++i) {
        alea_transport_source_t sample;
        err = alea_source_sample((void*)source, (uint64_t)seed, offset + i, &sample);
        if (err != ALEA_OK) break;
        double* p = (double*)PyArray_DATA(position) + 3*(size_t)i;
        double* d = (double*)PyArray_DATA(direction) + 3*(size_t)i;
        memcpy(p, sample.position, 3*sizeof(double));
        memcpy(d, sample.particle.direction, 3*sizeof(double));
        ((double*)PyArray_DATA(energy))[i] = sample.particle.energy;
        ((double*)PyArray_DATA(time))[i] = sample.particle.time;
        ((double*)PyArray_DATA(weight))[i] = sample.particle.weight;
        ((int32_t*)PyArray_DATA(particle))[i] = (int32_t)sample.particle.type;
        ((uint32_t*)PyArray_DATA(history_id))[i] = offset + i;
    }
    Py_END_ALLOW_THREADS
    int interrupted = restore_sigint(old);
    if (interrupted) goto preview_fail;
    if (err != ALEA_OK) {
        PyErr_Format(PyExc_RuntimeError, "source sampling failed: %s", alea_error_string(err));
        goto preview_fail;
    }
    PyObject* out = PyDict_New();
    if (!out) goto preview_fail;
    if (dict_set_new(out, "position", (PyObject*)position) < 0) { position = NULL; goto preview_dict_fail; }
    position = NULL;
    if (dict_set_new(out, "direction", (PyObject*)direction) < 0) { direction = NULL; goto preview_dict_fail; }
    direction = NULL;
    if (dict_set_new(out, "energy", (PyObject*)energy) < 0) { energy = NULL; goto preview_dict_fail; }
    energy = NULL;
    if (dict_set_new(out, "time", (PyObject*)time) < 0) { time = NULL; goto preview_dict_fail; }
    time = NULL;
    if (dict_set_new(out, "weight", (PyObject*)weight) < 0) { weight = NULL; goto preview_dict_fail; }
    weight = NULL;
    if (dict_set_new(out, "particle", (PyObject*)particle) < 0) { particle = NULL; goto preview_dict_fail; }
    particle = NULL;
    if (dict_set_new(out, "history_id", (PyObject*)history_id) < 0) { history_id = NULL; goto preview_dict_fail; }
    history_id = NULL;
    alea_source_free(owned);
    return out;
preview_dict_fail:
    Py_DECREF(out);
preview_fail:
    Py_XDECREF(position); Py_XDECREF(direction); Py_XDECREF(energy);
    Py_XDECREF(time); Py_XDECREF(weight); Py_XDECREF(particle);
    Py_XDECREF(history_id);
    alea_source_free(owned);
    return NULL;
}

static int tr_tally_forbid(PyObject* item, const char* const* keys) {
    for (; *keys; ++keys) {
        if (PyDict_GetItemString(item, *keys)) {
            PyErr_Format(PyExc_ValueError, "%s is incompatible with this tally", *keys);
            return -1;
        }
    }
    return 0;
}

static int tr_tally_surface_geometry(PyObject* item, int shape) {
    static const struct { const char* key; unsigned shapes; } geometry[] = {
        {"center", (1u << ALEA_TALLY_PLANE) | (1u << ALEA_TALLY_DISK) |
                   (1u << ALEA_TALLY_RECTANGLE)},
        {"normal", (1u << ALEA_TALLY_PLANE) | (1u << ALEA_TALLY_DISK) |
                   (1u << ALEA_TALLY_RECTANGLE)},
        {"axis_u", 1u << ALEA_TALLY_RECTANGLE},
        {"radius", 1u << ALEA_TALLY_DISK},
        {"half_width", 1u << ALEA_TALLY_RECTANGLE},
        {"half_height", 1u << ALEA_TALLY_RECTANGLE},
        {"surface_id", 1u << ALEA_TALLY_BOUNDARY}
    };
    unsigned selected = shape < 0 ? 0u : (1u << shape);
    for (size_t i = 0; i < sizeof(geometry) / sizeof(geometry[0]); ++i) {
        int present = PyDict_GetItemString(item, geometry[i].key) != NULL;
        int required = (geometry[i].shapes & selected) != 0;
        if (present != required) {
            PyErr_Format(PyExc_ValueError, required ? "missing %s" :
                         "%s is incompatible with this tally", geometry[i].key);
            return -1;
        }
    }
    return 0;
}

static int tr_tally_values(PyObject* item, const char* key,
                           double** data, size_t* count) {
    PyObject* raw = PyDict_GetItemString(item, key);
    if (!raw) return 0;
    PyObject* seq = PySequence_Fast(raw, "expected a tally value sequence");
    if (!seq) return -1;
    Py_ssize_t len = PySequence_Fast_GET_SIZE(seq);
    double* values = PyMem_New(double, len);
    if (!values) {
        Py_DECREF(seq);
        PyErr_NoMemory();
        return -1;
    }
    for (Py_ssize_t i = 0; i < len; ++i) {
        values[i] = PyFloat_AsDouble(PySequence_Fast_GET_ITEM(seq, i));
        if (PyErr_Occurred()) {
            PyMem_Free(values);
            Py_DECREF(seq);
            return -1;
        }
    }
    Py_DECREF(seq);
    *data = values;
    *count = (size_t)len;
    return 0;
}

static int tr_tally_surface(alea_tally_plan_t* plan, const alea_tally_spec_t* spec,
                            PyObject* item) {
    static const char* const incompatible[] = {
        "lower", "upper", "dimensions", "reaction_mt", "nuclide_zaid",
        "energy_group_count", "mu_bin_count", NULL
    };
    int shape = tr_name(item, "shape", tr_surface_shapes, 4, -1);
    if (shape < 0) {
        if (!PyErr_Occurred()) PyErr_SetString(PyExc_ValueError, "surface tally requires shape");
        return -1;
    }
    int history = tr_name(item, "history", tr_surface_histories, 3, ALEA_TALLY_ANY_HISTORY);
    if (history < 0) return -1;

    int next_event = 0;
    PyObject* estimator = PyDict_GetItemString(item, "estimator");
    if (estimator) {
        if (!PyUnicode_Check(estimator)) {
            PyErr_SetString(PyExc_TypeError, "estimator must be a string");
            return -1;
        }
        Py_ssize_t length = PyUnicode_GET_LENGTH(estimator);
        next_event = length == sizeof("next_event") - 1 &&
            PyUnicode_CompareWithASCIIString(estimator, "next_event") == 0;
        if (!next_event && (length != sizeof("crossing") - 1 ||
                            PyUnicode_CompareWithASCIIString(estimator, "crossing") != 0)) {
            PyErr_Format(PyExc_ValueError, "unknown estimator: %R", estimator);
            return -1;
        }
    }
    if (next_event && (shape != ALEA_TALLY_DISK || history != ALEA_TALLY_COLLIDED)) {
        PyErr_SetString(PyExc_ValueError, "next_event estimator requires disk shape and collided history");
        return -1;
    }
    if (tr_tally_forbid(item, incompatible) < 0 ||
        tr_tally_surface_geometry(item, shape) < 0) return -1;

    alea_tally_surface_t surface = {0};
    surface.shape = (alea_tally_surface_shape_t)shape;
    surface.history = (alea_tally_history_t)history;
    if (surface.shape == ALEA_TALLY_BOUNDARY) {
        long id = PyLong_AsLong(PyDict_GetItemString(item, "surface_id"));
        if (PyErr_Occurred()) return -1;
        if (id <= 0 || id > INT_MAX) {
            PyErr_SetString(PyExc_ValueError, "surface_id must be a positive int");
            return -1;
        }
        surface.surface_id = (int)id;
    } else if (tr_vec3(item, "center", surface.center, 1) < 0 ||
               tr_vec3(item, "normal", surface.normal, 1) < 0 ||
               tr_vec3(item, "axis_u", surface.axis_u, 0) < 0 ||
               tr_number(item, "radius", &surface.radius) < 0 ||
               tr_number(item, "half_width", &surface.half_width) < 0 ||
               tr_number(item, "half_height", &surface.half_height) < 0) {
        return -1;
    }
    if (tr_number(item, "mu_min", &surface.mu_min) < 0) return -1;

    double* mu_edges = NULL;
    double* response = NULL;
    size_t mu_count = 0;
    size_t response_count = 0;
    int status = -1;
    if (tr_tally_values(item, "mu_edges", &mu_edges, &mu_count) < 0 ||
        tr_tally_values(item, "response", &response, &response_count) < 0) goto done;
    if (mu_edges && mu_count < 2) {
        PyErr_SetString(PyExc_ValueError, "mu_edges needs at least two entries");
        goto done;
    }
    if (response && (!spec->energy_group_count ||
                     response_count != spec->energy_group_count)) {
        PyErr_SetString(PyExc_ValueError, "response requires one entry per energy group");
        goto done;
    }
    surface.mu_edges = mu_edges;
    surface.mu_bin_count = mu_edges ? mu_count - 1 : 0;
    surface.response = response;
    alea_error_t err = next_event ?
        alea_tally_plan_add_next_event_disk(plan, spec, &surface, NULL) :
        alea_tally_plan_add_surface(plan, spec, &surface, NULL);
    if (err == ALEA_OK) status = 0;
    else PyErr_Format(PyExc_ValueError, "invalid surface tally: %s", alea_error_string(err));
done:
    PyMem_Free(mu_edges);
    PyMem_Free(response);
    return status;
}

static int tr_tally(alea_tally_plan_t* plan, PyObject* item) {
    if (!PyDict_Check(item)) {
        PyErr_SetString(PyExc_TypeError, "each tally must be a dict");
        return -1;
    }
    alea_tally_spec_t spec = {0};
    int score = tr_name(item, "score", tr_scores, ALEA_TALLY_SURFACE_CURRENT + 1, 0);
    int domain = tr_name(item, "domain", tr_domains, ALEA_TALLY_SURFACE + 1, 0);
    int particle = tr_name(item, "particle", tr_particles, 3, 2);
    if (score < 0 || domain < 0 || particle < 0) return -1;
    spec.score = (alea_tally_score_t)score;
    spec.domain = (alea_tally_domain_t)domain;
    spec.particle_mask = particle == 2 ? 0 : (1u << particle);
    if ((score == ALEA_TALLY_SURFACE_CURRENT) != (domain == ALEA_TALLY_SURFACE)) {
        PyErr_SetString(PyExc_ValueError, "surface_current score requires surface domain and vice versa");
        return -1;
    }
    if (domain != ALEA_TALLY_SURFACE) {
        static const char* const surface_only[] = {
            "shape", "history", "mu_min", "mu_edges", "response", "mu_bin_count",
            "estimator", NULL
        };
        if (tr_tally_forbid(item, surface_only) < 0 ||
            tr_tally_surface_geometry(item, -1) < 0 ||
            tr_vec3(item, "lower", spec.lower, domain == ALEA_TALLY_CARTESIAN_MESH) < 0 ||
            tr_vec3(item, "upper", spec.upper, domain == ALEA_TALLY_CARTESIAN_MESH) < 0) return -1;
    }
    if (domain == ALEA_TALLY_CARTESIAN_MESH) {
        PyObject* dims = PyDict_GetItemString(item, "dimensions");
        if (!dims) { PyErr_SetString(PyExc_ValueError, "mesh requires dimensions"); return -1; }
        PyObject* seq = PySequence_Fast(dims, "dimensions must be a sequence");
        if (!seq) return -1;
        if (PySequence_Fast_GET_SIZE(seq) != 3) {
            Py_DECREF(seq);
            PyErr_SetString(PyExc_ValueError, "dimensions must have three elements");
            return -1;
        }
        for (int i = 0; i < 3; ++i) {
            unsigned long n = PyLong_AsUnsignedLong(PySequence_Fast_GET_ITEM(seq, i));
            if (PyErr_Occurred()) { Py_DECREF(seq); return -1; }
            if (n > UINT32_MAX) { Py_DECREF(seq); PyErr_SetString(PyExc_OverflowError, "mesh dimension exceeds uint32"); return -1; }
            spec.dimensions[i] = (uint32_t)n;
        }
        Py_DECREF(seq);
    }
    if (tr_number(item, "energy_min", &spec.energy_min) < 0 ||
        tr_number(item, "energy_max", &spec.energy_max) < 0 ||
        tr_number(item, "time_min", &spec.time_min) < 0 ||
        tr_number(item, "time_max", &spec.time_max) < 0) return -1;
    unsigned long long n = 0;
    PyObject* material = PyDict_GetItemString(item, "material_id");
    if (material) {
        long value = PyLong_AsLong(material);
        if (PyErr_Occurred()) return -1;
        if (value < -1 || value > INT_MAX) { PyErr_SetString(PyExc_ValueError, "invalid material_id"); return -1; }
        spec.material_id = (int)value;
    }
    if (domain != ALEA_TALLY_SURFACE) {
        if (tr_uint(item, "reaction_mt", &n) < 0 || n > INT_MAX) goto bad_int;
        spec.reaction_mt = (int)n; n = 0;
        if (tr_uint(item, "nuclide_zaid", &n) < 0 || n > INT_MAX) goto bad_int;
        spec.nuclide_zaid = (int)n;
    }
    double* edge_data = NULL;
    size_t edge_count = 0;
    if (tr_tally_values(item, "energy_edges", &edge_data, &edge_count) < 0) return -1;
    if (edge_data) {
        if (edge_count < 2) {
            PyMem_Free(edge_data);
            PyErr_SetString(PyExc_ValueError, "energy_edges needs at least two entries");
            return -1;
        }
        spec.energy_edges = edge_data;
        spec.energy_group_count = edge_count - 1;
    }
    int status = 0;
    if (domain == ALEA_TALLY_SURFACE) {
        status = tr_tally_surface(plan, &spec, item);
    } else {
        alea_error_t err = alea_tally_plan_add(plan, &spec, NULL);
        if (err != ALEA_OK) {
            PyErr_Format(PyExc_ValueError, "invalid tally: %s", alea_error_string(err));
            status = -1;
        }
    }
    PyMem_Free(edge_data);
    return status;
bad_int:
    if (!PyErr_Occurred()) PyErr_SetString(PyExc_OverflowError, "tally integer exceeds int range");
    return -1;
}

static int tr_result_surface(PyObject* tally, const alea_tally_results_t* results,
                             size_t index, size_t energy_group_count) {
    alea_tally_surface_t s;
    alea_error_t err = alea_tally_results_surface(results, index, &s);
    if (err != ALEA_OK) {
        PyErr_Format(PyExc_RuntimeError, "could not read surface tally: %s", alea_error_string(err));
        return -1;
    }
    const char* estimator = alea_tally_results_is_next_event(results, index) ?
        "next_event" : "crossing";
    if (dict_set_new(tally, "estimator", PyUnicode_FromString(estimator)) < 0 ||
        dict_set_new(tally, "shape", PyUnicode_FromString(tr_surface_shapes[s.shape])) < 0 ||
        dict_set_new(tally, "history", PyUnicode_FromString(tr_surface_histories[s.history])) < 0 ||
        dict_set_new(tally, "mu_min", PyFloat_FromDouble(s.mu_min)) < 0 ||
        dict_set_new(tally, "mu_bin_count", PyLong_FromSize_t(s.mu_bin_count)) < 0 ||
        dict_set_new(tally, "mu_edges", s.mu_edges ?
            tr_floats(s.mu_edges, s.mu_bin_count + 1) : Py_NewRef(Py_None)) < 0 ||
        dict_set_new(tally, "response", s.response ?
            tr_floats(s.response, energy_group_count) : Py_NewRef(Py_None)) < 0) return -1;

    if (s.shape == ALEA_TALLY_BOUNDARY)
        return dict_set_new(tally, "surface_id", PyLong_FromLong(s.surface_id));
    if (dict_set_new(tally, "center", Py_BuildValue("(ddd)",
            s.center[0], s.center[1], s.center[2])) < 0 ||
        dict_set_new(tally, "normal", Py_BuildValue("(ddd)",
            s.normal[0], s.normal[1], s.normal[2])) < 0) return -1;
    if (s.shape == ALEA_TALLY_DISK)
        return dict_set_new(tally, "radius", PyFloat_FromDouble(s.radius));
    if (s.shape == ALEA_TALLY_RECTANGLE) {
        if (dict_set_new(tally, "axis_u", Py_BuildValue("(ddd)",
                s.axis_u[0], s.axis_u[1], s.axis_u[2])) < 0 ||
            dict_set_new(tally, "half_width", PyFloat_FromDouble(s.half_width)) < 0 ||
            dict_set_new(tally, "half_height", PyFloat_FromDouble(s.half_height)) < 0) return -1;
    }
    return 0;
}

static PyObject* tr_result(const alea_transport_result_t* result) {
    PyObject* out = Py_BuildValue("{s:I,s:K,s:K,s:K,s:K,s:K,s:K,s:K,s:K,s:K,s:K,s:K,s:K}",
        "histories", result->histories,
        "absorbed", result->absorbed, "replaced", result->replaced,
        "leaked", result->leaked, "collisions", result->collisions,
        "boundary_crossings", result->boundary_crossings,
        "reflections", result->reflections, "emitted_neutrons", result->emitted_neutrons,
        "emitted_photons", result->emitted_photons,
        "photon_collisions", result->photon_collisions,
        "photon_absorbed", result->photon_absorbed,
        "photon_replaced", result->photon_replaced,
        "photon_leaked", result->photon_leaked);
    if (!out) return NULL;
    const alea_nav_recovery_stats_t* stats = &result->recovery;
    if (dict_set_new(out, "recovery", Py_BuildValue("{s:K,s:K,s:d,s:i,s:i}",
            "gaps", (unsigned long long)stats->gaps, "overlaps", (unsigned long long)stats->overlaps,
            "distance_cm", stats->distance_cm, "last_enter_surface_id", stats->last_enter_surface_id,
            "last_exit_surface_id", stats->last_exit_surface_id)) < 0) {
        Py_DECREF(out);
        return NULL;
    }
    PyObject* tallies = PyList_New((Py_ssize_t)alea_tally_results_count(result->tallies));
    if (!tallies) { Py_DECREF(out); return NULL; }
    for (Py_ssize_t i = 0; i < PyList_GET_SIZE(tallies); ++i) {
        alea_tally_view_t v;
        if (alea_tally_results_view(result->tallies, (size_t)i, &v) != ALEA_OK) goto fail;
        PyObject* t = Py_BuildValue("{s:s,s:s,s:s,s:I,s:n,s:n,s:n,s:i,s:i,s:i,s:d,s:d,s:d,s:d}",
            "score", tr_scores[v.score], "domain", tr_domains[v.domain],
            "particle", v.particle_mask == ALEA_TALLY_NEUTRON ? "neutron" :
                        v.particle_mask == ALEA_TALLY_PHOTON ? "photon" : "all",
            "histories", v.histories, "bin_count", (Py_ssize_t)v.bin_count,
            "spatial_bin_count", (Py_ssize_t)v.spatial_bin_count,
            "energy_group_count", (Py_ssize_t)v.energy_group_count,
            "material_id", v.material_id, "reaction_mt", v.reaction_mt,
            "nuclide_zaid", v.nuclide_zaid,
            "energy_min", v.energy_min, "energy_max", v.energy_max,
            "time_min", v.time_min, "time_max", v.time_max);
        if (!t) goto fail;
        if (dict_set_new(t, "sum", tr_floats(v.sum, v.bin_count)) < 0 ||
            dict_set_new(t, "sum_squared", tr_floats(v.sum_squared, v.bin_count)) < 0 ||
            dict_set_new(t, "bin_ids", tr_ints(v.bin_ids, v.spatial_bin_count)) < 0 ||
            dict_set_new(t, "energy_edges", v.energy_edges ?
                tr_floats(v.energy_edges, v.energy_group_count + 1) : Py_NewRef(Py_None)) < 0) {
            Py_DECREF(t); goto fail;
        }
        if (v.bin_count > (size_t)NPY_MAX_INTP) {
            PyErr_SetString(PyExc_OverflowError, "tally is too large for NumPy");
            Py_DECREF(t); goto fail;
        }
        npy_intp dimensions[1] = {(npy_intp)v.bin_count};
        PyArrayObject* means = (PyArrayObject*)PyArray_SimpleNew(1, dimensions, NPY_FLOAT64);
        if (!means) { Py_DECREF(t); goto fail; }
        PyArrayObject* errors = (PyArrayObject*)PyArray_SimpleNew(1, dimensions, NPY_FLOAT64);
        if (!errors) { Py_DECREF(means); Py_DECREF(t); goto fail; }
        double* mean_data = (double*)PyArray_DATA(means);
        double* error_data = (double*)PyArray_DATA(errors);
        for (size_t k = 0; k < v.bin_count; ++k) {
            double h = (double)v.histories;
            mean_data[k] = v.sum[k] / h;
            double variance = h > 1 ? (v.sum_squared[k] - v.sum[k] * v.sum[k] / h) / (h - 1) : 0;
            error_data[k] = v.domain == ALEA_TALLY_SURFACE && h == 1 ?
                NAN : sqrt(fmax(0.0, variance / h));
        }
        if (dict_set_new(t, "mean", (PyObject*)means) < 0) {
            Py_DECREF(errors); Py_DECREF(t); goto fail;
        }
        if (dict_set_new(t, "standard_error", (PyObject*)errors) < 0) {
            Py_DECREF(t); goto fail;
        }
        if (v.domain == ALEA_TALLY_SURFACE) {
            if (tr_result_surface(t, result->tallies, (size_t)i, v.energy_group_count) < 0) {
                Py_DECREF(t); goto fail;
            }
        } else if (dict_set_new(t, "lower", Py_BuildValue("(ddd)",
                v.lower[0], v.lower[1], v.lower[2])) < 0 ||
            dict_set_new(t, "upper", Py_BuildValue("(ddd)",
                v.upper[0], v.upper[1], v.upper[2])) < 0 ||
            dict_set_new(t, "dimensions", Py_BuildValue("(III)",
                v.dimensions[0], v.dimensions[1], v.dimensions[2])) < 0) {
            Py_DECREF(t); goto fail;
        }
        PyList_SET_ITEM(tallies, i, t);
    }
    if (dict_set_new(out, "tallies", tallies) < 0 ||
        dict_set_new(out, "track_length", tr_floats(result->track_length, result->cell_count)) < 0 ||
        dict_set_new(out, "track_length_squared", tr_floats(result->track_length_squared, result->cell_count)) < 0) {
        Py_DECREF(out); return NULL;
    }
    return out;
fail:
    Py_DECREF(tallies); Py_DECREF(out);
    return NULL;
}

static PyObject* mod_transport_run(PyObject* module, PyObject* args, PyObject* kwds) {
    (void)module;
    static char* names[] = {"system", "xsdir", "config", NULL};
    PyAleaSystemObject* system;
    PyAleaXsDirObject* xsdir;
    PyObject* config;
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "O!O!O!", names,
        &PyAleaSystemType, &system, &PyAleaXsDirType, &xsdir,
        &PyDict_Type, &config)) return NULL;
    if (!system->sys || !xsdir->xsdir) {
        PyErr_SetString(PyExc_RuntimeError, "system and xsdir must be initialized"); return NULL;
    }
    alea_transport_options_t options = {.histories = 1, .seed = 1,
        .max_events_per_history = 100000, .max_segment_distance = 100.0};
    unsigned long long n = options.histories;
    if (tr_uint(config, "histories", &n) < 0) return NULL;
    if (n == 0 || n > UINT32_MAX) { PyErr_SetString(PyExc_ValueError, "histories must be 1..UINT32_MAX"); return NULL; }
    options.histories = (uint32_t)n;
    n = options.seed;
    if (tr_uint(config, "seed", &n) < 0) return NULL;
    options.seed = (uint64_t)n;
    n = 0; if (tr_uint(config, "history_offset", &n) < 0) return NULL;
    if (n > UINT32_MAX) { PyErr_SetString(PyExc_ValueError, "history_offset exceeds UINT32_MAX"); return NULL; }
    options.history_offset = (uint32_t)n;
    n = options.max_events_per_history;
    if (tr_uint(config, "max_events_per_history", &n) < 0) return NULL;
    if (n > UINT32_MAX) { PyErr_SetString(PyExc_ValueError, "max_events_per_history exceeds UINT32_MAX"); return NULL; }
    options.max_events_per_history = (uint32_t)n;
    n = 0; if (tr_uint(config, "max_pending_particles", &n) < 0) return NULL;
    if (n > SIZE_MAX) { PyErr_SetString(PyExc_ValueError, "max_pending_particles exceeds SIZE_MAX"); return NULL; }
    options.max_pending_particles = (size_t)n;
    if (tr_number(config, "max_segment_distance", &options.max_segment_distance) < 0) return NULL;
    static const char* const modes[] = {"strict", "fast", "interval", "transport"};
    int validation = tr_name(config, "navigation_validation", modes, 4, ALEA_NAV_VALIDATE_STRICT);
    if (validation < 0) return NULL;
    options.navigation_validation = (alea_nav_validation_mode_t)validation;
    if (PyDict_GetItemString(config, "boundary_distance_tolerance")) {
        if (tr_number(config, "boundary_distance_tolerance",
                      &options.boundary_distance_tolerance) < 0) return NULL;
        options.boundary_distance_tolerance_is_set = 1;
    }
    PyObject* coupled_obj = PyDict_GetItemString(config, "coupled");
    int coupled = coupled_obj ? PyObject_IsTrue(coupled_obj) : 0;
    if (coupled < 0) return NULL;
    PyObject* source_config = PyDict_GetItemString(config, "source");
    Py_XINCREF(source_config); /* pin a prepared Source while the GIL is released */
    alea_source_t* owned_source = NULL;
    const alea_source_t* source = NULL;
    if (source_config && PyObject_TypeCheck(source_config, &PyAleaSourceType))
        source = ((PyAleaSourceObject*)source_config)->source;
    else if (source_config && PyDict_Check(source_config))
        source = owned_source = tr_prepare_source(source_config);
    else PyErr_SetString(PyExc_ValueError, "source must be Source or dict");
    if (!source) { Py_XDECREF(source_config); return NULL; }
    alea_tally_plan_t* plan = NULL;
    PyObject* tallies = PyDict_GetItemString(config, "tallies");
    if (tallies) {
        PyObject* seq = PySequence_Fast(tallies, "tallies must be a sequence");
        if (!seq) { alea_source_free(owned_source); Py_DECREF(source_config); return NULL; }
        plan = alea_tally_plan_create(system->sys);
        if (!plan) { Py_DECREF(seq); alea_source_free(owned_source);
            Py_DECREF(source_config); return PyErr_NoMemory(); }
        for (Py_ssize_t i = 0; i < PySequence_Fast_GET_SIZE(seq); ++i) {
            if (tr_tally(plan, PySequence_Fast_GET_ITEM(seq, i)) < 0) {
                Py_DECREF(seq); alea_tally_plan_free(plan);
                alea_source_free(owned_source); Py_DECREF(source_config); return NULL;
            }
        }
        Py_DECREF(seq);
    }
    options.tally_plan = plan;
    alea_nuc_prepare_requirements_t req = {.required_capabilities =
        ALEA_NUC_CAP_CONTINUOUS_NEUTRON |
        (coupled ? ALEA_NUC_CAP_PHOTON_PRODUCTION : 0)};
    uint32_t mask = alea_source_particle_mask(source) |
        (coupled ? ALEA_NUC_BIND_NEUTRON | ALEA_NUC_BIND_PHOTON : 0);
    alea_nuc_cell_bindings_t* bindings = NULL;
    alea_transport_result_t result = {0};
    alea_transport_failure_t failure = {0};
    alea_error_t err;
    int prepared = 0;
    sighandler_func old = install_sigint();
    Py_BEGIN_ALLOW_THREADS
    err = alea_nuc_cell_bindings_prepare(system->sys, xsdir->xsdir, mask,
        mask & ALEA_NUC_BIND_NEUTRON ? &req : NULL, NULL, &bindings);
    if (err == ALEA_OK) {
        prepared = 1;
        err = alea_transport_run_sampled_source(system->sys, bindings,
            alea_source_sample, (void*)source, &options, &result, &failure);
    }
    Py_END_ALLOW_THREADS
    int interrupted = restore_sigint(old);
    PyObject* out = NULL;
    if (!interrupted) {
        if (err == ALEA_OK) out = tr_result(&result);
        else if (!prepared) PyErr_Format(PyExc_RuntimeError,
            "nuclear-data binding failed: %s", alea_error_string(err));
        else {
            char message[256];
            snprintf(message, sizeof(message),
                "transport failed: %s (history %u, cell %d, position %.6g %.6g %.6g)",
                alea_error_string(err), failure.history_id, failure.cell_id,
                failure.position[0], failure.position[1], failure.position[2]);
            PyErr_SetString(PyExc_RuntimeError, message);
        }
    }
    alea_transport_result_free(&result);
    alea_nuc_cell_bindings_free(bindings);
    alea_tally_plan_free(plan);
    alea_source_free(owned_source);
    Py_DECREF(source_config);
    return out;
}
