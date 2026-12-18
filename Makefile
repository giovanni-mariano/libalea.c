# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
#
# SPDX-License-Identifier: MPL-2.0

# Alea Project Makefile

# ============================================================================
# Compiler Configuration
# ============================================================================

# Keep gcc as the default without overriding a compiler selected by the
# environment (for example, an activated conda toolchain).
ifeq ($(origin CC),default)
CC = gcc
endif
CC ?= gcc
MPICC ?= mpicc
MPIEXEC ?= mpiexec
AR ?= ar
INSTALL ?= install
INSTALL_PROGRAM ?= $(INSTALL) -m 755
INSTALL_DATA ?= $(INSTALL) -m 644
MKDIR_P ?= mkdir -p

# Detect native Windows GNU builds once for TinyPar, Lua, and executable names.
# WINDOWS_GNU=1 remains available for cross-compilation from a Unix host.
UNAME_S := $(shell uname -s 2>/dev/null)
WINDOWS_GNU ?= $(if $(filter Windows_NT,$(OS))$(filter MINGW% MSYS%,$(UNAME_S)),1,0)

# Conda/MSYS2-style MinGW-w64 UCRT builds are detected automatically.
# Conda users need the UCRT GCC and binutils packages, e.g.
#   mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-binutils
#   make WINDOWS_GNU=1 CC=x86_64-w64-mingw32-gcc AR=x86_64-w64-mingw32-ar full cli tools
DEFAULT_CFLAGS = -Wall -Wextra -g -std=c11
ifneq ($(WINDOWS_GNU),1)
  DEFAULT_CFLAGS += -fPIC
endif
CFLAGS ?= $(DEFAULT_CFLAGS)
LDFLAGS ?= -lm

ifeq ($(WINDOWS_GNU),1)
  EXEEXT ?= .exe
  PICFLAGS ?=
else
  EXEEXT ?=
  PICFLAGS ?= -fPIC
endif

# Installation directories (override with e.g. PREFIX=/opt/alea)
PREFIX ?= /usr/local
EXEC_PREFIX ?= $(PREFIX)
BINDIR ?= $(EXEC_PREFIX)/bin
LIBDIR ?= $(EXEC_PREFIX)/lib
INCLUDEDIR ?= $(PREFIX)/include
DOCDIR ?= $(PREFIX)/share/doc/libalea
LUACMODDIR ?= $(LIBDIR)/lua/5.5

# Automatic dependency generation
DEPFLAGS = -MMD -MP

# Native TinyPar threads are the default. Select the serial backend for builds
# that must not create worker threads (including single-threaded WebAssembly).
TINYPAR_BACKEND ?= native
USE_MPI ?= 0

# TinyPar backend. The native backend uses POSIX or Win32 worker threads;
# the serial backend is dependency-free and executes work on the caller.
TINYPAR_DIR = vendor/tinypar
TINYPAR_SRC_DIR = $(TINYPAR_DIR)/src
TINYPAR_INCLUDE_DIR = $(TINYPAR_DIR)/include
ifeq ($(TINYPAR_BACKEND),native)
  CFLAGS += -DALEA_TINYPAR_THREADED=1
  ifeq ($(WINDOWS_GNU),1)
    TINYPAR_PLATFORM_SRC = $(TINYPAR_SRC_DIR)/tinypar_win32.c
  else
    TINYPAR_PLATFORM_SRC = $(TINYPAR_SRC_DIR)/tinypar_posix.c
    CFLAGS += -pthread
    LDFLAGS += -pthread
  endif
else ifeq ($(TINYPAR_BACKEND),serial)
  TINYPAR_PLATFORM_SRC = $(TINYPAR_SRC_DIR)/tinypar_serial.c
  CFLAGS += -DTINYPAR_NO_THREADS
else
  $(error TINYPAR_BACKEND must be native or serial)
endif

# Release build (set RELEASE=1)
ifdef RELEASE
    ifeq ($(PORTABLE),1)
        CFLAGS += -O3 -DNDEBUG
    else
        CFLAGS += -O3 -march=native -DNDEBUG
    endif
else
    CFLAGS += -O0
endif

# ============================================================================
# Directory Structure
# ============================================================================

# Source directories
SRC_DIR = src
CORE_DIR = $(SRC_DIR)/core
UTIL_DIR = $(SRC_DIR)/util
PRIMITIVES_DIR = $(SRC_DIR)/primitives
MCNP_PARSER_DIR = $(SRC_DIR)/mcnp/parser
MCNP_CONV_DIR = $(SRC_DIR)/mcnp/conversion
MCNP_EXPO_DIR = $(SRC_DIR)/mcnp/exporter
MCNP_MODEL_DIR = $(SRC_DIR)/mcnp

OPENMC_DIR = $(SRC_DIR)/openmc
ALEA_XML_DIR = $(SRC_DIR)/alea_xml
SERPENT_DIR = $(SRC_DIR)/serpent
TRANSPORT_DIR = $(SRC_DIR)/transport
NUCDATA_DIR = $(SRC_DIR)/nucdata
RAYCAST_DIR = $(SRC_DIR)/raycast
RNG_DIR = $(SRC_DIR)/rng
SLICE_DIR = $(SRC_DIR)/slice
RENDER_DIR = $(SRC_DIR)/render
MESH_DIR = $(SRC_DIR)/mesh
GEO_VALIDATOR_DIR = $(SRC_DIR)/geo_validator
CLUSTER_DIR = $(SRC_DIR)/cluster
WASM_BIND_DIR = bindings/wasm

# Lua (vendored)
LUA_DIR = vendor/lua/src
LUA_BIND_DIR = $(SRC_DIR)/lua_bind
LINENOISE_DIR = vendor/linenoise

# Build directories
BUILD_DIR = build
BIN_DIR = bin
INCLUDE_DIR = include

# Include paths
INCLUDES = -I$(INCLUDE_DIR) -I$(SRC_DIR) -I$(TINYPAR_INCLUDE_DIR)

# Test directory
TEST_DIR = tests
UNIT_TEST_DIR = $(TEST_DIR)/unit
INTEGRATION_TEST_DIR = $(TEST_DIR)/integration

# ============================================================================
# Source Files by Layer (NEW Flattened Architecture)
# ============================================================================


# Core system
CORE_SRCS = \
	$(CORE_DIR)/alea_system.c \
	$(CORE_DIR)/alea_export.c \
	$(CORE_DIR)/alea_tolerance.c \
	$(CORE_DIR)/alea_primitive_dedup.c \
	$(CORE_DIR)/alea_materials.c \
	$(CORE_DIR)/alea_elements_data.c \
	$(CORE_DIR)/alea_error.c \
	$(CORE_DIR)/alea_fingerprint.c \
	$(CORE_DIR)/alea_snapshot.c \
	$(CORE_DIR)/alea_model.c \
	$(CORE_DIR)/alea_public_api.c \
	$(CORE_DIR)/alea_eval.c \
	$(CORE_DIR)/alea_regional.c \
	$(CORE_DIR)/alea_ops.c \
	$(CORE_DIR)/alea_simplify.c \
	$(CORE_DIR)/alea_universe.c \
	$(CORE_DIR)/alea_cell_complement.c \
	$(CORE_DIR)/alea_cell_volume.c \
	$(CORE_DIR)/alea_proof_simplify.c \
	$(CORE_DIR)/alea_void.c \
	$(CORE_DIR)/alea_macrobody.c \
	$(CORE_DIR)/alea_spatial_hier.c

# Memory management and utilities
UTIL_SRCS = \
	$(UTIL_DIR)/alea_mcnp_input.c \
	$(UTIL_DIR)/alea_digest.c \
	$(UTIL_DIR)/ray_profile.c \
	$(UTIL_DIR)/arena.c \
	$(UTIL_DIR)/alea_alloc.c \
	$(UTIL_DIR)/xml_dom.c \
	$(UTIL_DIR)/alea_parallel.c \
	$(UTIL_DIR)/str_builder.c \
	$(UTIL_DIR)/alea_log.c \
	$(UTIL_DIR)/poly_solve.c \
	$(UTIL_DIR)/compat.c \
	$(UTIL_DIR)/alea_svg.c

# Primitives
PRIMITIVES_SRCS = \
	$(PRIMITIVES_DIR)/primitive_eval.c \
	$(PRIMITIVES_DIR)/primitive_create.c \
	$(PRIMITIVES_DIR)/primitive_desc.c \
	$(PRIMITIVES_DIR)/primitive_codec.c \
	$(PRIMITIVES_DIR)/bbox.c




# MCNP parser
MCNP_PARSER_SRCS = \
	$(MCNP_PARSER_DIR)/mcnp_parser.c \
	$(MCNP_PARSER_DIR)/mcnp_lexer.c \

# MCNP geometry parser
MCNP_GEOM_SRCS = \
	$(MCNP_PARSER_DIR)/geom_parser.c \
	$(MCNP_PARSER_DIR)/geom_lexer.c

# MCNP conversion (NEW simplified)
MCNP_CONV_SRCS = \
	$(MCNP_CONV_DIR)/mcnp_conversion.c \
	$(MCNP_CONV_DIR)/surface_conv.c \
	$(MCNP_CONV_DIR)/cell_conv.c

MCNP_EXPO_SRCS = \
	$(MCNP_EXPO_DIR)/mcnp_str.c \
	$(MCNP_EXPO_DIR)/mcnp_export.c

MCNP_MODEL_SRCS = \
	$(MCNP_MODEL_DIR)/mcnp_cache.c \
	$(MCNP_MODEL_DIR)/mcnp_model.c

# Nuclear data module
NUCDATA_SRCS = \
    $(NUCDATA_DIR)/alloc.c \
    $(NUCDATA_DIR)/rng.c \
	$(NUCDATA_DIR)/context.c \
	$(NUCDATA_DIR)/ace_reader.c \
	$(NUCDATA_DIR)/xsdir.c \
	$(NUCDATA_DIR)/xs_decode.c \
	$(NUCDATA_DIR)/lookup.c \
	$(NUCDATA_DIR)/material.c \
	$(NUCDATA_DIR)/interpolation.c \
	$(NUCDATA_DIR)/energy_sample.c \
	$(NUCDATA_DIR)/free_gas.c \
	$(NUCDATA_DIR)/thermal.c \
	$(NUCDATA_DIR)/photon_sample.c \
	$(NUCDATA_DIR)/photon_production.c \
	$(NUCDATA_DIR)/photon_bin_probability.c \
	$(NUCDATA_DIR)/collision.c \
	$(NUCDATA_DIR)/reaction.c \
	$(NUCDATA_DIR)/angular.c \
	$(NUCDATA_DIR)/energy_dist.c \
	$(NUCDATA_DIR)/doppler.c \
	$(NUCDATA_DIR)/elastic_angular.c \
	$(NUCDATA_DIR)/photon_projection.c \
	$(NUCDATA_DIR)/multigroup.c \
	$(NUCDATA_DIR)/material_bridge.c

# Optional transport driver and geometry-to-material bindings
TRANSPORT_SRCS = \
	$(TRANSPORT_DIR)/material_binding.c \
	$(TRANSPORT_DIR)/fixed_source.c \
	$(TRANSPORT_DIR)/paired_sweep.c \
	$(TRANSPORT_DIR)/diagnostics.c \
	$(TRANSPORT_DIR)/random_ray.c \
	$(TRANSPORT_DIR)/replicate_stats.c \
	$(TRANSPORT_DIR)/detector_replicates.c \
	$(TRANSPORT_DIR)/green_matrix.c \
	$(TRANSPORT_DIR)/source_mesh.c \
	$(TRANSPORT_DIR)/random_ray_iteration.c \
	$(TRANSPORT_DIR)/adjoint.c \
	$(TRANSPORT_DIR)/multigroup_material.c \
	$(TRANSPORT_DIR)/source.c \
	$(TRANSPORT_DIR)/tally.c

OPENMC_EXPO_SRCS = \
	$(OPENMC_DIR)/openmc_xml.c \
	$(OPENMC_DIR)/openmc_export.c

SERPENT_EXPO_SRCS = \
	$(SERPENT_DIR)/serpent_export.c

# OpenMC parser and conversion
OPENMC_PARSE_SRCS = \
	$(OPENMC_DIR)/openmc_parse.c \
	$(OPENMC_DIR)/openmc_region.c \
	$(OPENMC_DIR)/openmc_conversion.c

# Raycast module
RAYCAST_SRCS = \
	$(RAYCAST_DIR)/raycast.c \
	$(RAYCAST_DIR)/regional/regional_trace.c \
	$(RAYCAST_DIR)/regional/interval_build.c \
	$(RAYCAST_DIR)/ray_request.c \
	$(RAYCAST_DIR)/ray_substep.c \
	$(RAYCAST_DIR)/ray_coverage.c \
	$(RAYCAST_DIR)/ray_coverage_api.c \
	$(RAYCAST_DIR)/ray_intersect.c \
	$(RAYCAST_DIR)/bvh.c \
	$(RAYCAST_DIR)/raycast_api.c

RNG_SRCS = \
	$(RNG_DIR)/alea_rng.c \
	$(RNG_DIR)/alea_rng_distribution.c

# Slice module (analytical intersection + vector export)
SLICE_SRCS = \
	$(SLICE_DIR)/curve_intersect.c \
	$(SLICE_DIR)/slice_directional_trace.c \
	$(SLICE_DIR)/slice_api.c \
	$(SLICE_DIR)/slice_ray_raster.c

# Render module (3D batch renderer)
RENDER_SRCS = \
	$(RENDER_DIR)/render3d.c

# Mesh export module
MESH_SRCS = \
	$(MESH_DIR)/mesh_export.c \
	$(MESH_DIR)/adaptive_grid.c

# Geometry validator module
GEO_VALIDATOR_SRCS = \
	$(GEO_VALIDATOR_DIR)/geo_validator.c \
	$(GEO_VALIDATOR_DIR)/transition_validation.c \
	$(GEO_VALIDATOR_DIR)/transition_slice_screen.c \
	$(GEO_VALIDATOR_DIR)/transition_slice_critical.c \
	$(GEO_VALIDATOR_DIR)/ray_slice_validation.c

# Core library sources (geometry engine + raycast/slice/render/mesh)
CORE_LIB_SRCS = \
	$(CORE_SRCS) \
	$(UTIL_SRCS) \
	$(PRIMITIVES_SRCS) \
	$(RNG_SRCS) \
	$(RAYCAST_SRCS) \
	$(SLICE_SRCS) \
	$(RENDER_SRCS) \
	$(MESH_SRCS) \
	$(GEO_VALIDATOR_SRCS)

# MCNP module sources (parser + conversion + exporter + model)
MCNP_MODULE_SRCS = $(MCNP_PARSER_SRCS) $(MCNP_GEOM_SRCS) $(MCNP_CONV_SRCS) $(MCNP_EXPO_SRCS) $(MCNP_MODEL_SRCS)

# OpenMC model
OPENMC_MODEL_SRCS = $(OPENMC_DIR)/openmc_model.c

# OpenMC module sources (parser + conversion + exporter + model)
OPENMC_MODULE_SRCS = $(OPENMC_EXPO_SRCS) $(OPENMC_PARSE_SRCS) $(OPENMC_MODEL_SRCS)

# Native ALEA XML model format
ALEA_XML_MODULE_SRCS = \
	$(ALEA_XML_DIR)/alea_xml.c \
	$(ALEA_XML_DIR)/xml_writer.c \
	$(ALEA_XML_DIR)/region.c

# Serpent module sources (exporter only)
SERPENT_MODULE_SRCS = $(SERPENT_EXPO_SRCS)

# Lua 5.5 (vendored) - exclude standalone binaries
LUA_SRCS = $(filter-out $(LUA_DIR)/lua.c $(LUA_DIR)/luac.c $(LUA_DIR)/onelua.c, $(wildcard $(LUA_DIR)/*.c))
LUA_OBJS = $(patsubst $(LUA_DIR)/%.c,$(BUILD_DIR)/lua/%.o,$(LUA_SRCS))

# Lua bindings
LUA_BIND_SRCS = $(filter-out $(LUA_BIND_DIR)/lua_main.c $(LUA_BIND_DIR)/lua_cluster.c, $(wildcard $(LUA_BIND_DIR)/*.c))
LUA_BIND_OBJS = $(LUA_BIND_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
LUA_CLUSTER_BIND_OBJ = $(BUILD_DIR)/lua_cluster_bind/lua_cluster.o

# ============================================================================
# Object Files
# ============================================================================

CORE_OBJS = $(CORE_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
UTIL_OBJS = $(UTIL_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
PRIMITIVES_OBJS = $(PRIMITIVES_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
RNG_OBJS = $(RNG_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
MCNP_PARSER_OBJS = $(MCNP_PARSER_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
MCNP_GEOM_OBJS = $(MCNP_GEOM_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
MCNP_CONV_OBJS = $(MCNP_CONV_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
MCNP_EXPO_OBJS = $(MCNP_EXPO_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
MCNP_MODEL_OBJS = $(MCNP_MODEL_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
TRANSPORT_OBJS = $(TRANSPORT_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
NUCDATA_OBJS = $(NUCDATA_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
OPENMC_EXPO_OBJS = $(OPENMC_EXPO_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
SERPENT_EXPO_OBJS = $(SERPENT_EXPO_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
OPENMC_PARSE_OBJS = $(OPENMC_PARSE_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
OPENMC_MODEL_OBJS = $(OPENMC_MODEL_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
ALEA_XML_MODULE_OBJS = $(ALEA_XML_MODULE_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
RAYCAST_OBJS = $(RAYCAST_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
SLICE_OBJS = $(SLICE_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
RENDER_OBJS = $(RENDER_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
MESH_OBJS = $(MESH_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
GEO_VALIDATOR_OBJS = $(GEO_VALIDATOR_SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
ifeq ($(USE_MPI),1)
  CLUSTER_BUILD_DIR = $(BUILD_DIR)/cluster/mpi
  CLUSTER_OBJS = $(CLUSTER_BUILD_DIR)/cluster.o $(CLUSTER_BUILD_DIR)/cluster_input.o $(CLUSTER_BUILD_DIR)/cluster_raycast.o $(CLUSTER_BUILD_DIR)/cluster_coverage.o $(CLUSTER_BUILD_DIR)/cluster_render.o $(CLUSTER_BUILD_DIR)/cluster_slice.o $(CLUSTER_BUILD_DIR)/cluster_mesh.o $(CLUSTER_BUILD_DIR)/cluster_validator.o $(CLUSTER_BUILD_DIR)/cluster_validator_slice.o $(CLUSTER_BUILD_DIR)/cluster_mpi.o
else ifeq ($(USE_MPI),0)
  CLUSTER_BUILD_DIR = $(BUILD_DIR)/cluster/local
  CLUSTER_OBJS = $(CLUSTER_BUILD_DIR)/cluster.o $(CLUSTER_BUILD_DIR)/cluster_input.o $(CLUSTER_BUILD_DIR)/cluster_raycast.o $(CLUSTER_BUILD_DIR)/cluster_coverage.o $(CLUSTER_BUILD_DIR)/cluster_render.o $(CLUSTER_BUILD_DIR)/cluster_slice.o $(CLUSTER_BUILD_DIR)/cluster_mesh.o $(CLUSTER_BUILD_DIR)/cluster_validator.o $(CLUSTER_BUILD_DIR)/cluster_validator_slice.o
else
  $(error USE_MPI must be 0 or 1)
endif
TINYPAR_SRCS = $(TINYPAR_SRC_DIR)/tinypar.c $(TINYPAR_PLATFORM_SRC)
TINYPAR_OBJS = $(TINYPAR_SRCS:$(TINYPAR_SRC_DIR)/%.c=$(BUILD_DIR)/vendor/tinypar/%.o)

# Shared XML adapter and pinned, statically linked Expat implementation.
EXPAT_DIR = vendor/expat/lib
EXPAT_SRCS = $(EXPAT_DIR)/xmlparse.c $(EXPAT_DIR)/xmlrole.c $(EXPAT_DIR)/xmltok.c $(EXPAT_DIR)/xcs.c
ifeq ($(WINDOWS_GNU),1)
  EXPAT_SRCS += $(EXPAT_DIR)/random_rand_s.c
else ifneq ($(findstring emcc,$(CC)),)
  EXPAT_SRCS += $(EXPAT_DIR)/random_getentropy.c
else
  EXPAT_SRCS += $(EXPAT_DIR)/random_dev_urandom.c
endif
EXPAT_OBJS = $(EXPAT_SRCS:$(EXPAT_DIR)/%.c=$(BUILD_DIR)/vendor/expat/%.o)

# Core library objects (geometry engine + raycast/slice/render/mesh)
CORE_LIB_OBJS = $(CORE_OBJS) $(UTIL_OBJS) $(PRIMITIVES_OBJS) $(RNG_OBJS) $(RAYCAST_OBJS) $(SLICE_OBJS) $(RENDER_OBJS) $(MESH_OBJS) $(GEO_VALIDATOR_OBJS) $(TINYPAR_OBJS) $(EXPAT_OBJS)

# MCNP module objects
MCNP_MODULE_OBJS = $(MCNP_PARSER_OBJS) $(MCNP_GEOM_OBJS) $(MCNP_CONV_OBJS) $(MCNP_EXPO_OBJS) $(MCNP_MODEL_OBJS)

# OpenMC module objects
OPENMC_MODULE_OBJS = $(OPENMC_EXPO_OBJS) $(OPENMC_PARSE_OBJS) $(OPENMC_MODEL_OBJS)

# Serpent module objects
SERPENT_MODULE_OBJS = $(SERPENT_EXPO_OBJS)

# All objects (for full library)
ALL_OBJS = $(CORE_LIB_OBJS) $(NUCDATA_OBJS) $(TRANSPORT_OBJS) $(MCNP_MODULE_OBJS) $(OPENMC_MODULE_OBJS) $(ALEA_XML_MODULE_OBJS) $(SERPENT_MODULE_OBJS)

# Dependency files (generated by -MMD)
ALL_DEPS = $(ALL_OBJS:.o=.d) $(CLUSTER_OBJS:.o=.d)

# ============================================================================
# Libraries
# ============================================================================

# Core library (geometry engine + raycast/slice/render/mesh)
LIB_CORE = $(BIN_DIR)/libalea.a

# Format modules (optional)
LIB_MCNP = $(BIN_DIR)/libalea_mcnp.a
LIB_OPENMC = $(BIN_DIR)/libalea_openmc.a
LIB_ALEA_XML = $(BIN_DIR)/libalea_xml.a
LIB_SERPENT = $(BIN_DIR)/libalea_serpent.a
LIB_TRANSPORT = $(BIN_DIR)/libalea_transport.a
LIB_NUCDATA = $(BIN_DIR)/libalea_nucdata.a
LIB_CLUSTER = $(BIN_DIR)/libalea_cluster.a

# Full library (everything)
LIB = $(BIN_DIR)/libalea_full.a

# ============================================================================
# Test Sources
# ============================================================================

# Unit tests
UNIT_TEST_SRCS = $(wildcard $(UNIT_TEST_DIR)/*.c)
UNIT_TEST_BINS = $(UNIT_TEST_SRCS:$(UNIT_TEST_DIR)/%.c=$(BIN_DIR)/tests/unit/%$(EXEEXT))

# Integration tests
INTEGRATION_TEST_SRCS = $(wildcard $(INTEGRATION_TEST_DIR)/*.c)
INTEGRATION_TEST_BINS = $(INTEGRATION_TEST_SRCS:$(INTEGRATION_TEST_DIR)/%.c=$(BIN_DIR)/tests/integration/%$(EXEEXT))

# All tests
ALL_TEST_BINS = $(UNIT_TEST_BINS) $(INTEGRATION_TEST_BINS)

# ============================================================================
# Main Targets
# ============================================================================

.PHONY: all clean full lib-core modules transport cluster test-cluster test-cluster-mpi tests structure help test cli lua-module lua-cluster-module test-lua test-lua-module test-lua-cluster tools mesh-benchmark wasm wasm-threaded wasm-demo test-wasm test-wasm-threaded install install-libs install-cluster install-cli install-lua-module install-lua-cluster-module install-tools install-doc uninstall check-public-headers FORCE

# Default target: core library only
all: lib-core

# Build core library (recommended)
lib-core: structure $(LIB_CORE)

# Build optional format modules
modules: structure $(LIB_MCNP) $(LIB_OPENMC) $(LIB_ALEA_XML) $(LIB_SERPENT) $(LIB_NUCDATA) $(LIB_TRANSPORT)

transport: lib-core $(LIB_NUCDATA) $(LIB_TRANSPORT)

# Optional cluster module. USE_MPI=0 builds a one-rank local backend;
# USE_MPI=1 builds the MPI backend without adding MPI to the core library.
cluster: lib-core structure $(LIB_CLUSTER)

CLUSTER_TEST = $(BIN_DIR)/tests/cluster/test_cluster$(EXEEXT)
ifeq ($(USE_MPI),1)
CLUSTER_GROUP_TEST = $(BIN_DIR)/tests/cluster/test_cluster_mpi_groups$(EXEEXT)
endif

test-cluster: cluster $(CLUSTER_TEST) $(CLUSTER_GROUP_TEST)
	@if [ "$(USE_MPI)" = "1" ]; then \
		$(MPIEXEC) -n 2 $(CLUSTER_TEST) && \
		$(MPIEXEC) -n 4 $(CLUSTER_GROUP_TEST); \
	else \
		$(CLUSTER_TEST); \
	fi

test-cluster-mpi:
	@$(MAKE) test-cluster USE_MPI=1

# Build everything (core + modules + full archive)
full: lib-core modules $(LIB)

# CLI binary
ALEA_CLI = $(BIN_DIR)/alea$(EXEEXT)
cli: lib-core modules $(ALEA_CLI)

# Loadable module for a host Lua 5.5 interpreter. It deliberately does not
# link the vendored Lua runtime; Lua symbols are resolved by the host process.
LUA_CMODULE = $(BIN_DIR)/lua/alea.so
LUA_CLUSTER_CMODULE = $(BIN_DIR)/lua_cluster/alea_cluster.so
LUA_HOST = $(BIN_DIR)/lua-host$(EXEEXT)
lua-module: lib-core modules $(LUA_CMODULE)
lua-cluster-module: cluster modules $(LUA_CLUSTER_CMODULE)

# Build tools (mc_convert, mc_plotter)
tools: lib-core modules
	$(MAKE) -C tools WINDOWS_GNU=$(WINDOWS_GNU) EXEEXT=$(EXEEXT)

# Emscripten bindings. These use isolated build/bin directories so native
# objects are never mixed with WebAssembly objects.
wasm:
	$(MAKE) -C $(WASM_BIND_DIR) single

wasm-threaded:
	$(MAKE) -C $(WASM_BIND_DIR) threaded

wasm-demo:
	$(MAKE) -C $(WASM_BIND_DIR) demo

test-wasm:
	$(MAKE) -C $(WASM_BIND_DIR) test

test-wasm-threaded:
	$(MAKE) -C $(WASM_BIND_DIR) test-threaded

# Build all tests (requires core + modules)
tests: check-public-headers lib-core modules $(ALL_TEST_BINS)

# Public headers must be usable from an installed include directory alone.
# This catches accidental dependencies on headers below src/.
check-public-headers:
	@echo "CHECK public headers"
	@$(CC) -std=c11 -Wall -Wextra -Werror -I$(INCLUDE_DIR) \
		-fsyntax-only $(TEST_DIR)/public_headers.c

# ============================================================================
# Directory Structure Creation
# ============================================================================

# Directory creation rules (order-only prerequisites for parallel safety)
BUILD_DIRS = $(BUILD_DIR)/core $(BUILD_DIR)/util $(BUILD_DIR)/primitives \
	$(BUILD_DIR)/nucdata $(BUILD_DIR)/transport $(BUILD_DIR)/rng \
	$(BUILD_DIR)/mcnp/parser $(BUILD_DIR)/mcnp/geometry $(BUILD_DIR)/mcnp/conversion \
	$(BUILD_DIR)/mcnp/exporter $(BUILD_DIR)/mcnp $(BUILD_DIR)/openmc $(BUILD_DIR)/alea_xml $(BUILD_DIR)/serpent \
	$(BUILD_DIR)/raycast $(BUILD_DIR)/raycast/regional $(BUILD_DIR)/slice $(BUILD_DIR)/render $(BUILD_DIR)/mesh \
	$(BUILD_DIR)/geo_validator \
	$(BUILD_DIR)/cluster/local $(BUILD_DIR)/cluster/mpi \
	$(BUILD_DIR)/vendor/tinypar $(BUILD_DIR)/vendor/expat $(BUILD_DIR)/lua_cluster_bind \
	$(BUILD_DIR)/lua $(BUILD_DIR)/lua_bind $(BUILD_DIR)/linenoise \
	$(BIN_DIR) $(BIN_DIR)/lua $(BIN_DIR)/lua_cluster $(BIN_DIR)/tests/unit $(BIN_DIR)/tests/integration \
	$(BIN_DIR)/tests/cluster

$(BUILD_DIRS):
	@$(MKDIR_P) $@

structure: $(BUILD_DIRS)

# ============================================================================
# Library Build Rules
# ============================================================================

# Core library (default)
$(LIB_CORE): $(CORE_LIB_OBJS) | $(BIN_DIR)
	@echo "AR  $@"
	@$(AR) rcs $@ $^
	@echo "✓ Built library: $@"

# MCNP module (optional)
$(LIB_MCNP): $(MCNP_MODULE_OBJS) | $(BIN_DIR)
	@echo "AR  $@"
	@$(AR) rcs $@ $^
	@echo "✓ Built MCNP module: $@"

# Nuclear data module (optional)
$(LIB_NUCDATA): $(NUCDATA_OBJS) Makefile | $(BIN_DIR)
	@echo "AR  $@"
	@$(RM) $@
	@$(AR) rcs $@ $(NUCDATA_OBJS)
	@echo "✓ Built nucdata module: $@"

$(LIB_TRANSPORT): $(TRANSPORT_OBJS) Makefile | $(BIN_DIR)
	@echo "AR  $@"
	@$(RM) $@
	@$(AR) rcs $@ $(TRANSPORT_OBJS)
	@echo "✓ Built transport module: $@"

FORCE:

$(LIB_CLUSTER): $(CLUSTER_OBJS) FORCE | $(BIN_DIR)
	@echo "AR  $@"
	@$(RM) $@
	@$(AR) rcs $@ $(CLUSTER_OBJS)
	@echo "✓ Built cluster module ($(if $(filter 1,$(USE_MPI)),MPI,local)): $@"

# OpenMC module (optional)
$(LIB_OPENMC): $(OPENMC_MODULE_OBJS) | $(BIN_DIR)
	@echo "AR  $@"
	@$(AR) rcs $@ $^
	@echo "✓ Built OpenMC module: $@"

# Native ALEA XML module
$(LIB_ALEA_XML): $(ALEA_XML_MODULE_OBJS) Makefile | $(BIN_DIR)
	@echo "AR  $@"
	@$(RM) $@
	@$(AR) rcs $@ $(ALEA_XML_MODULE_OBJS)
	@echo "✓ Built ALEA XML module: $@"

# Serpent module (optional)
$(LIB_SERPENT): $(SERPENT_MODULE_OBJS) | $(BIN_DIR)
	@echo "AR  $@"
	@$(AR) rcs $@ $^
	@echo "✓ Built Serpent module: $@"

# Full library (core + all format modules)
$(LIB): $(ALL_OBJS) Makefile | $(BIN_DIR)
	@echo "AR  $@"
	@$(RM) $@
	@$(AR) rcs $@ $(ALL_OBJS)
	@echo "✓ Built full library: $@"

# ============================================================================
# Object File Rules by Layer
# ============================================================================



# Core system
$(BUILD_DIR)/core/%.o: $(CORE_DIR)/%.c | $(BUILD_DIR)/core
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# Utilities
$(BUILD_DIR)/util/%.o: $(UTIL_DIR)/%.c | $(BUILD_DIR)/util
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# Expat headers and build configuration are private; public headers stay C-only.
$(BUILD_DIR)/util/xml_dom.o: INCLUDES += -I$(EXPAT_DIR)
$(BUILD_DIR)/vendor/expat/%.o: $(EXPAT_DIR)/%.c src/util/expat/expat_config.h src/util/expat/expat_prefix.h | $(BUILD_DIR)/vendor/expat
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) -DXML_STATIC -include src/util/expat/expat_prefix.h -Isrc/util/expat -I$(EXPAT_DIR) -c $< -o $@

# Primitives
$(BUILD_DIR)/primitives/%.o: $(PRIMITIVES_DIR)/%.c | $(BUILD_DIR)/primitives
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# Vendored tinypar backend
$(BUILD_DIR)/vendor/tinypar/%.o: $(TINYPAR_SRC_DIR)/%.c | $(BUILD_DIR)/vendor/tinypar
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -I$(TINYPAR_SRC_DIR) -c $< -o $@

# Counter-based random number generation
$(BUILD_DIR)/rng/%.o: $(RNG_DIR)/%.c | $(BUILD_DIR)/rng
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# MCNP parser
$(BUILD_DIR)/mcnp/parser/%.o: $(MCNP_PARSER_DIR)/%.c | $(BUILD_DIR)/mcnp/parser
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# MCNP conversion
$(BUILD_DIR)/mcnp/conversion/%.o: $(MCNP_CONV_DIR)/%.c | $(BUILD_DIR)/mcnp/conversion
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# MCNP exporter
$(BUILD_DIR)/mcnp/exporter/%.o: $(MCNP_EXPO_DIR)/%.c | $(BUILD_DIR)/mcnp/exporter
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# MCNP model
$(BUILD_DIR)/mcnp/%.o: $(MCNP_MODEL_DIR)/%.c | $(BUILD_DIR)/mcnp
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# OpenMC
$(BUILD_DIR)/openmc/%.o: $(OPENMC_DIR)/%.c | $(BUILD_DIR)/openmc
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# Serpent
$(BUILD_DIR)/serpent/%.o: $(SERPENT_DIR)/%.c | $(BUILD_DIR)/serpent
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# Nuclear data
$(BUILD_DIR)/nucdata/%.o: $(NUCDATA_DIR)/%.c | $(BUILD_DIR)/nucdata
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# Transport
$(BUILD_DIR)/transport/%.o: $(TRANSPORT_DIR)/%.c | $(BUILD_DIR)/transport
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# Native ALEA XML
$(BUILD_DIR)/alea_xml/%.o: $(ALEA_XML_DIR)/%.c | $(BUILD_DIR)/alea_xml
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# Raycast
$(BUILD_DIR)/raycast/regional/interval_build.o $(BUILD_DIR)/raycast/regional/regional_trace.o: | $(BUILD_DIR)/raycast/regional
$(BUILD_DIR)/raycast/%.o: $(RAYCAST_DIR)/%.c | $(BUILD_DIR)/raycast
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# Slice (analytical intersection + vector export)
$(BUILD_DIR)/slice/%.o: $(SLICE_DIR)/%.c | $(BUILD_DIR)/slice
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# Render (3D batch renderer)
$(BUILD_DIR)/render/%.o: $(RENDER_DIR)/%.c | $(BUILD_DIR)/render
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# Mesh export
$(BUILD_DIR)/mesh/%.o: $(MESH_DIR)/%.c | $(BUILD_DIR)/mesh
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# Geometry validator
$(BUILD_DIR)/geo_validator/%.o: $(GEO_VALIDATOR_DIR)/%.c | $(BUILD_DIR)/geo_validator
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

# Optional cluster backends use isolated object directories so changing
# USE_MPI cannot mix local and MPI objects in the archive.
$(BUILD_DIR)/cluster/local/cluster.o: $(CLUSTER_DIR)/cluster.c | $(BUILD_DIR)/cluster/local
	@echo "CC  $< (local cluster)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

$(BUILD_DIR)/cluster/local/cluster_raycast.o: $(CLUSTER_DIR)/cluster_raycast.c | $(BUILD_DIR)/cluster/local
	@echo "CC  $< (local cluster raycast)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

$(BUILD_DIR)/cluster/local/cluster_coverage.o: $(CLUSTER_DIR)/cluster_coverage.c | $(BUILD_DIR)/cluster/local
	@echo "CC  $< (local cluster coverage)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

$(BUILD_DIR)/cluster/local/cluster_input.o: $(CLUSTER_DIR)/cluster_input.c | $(BUILD_DIR)/cluster/local
	@echo "CC  $< (local cluster input)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

$(BUILD_DIR)/cluster/local/cluster_render.o: $(CLUSTER_DIR)/cluster_render.c | $(BUILD_DIR)/cluster/local
	@echo "CC  $< (local cluster render)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

$(BUILD_DIR)/cluster/local/cluster_slice.o: $(CLUSTER_DIR)/cluster_slice.c | $(BUILD_DIR)/cluster/local
	@echo "CC  $< (local cluster slice)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

$(BUILD_DIR)/cluster/local/cluster_mesh.o: $(CLUSTER_DIR)/cluster_mesh.c | $(BUILD_DIR)/cluster/local
	@echo "CC  $< (local cluster mesh)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

$(BUILD_DIR)/cluster/local/cluster_validator.o: $(CLUSTER_DIR)/cluster_validator.c | $(BUILD_DIR)/cluster/local
	@echo "CC  $< (local cluster validator)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

$(BUILD_DIR)/cluster/local/cluster_validator_slice.o: $(CLUSTER_DIR)/cluster_validator_slice.c | $(BUILD_DIR)/cluster/local
	@echo "CC  $< (local cluster slice validator)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

$(BUILD_DIR)/cluster/mpi/cluster.o: $(CLUSTER_DIR)/cluster.c | $(BUILD_DIR)/cluster/mpi
	@echo "CC  $< (MPI cluster)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -DALEA_CLUSTER_USE_MPI=1 -c $< -o $@

$(BUILD_DIR)/cluster/mpi/cluster_raycast.o: $(CLUSTER_DIR)/cluster_raycast.c | $(BUILD_DIR)/cluster/mpi
	@echo "CC  $< (MPI cluster raycast)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -DALEA_CLUSTER_USE_MPI=1 -c $< -o $@

$(BUILD_DIR)/cluster/mpi/cluster_coverage.o: $(CLUSTER_DIR)/cluster_coverage.c | $(BUILD_DIR)/cluster/mpi
	@echo "CC  $< (MPI cluster coverage)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -DALEA_CLUSTER_USE_MPI=1 -c $< -o $@

$(BUILD_DIR)/cluster/mpi/cluster_input.o: $(CLUSTER_DIR)/cluster_input.c | $(BUILD_DIR)/cluster/mpi
	@echo "CC  $< (MPI cluster input)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -DALEA_CLUSTER_USE_MPI=1 -c $< -o $@

$(BUILD_DIR)/cluster/mpi/cluster_render.o: $(CLUSTER_DIR)/cluster_render.c | $(BUILD_DIR)/cluster/mpi
	@echo "CC  $< (MPI cluster render)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -DALEA_CLUSTER_USE_MPI=1 -c $< -o $@

$(BUILD_DIR)/cluster/mpi/cluster_slice.o: $(CLUSTER_DIR)/cluster_slice.c | $(BUILD_DIR)/cluster/mpi
	@echo "CC  $< (MPI cluster slice)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -DALEA_CLUSTER_USE_MPI=1 -c $< -o $@

$(BUILD_DIR)/cluster/mpi/cluster_mesh.o: $(CLUSTER_DIR)/cluster_mesh.c | $(BUILD_DIR)/cluster/mpi
	@echo "CC  $< (MPI cluster mesh)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -DALEA_CLUSTER_USE_MPI=1 -c $< -o $@

$(BUILD_DIR)/cluster/mpi/cluster_validator.o: $(CLUSTER_DIR)/cluster_validator.c | $(BUILD_DIR)/cluster/mpi
	@echo "CC  $< (MPI cluster validator)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -DALEA_CLUSTER_USE_MPI=1 -c $< -o $@

$(BUILD_DIR)/cluster/mpi/cluster_validator_slice.o: $(CLUSTER_DIR)/cluster_validator_slice.c | $(BUILD_DIR)/cluster/mpi
	@echo "CC  $< (MPI cluster slice validator)"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -DALEA_CLUSTER_USE_MPI=1 -c $< -o $@

$(BUILD_DIR)/cluster/mpi/cluster_mpi.o: $(CLUSTER_DIR)/cluster_mpi.c | $(BUILD_DIR)/cluster/mpi
	@echo "MPICC  $<"
	@$(MPICC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

ifeq ($(USE_MPI),1)
$(CLUSTER_TEST): $(TEST_DIR)/cluster/test_cluster.c $(LIB_CLUSTER) $(LIB_CORE) | $(BIN_DIR)/tests/cluster
	@echo "MPICC  $<"
	@$(MPICC) $(CFLAGS) $(INCLUDES) $< $(LIB_CLUSTER) $(LIB_CORE) $(LDFLAGS) -o $@

$(CLUSTER_GROUP_TEST): $(TEST_DIR)/cluster/test_cluster_mpi_groups.c $(LIB_CLUSTER) $(LIB_CORE) | $(BIN_DIR)/tests/cluster
	@echo "MPICC  $<"
	@$(MPICC) $(CFLAGS) $(INCLUDES) $< $(LIB_CLUSTER) $(LIB_CORE) $(LDFLAGS) -o $@
else
$(CLUSTER_TEST): $(TEST_DIR)/cluster/test_cluster.c $(LIB_CLUSTER) $(LIB_CORE) | $(BIN_DIR)/tests/cluster
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(INCLUDES) $< $(LIB_CLUSTER) $(LIB_CORE) $(LDFLAGS) -o $@
endif

# Lua 5.5 (vendored) - suppress warnings with -w
# Enable the platform loader so a plain interpreter can require C modules.
ifeq ($(WINDOWS_GNU),1)
  LUA_PLAT_FLAGS = -DLUA_USE_WINDOWS
  LUA_HOST_LDFLAGS =
else ifeq ($(UNAME_S),Darwin)
  LUA_PLAT_FLAGS = -DLUA_USE_MACOSX
  LUA_HOST_LDFLAGS =
else ifeq ($(UNAME_S),Linux)
  LUA_PLAT_FLAGS = -DLUA_USE_LINUX
  LUA_HOST_LDFLAGS = -Wl,-E -ldl
else
  LUA_PLAT_FLAGS = -DLUA_USE_POSIX
  LUA_HOST_LDFLAGS =
endif

$(BUILD_DIR)/lua/%.o: $(LUA_DIR)/%.c | $(BUILD_DIR)/lua
	@echo "CC  $< (lua)"
	@$(CC) -std=gnu11 -O2 $(PICFLAGS) $(LUA_PLAT_FLAGS) -w -MMD -MP -c $< -o $@

# Lua bindings
$(BUILD_DIR)/lua_bind/%.o: $(LUA_BIND_DIR)/%.c | $(BUILD_DIR)/lua_bind
	@echo "CC  $<"
	@$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -I$(LUA_DIR) -I$(LINENOISE_DIR) -c $< -o $@

ifeq ($(USE_MPI),1)
  LUA_CLUSTER_CC = $(MPICC)
else
  LUA_CLUSTER_CC = $(CC)
endif

$(LUA_CLUSTER_BIND_OBJ): $(LUA_BIND_DIR)/lua_cluster.c | $(BUILD_DIR)/lua_cluster_bind
	@echo "CC  $< ($(if $(filter 1,$(USE_MPI)),MPI,local) Lua cluster)"
	@$(LUA_CLUSTER_CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -I$(LUA_DIR) -c $< -o $@

# Linenoise (POSIX only - provides line editing in REPL)
# Windows uses fgets fallback in lua_main.c
ifeq ($(WINDOWS_GNU),1)
  LINENOISE_OBJ =
  LINENOISE_INC =
  CLI_LDFLAGS = $(LDFLAGS)
else
  LINENOISE_OBJ = $(BUILD_DIR)/linenoise/linenoise.o
  LINENOISE_INC = -I$(LINENOISE_DIR)
  CLI_LDFLAGS = $(LDFLAGS) -ldl
endif

$(BUILD_DIR)/linenoise/linenoise.o: $(LINENOISE_DIR)/linenoise.c | $(BUILD_DIR)/linenoise
	@echo "CC  $< (linenoise)"
	@$(CC) -std=gnu11 -O2 $(PICFLAGS) -w -MMD -MP -c $< -o $@

# CLI binary (lua_main.c + bindings + linenoise + all alea libs + lua)
# Platform-specific whole-archive flags for format modules
CLI_UNAME_S := $(shell uname -s)
ifeq ($(CLI_UNAME_S),Darwin)
  CLI_LIBS = -Wl,-force_load,$(LIB_MCNP) -Wl,-force_load,$(LIB_OPENMC) -Wl,-force_load,$(LIB_ALEA_XML) -Wl,-force_load,$(LIB_SERPENT) -Wl,-force_load,$(LIB_TRANSPORT) -Wl,-force_load,$(LIB_NUCDATA) $(LIB_CORE)
else
  CLI_LIBS = -Wl,--whole-archive $(LIB_MCNP) $(LIB_OPENMC) $(LIB_ALEA_XML) $(LIB_SERPENT) $(LIB_TRANSPORT) $(LIB_NUCDATA) -Wl,--no-whole-archive $(LIB_CORE)
endif

$(ALEA_CLI): $(LUA_BIND_DIR)/lua_main.c $(LUA_BIND_OBJS) $(LINENOISE_OBJ) $(LUA_OBJS) $(LIB_CORE) $(LIB_MCNP) $(LIB_OPENMC) $(LIB_ALEA_XML) $(LIB_SERPENT) $(LIB_TRANSPORT) $(LIB_NUCDATA) | $(BIN_DIR)
	@echo "LD  $@"
	@$(CC) $(CFLAGS) $(INCLUDES) -I$(LUA_DIR) $(LINENOISE_INC) $< $(LUA_BIND_OBJS) $(LINENOISE_OBJ) $(LUA_OBJS) \
		$(CLI_LIBS) $(CLI_LDFLAGS) -o $@

ifeq ($(CLI_UNAME_S),Darwin)
  LUA_MODULE_LINK = -bundle -undefined dynamic_lookup
else
  LUA_MODULE_LINK = -shared
endif

$(LUA_CMODULE): $(LUA_BIND_OBJS) $(LIB_CORE) $(LIB_MCNP) $(LIB_OPENMC) $(LIB_ALEA_XML) $(LIB_SERPENT) $(LIB_TRANSPORT) $(LIB_NUCDATA) | $(BIN_DIR)/lua
	@echo "LD  $@"
	@$(CC) $(LUA_MODULE_LINK) $(LUA_BIND_OBJS) $(CLI_LIBS) $(LDFLAGS) -o $@

$(LUA_CLUSTER_CMODULE): $(LUA_CLUSTER_BIND_OBJ) $(LUA_BIND_OBJS) $(LIB_CLUSTER) $(LIB_CORE) $(LIB_MCNP) $(LIB_OPENMC) $(LIB_ALEA_XML) $(LIB_SERPENT) $(LIB_TRANSPORT) $(LIB_NUCDATA) | $(BIN_DIR)/lua_cluster
	@echo "LD  $@"
	@$(LUA_CLUSTER_CC) $(LUA_MODULE_LINK) $(LUA_CLUSTER_BIND_OBJ) $(LUA_BIND_OBJS) \
		$(LIB_CLUSTER) $(CLI_LIBS) $(LDFLAGS) -o $@

# A plain Lua interpreter used only to verify that the module is genuinely
# host-loadable. The module itself is not linked to these vendored objects.
$(LUA_HOST): $(LUA_DIR)/lua.c $(LUA_OBJS) | $(BIN_DIR)
	@echo "LD  $@"
	@$(CC) -std=gnu11 -O2 $(LUA_PLAT_FLAGS) -I$(LUA_DIR) $< $(LUA_OBJS) $(LDFLAGS) $(LUA_HOST_LDFLAGS) -o $@

# ============================================================================
# Test Build Rules
# ============================================================================

# Test include path (adds tests/ for alea_test.h)
# Strip -DNDEBUG from test builds so assert() remains active
TEST_INCLUDES = $(INCLUDES) -I$(TEST_DIR)
TEST_CFLAGS = $(filter-out -DNDEBUG,$(CFLAGS))

# Platform-specific whole-archive flags for format modules
TEST_UNAME_S := $(shell uname -s)
ifeq ($(TEST_UNAME_S),Darwin)
  TEST_LIBS = -Wl,-force_load,$(LIB_MCNP) -Wl,-force_load,$(LIB_OPENMC) -Wl,-force_load,$(LIB_ALEA_XML) -Wl,-force_load,$(LIB_SERPENT) -Wl,-force_load,$(LIB_TRANSPORT) -Wl,-force_load,$(LIB_NUCDATA) $(LIB_CORE)
else
  TEST_LIBS = -Wl,--whole-archive $(LIB_MCNP) $(LIB_OPENMC) $(LIB_ALEA_XML) $(LIB_SERPENT) $(LIB_TRANSPORT) $(LIB_NUCDATA) -Wl,--no-whole-archive $(LIB_CORE)
endif

# Unit tests
# Independent multigroup reference, linked only into its two tests.
MG_REFERENCE_TESTS = $(BIN_DIR)/tests/unit/test_mg_sphere$(EXEEXT) \
                     $(BIN_DIR)/tests/integration/test_mg_reference$(EXEEXT)
$(MG_REFERENCE_TESTS): $(TEST_DIR)/reference/mg_sphere.c $(TEST_DIR)/reference/mg_sphere.h

CAMERA_REFERENCE_TESTS = $(BIN_DIR)/tests/unit/test_camera_reference$(EXEEXT) \
                         $(BIN_DIR)/tests/integration/test_tokamak_camera$(EXEEXT)
$(CAMERA_REFERENCE_TESTS): $(TEST_DIR)/reference/tokamak_camera.c $(TEST_DIR)/reference/tokamak_camera.h

$(BIN_DIR)/tests/unit/test_characteristic_product$(EXEEXT): $(TRANSPORT_DIR)/characteristic_product.h

$(BIN_DIR)/tests/unit/test_aperture_quadrature$(EXEEXT): $(TRANSPORT_DIR)/aperture_quadrature.h

$(BIN_DIR)/tests/unit/test_random_ray_basis$(EXEEXT): $(TRANSPORT_DIR)/random_ray_basis.h

$(BIN_DIR)/tests/unit/test_surface_crossing$(EXEEXT): $(TRANSPORT_DIR)/surface_crossing.h

$(BIN_DIR)/tests/unit/test_next_event_angle$(EXEEXT): $(TRANSPORT_DIR)/next_event_angle.h $(TRANSPORT_DIR)/surface_crossing.h
$(BIN_DIR)/tests/unit/test_next_event_path$(EXEEXT): $(TRANSPORT_DIR)/next_event_path.h

$(BIN_DIR)/tests/unit/test_characteristic$(EXEEXT) \
$(BIN_DIR)/tests/integration/test_characteristic_tracks$(EXEEXT): $(TRANSPORT_DIR)/characteristic.h

$(BIN_DIR)/tests/unit/%$(EXEEXT): $(UNIT_TEST_DIR)/%.c $(LIB_CORE) $(LIB_MCNP) $(LIB_OPENMC) $(LIB_ALEA_XML) $(LIB_SERPENT) $(LIB_TRANSPORT) $(LIB_NUCDATA) | $(BIN_DIR)/tests/unit
	@echo "LD  $@"
	@$(CC) $(TEST_CFLAGS) $(TEST_INCLUDES) $(filter %.c,$^) $(TEST_LIBS) $(LDFLAGS) -o $@

mesh-benchmark: $(LIB_CORE) | $(BIN_DIR)
	@echo "LD  $(BIN_DIR)/mesh_sampling_benchmark$(EXEEXT)"
	@$(CC) $(CFLAGS) $(INCLUDES) benchmarks/mesh_sampling.c $(LIB_CORE) $(LDFLAGS) \
		-o $(BIN_DIR)/mesh_sampling_benchmark$(EXEEXT)

$(BIN_DIR)/characteristic_tracks$(EXEEXT): examples/c/characteristic_tracks.c $(LIB_CORE) | $(BIN_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(LIB_CORE) $(LDFLAGS) -o $@

$(BIN_DIR)/geometry_queries$(EXEEXT): benchmarks/geometry_queries.c $(LIB_CORE) | $(BIN_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(LIB_CORE) $(LDFLAGS) -o $@

$(BIN_DIR)/geometry_model_queries$(EXEEXT): benchmarks/geometry_model_queries.c $(LIB_MCNP) $(LIB_CORE) | $(BIN_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(LIB_MCNP) $(LIB_CORE) $(LDFLAGS) -o $@

$(BIN_DIR)/geometry_slice_queries$(EXEEXT): benchmarks/geometry_slice_queries.c $(LIB_MCNP) $(LIB_CORE) | $(BIN_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(LIB_MCNP) $(LIB_CORE) $(LDFLAGS) -o $@

.PHONY: test-geometry-queries
test-geometry-queries: $(BIN_DIR)/tests/unit/test_torus_elliptical$(EXEEXT) $(BIN_DIR)/tests/unit/test_geometry_queries$(EXEEXT) $(BIN_DIR)/characteristic_tracks$(EXEEXT)
	@$(BIN_DIR)/tests/unit/test_geometry_queries$(EXEEXT)
	@$(BIN_DIR)/tests/unit/test_torus_elliptical$(EXEEXT)
	@$(BIN_DIR)/characteristic_tracks$(EXEEXT)

# Integration tests
$(BIN_DIR)/tests/integration/%$(EXEEXT): $(INTEGRATION_TEST_DIR)/%.c $(LIB_CORE) $(LIB_MCNP) $(LIB_OPENMC) $(LIB_ALEA_XML) $(LIB_SERPENT) $(LIB_TRANSPORT) $(LIB_NUCDATA) | $(BIN_DIR)/tests/integration
	@echo "LD  $@"
	@$(CC) $(TEST_CFLAGS) $(TEST_INCLUDES) $(filter %.c,$^) $(TEST_LIBS) $(LDFLAGS) -o $@

# ============================================================================
# Run Tests
# ============================================================================

test: tests
	@echo ""
	@echo "=== Running Unit Tests ==="
	@for test in $(UNIT_TEST_BINS); do \
		if [ -f $$test ]; then \
			echo ""; \
			echo "Running $$test..."; \
			LD_LIBRARY_PATH=$(BIN_DIR) $$test || exit 1; \
		fi \
	done
	@echo ""
	@echo "=== Running Integration Tests ==="
	@for test in $(INTEGRATION_TEST_BINS); do \
		if [ -f $$test ]; then \
			echo ""; \
			echo "Running $$test..."; \
			LD_LIBRARY_PATH=$(BIN_DIR) $$test || exit 1; \
		fi \
	done
	@echo ""
	@echo "✓ All tests passed!"

# Run only unit tests
.PHONY: test-unit
test-unit: check-public-headers $(UNIT_TEST_BINS)
	@echo ""
	@echo "=== Running Unit Tests ==="
	@for test in $(UNIT_TEST_BINS); do \
		if [ -f $$test ]; then \
			echo ""; \
			echo "Running $$test..."; \
			LD_LIBRARY_PATH=$(BIN_DIR) $$test || exit 1; \
		fi \
	done
	@echo ""
	@echo "✓ All unit tests passed!"

# Run only integration tests
.PHONY: test-integration
test-integration: check-public-headers $(INTEGRATION_TEST_BINS)
	@echo ""
	@echo "=== Running Integration Tests ==="
	@for test in $(INTEGRATION_TEST_BINS); do \
		if [ -f $$test ]; then \
			echo ""; \
			echo "Running $$test..."; \
			LD_LIBRARY_PATH=$(BIN_DIR) $$test || exit 1; \
		fi \
	done
	@echo ""
	@echo "✓ All integration tests passed!"


# Run Lua tests
test-lua: cli
	@echo ""
	@echo "=== Running Lua Tests ==="
	@for test in tests/lua/test_*.lua; do \
		if [ -f $$test ]; then \
			echo ""; \
			echo "Running $$test..."; \
			$(ALEA_CLI) $$test || exit 1; \
		fi \
	done
	@echo ""
	@echo "✓ All Lua tests passed!"

test-lua-module: lua-module $(LUA_HOST)
	@echo ""
	@echo "=== Testing loadable Lua module ==="
	@LUA_CPATH="$(abspath $(BIN_DIR)/lua)/?.so;;" $(LUA_HOST) tests/lua/test_require.lua
	@echo "✓ Loadable Lua module passed!"

test-lua-cluster: lua-cluster-module $(LUA_HOST)
	@echo ""
	@echo "=== Testing Lua cluster module ($(if $(filter 1,$(USE_MPI)),MPI,local)) ==="
	@if [ "$(USE_MPI)" = "1" ]; then \
		LUA_CPATH="$(abspath $(BIN_DIR)/lua_cluster)/?.so;;" $(MPIEXEC) -n 2 $(LUA_HOST) tests/lua/cluster_test.lua; \
	else \
		LUA_CPATH="$(abspath $(BIN_DIR)/lua_cluster)/?.so;;" $(LUA_HOST) tests/lua/cluster_test.lua; \
	fi
	@echo "✓ Lua cluster module passed!"

# ============================================================================
# Valgrind (memory leak and error detection)
# ============================================================================

VALGRIND = valgrind --leak-check=full --errors-for-leak-kinds=definite,indirect,possible \
	--track-origins=yes --error-exitcode=1 \
	--suppressions=valgrind.supp

.PHONY: test-valgrind
test-valgrind: tests cli
	@echo ""
	@echo "=== Running Unit Tests under Valgrind ==="
	@for test in $(UNIT_TEST_BINS); do \
		if [ -f $$test ]; then \
			echo ""; \
			echo "Running $$test..."; \
			LD_LIBRARY_PATH=$(BIN_DIR) $(VALGRIND) $$test || exit 1; \
		fi \
	done
	@echo ""
	@echo "=== Running Integration Tests under Valgrind ==="
	@for test in $(INTEGRATION_TEST_BINS); do \
		if [ -f $$test ]; then \
			echo ""; \
			echo "Running $$test..."; \
			LD_LIBRARY_PATH=$(BIN_DIR) $(VALGRIND) $$test || exit 1; \
		fi \
	done
	@echo ""
	@echo "=== Running Lua Tests under Valgrind ==="
	@for test in tests/lua/test_*.lua; do \
		if [ -f $$test ]; then \
			echo ""; \
			echo "Running $$test..."; \
			$(VALGRIND) $(ALEA_CLI) $$test || exit 1; \
		fi \
	done
	@echo ""
	@echo "All tests passed under Valgrind (no leaks, no errors)!"

# ============================================================================
# Fuzzing (requires clang with libFuzzer)
# ============================================================================

FUZZ_DIR = tests/fuzz
FUZZ_CC = clang
FUZZ_CFLAGS = -g -O1 -fsanitize=fuzzer,address,undefined -fno-omit-frame-pointer
FUZZ_BUILD_DIR = $(BUILD_DIR)/fuzz
FUZZ_BIN_DIR = $(BIN_DIR)/fuzz-lib
FUZZ_LIB = $(FUZZ_BIN_DIR)/libalea_full.a
FUZZ_LIBRARY_CFLAGS = $(filter-out -O0 -O3 -DNDEBUG,$(CFLAGS)) -O1 -fsanitize=fuzzer-no-link,address,undefined -fno-omit-frame-pointer

# Keep ordinary artifacts separate from the instrumented library. FORCE lets
# the recursive make discover changed sources and headers on every invocation.
$(FUZZ_LIB): FORCE
	@$(MAKE) CC="$(FUZZ_CC)" BUILD_DIR="$(FUZZ_BUILD_DIR)" BIN_DIR="$(FUZZ_BIN_DIR)" \
		CFLAGS="$(FUZZ_LIBRARY_CFLAGS)" TINYPAR_BACKEND=$(TINYPAR_BACKEND) full


# MCNP parser fuzzer
$(BIN_DIR)/fuzz_mcnp: $(FUZZ_DIR)/fuzz_mcnp_parser.c $(FUZZ_LIB) | $(BIN_DIR)
	@echo "FUZZ  $@"
	@$(FUZZ_CC) $(FUZZ_CFLAGS) $(INCLUDES) $< $(FUZZ_LIB) $(LDFLAGS) -o $@

# OpenMC parser fuzzer
$(BIN_DIR)/fuzz_openmc: $(FUZZ_DIR)/fuzz_openmc_parser.c $(FUZZ_LIB) | $(BIN_DIR)
	@echo "FUZZ  $@"
	@$(FUZZ_CC) $(FUZZ_CFLAGS) $(INCLUDES) $< $(FUZZ_LIB) $(LDFLAGS) -o $@

# Native ALEA XML parser fuzzer
$(BIN_DIR)/fuzz_alea_xml: $(FUZZ_DIR)/fuzz_alea_xml.c $(FUZZ_LIB) | $(BIN_DIR)
	@echo "FUZZ  $@"
	@$(FUZZ_CC) $(FUZZ_CFLAGS) $(INCLUDES) $< $(FUZZ_LIB) $(LDFLAGS) -o $@

# Legacy alias
$(BIN_DIR)/fuzz_parser: $(BIN_DIR)/fuzz_mcnp
	@ln -sf fuzz_mcnp $@

# Build all fuzzers
fuzz-build: $(BIN_DIR)/fuzz_mcnp $(BIN_DIR)/fuzz_openmc $(BIN_DIR)/fuzz_alea_xml
	@echo "✓ Fuzzers built:"
	@echo "    $(BIN_DIR)/fuzz_mcnp    - MCNP parser fuzzer"
	@echo "    $(BIN_DIR)/fuzz_openmc  - OpenMC parser fuzzer"
	@echo "    $(BIN_DIR)/fuzz_alea_xml - ALEA XML parser fuzzer"
	@echo ""
	@echo "Run with:"
	@echo "    make fuzz-mcnp    - Fuzz MCNP parser"
	@echo "    make fuzz-openmc  - Fuzz OpenMC parser"

# Fuzz MCNP parser
fuzz-mcnp: $(BIN_DIR)/fuzz_mcnp
	@echo "Starting MCNP fuzzer (Ctrl+C to stop)..."
	@echo "Crashes saved to fuzz/crashes/"
	@mkdir -p $(FUZZ_DIR)/crashes
	@$(BIN_DIR)/fuzz_mcnp $(FUZZ_DIR)/corpus/ -artifact_prefix=$(FUZZ_DIR)/crashes/ -max_len=65536

# Fuzz OpenMC parser
fuzz-openmc: $(BIN_DIR)/fuzz_openmc
	@echo "Starting OpenMC fuzzer (Ctrl+C to stop)..."
	@echo "Crashes saved to fuzz/crashes/"
	@mkdir -p $(FUZZ_DIR)/crashes
	@$(BIN_DIR)/fuzz_openmc $(FUZZ_DIR)/corpus_openmc/ -artifact_prefix=$(FUZZ_DIR)/crashes/ -max_len=65536

fuzz-alea-xml: $(BIN_DIR)/fuzz_alea_xml
	@echo "Starting ALEA XML fuzzer (Ctrl+C to stop)..."
	@mkdir -p $(FUZZ_DIR)/crashes
	@$(BIN_DIR)/fuzz_alea_xml $(FUZZ_DIR)/corpus_alea_xml/ -artifact_prefix=$(FUZZ_DIR)/crashes/ -max_len=1048576

# Default fuzz target (MCNP)
fuzz: fuzz-mcnp

# ============================================================================
# Install
# ============================================================================

install: install-libs install-cli install-tools install-doc
	@echo "✓ Installed libalea to $(DESTDIR)$(PREFIX)"

install-libs: full
	@$(MKDIR_P) "$(DESTDIR)$(LIBDIR)" "$(DESTDIR)$(INCLUDEDIR)"
	@$(INSTALL_DATA) $(LIB_CORE) "$(DESTDIR)$(LIBDIR)/"
	@$(INSTALL_DATA) $(LIB_MCNP) "$(DESTDIR)$(LIBDIR)/"
	@$(INSTALL_DATA) $(LIB_OPENMC) "$(DESTDIR)$(LIBDIR)/"
	@$(INSTALL_DATA) $(LIB_ALEA_XML) "$(DESTDIR)$(LIBDIR)/"
	@$(INSTALL_DATA) $(LIB_SERPENT) "$(DESTDIR)$(LIBDIR)/"
	@$(INSTALL_DATA) $(LIB_TRANSPORT) "$(DESTDIR)$(LIBDIR)/"
	@$(INSTALL_DATA) $(LIB_NUCDATA) "$(DESTDIR)$(LIBDIR)/"
	@$(INSTALL_DATA) $(LIB) "$(DESTDIR)$(LIBDIR)/"
	@$(INSTALL_DATA) $(INCLUDE_DIR)/*.h "$(DESTDIR)$(INCLUDEDIR)/"

install-cluster: cluster
	@$(MKDIR_P) "$(DESTDIR)$(LIBDIR)" "$(DESTDIR)$(INCLUDEDIR)"
	@$(INSTALL_DATA) $(LIB_CLUSTER) "$(DESTDIR)$(LIBDIR)/"
	@$(INSTALL_DATA) $(INCLUDE_DIR)/alea_cluster*.h "$(DESTDIR)$(INCLUDEDIR)/"

install-cli: cli
	@$(MKDIR_P) "$(DESTDIR)$(BINDIR)"
	@$(INSTALL_PROGRAM) $(ALEA_CLI) "$(DESTDIR)$(BINDIR)/"

install-lua-module: lua-module
	@$(MKDIR_P) "$(DESTDIR)$(LUACMODDIR)"
	@$(INSTALL_PROGRAM) $(LUA_CMODULE) "$(DESTDIR)$(LUACMODDIR)/alea.so"

install-lua-cluster-module: lua-cluster-module
	@$(MKDIR_P) "$(DESTDIR)$(LUACMODDIR)"
	@$(INSTALL_PROGRAM) $(LUA_CLUSTER_CMODULE) "$(DESTDIR)$(LUACMODDIR)/alea_cluster.so"

install-tools: tools
	@$(MKDIR_P) "$(DESTDIR)$(BINDIR)"
	@$(INSTALL_PROGRAM) $(BIN_DIR)/mc_compare$(EXEEXT) "$(DESTDIR)$(BINDIR)/"
	@$(INSTALL_PROGRAM) $(BIN_DIR)/mc_convert$(EXEEXT) "$(DESTDIR)$(BINDIR)/"
	@$(INSTALL_PROGRAM) $(BIN_DIR)/mc_plotter$(EXEEXT) "$(DESTDIR)$(BINDIR)/"
	@$(INSTALL_PROGRAM) $(BIN_DIR)/render3d$(EXEEXT) "$(DESTDIR)$(BINDIR)/"
	@$(INSTALL_PROGRAM) $(BIN_DIR)/nuc_plot$(EXEEXT) "$(DESTDIR)$(BINDIR)/"
	@$(INSTALL_PROGRAM) $(BIN_DIR)/nuc_inventory$(EXEEXT) "$(DESTDIR)$(BINDIR)/"
	@$(INSTALL_PROGRAM) $(BIN_DIR)/large_model_probe$(EXEEXT) "$(DESTDIR)$(BINDIR)/"

install-doc:
	@$(MKDIR_P) "$(DESTDIR)$(DOCDIR)"
	@$(INSTALL_DATA) README.md "$(DESTDIR)$(DOCDIR)/"
	@cp -R LICENSES "$(DESTDIR)$(DOCDIR)/"

uninstall:
	@rm -f "$(DESTDIR)$(BINDIR)/alea"
	@rm -f "$(DESTDIR)$(BINDIR)/alea.exe"
	@rm -f "$(DESTDIR)$(LUACMODDIR)/alea.so"
	@rm -f "$(DESTDIR)$(LUACMODDIR)/alea_cluster.so"
	@rm -f "$(DESTDIR)$(BINDIR)/mc_compare"
	@rm -f "$(DESTDIR)$(BINDIR)/mc_compare.exe"
	@rm -f "$(DESTDIR)$(BINDIR)/mc_convert"
	@rm -f "$(DESTDIR)$(BINDIR)/mc_convert.exe"
	@rm -f "$(DESTDIR)$(BINDIR)/mc_plotter"
	@rm -f "$(DESTDIR)$(BINDIR)/mc_plotter.exe"
	@rm -f "$(DESTDIR)$(BINDIR)/render3d"
	@rm -f "$(DESTDIR)$(BINDIR)/render3d.exe"
	@rm -f "$(DESTDIR)$(BINDIR)/nuc_plot"
	@rm -f "$(DESTDIR)$(BINDIR)/nuc_plot.exe"
	@rm -f "$(DESTDIR)$(BINDIR)/nuc_inventory"
	@rm -f "$(DESTDIR)$(BINDIR)/nuc_inventory.exe"
	@rm -f "$(DESTDIR)$(BINDIR)/large_model_probe"
	@rm -f "$(DESTDIR)$(BINDIR)/large_model_probe.exe"
	@rm -f "$(DESTDIR)$(LIBDIR)/libalea.a"
	@rm -f "$(DESTDIR)$(LIBDIR)/libalea_mcnp.a"
	@rm -f "$(DESTDIR)$(LIBDIR)/libalea_openmc.a"
	@rm -f "$(DESTDIR)$(LIBDIR)/libalea_xml.a"
	@rm -f "$(DESTDIR)$(LIBDIR)/libalea_serpent.a"
	@rm -f "$(DESTDIR)$(LIBDIR)/libalea_transport.a"
	@rm -f "$(DESTDIR)$(LIBDIR)/libalea_nucdata.a"
	@rm -f "$(DESTDIR)$(LIBDIR)/libalea_cluster.a"
	@rm -f "$(DESTDIR)$(LIBDIR)/libalea_compute.a"
	@rm -f "$(DESTDIR)$(LIBDIR)/libalea_full.a"
	@rm -f "$(DESTDIR)$(INCLUDEDIR)"/alea*.h
	@rm -rf "$(DESTDIR)$(DOCDIR)"
	@echo "✓ Uninstalled libalea from $(DESTDIR)$(PREFIX)"

# ============================================================================
# Clean Targets
# ============================================================================

clean:
	@echo "Cleaning build artifacts..."
	@rm -rf $(BUILD_DIR) $(BIN_DIR)
	@$(MAKE) -C tools clean 2>/dev/null || true
	@echo "✓ Clean complete"

distclean: clean
	@echo "Deep cleaning..."
	@find . -name "*.o" -delete
	@find . -name "*.a" -delete
	@find . -name "*~" -delete
	@echo "✓ Distclean complete"

# ============================================================================
# Show Project Structure
# ============================================================================

.PHONY: tree
tree:
	@echo "Project structure:"
	@tree -I 'obj|bin|__pycache__|*.pyc' || ls -R

# ============================================================================
# Help
# ============================================================================

help:
	@echo "Alea Project Makefile"
	@echo ""
	@echo "Main Targets:"
	@echo "  all              - Build core library (default)"
	@echo "  transport        - Build transport and its geometry/nucdata dependencies"
	@echo "  modules          - Build format, nucdata, and transport modules"
	@echo "  cluster          - Build optional cluster module (USE_MPI=0 or 1)"
	@echo "  compute          - Build optional rendering/compute library (USE_METAL=0 or 1)"
	@echo "  test-compute     - Test the selected compute build, including GPU if enabled"
	@echo "  benchmark-compute - Compare complete CPU/Metal batch times"
	@echo "  benchmark-render-compute - Compare CPU/Metal frame times (USE_METAL=1)"
	@echo "  full             - Build full library (core + all modules)"
	@echo "  cli              - Build alea CLI"
	@echo "  lua-module       - Build loadable Lua 5.5 module"
	@echo "  lua-cluster-module - Build Lua module with local/MPI cluster support"
	@echo "  tools            - Build conversion, plotting, and inspection tools"
	@echo "  wasm             - Build single-threaded Emscripten binding"
	@echo "  wasm-threaded    - Build threaded TinyPar Emscripten binding"
	@echo "  wasm-demo        - Build the browser reference animation"
	@echo "  test-wasm        - Run native-facade and generated WASM smoke tests"
	@echo "  test-wasm-threaded - Run native-facade and threaded WASM smoke tests"
	@echo "  install          - Install libraries, headers, CLI, tools, and docs"
	@echo "  install-libs     - Install static libraries and public headers"
	@echo "  install-cluster  - Install optional cluster archive and header"
	@echo "  install-compute  - Install the selected compute archive and header"
	@echo "  install-cli      - Install alea CLI"
	@echo "  install-lua-module - Install loadable Lua 5.5 module"
	@echo "  install-lua-cluster-module - Install optional Lua cluster module"
	@echo "  install-tools    - Install command-line tools"
	@echo "  uninstall        - Remove installed libalea files"
	@echo "  tests            - Build all tests"
	@echo "  test             - Build and run all tests"
	@echo "  test-unit        - Run only unit tests"
	@echo "  test-integration - Run only integration tests"
	@echo "  test-cluster     - Run cluster test (two ranks with USE_MPI=1)"
	@echo "  test-lua         - Run Lua tests"
	@echo "  test-lua-module  - Test require('alea') in a plain Lua host"
	@echo "  test-lua-cluster - Test Lua cluster module (USE_MPI=0 or 1)"
	@echo "  clean            - Remove build artifacts"
	@echo "  distclean        - Deep clean (all generated files)"
	@echo "  tree             - Show project structure"
	@echo "  help             - Show this help message"
	@echo ""
	@echo "Common Variables:"
	@echo "  CC=$(CC)"
	@echo "  AR=$(AR)"
	@echo "  PREFIX=$(PREFIX)"
	@echo "  DESTDIR=$(DESTDIR)"
	@echo "  BINDIR=$(BINDIR)"
	@echo "  LIBDIR=$(LIBDIR)"
	@echo "  LUACMODDIR=$(LUACMODDIR)"
	@echo "  INCLUDEDIR=$(INCLUDEDIR)"
	@echo "  TINYPAR_BACKEND=native - Select native or serial TinyPar backend"
	@echo "  USE_MPI=0        - Select local (0) or MPI (1) cluster backend"
	@echo "  USE_METAL=0      - Add Metal to the optional compute library (macOS only)"
	@echo "  MPICC=$(MPICC)"
	@echo "  MPIEXEC=$(MPIEXEC)"
	@echo "  RELEASE=1        - Optimized build"
	@echo "  PORTABLE=1       - Avoid -march=native in release builds"
	@echo "  WINDOWS_GNU=1    - MinGW-w64/UCRT Windows build (.exe, no -fPIC)"
	@echo ""
	@echo "Windows Toolchain Examples:"
	@echo "  conda install -c conda-forge/label/m2w64-experimental -c conda-forge mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-binutils make"
	@echo "  make WINDOWS_GNU=1 CC=x86_64-w64-mingw32-gcc AR=x86_64-w64-mingw32-ar full cli tools"
	@echo "  nmake /f Makefile.msvc full     # MSVC/Windows SDK environment"
	@echo ""
	@echo "Directory Layout:"
	@echo "  src/             - Source code"
	@echo "    core/          - Core CSG system"
	@echo "    util/          - Memory management"
	@echo "    primitives/    - Geometric primitives"
	@echo "    mcnp/          - MCNP parser, converter, exporter"
	@echo "    openmc/        - OpenMC parser, converter, exporter"
	@echo "    serpent/       - Serpent exporter"
	@echo "    nucdata/       - Nuclear data"
	@echo "    cluster/       - Optional local/MPI cluster execution"
	@echo "  include/         - Public headers"
	@echo "  build/           - Compiled object files"
	@echo "  bin/             - Executables and libraries"
	@echo "  tests/           - Test code"
	@echo "    unit/          - Unit tests"
	@echo "    integration/   - Integration tests"

# ============================================================================
# Automatic Dependencies
# ============================================================================

# Optional rendering/compute module; CPU-only unless USE_METAL=1 is requested.
include $(SRC_DIR)/compute/compute.mk

# Include generated dependency files (ignore if they don't exist yet)
-include $(ALL_DEPS)

.PHONY: all full lib-core modules cluster test-cluster test-cluster-mpi cli lua-module lua-cluster-module tools wasm wasm-threaded wasm-demo test-wasm test-wasm-threaded tests test test-unit test-integration test-lua test-lua-module test-lua-cluster test-valgrind install install-libs install-cluster install-cli install-lua-module install-lua-cluster-module install-tools install-doc uninstall clean distclean tree help structure fuzz-build fuzz-mcnp fuzz-openmc fuzz-alea-xml fuzz FORCE

# Snapshot compatibility changes whenever engine or format sources change.
# The helper runs on the build host, including when CC targets WASM or MinGW.
HOSTCC ?= cc
HASH_TOOL = $(BUILD_DIR)/core/generate_engine_hash$(HOSTEXEEXT)
HASH_SOURCES = tools/generate_engine_hash.c src/util/alea_digest.c src/util/compat.c
ifeq ($(OS),Windows_NT)
HOSTEXEEXT ?= .exe
endif
$(HASH_TOOL): $(HASH_SOURCES) src/util/alea_digest.h src/util/compat.h | $(BUILD_DIR)/core
	$(HOSTCC) -std=c11 -O2 -Isrc $(HASH_SOURCES) -o $@
$(BUILD_DIR)/core/alea_engine_hash.h: $(HASH_TOOL) FORCE
	@$(HASH_TOOL) $@
$(BUILD_DIR)/core/alea_snapshot.o: $(BUILD_DIR)/core/alea_engine_hash.h

INCLUDES += -I$(BUILD_DIR)/core

$(BIN_DIR)/plane_bounds$(EXEEXT): benchmarks/plane_bounds.c $(LIB_CORE) | $(BIN_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(LIB_CORE) $(LDFLAGS) -o $@
.PHONY: plane-bounds-benchmark
plane-bounds-benchmark: $(BIN_DIR)/plane_bounds$(EXEEXT)
	$(BIN_DIR)/plane_bounds$(EXEEXT)

$(BIN_DIR)/model_lifecycle$(EXEEXT): benchmarks/model_lifecycle.c benchmarks/navigator_replay.h benchmarks/interval_memory.h $(LIB_MCNP) $(LIB_CORE) | $(BIN_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(LIB_MCNP) $(LIB_CORE) $(LDFLAGS) -o $@

$(BIN_DIR)/compare_parent_interval$(EXEEXT): benchmarks/parent_interval.c benchmarks/interval_overlap.h benchmarks/interval_image.c benchmarks/interval_image.h benchmarks/interval_memory.h $(LIB_MCNP) $(LIB_CORE) | $(BIN_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< benchmarks/interval_image.c $(LIB_MCNP) $(LIB_CORE) $(LDFLAGS) -o $@

.PHONY: check-parent-intervals
check-parent-intervals: $(BIN_DIR)/compare_parent_interval$(EXEEXT)
	python3 tools/check_parent_intervals.py $<

.PHONY: check-mc-compare
check-mc-compare: tools
	python3 tools/check_mc_compare.py $(BIN_DIR)/mc_compare$(EXEEXT)

.PHONY: check-model-lifecycle
check-model-lifecycle: $(BIN_DIR)/model_lifecycle$(EXEEXT)
	python3 tools/check_model_lifecycle.py $(BIN_DIR)/model_lifecycle$(EXEEXT)
