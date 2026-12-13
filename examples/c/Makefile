# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
#
# SPDX-License-Identifier: MPL-2.0

# Examples Makefile

CC = gcc
MPICC ?= mpicc
CFLAGS = -Wall -Wextra -g -std=c11
INCLUDES = -I../../include

# Match the library default; only the POSIX native backend needs pthread linkage.
TINYPAR_BACKEND ?= native
ifeq ($(TINYPAR_BACKEND),native)
  THREAD_FLAGS = -pthread
else ifeq ($(TINYPAR_BACKEND),serial)
  THREAD_FLAGS =
else
  $(error TINYPAR_BACKEND must be native or serial)
endif

# Libraries
BIN_DIR = ../../bin
UNAME_S := $(shell uname -s 2>/dev/null)
LIBS_CORE = ../../bin/libalea.a $(THREAD_FLAGS) -lm
LIBS_MCNP = -Wl,--whole-archive ../../bin/libalea_mcnp.a -Wl,--no-whole-archive
LIBS_OPENMC = -Wl,--whole-archive ../../bin/libalea_openmc.a -Wl,--no-whole-archive
ifeq ($(UNAME_S),Darwin)
  LIBS_MCNP = -Wl,-force_load,../../bin/libalea_mcnp.a
  LIBS_OPENMC = -Wl,-force_load,../../bin/libalea_openmc.a
endif
LIBS_ALL = $(LIBS_MCNP) $(LIBS_OPENMC) $(LIBS_CORE)
LIBS_NUCDATA = ../../bin/libalea_nucdata.a $(LIBS_CORE)

.DEFAULT_GOAL := all
include ../../tools/sdl.mk
include ../../tools/compute_view.mk

EXAMPLES = basic mcnp_roundtrip mcnp_volume render3d void_demo fusion_fixed_source adjoint_neutron

all: $(EXAMPLES) characteristic_tracks diagnostic_replicates

diagnostic_replicates: $(BIN_DIR)/diagnostic_replicates

$(BIN_DIR)/diagnostic_replicates: diagnostic_replicates.c $(BIN_DIR)/libalea_transport.a $(BIN_DIR)/libalea_nucdata.a $(BIN_DIR)/libalea.a
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ $< $(BIN_DIR)/libalea_transport.a $(LIBS_NUCDATA)

basic: basic.c
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ $< $(LIBS_ALL)

characteristic_tracks: $(BIN_DIR)/characteristic_tracks

$(BIN_DIR)/characteristic_tracks: characteristic_tracks.c ../../bin/libalea.a
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ $< $(LIBS_CORE)

mcnp_roundtrip: mcnp_roundtrip.c
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ $< $(LIBS_ALL)

mcnp_volume: mcnp_volume.c
	$(CC) $(CFLAGS) $(THREAD_FLAGS) $(INCLUDES) -o $@ $< $(LIBS_ALL)

render3d: render3d.c ../../tools/render_view.h ../../tools/sdl_view.h $(VIEW_INSPECTOR_DEPS) viewer-config $(VIEW_COMPUTE_DEP)
	$(CC) $(CFLAGS) $(THREAD_FLAGS) -O2 $(INCLUDES) $(SDL_CFLAGS) $(VIEW_COMPUTE_CFLAGS) -o $@ $< $(VIEW_INSPECTOR_SRC) $(VIEW_COMPUTE_LIBS) $(LIBS_ALL) $(SDL_LIBS)

void_demo: void_demo.c
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ $< $(LIBS_ALL)

slab_transport: slab_transport.c
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ $< $(LIBS_NUCDATA)

fusion_fixed_source: fusion_fixed_source.c ../../bin/libalea_full.a
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ $< ../../bin/libalea_full.a $(THREAD_FLAGS) -lm

adjoint_neutron: adjoint_neutron.c ../../bin/libalea_transport.a ../../bin/libalea_nucdata.a
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ $< ../../bin/libalea_transport.a \
		../../bin/libalea_nucdata.a $(LIBS_CORE)

cluster_volumes: cluster_volumes.c ../../bin/libalea_cluster.a \
		../../bin/libalea.a ../../bin/libalea_mcnp.a ../../bin/libalea_openmc.a
	$(MPICC) $(CFLAGS) $(THREAD_FLAGS) $(INCLUDES) -o $@ $< \
		../../bin/libalea_cluster.a $(LIBS_ALL)

cluster_render: cluster_render.c ../../bin/libalea_cluster.a \
		../../bin/libalea.a ../../bin/libalea_mcnp.a ../../bin/libalea_openmc.a
	$(MPICC) $(CFLAGS) $(THREAD_FLAGS) $(INCLUDES) -o $@ $< \
		../../bin/libalea_cluster.a $(LIBS_ALL)

clean:
	rm -f $(EXAMPLES) slab_transport cluster_volumes cluster_render *.inp *.ppm *.bmp *.png

.PHONY: all clean characteristic_tracks diagnostic_replicates
