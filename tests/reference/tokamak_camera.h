// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
// SPDX-License-Identifier: MPL-2.0
#ifndef TEST_TOKAMAK_CAMERA_H
#define TEST_TOKAMAK_CAMERA_H

#include <stddef.h>
#include <stdint.h>

/* Synthetic dimensions in cm. Camera at positive x, looking inward.
 * Unit isotropic fast neutron emission uniformly in z>0 half of the torus. */
#define CAM_MAJOR 3.0
#define CAM_MINOR 1.0
#define CAM_INNER 4.5
#define CAM_JOINT 5.0
#define CAM_OUTER 6.5
#define CAM_Y 1.2
#define CAM_Z 1.5
#define CAM_OFFSET 0.45
#define CAM_BORE 0.29
#define CAM_X 6.7
#define CAM_DISK 0.13
#define CAM_MU 0.965
#define CAM_FLIGHT 11.0
#define CAM_BOUNDARY 7.0

enum { CAM_UPPER, CAM_LOWER, CAM_CHANNELS };
enum { CAM_FAST, CAM_SLOW, CAM_GAMMA, CAM_BINS };
typedef struct { double total[CAM_BINS], slow, gamma; } cam_material_t;
/* Local vessel panel, then collimator. Macroscopic coefficients in 1/cm.
 * Fast neutrons produce only isotropic low-group neutrons and photons.
 * Both secondary groups are pure absorbers. */
static const cam_material_t cam_data[2] = {
    {{.8,.65,.38}, .35,.6},
    {{1.35,.95,.6}, .48,.85}
};

typedef struct { double mean, se; } cam_estimate_t;
typedef struct { cam_estimate_t bin[CAM_CHANNELS][CAM_BINS]; } cam_reference_t;

int cam_reference(size_t histories, uint64_t seed, cam_reference_t* result);
static const double cam_x_edges[] = {CAM_INNER,4.75,CAM_JOINT,5.375,5.75,6.125,CAM_OUTER};
static const double cam_y_edges[] = {0,.42,CAM_Y};
static const double cam_z_edges[] = {-CAM_Z,-.85,-.45,0,.45,.85,CAM_Z};

/* Compare pointwise and cell-averaged incident neutron flux with paired
 * collision samples. Rows cover all solids, panel only, collimator only.
 * refine subdivides each original x, |y| and z interval. At factor 2 the
 * innermost |y| cut follows the bore radius to avoid empty bins. */
enum { CAM_ALL, CAM_PANEL, CAM_COLLIMATOR, CAM_PARTS };
typedef struct {
    cam_reference_t point[CAM_PARTS], projected[CAM_PARTS], delta[CAM_PARTS];
} cam_projection_t;
int cam_projection(size_t histories, uint64_t seed, unsigned refine, cam_projection_t* result);
#endif
