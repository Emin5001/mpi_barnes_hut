/**
 * @file    defines.h
 * @brief   Includes macro definitions for commonly used variables
 *
 */
#pragma once

// Macros for returns
#define OK                          (0)
#define ERR                         (1)

// Child nodes
#define NW_NODE                     (0)
#define NE_NODE                     (1)
#define SW_NODE                     (2)
#define SE_NODE                     (3)

// Parameters used 
#define G                           (0.0001)
#define DIST_RLIMIT                 (0.03)

// CLI Defaults
#define NUM_ITERATIONS_DEFAULT      (10)
#define THETA_MAC_THRESHOLD_DEFAULT (0.5)
#define TIMESTEMP_THRESHOLD         (0.005)

// Boundaries - valid boundaries are between (0, 0) -> (4, 4)
#define MIN_BOUNDARY_X_Y            (0)
#define MAX_BOUNDARY_X_Y            (4)
#define BODY_NOT_IN_BOUNDS          (-1)

// MPI
#define MPI_READER_WRITER           (0)

// Optional optimizations, disabled unless enabled at compile time.
#ifndef NBODY_FAST_FORCE
    #define NBODY_FAST_FORCE 0
#endif
#ifndef NBODY_SPATIAL_ORDER
    #define NBODY_SPATIAL_ORDER 0
#endif
