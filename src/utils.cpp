/**
 * @file    utils.cpp
 * @brief   Contains implementation for util functions.
 * 
 */
// Internal Modules
#include "defines.h"
#include "utils.h"
#include "BHTree.h"

// Std libs
#include <iostream>
#include <cstddef>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <string>
#include <stdexcept>
#include <iomanip>
#include <cstddef>

// External libs
#include <mpi.h>

// Forward declarations
std::vector<Body> bodies_from_file(std::string filename);
int get_insertion_quadrant(Body& body, float midpointX, float midpointY);
bool body_in_boundary(Body& body);

/**
 * Create a vector of Body's by reading the input file.
 */
std::vector<Body> bodies_from_file(std::string filename) {
    std::ifstream file(filename);

    if (!file.is_open()) {
        throw std::runtime_error("Cannot open file!");
    }

    int body_count{};
    if (!(file >> body_count) || body_count < 0) {
        throw std::runtime_error("Invalid body count!");
    }

    std::vector<Body> bodies;
    bodies.reserve(body_count);

    for (int i = 0; i < body_count; i++) {
        Body body{};

        if (!(file >> body.index
                   >> body.px >> body.py
                   >> body.mass
                   >> body.vx >> body.vy)) {
            throw std::runtime_error("Invalid or missing body data!");
        }

        if (false == body_in_boundary(body)) {
            body.mass = BODY_NOT_IN_BOUNDS;
        }

        bodies.push_back(body);
    }

    return bodies;
}

/**
 * Write the resulting output to the output file
 */
void write_result_to_output(std::vector<Body> bodies, std::string filename) {
    std::ofstream file(filename);

    if (!file.is_open()) {
        throw std::runtime_error("Cannot open output file!");
    }

    file << bodies.size() << '\n';
    file << std::scientific << std::setprecision(6);

    for (const Body& body : bodies) {
        file << body.index << '\t'
             << body.px << '\t' << body .py << '\t'
             << body.mass << '\t'
             << body.vx << '\t' << body.vy << '\n';
    }

    file.close();
}

/**
 * Decide what quadrant to insert a body into, given the midpoint coordinates
 */
int get_insertion_quadrant(Body& body, float midpointX, float midpointY) {
    bool east = body.px >= midpointX;
    bool north = body.py >= midpointY;

    return north ? (east ? NE_NODE : NW_NODE)
                 : (east ? SE_NODE : SW_NODE);
}

/**
 * Determine if the given Body is within the default boundaries of the simulation
 */
bool body_in_boundary(Body& body) {
    if ((body.px < MIN_BOUNDARY_X_Y)
        || (body.py < MIN_BOUNDARY_X_Y)
        || (body.px > MAX_BOUNDARY_X_Y)
        || (body.py > MAX_BOUNDARY_X_Y))
    {
        return false;
    }

    return true;
}

/**
 * Run the gravitational force calculation
 */
Force calculate_gravitational_force(double sourceX, double sourceY, double targetX, double targetY, float sourceMass, float targetMass) {
    double dx = sourceX - targetX;
    double dy = sourceY - targetY;
    double d = std::max(std::hypot(dx, dy), DIST_RLIMIT);

#if NBODY_FAST_FORCE
    // remove a division and std::pow
    const double scale = (G * sourceMass * targetMass) / (d * d * d);
    return {static_cast<float>(scale * dx), static_cast<float>(scale * dy)};
#else
    float Fx = (G * sourceMass * targetMass * dx ) / (std::pow(d, 3));
    float Fy = (G * sourceMass * targetMass * dy)  / (std::pow(d, 3));

    return {Fx, Fy};
#endif
}

/**
 * Create a MPI datatype of the Body struct
 */
MPI_Datatype create_body_mpi_type() {
    int blockLengths[NUM_BODY_CONTIGIOUS_SECTIONS] = {5, 1};
    MPI_Datatype types[NUM_BODY_CONTIGIOUS_SECTIONS] = {MPI_FLOAT, MPI_INT};
    MPI_Aint offsets[NUM_BODY_CONTIGIOUS_SECTIONS] = {offsetof(Body, px), offsetof(Body, index)};

    MPI_Datatype mpi_body_type;
    MPI_Type_create_struct(
        NUM_BODY_CONTIGIOUS_SECTIONS,
        blockLengths,
        offsets,
        types,
        &mpi_body_type);
 
    MPI_Type_commit(&mpi_body_type);

    return mpi_body_type;
}

/**
 * Create a MPI datatype for the Force struct
 */
MPI_Datatype create_force_mpi_type() {
    int blockLengths[NUM_FORCE_CONTIGIOUS_SECTIONS] = {1, 1};
    MPI_Datatype types[NUM_FORCE_CONTIGIOUS_SECTIONS] = {MPI_FLOAT, MPI_FLOAT};
    MPI_Aint offsets[NUM_FORCE_CONTIGIOUS_SECTIONS] = {offsetof(Force, x), offsetof(Force, y)};

    MPI_Datatype mpi_force_type;
    MPI_Type_create_struct(
        NUM_FORCE_CONTIGIOUS_SECTIONS,
        blockLengths,
        offsets,
        types,
        &mpi_force_type);

    MPI_Type_commit(&mpi_force_type);

    return mpi_force_type;
}
