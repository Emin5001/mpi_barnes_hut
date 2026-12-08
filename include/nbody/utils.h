/**
 * @file    utils.h
 * @brief   Header file for util functions
 * 
 */

#pragma once

// Internal Modules
#include "BHTree.h"

// External libs
#include <mpi.h>

// Std libs
#include <string>
#include <vector>

std::vector<Body> bodies_from_file(std::string filename);
void write_result_to_output(std::vector<Body> bodies, std::string filename);
int get_insertion_quadrant(Body& body, float midpointX, float midpointY);
Force calculate_gravitational_force(double sourceX, double sourceY, double targetX, double targetY, float sourceMass, float targetMass);
MPI_Datatype create_body_mpi_type();
MPI_Datatype create_force_mpi_type();
bool body_in_boundary(Body& body);
