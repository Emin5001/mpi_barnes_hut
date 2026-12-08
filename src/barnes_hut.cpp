/**
 * @file    barnes_hut.cpp
 * @brief   Contains the code that sets up and runs the Barnes Hut N-Body Simulation
 */

// Internal Modules
#include "defines.h"
#include "utils.h"
#include "BHTree.h"
#if NBODY_VISUALIZATION
#include "visualization.h"
#endif

// External Libs
#include <CLI11/CLI11.hpp>
#include <mpi.h>

// Std libs
#include <algorithm>
#include <memory>

int main(int argc, char** argv) {
    // Initialize MPI
    MPI_Init(&argc, &argv);

    int world_size;
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);

    int my_rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    const bool sequential = world_size == 1;
    // Yoink the CLI args with CLI11 external lib
    CLI::App app{"Barnes Hut N-Body Simulation w/ MPI"};
    
    std::string input_file_name{"default_input.txt"};
    std::string output_file_name{"default_output.txt"};
    int steps{NUM_ITERATIONS_DEFAULT};
    double theta{THETA_MAC_THRESHOLD_DEFAULT};
    double timestep{TIMESTEMP_THRESHOLD};
    bool vis_flag{false};

    app.add_option("-i", input_file_name,  "Name of the Input file");
    app.add_option("-o", output_file_name, "Name of the Output file");
    app.add_option("-s", steps,            "Number of Iterations");
    app.add_option("-t", theta,            "Theta");
    app.add_option("-d", timestep,         "Timestep");
    app.add_flag  ("-V", vis_flag,         "Flag to turn on the Visualization window");

    CLI11_PARSE(app, argc, argv);

#if !NBODY_VISUALIZATION
    if (vis_flag) {
        if (my_rank == MPI_READER_WRITER) {
            std::cerr << "Visualization (-V) is only available in macOS builds.\n";
        }
        MPI_Finalize();
        return 1;
    }
#endif

    std::vector<Body> bodies{};
    int num_bodies{};

    if (MPI_READER_WRITER == my_rank) {
        /**
         * 0'th ranked MPI process reads the input and divides the 
         * work among all other processes that are waiting for it.
         */
        bodies = bodies_from_file(input_file_name);
        num_bodies = static_cast<int>(bodies.size());
    }

    // A single process computes every target locally without MPI data exchange.
    int my_start = 0;
    int my_end = num_bodies;
    MPI_Datatype mpi_body_type = MPI_DATATYPE_NULL;
    MPI_Datatype mpi_force_type = MPI_DATATYPE_NULL;
    std::vector<int> force_counts;
    std::vector<int> force_offsets;

    if (!sequential) {
        MPI_Bcast(&num_bodies, 1, MPI_INT, MPI_READER_WRITER, MPI_COMM_WORLD);
        // Every rank stores all bodies, but owns a separate range of targets.
        bodies.resize(num_bodies);
        int work_per_rank = num_bodies / world_size;
        int remainder = num_bodies % world_size;
        int my_count = work_per_rank + (my_rank < remainder ? 1 : 0);
        my_start = my_rank * work_per_rank + std::min(my_rank, remainder);
        my_end = my_start + my_count;

        mpi_body_type = create_body_mpi_type();
        mpi_force_type = create_force_mpi_type();
        force_counts.resize(world_size);
        force_offsets.resize(world_size);
        for (int rank = 0; rank < world_size; ++rank) {
            force_counts[rank] = work_per_rank + (rank < remainder ? 1 : 0);
            force_offsets[rank] = rank * work_per_rank + std::min(rank, remainder);
        }

        if (num_bodies > 0) {
            MPI_Bcast(bodies.data(), num_bodies, mpi_body_type, MPI_READER_WRITER, MPI_COMM_WORLD);
        }
    }

#if NBODY_VISUALIZATION
    std::unique_ptr<Visualization> visualization;
    if (vis_flag && my_rank == MPI_READER_WRITER) {
        visualization = std::make_unique<Visualization>(bodies);
    }
#endif

    // Store the forces acting on each body in this vector.
    std::vector<Force> forces(num_bodies);
#if NBODY_SPATIAL_ORDER
    std::vector<int> target_order;
    target_order.reserve(my_end - my_start);
#endif

    BHTree tree{theta};

    // Dont include visualization when calculating the accumulated time.
    double start_time{}, end_time{}, accumulated_total_time{};
    // Kick off the simulation.
    for (int step = 0; step < steps; step++) {
        start_time = MPI_Wtime(); // for timing
        tree.build(bodies);
        end_time = MPI_Wtime();   // for timing
        accumulated_total_time += end_time - start_time; // for timing

        // Draw on GLFW window if visualization is enabled
#if NBODY_VISUALIZATION
        if (vis_flag) {
            int continue_simulation = 1;
            if (visualization) {
                visualization->set_progress(step + 1, steps);
                continue_simulation = visualization->draw(bodies) ? 1 : 0;
            }
            
            // All ranks should leave together - only for visualization
            if (!sequential) {
                MPI_Bcast(&continue_simulation, 1, MPI_INT,
                          MPI_READER_WRITER, MPI_COMM_WORLD);
            }
            if (!continue_simulation) break;
        }
#endif

        start_time = MPI_Wtime(); // for timing
        // each rank should calculate the forces for its assigned bodies
#if NBODY_SPATIAL_ORDER
        std::fill(forces.begin() + my_start, forces.begin() + my_end, Force{});
        tree.target_order(bodies, my_start, my_end, target_order);
        for (int i : target_order) {
#else
        for (int i = my_start; i < my_end; i++) {
#endif
            if (BODY_NOT_IN_BOUNDS == bodies[i].mass) {
                // Only act on ACTIVE bodies.
                forces[i] = {};
                continue;
            }

            forces[i] = tree.get_forces_on_body(bodies[i]);
        }

        // assemble everyones calculated chunks of forces together
        if (!sequential) {
            MPI_Allgatherv(MPI_IN_PLACE, 0, mpi_force_type,
                           forces.data(), force_counts.data(), force_offsets.data(),
                           mpi_force_type, MPI_COMM_WORLD);
        }

        // every rank updates its copy of bodies identically
        for (std::size_t i = 0; i < bodies.size(); i++) {
            if (BODY_NOT_IN_BOUNDS == bodies[i].mass) {
                // Only act on ACTIVE bodies.
                continue;
            }

            tree.leapfrog_verlet_integration(
                bodies[i], forces[i], timestep);

            // Body has left the bounds. Goodbye buddy.
            if (!body_in_boundary(bodies[i])) {
                bodies[i].mass = BODY_NOT_IN_BOUNDS;
            }
        }

        end_time = MPI_Wtime(); // for timing
        accumulated_total_time += end_time - start_time; // for timing
    }

#if NBODY_VISUALIZATION
    if (visualization) {
        visualization->wait_until_closed(bodies);
    }
#endif

    if (MPI_READER_WRITER == my_rank) {
        write_result_to_output(bodies, output_file_name);
        std::cout << accumulated_total_time << std::endl;
    }

    // Clean up MPI stuff
    if (!sequential) {
        MPI_Type_free(&mpi_force_type);
        MPI_Type_free(&mpi_body_type);
    }
    MPI_Finalize();

    return 0;
}
