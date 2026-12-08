# Barnes Hut N-Body Simulation w/ MPI

This repo includes the implementation of N-Body simulation that runs in O(n * log(n)) runtime thanks to the Barnes-Hut implementation. It is also parallelized with MPI.

Launching with `mpiexec -n 1` automatically runs the simulation sequentially.

On macOS, the N-Body simulation can be visualized with the -V flag. Note, the visualization library interprets each body as a part of a "galaxy" - this was to add different colors to a specific dataset that showed two galaxies colliding.

The Makefile detects the operating system automatically. Linux/Codio builds
exclude visualization and require no `pkg-config`, GLFW, GLEW, GLM, or OpenGL.
Omit `-V` on Linux. macOS builds retain the graphics dependencies.
After updating the source or moving between platforms, run `make clean` then `make`.

Build with `make`. In order to run with both optimizations turned on, pass the following defines in to the binary invocation:
`-DNBODY_FAST_FORCE=1 -DNBODY_SPATIAL_ORDER=1`

Example to run with multiple MPI nodes:
`mpiexec -n 8 ./bin/nbody -i input/colliding-galaxies-6000.txt -o output/nb-galaxy-output.txt -s 5000 -t 0.5 -d 0.001 -V`
