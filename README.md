# Origami Robot Simulation

This project implements a simulation framework based on discrete differential geometry for robots inspired by origami.
It includes a magnet crawl example . The code is written in C++ and uses `CMake` for building.


## Dependencies

The project relies on the following libraries:

- Eigen3  – Linear algebra
- OpenMP – Multi-threading
- Intel MKL (optional, for optimized math routines)
- OpenGL (`GL`, `GLU`, `glut`) – Visualization

## Build Instructions

  **Create build directory (if not already existing):**
   
   mkdir build
   cd build
   cmake ..
   make 

## Run the Simulation

After building, you can run the simulation from the build/ directory:
  ./origami_robot ../example

Or from the root directory:
  ./build/origami_robot ../example

## Examples
The /example folder contains  inputs and configurations for a compliant magent crawl robot .

## FEM Scripts
The Python scripts located in /FEM_scripts are the Abaqus scripts used for benchmarking.
