cmake_minimum_required(VERSION 3.10)
project(origami_robot LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# --------------------------
# Build type
# --------------------------
set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Build type" FORCE)
if(CMAKE_BUILD_TYPE STREQUAL "Release")
    message(STATUS "Release mode (O2)")
    add_compile_options(-O2 -march=native -fdiagnostics-color=always)
endif()

# --------------------------
# Sources
# --------------------------
file(GLOB_RECURSE SOURCES src/*.cpp)
add_executable(origami_robot ${SOURCES})

# --------------------------
# Dependencies
# --------------------------
find_package(OpenMP REQUIRED)
find_package(Eigen3 REQUIRED)

# MKL: auto-detect installed version
file(GLOB MKL_VERSION_DIR LIST_DIRECTORIES true "/opt/intel/oneapi/mkl/[0-9]*")
if(NOT MKL_VERSION_DIR)
    message(FATAL_ERROR "Intel MKL not found under /opt/intel/oneapi/mkl/")
endif()
list(GET MKL_VERSION_DIR 0 MKL_ROOT)
message(STATUS "Using MKL: ${MKL_ROOT}")

# --------------------------
# Include & Link
# --------------------------
target_include_directories(origami_robot PRIVATE
    ${PROJECT_SOURCE_DIR}/src
    ${PROJECT_SOURCE_DIR}/src/force
    ${MKL_ROOT}/include
)

target_link_directories(origami_robot PRIVATE
    ${MKL_ROOT}/lib
)

target_link_libraries(origami_robot PRIVATE
    OpenMP::OpenMP_CXX
    Eigen3::Eigen
    mkl_rt
    pthread
    dl
    glut
    GL
    GLU
)
