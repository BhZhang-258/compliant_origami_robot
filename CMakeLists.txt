cmake_minimum_required(VERSION 3.10)

project(origami_robot LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Export compile_commands.json (useful for VSCode / clangd)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# --------------------------
# Build type
# --------------------------
# 固定为稳定的 Release 版本（保守优化 O2）
set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Build type" FORCE)
if(CMAKE_BUILD_TYPE STREQUAL "Release")
    message(STATUS "Release mode (stable O2)")
    add_compile_options(
        -O2
        -march=native
        -fdiagnostics-color=always
    )
endif()

# Extra compile options
add_compile_options(-fdiagnostics-color=always)

# --------------------------
# Sources
# --------------------------
file(GLOB_RECURSE SOURCES
    src/*.cpp
)

add_executable(origami_robot ${SOURCES})

# --------------------------
# Dependencies
# --------------------------
find_package(OpenMP REQUIRED)
find_package(Eigen3 REQUIRED)

# --------------------------
# Include directories
# --------------------------
target_include_directories(origami_robot PRIVATE
    ${PROJECT_SOURCE_DIR}/src
    ${PROJECT_SOURCE_DIR}/src/force
    /opt/intel/oneapi/mkl/2025.2/include
)

# --------------------------
# Link libraries
# --------------------------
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