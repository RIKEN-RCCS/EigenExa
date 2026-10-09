# EigenExa::PentaSolver: C++ port of EigenExa's eigen_sx.
# Design decisions: doc/C++PORT.md.

cmake_minimum_required(VERSION 3.21)

project(EigenExaPenta
    VERSION 0.1.0
    DESCRIPTION "Distributed dense symmetric eigensolver via pentadiagonal reduction"
    LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|IntelLLVM")
    add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:-Wall;-Wextra;-Wpedantic>")
endif()

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake")

# ---------------------------------------------------------------------------
# Options
# ---------------------------------------------------------------------------

if(DEFINED ENV{MKLROOT})
    set(_eigenexa_default_backend MKL)
else()
    set(_eigenexa_default_backend Generic)
endif()
set(EIGENEXA_MATH_BACKEND ${_eigenexa_default_backend} CACHE STRING
    "Provider of BLAS/LAPACK/ScaLAPACK: MKL (oneMKL CMake config) or Generic (FindBLAS/FindLAPACK + a ScaLAPACK library)")
set_property(CACHE EIGENEXA_MATH_BACKEND PROPERTY STRINGS MKL Generic)

option(EIGENEXA_ILP64
    "Link BLAS/LAPACK/ScaLAPACK with 64-bit integers (ILP64). MKL backend only." OFF)

option(EIGENEXA_WITH_REFERENCE
    "Link the tests against the Fortran reference EigenExa (built with autotools from ../src)" ON)

set(EIGENEXA_REFERENCE_PREFIX "${PROJECT_SOURCE_DIR}/.." CACHE PATH
    "Install prefix of the Fortran reference (contains lib/libEigenExa.a and include/*.mod)")

set(EIGENEXA_TEST_NPROCS "1;2;4" CACHE STRING
    "Numbers of MPI processes each MPI test is run with")

option(EIGENEXA_PYTHON_TESTS
    "Build the tests that compare with Python/numpy (requires Python 3 with numpy)" ON)

if(EIGENEXA_ILP64 AND NOT EIGENEXA_MATH_BACKEND STREQUAL "MKL")
    message(FATAL_ERROR "EIGENEXA_ILP64=ON requires EIGENEXA_MATH_BACKEND=MKL.")
endif()

if(EIGENEXA_ILP64 AND EIGENEXA_WITH_REFERENCE)
    message(FATAL_ERROR
        "The Fortran reference uses 32-bit (LP64) BLAS/LAPACK/ScaLAPACK, which cannot be "
        "linked into the same executable as their ILP64 variants. "
        "Configure with -DEIGENEXA_WITH_REFERENCE=OFF for ILP64 builds.")
endif()

# ---------------------------------------------------------------------------
# Dependencies
# ---------------------------------------------------------------------------

# Needed to tell Intel MPI / Open MPI / MPICH apart (MKL's BLACS must match).
set(MPI_DETERMINE_LIBRARY_VERSION ON)
find_package(MPI REQUIRED COMPONENTS CXX)
find_package(OpenMP REQUIRED COMPONENTS CXX)
include(EigenExaMath)        # defines EigenExa::Math

# ---------------------------------------------------------------------------
# Library
# ---------------------------------------------------------------------------

configure_file(include/EigenExa/Config.hpp.in
               "${PROJECT_BINARY_DIR}/include/EigenExa/Config.hpp" @ONLY)

add_library(EigenExaPenta
    src/CachePadding.cpp
    src/LocalLayout.cpp
    src/Log.cpp
    src/ProcessGrid.cpp
    src/Version.cpp)
add_library(EigenExa::PentaSolver ALIAS EigenExaPenta)

target_include_directories(EigenExaPenta PUBLIC
    "$<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>"
    "$<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/include>")
target_link_libraries(EigenExaPenta PUBLIC
    MPI::MPI_CXX
    OpenMP::OpenMP_CXX
    EigenExa::Math)

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

include(CTest)
if(BUILD_TESTING)
    if(EIGENEXA_WITH_REFERENCE)
        include(EigenExaReference)   # defines EigenExa::FortranReference
    endif()
    if(EIGENEXA_PYTHON_TESTS)
        include(EigenExaPython)      # Python 3 with numpy
    endif()
    add_subdirectory(tests)
    add_subdirectory(benchmarks)
endif()

message(STATUS "EigenExa: math backend    = ${EIGENEXA_MATH_BACKEND}")
message(STATUS "EigenExa: ILP64           = ${EIGENEXA_ILP64}")
message(STATUS "EigenExa: with reference  = ${EIGENEXA_WITH_REFERENCE}")
message(STATUS "EigenExa: test processes  = ${EIGENEXA_TEST_NPROCS}")
message(STATUS "EigenExa: Python tests    = ${EIGENEXA_PYTHON_TESTS}")
