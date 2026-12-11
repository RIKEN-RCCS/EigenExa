# EigenExa::PentaSolver: C++ port of EigenExa's eigen_sx.
# Design decisions: doc/C++PORT.md.

cmake_minimum_required(VERSION 3.21)

project(EigenExaPenta
    VERSION 1.0.0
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
    "Use the Fortran reference EigenExa (built with autotools from ../src) for the comparisons in the tests and benchmarks" ON)

set(EIGENEXA_REFERENCE_PREFIX "${PROJECT_SOURCE_DIR}/.." CACHE PATH
    "Install prefix of the Fortran reference (contains lib/libEigenExa.a and include/*.mod)")

set(EIGENEXA_TEST_NPROCS "1;2;4" CACHE STRING
    "Numbers of MPI processes each MPI test is run with")

# MKL's conditional numerical reproducibility in the tests. Without it, MKL
# may take other code paths for the same call depending on the alignment of
# the arrays and its version; the port and the reference pass arrays at
# different addresses, so the bit-for-bit comparisons with the reference
# then fail by rounding-level differences (found with oneAPI 2026.2: the
# whole-solver comparison and the D&C's lockstep test on 20 processes;
# optimisation.md, section 5.1). Set for the CTest runs only: the library and
# the benchmarks run as configured by the user's environment. Other BLAS
# libraries ignore the variable; empty: not set.
set(EIGENEXA_TEST_MKL_CBWR COMPATIBLE CACHE STRING
    "Value of MKL_CBWR in the environment of every CTest test (empty: not set)")

#[[
eigenexa_set_test_environment()

Adds MKL_CBWR=${EIGENEXA_TEST_MKL_CBWR} to the environment of every test
registered so far in the calling directory. Call it at the end of each
CMakeLists.txt that registers tests (set_tests_properties(... ENVIRONMENT)
after it would replace the variable).
]]
function(eigenexa_set_test_environment)
    if(NOT EIGENEXA_TEST_MKL_CBWR STREQUAL "")
        get_property(_tests DIRECTORY PROPERTY TESTS)
        if(_tests)
            set_property(TEST ${_tests} APPEND PROPERTY ENVIRONMENT "MKL_CBWR=${EIGENEXA_TEST_MKL_CBWR}")
        endif()
    endif()
endfunction()

option(EIGENEXA_LARGE_TESTS
    "Also run tests with messages above 2^31 elements (about 2.2 GB per process)" OFF)

option(EIGENEXA_PYTHON_TESTS
    "Build the tests that compare with Python/numpy (requires Python 3 with numpy)" ON)

# Contraction of a * b + c to fused multiply-add (D18): AUTO = off with the
# reference (bit-for-bit comparisons), on without it (release builds).
set(EIGENEXA_FP_CONTRACT AUTO CACHE STRING
    "Let the compiler fuse a * b + c into FMA within an expression: AUTO (OFF with EIGENEXA_WITH_REFERENCE, else ON), ON, OFF")
set_property(CACHE EIGENEXA_FP_CONTRACT PROPERTY STRINGS AUTO ON OFF)

# Target architecture of the library's own C++ code (optimisation.md, C1;
# doc/C++PORT.md, D18 item 3): NONE = the compiler's default (on x86-64 the
# baseline: SSE2, no FMA), NATIVE = the build host (-march=native), or any
# -march value, e.g. x86-64-v3 (AVX2 and FMA) or x86-64-v4 (AVX-512: both
# cluster queues and the workstation). Only with a target that has FMA does
# EIGENEXA_FP_CONTRACT=ON fuse, and does std::fma (double-double, B&II) run as
# one instruction instead of a library call.
set(EIGENEXA_ARCH NONE CACHE STRING
    "Target architecture of the library's C++ code: NONE (compiler default), NATIVE (-march=native), or a -march value such as x86-64-v3 or x86-64-v4")

# Variant of the reduction's matrix-vector kernel (D20): the reference's
# Intel variant (compiled by ifort and ifx) or its generic one (gfortran and
# others). AUTO = the one the reference was compiled with (by the Fortran
# compiler CMake uses for it), INTEL without the reference.
set(EIGENEXA_REDUCTION_KERNEL AUTO CACHE STRING
    "Variant of the reduction's matrix-vector kernel: AUTO (that of the reference's Fortran compiler, INTEL without the reference), INTEL, GENERIC")
set_property(CACHE EIGENEXA_REDUCTION_KERNEL PROPERTY STRINGS AUTO INTEL GENERIC)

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

# Open MPI's mpiexec refuses to start more processes than there are cores
# unless told to oversubscribe; some tests need up to 20 processes. Other MPI
# libraries oversubscribe by default and would reject the flag.
if(MPI_CXX_LIBRARY_VERSION_STRING MATCHES "Open MPI")
    set(_eigenexa_open_mpi ON)
else()
    set(_eigenexa_open_mpi OFF)
endif()
option(EIGENEXA_TEST_OVERSUBSCRIBE
    "Pass --oversubscribe to mpiexec in the tests (default: ON with Open MPI)" ${_eigenexa_open_mpi})
find_package(OpenMP REQUIRED COMPONENTS CXX)
include(EigenExaMath)        # defines EigenExa::Math

# MPI-4 large-count functions (MPI_Bcast_c, ...)? Used by src/MPI.cpp when
# available; otherwise large messages are split into chunks (D6).
include(CheckCXXSourceCompiles)
set(CMAKE_REQUIRED_LIBRARIES MPI::MPI_CXX)
check_cxx_source_compiles("
#include <mpi.h>
int main()
{
    double x = 0;
    MPI_Count n = 1;
    MPI_Request r;
    MPI_Bcast_c(&x, n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Allreduce_c(MPI_IN_PLACE, &x, n, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Send_c(&x, n, MPI_DOUBLE, 0, 0, MPI_COMM_WORLD);
    MPI_Recv_c(&x, n, MPI_DOUBLE, 0, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    MPI_Isend_c(&x, n, MPI_DOUBLE, 0, 0, MPI_COMM_WORLD, &r);
    MPI_Irecv_c(&x, n, MPI_DOUBLE, 0, 0, MPI_COMM_WORLD, &r);
    MPI_Allgather_c(&x, n, MPI_DOUBLE, &x, n, MPI_DOUBLE, MPI_COMM_WORLD);
    MPI_Aint d = 0;
    MPI_Allgatherv_c(&x, n, MPI_DOUBLE, &x, &n, &d, MPI_DOUBLE, MPI_COMM_WORLD);
    MPI_Alltoallv_c(&x, &n, &d, MPI_DOUBLE, &x, &n, &d, MPI_DOUBLE, MPI_COMM_WORLD);
    return 0;
}" EIGENEXA_HAVE_MPI_LARGE_COUNT)
unset(CMAKE_REQUIRED_LIBRARIES)
if(NOT EIGENEXA_HAVE_MPI_LARGE_COUNT)
    set(EIGENEXA_HAVE_MPI_LARGE_COUNT OFF)
endif()

# The Fortran reference, for the tests' and benchmarks' comparisons (the
# library itself has no Fortran since step 5.9).
if(EIGENEXA_WITH_REFERENCE)
    include(EigenExaReference)   # defines EigenExa::FortranReference
endif()

# The kernel variant (D20). The reference's eigen_prd_t2.F chooses it with
# __INTEL_COMPILER, which ifort and ifx define (ifx: CMake's IntelLLVM).
string(TOUPPER "${EIGENEXA_REDUCTION_KERNEL}" _eigenexa_reduction_kernel)
if(_eigenexa_reduction_kernel STREQUAL "AUTO")
    if(EIGENEXA_WITH_REFERENCE AND NOT CMAKE_Fortran_COMPILER_ID MATCHES "^Intel")
        set(_eigenexa_reduction_kernel GENERIC)
    else()
        set(_eigenexa_reduction_kernel INTEL)
    endif()
elseif(NOT _eigenexa_reduction_kernel MATCHES "^(INTEL|GENERIC)$")
    message(FATAL_ERROR
        "EIGENEXA_REDUCTION_KERNEL must be AUTO, INTEL or GENERIC (got '${EIGENEXA_REDUCTION_KERNEL}').")
endif()
if(EIGENEXA_WITH_REFERENCE AND CMAKE_Fortran_COMPILER_ID MATCHES "^(Fujitsu|XL|XLClang|NEC)$")
    message(WARNING "The reference compiled by ${CMAKE_Fortran_COMPILER_ID} uses a kernel variant that is not "
                    "ported (D20): the reduction is not bit for bit equal to it.")
endif()
if(_eigenexa_reduction_kernel STREQUAL "INTEL")
    set(EIGENEXA_REDUCTION_KERNEL_INTEL ON)
else()
    set(EIGENEXA_REDUCTION_KERNEL_INTEL OFF)
endif()

# ---------------------------------------------------------------------------
# Floating-point model (doc/C++PORT.md, D18)
# ---------------------------------------------------------------------------

# Never reassociate and never assume that there are no NaNs or infinities
# (icpx's default -fp-model=fast does both; GCC and Clang do neither without
# -ffast-math). Contraction to FMA is allowed within one expression only
# (-ffp-contract=on, as the C++ standard permits) or not at all (off, for
# bit-for-bit comparisons with the reference, whose own code is never
# contracted). On x86-64 the compiler emits FMA only for targets that have it
# (e.g. -march=native or -xHost in CMAKE_CXX_FLAGS). GCC before 14 treats
# "on" as "off" for C++. Set for this directory tree only, so the flags do not
# reach programs that use the library.
string(TOUPPER "${EIGENEXA_FP_CONTRACT}" _eigenexa_fp_contract)
if(_eigenexa_fp_contract STREQUAL "AUTO")
    if(EIGENEXA_WITH_REFERENCE)
        set(EIGENEXA_FP_CONTRACT_ENABLED OFF)
    else()
        set(EIGENEXA_FP_CONTRACT_ENABLED ON)
    endif()
elseif(_eigenexa_fp_contract STREQUAL "ON")
    set(EIGENEXA_FP_CONTRACT_ENABLED ON)
elseif(_eigenexa_fp_contract STREQUAL "OFF")
    set(EIGENEXA_FP_CONTRACT_ENABLED OFF)
else()
    message(FATAL_ERROR "EIGENEXA_FP_CONTRACT must be AUTO, ON or OFF (got '${EIGENEXA_FP_CONTRACT}').")
endif()
# icpx: -fp-model=precise (no reassociation, NaNs and infinities honoured)
# implies contraction "on"; an -ffp-contract=off after it switches only the
# contraction off, which icpx reports as overriding the model
# (-Woverriding-option). That override is intended, so the warning is
# silenced in that case only.
if(EIGENEXA_FP_CONTRACT_ENABLED)
    set(_eigenexa_contract_flags "-ffp-contract=on")
    set(_eigenexa_intel_flags "-fp-model=precise")
else()
    set(_eigenexa_contract_flags "-ffp-contract=off")
    set(_eigenexa_intel_flags "-fp-model=precise;-ffp-contract=off;-Wno-overriding-option")
endif()
add_compile_options(
    "$<$<COMPILE_LANG_AND_ID:CXX,IntelLLVM>:${_eigenexa_intel_flags}>"
    "$<$<COMPILE_LANG_AND_ID:CXX,GNU,Clang,AppleClang>:${_eigenexa_contract_flags}>")

# Target architecture (EIGENEXA_ARCH; optimisation.md, C1): -march for every
# compiler (GCC, Clang, AppleClang and icpx accept it; Intel's -x options are
# not used, since their code refuses to run on AMD processors). C++ only, for
# this directory tree only, like the floating-point flags: the Fortran
# reference keeps its own flags, and programs that use the library their own.
# Every node of a run must execute the same instructions (one binary on one
# kind of node), so that all processes compute the same bits (5.1, P7).
string(TOUPPER "${EIGENEXA_ARCH}" _eigenexa_arch)
if(_eigenexa_arch STREQUAL "NONE" OR _eigenexa_arch STREQUAL "")
    set(EIGENEXA_ARCH_FLAG "")
    set(EIGENEXA_ARCH_NAME "none")
else()
    if(_eigenexa_arch STREQUAL "NATIVE")
        set(EIGENEXA_ARCH_NAME "native")
    else()
        set(EIGENEXA_ARCH_NAME "${EIGENEXA_ARCH}")
    endif()
    set(EIGENEXA_ARCH_FLAG "-march=${EIGENEXA_ARCH_NAME}")
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag("${EIGENEXA_ARCH_FLAG}" EIGENEXA_ARCH_FLAG_ACCEPTED_${EIGENEXA_ARCH_NAME})
    if(NOT EIGENEXA_ARCH_FLAG_ACCEPTED_${EIGENEXA_ARCH_NAME})
        message(FATAL_ERROR "EIGENEXA_ARCH=${EIGENEXA_ARCH}: the C++ compiler does not accept ${EIGENEXA_ARCH_FLAG}.")
    endif()
    add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:${EIGENEXA_ARCH_FLAG}>")
endif()

# ---------------------------------------------------------------------------
# Library
# ---------------------------------------------------------------------------

configure_file(include/EigenExa/Config.hpp.in
               "${PROJECT_BINARY_DIR}/include/EigenExa/Config.hpp" @ONLY)

add_library(EigenExaPenta
    src/BackTransformation.cpp
    src/BlockCyclic.cpp
    src/CachePadding.cpp
    src/DivideAndConquer.cpp
    src/IntegerWidth.cpp
    src/BisectAndInvIter.cpp
    src/LocalLayout.cpp
    src/Log.cpp
    src/MPI.cpp
    src/PentaSolver.cpp
    src/PentadiagonalReduction.cpp
    src/ProcessGrid.cpp
    src/Scaling.cpp
    src/TreeReduction.cpp
    src/VectorRedistribution.cpp
    src/Version.cpp)
add_library(EigenExa::PentaSolver ALIAS EigenExaPenta)

target_include_directories(EigenExaPenta PUBLIC
    "$<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>"
    "$<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/include>")
target_link_libraries(EigenExaPenta PUBLIC
    MPI::MPI_CXX
    OpenMP::OpenMP_CXX
    EigenExa::Math)
# Keep the deprecated MPI C++ bindings (a global namespace MPI, removed from the
# standard in MPI-3) out of mpi.h: they would clash with EigenExa::MPI after
# `using namespace EigenExa;` (MPICH, Intel MPI, some Open MPI builds).
target_compile_definitions(EigenExaPenta PUBLIC MPICH_SKIP_MPICXX OMPI_SKIP_MPICXX)

# ---------------------------------------------------------------------------
# Install (step 7.1): the static library and the public headers, with the
# generated Config.hpp. Programs link it with a plain command line (README,
# section 4); no CMake package configuration for now.
# ---------------------------------------------------------------------------

include(GNUInstallDirs)
install(TARGETS EigenExaPenta ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
                              LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}")
set(EIGENEXA_PUBLIC_HEADERS
    "${PROJECT_SOURCE_DIR}/include/EigenExa/LocalLayout.hpp"
    "${PROJECT_SOURCE_DIR}/include/EigenExa/Log.hpp"
    "${PROJECT_SOURCE_DIR}/include/EigenExa/PentaSolver.hpp"
    "${PROJECT_SOURCE_DIR}/include/EigenExa/Types.hpp"
    "${PROJECT_SOURCE_DIR}/include/EigenExa/Version.hpp"
    "${PROJECT_BINARY_DIR}/include/EigenExa/Config.hpp")
install(FILES ${EIGENEXA_PUBLIC_HEADERS} DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/EigenExa")

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

include(CTest)
if(BUILD_TESTING)
    if(EIGENEXA_PYTHON_TESTS)
        include(EigenExaPython)      # Python 3 with numpy
    endif()
    add_subdirectory(tests)
    add_subdirectory(benchmarks)
endif()
add_subdirectory(examples)    # built in every build (step 7.2)

message(STATUS "EigenExa: math backend    = ${EIGENEXA_MATH_BACKEND}")
message(STATUS "EigenExa: ILP64           = ${EIGENEXA_ILP64}")
message(STATUS "EigenExa: architecture    = ${EIGENEXA_ARCH_NAME} (EIGENEXA_ARCH=${EIGENEXA_ARCH})")
message(STATUS "EigenExa: FMA contraction = ${EIGENEXA_FP_CONTRACT_ENABLED} (EIGENEXA_FP_CONTRACT=${EIGENEXA_FP_CONTRACT})")
message(STATUS "EigenExa: matvec kernel   = ${_eigenexa_reduction_kernel} (EIGENEXA_REDUCTION_KERNEL=${EIGENEXA_REDUCTION_KERNEL})")
message(STATUS "EigenExa: with reference  = ${EIGENEXA_WITH_REFERENCE}")
message(STATUS "EigenExa: test processes  = ${EIGENEXA_TEST_NPROCS} (oversubscribe: ${EIGENEXA_TEST_OVERSUBSCRIBE})")
message(STATUS "EigenExa: Python tests    = ${EIGENEXA_PYTHON_TESTS}")
message(STATUS "EigenExa: MPI large count = ${EIGENEXA_HAVE_MPI_LARGE_COUNT}")
message(STATUS "EigenExa: large tests     = ${EIGENEXA_LARGE_TESTS}")
message(STATUS "EigenExa: install prefix  = ${CMAKE_INSTALL_PREFIX}")
