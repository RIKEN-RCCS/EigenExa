# Imports the Fortran reference EigenExa (built and installed by autotools
# from ../src, see cpp/README.md) as the target EigenExa::FortranReference.
#
# Two uses while the port proceeds:
#  - the library calls the stages that are not ported yet through
#    src/fortran/FortranStages.f90 (doc/C++PORT.md, D14);
#  - tests and benchmarks compare results and performance with it (section 3).

enable_language(Fortran)
find_package(MPI REQUIRED COMPONENTS Fortran)

set(_ref_lib_dir "${EIGENEXA_REFERENCE_PREFIX}/lib")
set(_ref_mod_dir "${EIGENEXA_REFERENCE_PREFIX}/include")

# `make install` installs only the module files of the public interface
# (eigen_libs_mod, ...). The stage modules (eigen_scaling_mod, eigen_prd_mod,
# dcx_mod), used by the library's bridge to the Fortran stages and by the
# tests' wrappers around the reference, stay in its build directory.
set(EIGENEXA_REFERENCE_BUILD_DIR "${PROJECT_SOURCE_DIR}/../src" CACHE PATH
    "Build directory of the Fortran reference (contains the stage modules eigen_prd_mod.mod etc.)")

find_library(EIGENEXA_REFERENCE_LIBRARY
    NAMES libEigenExa.a EigenExa
    PATHS "${_ref_lib_dir}"
    NO_DEFAULT_PATH)

if(NOT EIGENEXA_REFERENCE_LIBRARY OR NOT EXISTS "${_ref_mod_dir}/eigen_libs_mod.mod")
    message(FATAL_ERROR
        "Fortran reference EigenExa not found in '${EIGENEXA_REFERENCE_PREFIX}' "
        "(expected lib/libEigenExa.a and include/eigen_libs_mod.mod). "
        "Build it first: ./bootstrap && ./configure && make && make install "
        "in the repository root, or set EIGENEXA_REFERENCE_PREFIX, "
        "or configure with -DEIGENEXA_WITH_REFERENCE=OFF.")
endif()
foreach(_mod IN ITEMS eigen_scaling_mod eigen_prd_mod dcx_mod)
    if(NOT EXISTS "${EIGENEXA_REFERENCE_BUILD_DIR}/${_mod}.mod")
        message(FATAL_ERROR
            "Module file ${_mod}.mod of the Fortran reference not found in "
            "'${EIGENEXA_REFERENCE_BUILD_DIR}'. Build the reference first (make -C src), "
            "or set EIGENEXA_REFERENCE_BUILD_DIR to its build directory.")
    endif()
endforeach()

set(EIGENEXA_REFERENCE_EXTRA_LIBRARIES "" CACHE STRING
    "Additional libraries the reference needs on this platform (rarely needed)")

# Unless built with MKL, the reference's C++ part (src/blas.hpp) calls LAPACKE
# functions. Some LAPACK builds include LAPACKE (Homebrew OpenBLAS), others do
# not (Debian/Ubuntu OpenBLAS); then the separate liblapacke is added.
set(_ref_lapacke "")
if(EIGENEXA_MATH_BACKEND STREQUAL "Generic")
    include(CheckFunctionExists)
    set(CMAKE_REQUIRED_LIBRARIES ${LAPACK_LIBRARIES})
    check_function_exists(LAPACKE_dstedc_work EIGENEXA_LAPACK_HAS_LAPACKE)
    unset(CMAKE_REQUIRED_LIBRARIES)
    if(NOT EIGENEXA_LAPACK_HAS_LAPACKE)
        find_library(EIGENEXA_LAPACKE_LIBRARY NAMES lapacke
            DOC "LAPACKE library (needed by the Fortran reference)")
        if(NOT EIGENEXA_LAPACKE_LIBRARY)
            message(FATAL_ERROR
                "The Fortran reference needs LAPACKE, which the LAPACK found "
                "(${LAPACK_LIBRARIES}) does not contain, and no liblapacke was found. "
                "Set EIGENEXA_LAPACKE_LIBRARY or use a LAPACK that includes LAPACKE.")
        endif()
        set(_ref_lapacke "${EIGENEXA_LAPACKE_LIBRARY}")
    endif()
endif()

# The reference's C++ part also calls LAPACK's DLANST/SLANST by the C names
# `dlanst`/`slanst` (no trailing underscore). MKL exports these, OpenBLAS does
# not; then src/fortran/ReferenceLapackAliases.f90 provides them, in a small
# static library that is linked right after the reference (so the link order
# is always right, whoever links the reference).
include(CheckFunctionExists)
set(CMAKE_REQUIRED_LIBRARIES ${LAPACK_LIBRARIES})
if(EIGENEXA_MATH_BACKEND STREQUAL "MKL")
    set(EIGENEXA_LAPACK_HAS_C_DLANST TRUE)
else()
    check_function_exists(dlanst EIGENEXA_LAPACK_HAS_C_DLANST)
endif()
unset(CMAKE_REQUIRED_LIBRARIES)
set(_ref_aliases "")
if(NOT EIGENEXA_LAPACK_HAS_C_DLANST)
    add_library(eigenexa_reference_lapack_aliases STATIC
        "${PROJECT_SOURCE_DIR}/src/fortran/ReferenceLapackAliases.f90")
    set_target_properties(eigenexa_reference_lapack_aliases PROPERTIES
        Fortran_MODULE_DIRECTORY "${PROJECT_BINARY_DIR}/fortran-modules/aliases")
    target_link_libraries(eigenexa_reference_lapack_aliases PRIVATE EigenExa::Math)
    set(_ref_aliases eigenexa_reference_lapack_aliases)
endif()

add_library(EigenExa::FortranReference UNKNOWN IMPORTED)
set_target_properties(EigenExa::FortranReference PROPERTIES
    IMPORTED_LOCATION "${EIGENEXA_REFERENCE_LIBRARY}"
    INTERFACE_LINK_LIBRARIES
        "${_ref_aliases};${EIGENEXA_REFERENCE_EXTRA_LIBRARIES};${_ref_lapacke};EigenExa::Math;MPI::MPI_Fortran;OpenMP::OpenMP_CXX")

set(EIGENEXA_REFERENCE_MODULE_DIR "${_ref_mod_dir}")
message(STATUS "EigenExa: reference = ${EIGENEXA_REFERENCE_LIBRARY}")
