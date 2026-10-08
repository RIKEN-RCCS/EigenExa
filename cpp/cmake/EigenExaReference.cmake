# Imports the Fortran reference EigenExa (built and installed by autotools
# from ../src, see cpp/README.md) as the target EigenExa::FortranReference.
#
# Only tests and benchmarks link it. It is used for A/B comparison of results
# and performance while the port proceeds (doc/C++PORT.md, section 3).

enable_language(Fortran)
find_package(MPI REQUIRED COMPONENTS Fortran)

set(_ref_lib_dir "${EIGENEXA_REFERENCE_PREFIX}/lib")
set(_ref_mod_dir "${EIGENEXA_REFERENCE_PREFIX}/include")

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
# not; then tests/reference/ReferenceLapackAliases.f90 provides them.
include(CheckFunctionExists)
set(CMAKE_REQUIRED_LIBRARIES ${LAPACK_LIBRARIES})
if(EIGENEXA_MATH_BACKEND STREQUAL "MKL")
    set(EIGENEXA_LAPACK_HAS_C_DLANST TRUE)
else()
    check_function_exists(dlanst EIGENEXA_LAPACK_HAS_C_DLANST)
endif()
unset(CMAKE_REQUIRED_LIBRARIES)
if(EIGENEXA_LAPACK_HAS_C_DLANST)
    set(EIGENEXA_REFERENCE_NEEDS_LAPACK_ALIASES FALSE)
else()
    set(EIGENEXA_REFERENCE_NEEDS_LAPACK_ALIASES TRUE)
endif()

add_library(EigenExa::FortranReference UNKNOWN IMPORTED)
set_target_properties(EigenExa::FortranReference PROPERTIES
    IMPORTED_LOCATION "${EIGENEXA_REFERENCE_LIBRARY}"
    INTERFACE_LINK_LIBRARIES
        "${EIGENEXA_REFERENCE_EXTRA_LIBRARIES};${_ref_lapacke};EigenExa::Math;MPI::MPI_Fortran;OpenMP::OpenMP_CXX")

set(EIGENEXA_REFERENCE_MODULE_DIR "${_ref_mod_dir}")
message(STATUS "EigenExa: reference = ${EIGENEXA_REFERENCE_LIBRARY}")
