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

add_library(EigenExa::FortranReference UNKNOWN IMPORTED)
set_target_properties(EigenExa::FortranReference PROPERTIES
    IMPORTED_LOCATION "${EIGENEXA_REFERENCE_LIBRARY}"
    INTERFACE_LINK_LIBRARIES
        "${EIGENEXA_REFERENCE_EXTRA_LIBRARIES};EigenExa::Math;MPI::MPI_Fortran;OpenMP::OpenMP_CXX")

set(EIGENEXA_REFERENCE_MODULE_DIR "${_ref_mod_dir}")
message(STATUS "EigenExa: reference = ${EIGENEXA_REFERENCE_LIBRARY}")
