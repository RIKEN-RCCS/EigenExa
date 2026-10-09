# Defines the interface target EigenExa::Math: BLAS + LAPACK + ScaLAPACK + BLACS.
#
# EIGENEXA_MATH_BACKEND = MKL
#     Uses oneMKL's own CMake configuration (MKLConfig.cmake). The BLACS
#     flavour is chosen from the MPI library found by FindMPI, unless MKL_MPI
#     is set explicitly. Threading follows MKLConfig's default (intel_thread)
#     unless MKL_THREADING is set (e.g. gnu_thread for GCC builds).
#
# EIGENEXA_MATH_BACKEND = Generic
#     FindBLAS / FindLAPACK and a ScaLAPACK library found by name, or given
#     explicitly as EIGENEXA_SCALAPACK_LIBRARY. On macOS the default vendor is
#     OpenBLAS (Homebrew), not Accelerate: the Fortran reference needs LAPACKE,
#     which Accelerate does not provide, and Accelerate's legacy Fortran
#     interface returns REAL functions as double (f2c convention), which
#     gfortran-compiled code does not expect. Pass -DBLA_VENDOR=... to override.

add_library(EigenExa_Math INTERFACE)
add_library(EigenExa::Math ALIAS EigenExa_Math)

if(EIGENEXA_MATH_BACKEND STREQUAL "MKL")

    if(EIGENEXA_ILP64)
        set(MKL_INTERFACE ilp64)
    else()
        set(MKL_INTERFACE lp64)
    endif()

    if(NOT DEFINED MKL_MPI)
        if(MPI_CXX_LIBRARY_VERSION_STRING MATCHES "Open MPI")
            set(MKL_MPI openmpi)
        elseif(MPI_CXX_LIBRARY_VERSION_STRING MATCHES "Intel")
            set(MKL_MPI intelmpi)
        else()
            set(MKL_MPI mpich)
        endif()
    endif()

    set(ENABLE_BLACS ON)
    set(ENABLE_SCALAPACK ON)
    # We do not use oneMKL's SYCL (GPU) interfaces. With ICPX, MKLConfig would
    # otherwise detect a SYCL compiler and require SYCL libraries (e.g.
    # mkl_sycl_distributed_dft) that need not be installed. A normal variable
    # overrides MKLConfig's cache entry (policy CMP0126, CMake >= 3.21).
    set(ENABLE_SYCL_COMPILER OFF)
    find_package(MKL CONFIG REQUIRED)

    target_link_libraries(EigenExa_Math INTERFACE MKL::MKL_SCALAPACK)
    # MKL's BLACS library comes last on the link line and needs symbols of
    # mkl_core. Linkers that drop shared libraries not needed so far
    # (--as-needed, the default on Ubuntu) may drop mkl_core before, when the
    # program itself calls no MKL routine but BLACS (Intel's link line
    # advisor adds --no-as-needed for this reason).
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        target_link_options(EigenExa_Math INTERFACE "LINKER:--no-as-needed")
    endif()
    message(STATUS "EigenExa: MKL interface = ${MKL_INTERFACE}, BLACS for ${MKL_MPI}")

elseif(EIGENEXA_MATH_BACKEND STREQUAL "Generic")

    if(APPLE AND NOT DEFINED BLA_VENDOR)
        set(BLA_VENDOR OpenBLAS)
    endif()
    find_package(BLAS REQUIRED)
    find_package(LAPACK REQUIRED)

    find_library(EIGENEXA_SCALAPACK_LIBRARY
        NAMES scalapack scalapack-openmpi scalapack-mpich scalapack-apple
        DOC "ScaLAPACK library (built for the same MPI as this project)"
        REQUIRED)

    target_link_libraries(EigenExa_Math INTERFACE
        ${EIGENEXA_SCALAPACK_LIBRARY}
        LAPACK::LAPACK
        BLAS::BLAS)
    message(STATUS "EigenExa: ScaLAPACK = ${EIGENEXA_SCALAPACK_LIBRARY}")

else()
    message(FATAL_ERROR "Unknown EIGENEXA_MATH_BACKEND '${EIGENEXA_MATH_BACKEND}' (expected MKL or Generic).")
endif()

target_link_libraries(EigenExa_Math INTERFACE MPI::MPI_CXX)
