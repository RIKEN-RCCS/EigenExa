# Tests are plain executables that return 0 on success (doc/C++PORT.md, D10).
# MPI tests are registered once per entry of EIGENEXA_TEST_NPROCS.

#[[
eigenexa_add_mpi_test(<name> <target>)

Registers <target> as the CTest tests <name>.np<p> for every p in
EIGENEXA_TEST_NPROCS, launched through mpiexec. Each process runs with one
OpenMP thread unless the environment of the test is changed.
]]
# Open MPI: allow more processes than cores (EIGENEXA_TEST_OVERSUBSCRIBE);
# extends MPIEXEC_PREFLAGS for the tests of this directory only.
if(EIGENEXA_TEST_OVERSUBSCRIBE)
    list(APPEND MPIEXEC_PREFLAGS --oversubscribe)
endif()

function(eigenexa_add_mpi_test name target)
    foreach(np IN LISTS EIGENEXA_TEST_NPROCS)
        add_test(NAME ${name}.np${np}
                 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np}
                         ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${target}> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(${name}.np${np} PROPERTIES
            PROCESSORS ${np}
            ENVIRONMENT "OMP_NUM_THREADS=1"
            TIMEOUT 300)
    endforeach()
endfunction()

# --- Test support, used by every test and benchmark: pass/fail bookkeeping
# (support/Checks.hpp), deterministic test matrices (support/TestMatrix.hpp),
# matrices with known eigenvalues (support/KnownSpectrum.hpp), pentadiagonal
# test matrices (support/TestBands.hpp),
# accuracy measures (support/Verification.hpp), command lines and raw files
# (support/CommandLine.hpp, support/RawFile.hpp), where the reference sums by
# hand (support/ReferenceSums.hpp), digests of results (support/Digest.hpp),
# arrays mapped on first touch and the peak resident memory
# (support/LargeArray.hpp, support/ResidentMemory.hpp).
# Tests may use library-internal headers from ../src (e.g. Lapack.hpp,
# ProcessGrid.hpp).
add_library(eigenexa_test_support STATIC
    support/Checks.cpp
    support/CommandLine.cpp
    support/Digest.cpp
    support/KnownSpectrum.cpp
    support/LargeArray.cpp
    support/RawFile.cpp
    support/TestBands.cpp
    support/ReferenceSums.cpp
    support/ResidentMemory.cpp
    support/TestMatrix.cpp
    support/Verification.cpp)
target_include_directories(eigenexa_test_support PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}/support"
    "${PROJECT_SOURCE_DIR}/src")
target_link_libraries(eigenexa_test_support PUBLIC EigenExa::PentaSolver)
# 1 in builds with the Fortran reference: tests that run in every build
# compare with it where it is available (D30).
if(EIGENEXA_WITH_REFERENCE)
    target_compile_definitions(eigenexa_test_support PUBLIC EIGENEXA_TEST_WITH_REFERENCE=1)
else()
    target_compile_definitions(eigenexa_test_support PUBLIC EIGENEXA_TEST_WITH_REFERENCE=0)
endif()

# --- Toolchain smoke test: MPI, OpenMP and the library link and run.
add_executable(test_mpi_smoke test_mpi_smoke.cpp)
target_link_libraries(test_mpi_smoke PRIVATE eigenexa_test_support)
eigenexa_add_mpi_test(mpi_smoke test_mpi_smoke)

# --- MPI wrappers with 64-bit counts (src/MPI.hpp).
add_executable(test_mpi_wrappers test_mpi_wrappers.cpp)
target_link_libraries(test_mpi_wrappers PRIVATE eigenexa_test_support)
eigenexa_add_mpi_test(mpi_wrappers test_mpi_wrappers)
if(EIGENEXA_LARGE_TESTS)
    # Messages above 2^31 elements; about 2.2 GB per process.
    add_test(NAME mpi_wrappers_large
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:test_mpi_wrappers> ${MPIEXEC_POSTFLAGS} --large)
    set_tests_properties(mpi_wrappers_large PROPERTIES PROCESSORS 2 TIMEOUT 1200 LABELS large)
endif()

# --- Integer helpers (src/Math.hpp).
add_executable(test_math test_math.cpp)
target_link_libraries(test_math PRIVATE eigenexa_test_support)
add_test(NAME math COMMAND test_math)

# --- Double-double numbers (src/DoubleDouble.hpp; optimisation.md, 6.4, S1).
add_executable(test_double_double test_double_double.cpp)
target_link_libraries(test_double_double PRIVATE eigenexa_test_support)
add_test(NAME double_double COMMAND test_double_double)

# --- Quad-double numbers (src/QuadDouble.hpp; optimisation.md, 6.4, S7).
add_executable(test_quad_double test_quad_double.cpp)
target_link_libraries(test_quad_double PRIVATE eigenexa_test_support)
add_test(NAME quad_double COMMAND test_quad_double)

# --- The kernels of route P on the pentadiagonal T (src/PentadiagonalKernels.hpp;
# optimisation.md, 6.4, S2): against LAPACK (DSYEVD, DGBTRF, DGBTRS), in double
# and double-double. One process (the reduction of the test matrices needs MPI).
add_executable(test_pentadiagonal_kernels test_pentadiagonal_kernels.cpp)
target_link_libraries(test_pentadiagonal_kernels PRIVATE eigenexa_test_support)
add_test(NAME pentadiagonal_kernels
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
                 $<TARGET_FILE:test_pentadiagonal_kernels> ${MPIEXEC_POSTFLAGS})
set_tests_properties(pentadiagonal_kernels PROPERTIES PROCESSORS 1 ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 600)

# --- Route P's stage (src/BisectAndInvIter.hpp; optimisation.md, 6.4), part
# by part: so far up to the 212-bit path and its safety net (S3 to S8). Also
# with 3 threads on one process and 2 threads on each of 6 processes (the
# results must not change).
add_executable(test_bisect_and_inv_iter test_bisect_and_inv_iter.cpp)
target_link_libraries(test_bisect_and_inv_iter PRIVATE eigenexa_test_support)
eigenexa_add_mpi_test(bisect_and_inv_iter test_bisect_and_inv_iter)
# The whole adversarial matrices of B3.7 1e (sawtooth 30 x 8, dimerised 24 peaks): minutes, one process.
add_test(NAME bisect_and_inv_iter.adversarial
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_bisect_and_inv_iter> ${MPIEXEC_POSTFLAGS} --adversarial)
set_tests_properties(bisect_and_inv_iter.adversarial PROPERTIES PROCESSORS 1 TIMEOUT 1800)
add_test(NAME bisect_and_inv_iter.np1.threads3
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_bisect_and_inv_iter> ${MPIEXEC_POSTFLAGS})
set_tests_properties(bisect_and_inv_iter.np1.threads3 PROPERTIES
    PROCESSORS 3 ENVIRONMENT "OMP_NUM_THREADS=3;OMP_WAIT_POLICY=passive" TIMEOUT 300)
add_test(NAME bisect_and_inv_iter.np6.threads2
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 6
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_bisect_and_inv_iter> ${MPIEXEC_POSTFLAGS})
set_tests_properties(bisect_and_inv_iter.np6.threads2 PROPERTIES
    PROCESSORS 12 ENVIRONMENT "OMP_NUM_THREADS=2;OMP_WAIT_POLICY=passive" TIMEOUT 600)

# --- One dimension of a block-cyclic distribution (src/BlockCyclic.hpp;
# roadmap step 5.1), against ScaLAPACK's index tools.
add_executable(test_block_cyclic test_block_cyclic.cpp)
target_link_libraries(test_block_cyclic PRIVATE eigenexa_test_support)
add_test(NAME block_cyclic COMMAND test_block_cyclic)

# --- LocalLayout (include/EigenExa/LocalLayout.hpp) and the cache padding.
add_executable(test_local_layout test_local_layout.cpp)
target_link_libraries(test_local_layout PRIVATE eigenexa_test_support)
add_test(NAME local_layout COMMAND test_local_layout)

# --- ProcessGrid (src/ProcessGrid.hpp), also on sub-communicators.
add_executable(test_process_grid test_process_grid.cpp)
target_link_libraries(test_process_grid PRIVATE eigenexa_test_support)
eigenexa_add_mpi_test(process_grid test_process_grid)

# --- Log and the checked conversion Index -> Lapack::Int (src/Lapack.hpp).
add_executable(test_log test_log.cpp)
target_link_libraries(test_log PRIVATE eigenexa_test_support)
eigenexa_add_mpi_test(log test_log)

# Log::fail ends the job with MPI_Abort, so these runs are expected to abort:
# they pass if the FAIL line is printed (the exit code is then ignored).
set(_eigenexa_log_line_start
    "[0-9][0-9][0-9][0-9]-[0-9][0-9]-[0-9][0-9] [0-9][0-9]:[0-9][0-9]:[0-9][0-9]\\.[0-9][0-9][0-9] \\[EigenExa rank 0/")
foreach(np IN LISTS EIGENEXA_TEST_NPROCS)
    add_test(NAME log_fail.np${np}
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:test_log> ${MPIEXEC_POSTFLAGS} --fail)
    set_tests_properties(log_fail.np${np} PROPERTIES
        PROCESSORS ${np} TIMEOUT 60
        PASS_REGULAR_EXPRESSION "${_eigenexa_log_line_start}${np}\\] FAIL: deliberate failure \\(code 7\\)")
endforeach()

# Lapack::toInt(2^40): a fatal error with 32-bit LAPACK integers, exact with 64-bit ones.
add_test(NAME log_overflow
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
                 $<TARGET_FILE:test_log> ${MPIEXEC_POSTFLAGS} --overflow)
if(EIGENEXA_ILP64)
    set_tests_properties(log_overflow PROPERTIES TIMEOUT 60
        PASS_REGULAR_EXPRESSION "Lapack::toInt\\(2\\^40\\) = 1099511627776")
else()
    set_tests_properties(log_overflow PROPERTIES TIMEOUT 60
        PASS_REGULAR_EXPRESSION "${_eigenexa_log_line_start}1\\] FAIL: n = 1099511627776 does not fit")
endif()

add_executable(test_matrix_generator test_matrix_generator.cpp)
target_link_libraries(test_matrix_generator PRIVATE eigenexa_test_support)
add_test(NAME matrix_generator COMMAND test_matrix_generator)

# --- Accuracy measures: residual and orthogonality (support/Verification.hpp).
add_executable(test_verification test_verification.cpp)
target_link_libraries(test_verification PRIVATE eigenexa_test_support)
eigenexa_add_mpi_test(verification test_verification)

# --- Matrices with known eigenvalues (support/KnownSpectrum.hpp;
# optimisation.md, 5.1, step A0.1b).
add_executable(test_known_spectrum test_known_spectrum.cpp)
target_link_libraries(test_known_spectrum PRIVATE eigenexa_test_support)
eigenexa_add_mpi_test(known_spectrum test_known_spectrum)

# --- Eigensolvers for the pentadiagonal T, checked by mathematics alone
# (optimisation.md, 5.1, step A0.1e): the divide-and-conquer on reduced
# matrices of known spectrum and on directly generated T. Also on a 2 x 3
# grid with 2 threads per process (other paths of the D&C's distribution).
add_executable(test_band_eigensolver test_band_eigensolver.cpp)
target_link_libraries(test_band_eigensolver PRIVATE eigenexa_test_support)
eigenexa_add_mpi_test(band_eigensolver test_band_eigensolver)
add_test(NAME band_eigensolver.np6.threads2
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 6
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_band_eigensolver> ${MPIEXEC_POSTFLAGS})
set_tests_properties(band_eigensolver.np6.threads2 PROPERTIES
    PROCESSORS 12 ENVIRONMENT "OMP_NUM_THREADS=2;OMP_WAIT_POLICY=passive" TIMEOUT 600)

# --- The whole solver on matrices with known eigenvalues, both eigensolvers
# for T (optimisation.md, 5.1, P3, step A0.1c). Also on a 2 x 3 grid with
# 2 threads per process.
add_executable(test_penta_solver_families test_penta_solver_families.cpp)
target_link_libraries(test_penta_solver_families PRIVATE eigenexa_test_support)
eigenexa_add_mpi_test(penta_solver_families test_penta_solver_families)
add_test(NAME penta_solver_families.np6.threads2
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 6
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_penta_solver_families> ${MPIEXEC_POSTFLAGS})
set_tests_properties(penta_solver_families.np6.threads2 PROPERTIES
    PROCESSORS 12 ENVIRONMENT "OMP_NUM_THREADS=2;OMP_WAIT_POLICY=passive" TIMEOUT 1200)

# --- The reduction and the back-transformation by their invariants, without
# the reference (optimisation.md, 5.1, P4, step A0.1d). Also on a 2 x 3 grid
# with 2 threads per process.
add_executable(test_reduction_invariants test_reduction_invariants.cpp)
target_link_libraries(test_reduction_invariants PRIVATE eigenexa_test_support)
eigenexa_add_mpi_test(reduction_invariants test_reduction_invariants)
add_test(NAME reduction_invariants.np6.threads2
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 6
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_reduction_invariants> ${MPIEXEC_POSTFLAGS})
set_tests_properties(reduction_invariants.np6.threads2 PROPERTIES
    PROCESSORS 12 ENVIRONMENT "OMP_NUM_THREADS=2;OMP_WAIT_POLICY=passive" TIMEOUT 1200)

# --- Digests of results, to compare builds bit for bit (support/Digest.hpp; step 6.2).
# --- The integer width of the linked libraries (src/IntegerWidth.hpp; D32).
add_executable(test_integer_width test_integer_width.cpp)
target_link_libraries(test_integer_width PRIVATE eigenexa_test_support)
eigenexa_add_mpi_test(integer_width test_integer_width)

add_executable(test_digest test_digest.cpp)
target_link_libraries(test_digest PRIVATE eigenexa_test_support)
eigenexa_add_mpi_test(digest test_digest)

# --- Tests that compare with Python/numpy (Python found in cmake/EigenExaPython.cmake).
if(EIGENEXA_PYTHON_TESTS)
    # Bit-for-bit comparison of the test-matrix generator with its Python twin.
    add_test(NAME matrix_generator_python
             COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/python/eigenexa_test_matrix.py"
                     compare --exe $<TARGET_FILE:test_matrix_generator>)

    # Eigenvalue comparison with numpy, checked against LAPACK DSYEVD.
    add_test(NAME eigenvalue_check_python
             COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/python/eigenexa_check.py"
                     selftest --exe $<TARGET_FILE:test_matrix_generator>)
endif()

# --- Fortran reference: C-callable wrappers and a smoke test.
if(EIGENEXA_WITH_REFERENCE)
    # OBJECT library: compiled once, its object files go directly into each
    # test executable.
    add_library(eigenexa_reference_shim OBJECT reference/ReferenceShim.f90)
    target_include_directories(eigenexa_reference_shim PRIVATE
        "${EIGENEXA_REFERENCE_MODULE_DIR}" "${EIGENEXA_REFERENCE_BUILD_DIR}")
    target_include_directories(eigenexa_reference_shim INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}/reference")
    target_link_libraries(eigenexa_reference_shim PUBLIC EigenExa::FortranReference)

    add_executable(test_reference_smoke test_reference_smoke.cpp)
    target_link_libraries(test_reference_smoke PRIVATE eigenexa_reference_shim eigenexa_test_support)
    eigenexa_add_mpi_test(reference_smoke test_reference_smoke)

    # LocalLayout and the cache padding equal the reference's.
    add_executable(test_reference_layout test_reference_layout.cpp)
    target_link_libraries(test_reference_layout PRIVATE eigenexa_reference_shim eigenexa_test_support)
    eigenexa_add_mpi_test(reference_layout test_reference_layout)

    # ProcessGrid reproduces the reference's process grid.
    add_executable(test_reference_grid test_reference_grid.cpp)
    target_link_libraries(test_reference_grid PRIVATE eigenexa_reference_shim eigenexa_test_support)
    eigenexa_add_mpi_test(reference_grid test_reference_grid)
endif()

# --- The install tree (step 7.1): `cmake --install` into the build
# directory, the library and the public headers there, every header
# compiling on its own against the installed include directory and MPI's.
set(_eigenexa_installed_headers "")
foreach(header IN LISTS EIGENEXA_PUBLIC_HEADERS)
    get_filename_component(name "${header}" NAME)
    list(APPEND _eigenexa_installed_headers "${name}")
endforeach()
string(REPLACE ";" "\\;" _eigenexa_installed_headers "${_eigenexa_installed_headers}")
string(REPLACE ";" "\\;" _eigenexa_mpi_include_dirs "${MPI_CXX_INCLUDE_DIRS}")
add_test(NAME install_tree
         COMMAND ${CMAKE_COMMAND}
                 -DBUILD_DIR=${PROJECT_BINARY_DIR}
                 -DPREFIX=${PROJECT_BINARY_DIR}/install-check
                 -DLIBRARY=$<TARGET_FILE_NAME:EigenExaPenta>
                 -DHEADERS=${_eigenexa_installed_headers}
                 -DCXX=${CMAKE_CXX_COMPILER}
                 -DMPI_INCLUDE_DIRS=${_eigenexa_mpi_include_dirs}
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/install/CheckInstall.cmake")
set_tests_properties(install_tree PROPERTIES TIMEOUT 120)

# --- PentaSolver (include/EigenExa/PentaSolver.hpp): accurate in every build,
# identical to the reference's eigen_sx where it is available (step 1.5; all
# stages C++ since step 5.9, in every build since step 6.1).
add_executable(test_penta_solver test_penta_solver.cpp)
target_link_libraries(test_penta_solver PRIVATE eigenexa_test_support)
if(EIGENEXA_WITH_REFERENCE)
    target_link_libraries(test_penta_solver PRIVATE eigenexa_reference_shim)
endif()
eigenexa_add_mpi_test(penta_solver test_penta_solver)

# --- PentaSolver with leading dimensions beyond 2^31 doubles per local array
# (step 6.3): accuracy, and the padding left untouched (peak resident
# memory). Maps two arrays of about 16 GiB per process without touching them
# (virtual memory only); skipped (exit code 77) where they cannot be mapped.
add_executable(test_large_leading_dimension test_large_leading_dimension.cpp)
target_link_libraries(test_large_leading_dimension PRIVATE eigenexa_test_support)
foreach(np IN ITEMS 1 2 4)
    add_test(NAME large_leading_dimension.np${np}
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np}
                     ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_large_leading_dimension> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(large_leading_dimension.np${np} PROPERTIES
        PROCESSORS ${np} ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300 SKIP_RETURN_CODE 77)
endforeach()

#[[
eigenexa_add_failure_test(<name> <target> <np> <size> <mode> <message>)

Registers `<target> <mode>` on <np> processes as the CTest test
<name>; it passes if rank 0 of a communicator of <size> processes prints a
FAIL line of Log::fail with <message> (a regular expression). The exit code
is ignored (MPI_Abort).
]]
function(eigenexa_add_failure_test name target np size mode message)
    add_test(NAME ${name}
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:${target}> ${MPIEXEC_POSTFLAGS} ${mode})
    set_tests_properties(${name} PROPERTIES
        PROCESSORS ${np} TIMEOUT 60 ENVIRONMENT "OMP_NUM_THREADS=1"
        PASS_REGULAR_EXPRESSION "${_eigenexa_log_line_start}${size}\\] FAIL: ${message}")
endfunction()

eigenexa_add_failure_test(penta_solver_small_lda test_penta_solver 1 1 --small-lda
    "PentaSolver::solve: leading dimensions lda = [0-9]+, ldz = [0-9]+ must be at least")
eigenexa_add_failure_test(penta_solver_odd_block_size test_penta_solver 2 2 --odd-block-size
    "PentaSolver: the reduction block size must be even \\(47 given\\)")
eigenexa_add_failure_test(penta_solver_threads test_penta_solver 2 2 --threads
    "PentaSolver: all processes must run the same number of OpenMP threads \\(between 1 and 2 found\\)")
# Options::logTimings: the INFO line with the stage times (rank 0 only).
add_test(NAME penta_solver_log_timings
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
                 $<TARGET_FILE:test_penta_solver> ${MPIEXEC_POSTFLAGS} --log-timings)
set_tests_properties(penta_solver_log_timings PROPERTIES
    PROCESSORS 2 TIMEOUT 60 ENVIRONMENT "OMP_NUM_THREADS=1"
    PASS_REGULAR_EXPRESSION "${_eigenexa_log_line_start}2\\] INFO: solve n = 100: scaling [0-9.]+ s, reduction [0-9.]+ s \\(multiply [0-9.]+ s, trailing [0-9.]+ s, panel [0-9.]+ s, communication [0-9.]+ s\\), divide-and-conquer [0-9.]+ s \\(leaves [0-9.]+ s, deflation [0-9.]+ s, secular [0-9.]+ s, pdgemm [0-9.]+ s, [0-9.e+-]+ GFLOP, sort [0-9.]+ s, redistribute [0-9.]+ s\\), back-transformation [0-9.]+ s \\(single [0-9.]+ s, gather [0-9.]+ s, products [0-9.]+ s, allreduce [0-9.]+ s, update [0-9.]+ s\\), total [0-9.]+ s"
    FAIL_REGULAR_EXPRESSION "rank 1/2\\] INFO")
# The same with B&II for T: its statistics, then the times with its parts (rank 0 only).
add_test(NAME penta_solver_log_timings_bii
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
                 $<TARGET_FILE:test_penta_solver> ${MPIEXEC_POSTFLAGS} --log-timings-bii)
set_tests_properties(penta_solver_log_timings_bii PROPERTIES
    PROCESSORS 2 TIMEOUT 60 ENVIRONMENT "OMP_NUM_THREADS=1"
    PASS_REGULAR_EXPRESSION "${_eigenexa_log_line_start}2\\] INFO: B&II n = 100: [0-9]+ blocks; .*${_eigenexa_log_line_start}2\\] INFO: solve n = 100: scaling [0-9.]+ s, reduction [0-9.]+ s \\(multiply [0-9.]+ s, trailing [0-9.]+ s, panel [0-9.]+ s, communication [0-9.]+ s\\), B&II [0-9.]+ s \\(bisection [0-9.]+ s, grouping [0-9.]+ s, vectors [0-9.]+ s, exchange [0-9.]+ s, order [0-9.]+ s\\), back-transformation [0-9.]+ s \\(single [0-9.]+ s, gather [0-9.]+ s, products [0-9.]+ s, allreduce [0-9.]+ s, update [0-9.]+ s\\), total [0-9.]+ s"
    FAIL_REGULAR_EXPRESSION "rank 1/2\\] INFO")
eigenexa_add_failure_test(penta_solver_nan test_penta_solver 2 2 --nan
    "Scaling: the matrix contains NaN or infinite elements")
# LP64: the D&C's limit checked before the solve starts (step 6.4); maps
# two arrays of 16 GiB as virtual memory, touches none of it.
if(NOT EIGENEXA_ILP64)
    eigenexa_add_failure_test(penta_solver_lp64_limit test_penta_solver 1 1 --lp64-limit
        "DivideAndConquer: Q's local array \\(addressed by PBLAS\\) = [0-9]+ does not fit into the 32-bit integers")
endif()

# --- Back-transformation (src/BackTransformation.hpp; roadmap phase 3):
# bit for bit the reference's eigen_common_trbakwy, with 1 and 2 threads.
# Passive waiting: with more threads than cores (4 x 2 on 2 cores), spinning
# threads slowed the run down about 300 times; the results do not depend on it.
if(EIGENEXA_WITH_REFERENCE)
    add_executable(test_back_transformation test_back_transformation.cpp)
    target_link_libraries(test_back_transformation PRIVATE eigenexa_test_support eigenexa_reference_shim)
    eigenexa_add_mpi_test(back_transformation test_back_transformation)
    foreach(np IN LISTS EIGENEXA_TEST_NPROCS)
        add_test(NAME back_transformation_threads.np${np}
                 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np}
                         ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_back_transformation> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(back_transformation_threads.np${np} PROPERTIES
            PROCESSORS ${np} ENVIRONMENT "OMP_NUM_THREADS=2;OMP_WAIT_POLICY=passive" TIMEOUT 300)
    endforeach()
    # A 1 x 5 grid: the reference gathers blocks of reflectors with
    # MPI_Allgatherv there (more than 4 grid columns, block size not divisible).
    add_test(NAME back_transformation.np5
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 5
                     ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_back_transformation> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(back_transformation.np5 PROPERTIES
        PROCESSORS 5 ENVIRONMENT "OMP_NUM_THREADS=1;OMP_WAIT_POLICY=passive" TIMEOUT 300)
endif()

# --- Scaling stage (src/Scaling.hpp; roadmap phase 2): identical to the
# reference's eigen_scaling.
add_executable(test_scaling test_scaling.cpp)
target_link_libraries(test_scaling PRIVATE eigenexa_test_support)
if(EIGENEXA_WITH_REFERENCE)
    target_link_libraries(test_scaling PRIVATE eigenexa_reference_shim)
endif()
eigenexa_add_mpi_test(scaling test_scaling)
eigenexa_add_failure_test(scaling_inf test_scaling 2 2 --inf
    "Scaling: the matrix contains NaN or infinite elements")

# --- Row-to-column redistribution of vectors and the diagonal bookkeeping
# (src/VectorRedistribution.hpp, LocalLayout; roadmap step 4.1): with the
# reference, bit for bit its datacast_dbl2, eigen_vector_zeropad_x / _y and
# eigen_diag_loop_info. On 6 processes (a 2 x 3 grid) two grid rows feed each
# grid column (MPI_Allgatherv); on 1, 2 and 4 one does (a copy or MPI_Bcast).
add_executable(test_vector_redistribution test_vector_redistribution.cpp)
target_link_libraries(test_vector_redistribution PRIVATE eigenexa_test_support)
if(EIGENEXA_WITH_REFERENCE)
    target_link_libraries(test_vector_redistribution PRIVATE eigenexa_reference_shim)
endif()
eigenexa_add_mpi_test(vector_redistribution test_vector_redistribution)
add_test(NAME vector_redistribution.np6
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 6
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_vector_redistribution> ${MPIEXEC_POSTFLAGS})
set_tests_properties(vector_redistribution.np6 PROPERTIES
    PROCESSORS 6 ENVIRONMENT "OMP_NUM_THREADS=1;OMP_WAIT_POLICY=passive" TIMEOUT 300)

#[[
eigenexa_add_lockstep_test(<name> <target>)

Registers the lockstep test <target> as <name>.np<processes>.threads<threads>
on every grid shape up to 20 processes that differs in a way the stages care
about (1 x p grids, rows dividing cols or not, 3 or more grid rows), each with
1, 2 and 3 OpenMP threads (the reference's results depend on the number of
threads). The larger runs oversubscribe a workstation (20 processes x 3
threads), hence OMP_WAIT_POLICY=passive and the longer timeouts (and, with
Open MPI, --oversubscribe: EIGENEXA_TEST_OVERSUBSCRIBE).
]]
function(eigenexa_add_lockstep_test name target)
    foreach(np IN ITEMS 1 2 3 4 5 6 8 10 12 20)
        foreach(threads IN ITEMS 1 2 3)
            set(_name ${name}.np${np}.threads${threads})
            math(EXPR _processors "${np} * ${threads}")
            if(_processors GREATER 12)
                set(_timeout 1800)
            else()
                set(_timeout 600)
            endif()
            add_test(NAME ${_name}
                     COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np}
                             ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${target}> ${MPIEXEC_POSTFLAGS})
            set_tests_properties(${_name} PROPERTIES
                PROCESSORS ${_processors}
                ENVIRONMENT "OMP_NUM_THREADS=${threads};OMP_WAIT_POLICY=passive"
                TIMEOUT ${_timeout})
        endforeach()
    endforeach()
endfunction()

# --- Pentadiagonal reduction (src/PentadiagonalReduction.hpp; roadmap phase 4):
# lockstep with the reference's eigen_prd, driven part by part.
if(EIGENEXA_WITH_REFERENCE)
    add_executable(test_pentadiagonal_reduction test_pentadiagonal_reduction.cpp)
    target_link_libraries(test_pentadiagonal_reduction PRIVATE eigenexa_test_support eigenexa_reference_shim)
    eigenexa_add_lockstep_test(pentadiagonal_reduction test_pentadiagonal_reduction)
endif()

# --- Divide-and-conquer (roadmap phase 5): lockstep with the reference's
# eigen_dcx, driven part by part.
if(EIGENEXA_WITH_REFERENCE)
    add_executable(test_divide_and_conquer test_divide_and_conquer.cpp)
    target_link_libraries(test_divide_and_conquer PRIVATE eigenexa_test_support eigenexa_reference_shim)
    eigenexa_add_lockstep_test(divide_and_conquer test_divide_and_conquer)
endif()

# --- The reference's binary-tree reductions (src/TreeReduction.hpp; roadmap
# step 5.3), against the reference's own: every tree shape up to 8 processes,
# plus 12 and 20 (three and two subtrees). Small and quick.
if(EIGENEXA_WITH_REFERENCE)
    add_executable(test_tree_reduction test_tree_reduction.cpp)
    target_link_libraries(test_tree_reduction PRIVATE eigenexa_test_support eigenexa_reference_shim)
    foreach(np IN ITEMS 1 2 3 4 5 6 7 8 12 20)
        add_test(NAME tree_reduction.np${np}
                 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np}
                         ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_tree_reduction> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(tree_reduction.np${np} PROPERTIES
            PROCESSORS ${np} ENVIRONMENT "OMP_NUM_THREADS=1;OMP_WAIT_POLICY=passive" TIMEOUT 300)
    endforeach()
endif()

# MKL_CBWR for every test of this directory (EIGENEXA_TEST_MKL_CBWR); last.
eigenexa_set_test_environment()
