# Benchmark drivers (doc/C++PORT.md, roadmap steps 0.5, 1.6 and 3.0). Small
# runs are also registered as tests.

# Sum reductions: MPI_Allreduce against the reference's hand-written ones (D16).
# Uses the library's ProcessGrid and the test support (command line, the
# generator of the inputs).
add_executable(benchmark_reduction benchmark_reduction.cpp)
target_link_libraries(benchmark_reduction PRIVATE eigenexa_test_support)
foreach(np IN LISTS EIGENEXA_TEST_NPROCS)
    foreach(comm IN ITEMS all col)
        add_test(NAME reduction_benchmark.${comm}.np${np}
                 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
                         $<TARGET_FILE:benchmark_reduction> ${MPIEXEC_POSTFLAGS}
                         --comm ${comm} --sizes 1,5,33,1000,65542 --repeat 3)
        set_tests_properties(reduction_benchmark.${comm}.np${np} PROPERTIES
            PROCESSORS ${np} ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300)
    endforeach()
endforeach()

# The count of route P, one shift at a time against several (step S12b); a
# small run is a test (the batched counts must equal the plain ones).
add_executable(benchmark_count benchmark_count.cpp)
target_link_libraries(benchmark_count PRIVATE eigenexa_test_support)
add_test(NAME count_benchmark COMMAND $<TARGET_FILE:benchmark_count> --n 300 --shifts 64 --repeat 1)

# Solver: time (total and per stage), peak memory and accuracy of
# PentaSolver or the Fortran reference on the deterministic test matrices.

# In every build (step 6.2); --impl reference only with the reference.
add_executable(benchmark_solver benchmark_solver.cpp)
target_link_libraries(benchmark_solver PRIVATE eigenexa_test_support)
set(_eigenexa_solver_impls penta)
if(EIGENEXA_WITH_REFERENCE)
    target_link_libraries(benchmark_solver PRIVATE eigenexa_reference_shim)
    set(_eigenexa_solver_impls reference penta)
endif()

# Accuracy of the solvers on small problems, for every process count:
# residual and orthogonality (in the driver), eigenvalues against numpy;
# with the D&C for T (named: B&II is the library's default, Q36).
foreach(impl IN LISTS _eigenexa_solver_impls)
    foreach(np IN LISTS EIGENEXA_TEST_NPROCS)
        foreach(n IN ITEMS 64 257)
            set(_name ${impl}_accuracy.n${n}.np${np})
            set(_w "${CMAKE_CURRENT_BINARY_DIR}/eigenvalues_${impl}_n${n}_np${np}.bin")
            add_test(NAME ${_name}
                     COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
                             $<TARGET_FILE:benchmark_solver> ${MPIEXEC_POSTFLAGS}
                             --impl ${impl} --penta-eigensolver dc --n ${n} --seed 5 --check --eigenvalues ${_w})
            set_tests_properties(${_name} PROPERTIES
                PROCESSORS ${np} ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300
                FIXTURES_SETUP ${_name})
            if(EIGENEXA_PYTHON_TESTS)
                add_test(NAME ${_name}.eigenvalues
                         COMMAND ${Python3_EXECUTABLE}
                                 "${PROJECT_SOURCE_DIR}/tests/python/eigenexa_check.py"
                                 eigenvalues --file ${_w} --n ${n} --seed 5)
                set_tests_properties(${_name}.eigenvalues PROPERTIES FIXTURES_REQUIRED ${_name})
            endif()
        endforeach()
    endforeach()
endforeach()

# The same with B&II for T (--penta-eigensolver bii; route P,
# S11), in every build.
foreach(np IN LISTS EIGENEXA_TEST_NPROCS)
    foreach(n IN ITEMS 64 257)
        set(_name penta_bii_accuracy.n${n}.np${np})
        set(_w "${CMAKE_CURRENT_BINARY_DIR}/eigenvalues_penta_bii_n${n}_np${np}.bin")
        add_test(NAME ${_name}
                 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
                         $<TARGET_FILE:benchmark_solver> ${MPIEXEC_POSTFLAGS}
                         --penta-eigensolver bii --n ${n} --seed 5 --check --eigenvalues ${_w})
        set_tests_properties(${_name} PROPERTIES
            PROCESSORS ${np} ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300
            FIXTURES_SETUP ${_name})
        if(EIGENEXA_PYTHON_TESTS)
            add_test(NAME ${_name}.eigenvalues
                     COMMAND ${Python3_EXECUTABLE}
                             "${PROJECT_SOURCE_DIR}/tests/python/eigenexa_check.py"
                             eigenvalues --file ${_w} --n ${n} --seed 5)
            set_tests_properties(${_name}.eigenvalues PROPERTIES FIXTURES_REQUIRED ${_name})
        endif()
    endforeach()
endforeach()

# The sampled accuracy check (--check-samples, step 6.4), for every process
# count; the output must say that the measures were estimated.
foreach(np IN LISTS EIGENEXA_TEST_NPROCS)
    set(_name penta_accuracy_sampled.n257.np${np})
    add_test(NAME ${_name}
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:benchmark_solver> ${MPIEXEC_POSTFLAGS}
                     --n 257 --seed 5 --check --check-samples 8)
    set_tests_properties(${_name} PROPERTIES
        PROCESSORS ${np} ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300
        PASS_REGULAR_EXPRESSION ": ok \\(estimated from 8 random vectors")
endforeach()

# The timings' keys, the rates and the bandwidth in the summary (step A0.2e;
# optimisation.md 5.2.5), with the D&C and with B&II.
foreach(eigensolver IN ITEMS dc bii)
    set(_name penta_rates.${eigensolver})
    if(eigensolver STREQUAL "dc")
        set(_keys "dc_pdgemm_gflops=[0-9.]+")
    else()
        set(_keys "bii_bisection=[0-9.]+")
    endif()
    add_test(NAME ${_name}
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:benchmark_solver> ${MPIEXEC_POSTFLAGS}
                     --penta-eigensolver ${eigensolver} --n 200 --log-timings --bandwidth)
    set_tests_properties(${_name} PROPERTIES
        PROCESSORS 2 ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300
        PASS_REGULAR_EXPRESSION "RESULT .* bandwidth_gbs=[0-9.]+ scaling=[0-9.]+ .* red_gflops=[0-9.]+ red_trailing_gflops=[0-9.]+ red_multiply_gbs=[0-9.]+ .* bt_gflops=[0-9.]+ .*${_keys}")
endforeach()

# --dryrun: the memory estimate of a large job from one process, nothing
# allocated (optimisation.md, S13a2); without a limit, and with one the
# estimate exceeds (fits=0; the exit code is then 1).
foreach(eigensolver IN ITEMS dc bii)
    add_test(NAME penta_dryrun.${eigensolver}
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:benchmark_solver> ${MPIEXEC_POSTFLAGS}
                     --dryrun --penta-eigensolver ${eigensolver} --n 575000 --processes 960 --threads 2)
    set_tests_properties(penta_dryrun.${eigensolver} PROPERTIES
        PROCESSORS 1 TIMEOUT 60
        PASS_REGULAR_EXPRESSION "RESULT dryrun impl=penta penta_eigensolver=${eigensolver} n=575000 p=960 grid=30x32 threads=2 .*matrices_mib=5288.3 .*peak_mib=[0-9.]+ input_dependent=[01]")
    add_test(NAME penta_dryrun.${eigensolver}.limit
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:benchmark_solver> ${MPIEXEC_POSTFLAGS}
                     --dryrun --penta-eigensolver ${eigensolver} --n 575000 --processes 960 --threads 2
                     --memory-per-process 5)
    set_tests_properties(penta_dryrun.${eigensolver}.limit PROPERTIES
        PROCESSORS 1 TIMEOUT 60 PASS_REGULAR_EXPRESSION "limit_mib=5120.0 fits=0")
endforeach()

# LP64: --check without samples needs local arrays below 2^31 elements
# (PBLAS); checked before anything is allocated (S13a3).
if(NOT EIGENEXA_ILP64)
    add_test(NAME benchmark_check_lp64_limit
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:benchmark_solver> ${MPIEXEC_POSTFLAGS} --n 46400 --check)
    set_tests_properties(benchmark_check_lp64_limit PROPERTIES
        PROCESSORS 1 TIMEOUT 60 ENVIRONMENT "OMP_NUM_THREADS=1"
        PASS_REGULAR_EXPRESSION "FAIL: benchmark_solver --check: a local array \\(addressed by PBLAS; --check-samples avoids it\\) = [0-9]+ does not fit into the 32-bit integers")
endif()

# MKL_CBWR for every test of this directory (EIGENEXA_TEST_MKL_CBWR); last.
eigenexa_set_test_environment()

# Accuracy as users get it: without MKL_CBWR (unset even if the shell sets it;
# hence after eigenexa_set_test_environment), with the repeats and the timings
# that gave the processes different heaps, the case that found Q42 (S13b: the
# D&C's processes disagreed on |z|, orthogonality 1e-12 to 1e-9 on Varuna).
# Meaningful with MKL; elsewhere they pass as the other accuracy tests.
foreach(spectrum IN ITEMS cluster_1e-10 cluster_1e-14 pairs_1e-12 degenerate)
    foreach(eigensolver IN ITEMS dc bii)
        set(_name penta_accuracy_without_cbwr.${spectrum}.${eigensolver})
        add_test(NAME ${_name}
                 COMMAND ${CMAKE_COMMAND} -E env --unset=MKL_CBWR
                         ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
                         $<TARGET_FILE:benchmark_solver> ${MPIEXEC_POSTFLAGS}
                         --n 1000 --spectrum ${spectrum} --penta-eigensolver ${eigensolver} --check
                         --repeat 3 --log-timings)
        set_tests_properties(${_name} PROPERTIES
            PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=2" TIMEOUT 300)
    endforeach()
endforeach()
