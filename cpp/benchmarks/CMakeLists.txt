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
# residual and orthogonality (in the driver), eigenvalues against numpy.
foreach(impl IN LISTS _eigenexa_solver_impls)
    foreach(np IN LISTS EIGENEXA_TEST_NPROCS)
        foreach(n IN ITEMS 64 257)
            set(_name ${impl}_accuracy.n${n}.np${np})
            set(_w "${CMAKE_CURRENT_BINARY_DIR}/eigenvalues_${impl}_n${n}_np${np}.bin")
            add_test(NAME ${_name}
                     COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
                             $<TARGET_FILE:benchmark_solver> ${MPIEXEC_POSTFLAGS}
                             --impl ${impl} --n ${n} --seed 5 --check --eigenvalues ${_w})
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

# The same with the inverse iteration for T (--penta-eigensolver ii; route P,
# S11), in every build.
foreach(np IN LISTS EIGENEXA_TEST_NPROCS)
    foreach(n IN ITEMS 64 257)
        set(_name penta_ii_accuracy.n${n}.np${np})
        set(_w "${CMAKE_CURRENT_BINARY_DIR}/eigenvalues_penta_ii_n${n}_np${np}.bin")
        add_test(NAME ${_name}
                 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
                         $<TARGET_FILE:benchmark_solver> ${MPIEXEC_POSTFLAGS}
                         --penta-eigensolver ii --n ${n} --seed 5 --check --eigenvalues ${_w})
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

# MKL_CBWR for every test of this directory (EIGENEXA_TEST_MKL_CBWR); last.
eigenexa_set_test_environment()
