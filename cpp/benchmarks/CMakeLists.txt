# Benchmark drivers (doc/C++PORT.md, roadmap steps 0.5, 1.6 and 3.0). Small
# runs are also registered as tests.

# Sum reductions: MPI_Allreduce against the reference's hand-written ones (D16).
# Needs MPI and OpenMP only.
add_executable(benchmark_reduction benchmark_reduction.cpp)
target_link_libraries(benchmark_reduction PRIVATE MPI::MPI_CXX OpenMP::OpenMP_CXX)
target_compile_definitions(benchmark_reduction PRIVATE MPICH_SKIP_MPICXX OMPI_SKIP_MPICXX)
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

if(EIGENEXA_WITH_REFERENCE)
    add_executable(benchmark_solver benchmark_solver.cpp)
    target_link_libraries(benchmark_solver PRIVATE eigenexa_reference_shim eigenexa_test_support)

    # Accuracy of both solvers on small problems, for every process count:
    # residual and orthogonality (in the driver), eigenvalues against numpy.
    foreach(impl IN ITEMS reference penta)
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
endif()
