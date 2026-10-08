# Benchmark drivers: time, peak memory and accuracy of a solver on the
# deterministic test matrices (doc/C++PORT.md, roadmap step 0.5).
# Small runs are also registered as tests.

if(EIGENEXA_WITH_REFERENCE)
    add_executable(benchmark_reference benchmark_reference.cpp)
    target_link_libraries(benchmark_reference PRIVATE eigenexa_reference_shim eigenexa_test_support)

    # Accuracy of the reference on small problems, for every process count:
    # residual and orthogonality (in the driver), eigenvalues against numpy.
    foreach(np IN LISTS EIGENEXA_TEST_NPROCS)
        foreach(n IN ITEMS 64 257)
            set(_name reference_accuracy.n${n}.np${np})
            set(_w "${CMAKE_CURRENT_BINARY_DIR}/eigenvalues_reference_n${n}_np${np}.bin")
            add_test(NAME ${_name}
                     COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
                             $<TARGET_FILE:benchmark_reference> ${MPIEXEC_POSTFLAGS}
                             --n ${n} --seed 5 --check --eigenvalues ${_w})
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
endif()
