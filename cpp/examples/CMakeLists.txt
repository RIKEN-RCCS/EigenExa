# The example (example.cpp; step 7.2), built with every build so that it
# always compiles against the current library. Outside the tree it is
# built with the Makefile against an install (README, section 4).
add_executable(example example.cpp)
target_link_libraries(example PRIVATE EigenExa::PentaSolver)

# A small run per process count: the example's own check (trace and
# Frobenius norm against the eigenvalues) must pass.
if(BUILD_TESTING)
    if(EIGENEXA_TEST_OVERSUBSCRIBE)   # Open MPI: more processes than cores
        list(APPEND MPIEXEC_PREFLAGS --oversubscribe)
    endif()
    foreach(np IN LISTS EIGENEXA_TEST_NPROCS)
        add_test(NAME example.np${np}
                 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
                         $<TARGET_FILE:example> ${MPIEXEC_POSTFLAGS} 300)
        set_tests_properties(example.np${np} PROPERTIES
            PROCESSORS ${np} ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 120
            PASS_REGULAR_EXPRESSION "Check: .*: ok")
    endforeach()
    eigenexa_set_test_environment()   # MKL_CBWR (EIGENEXA_TEST_MKL_CBWR); last
endif()
