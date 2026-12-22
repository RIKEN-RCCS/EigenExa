# Finds Python 3 with numpy for the tests that compare with numpy
# (EIGENEXA_PYTHON_TESTS). Required when these tests are enabled, so that the
# same set of tests runs on every platform; a missing numpy is a configure error.

find_package(Python3 REQUIRED COMPONENTS Interpreter)
execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy"
                RESULT_VARIABLE _eigenexa_numpy_missing OUTPUT_QUIET ERROR_QUIET)
if(_eigenexa_numpy_missing)
    message(FATAL_ERROR
        "The Python found (${Python3_EXECUTABLE}) has no numpy, which the "
        "comparison tests need. Either install numpy for it, or point CMake "
        "to a Python that has numpy: -DPython3_EXECUTABLE=/path/to/python3 "
        "(reconfigure with cmake --fresh), or disable these tests with "
        "-DEIGENEXA_PYTHON_TESTS=OFF.")
endif()
message(STATUS "EigenExa: Python = ${Python3_EXECUTABLE}")
