# The install tree (step 7.1), run by CTest as `cmake -P`:
#  1. `cmake --install BUILD_DIR --prefix PREFIX` into a fresh PREFIX;
#  2. the library and every public header (HEADERS, file names) are there;
#  3. every installed header compiles on its own, with only PREFIX/include
#     and MPI's include directories (MPI_INCLUDE_DIRS) on the include path
#     (CXX: the C++ compiler; compile only, no link; the one-line sources
#     in PREFIX-sources).
#
# Variables: BUILD_DIR, PREFIX, LIBRARY (file name), HEADERS, CXX,
# MPI_INCLUDE_DIRS (may be empty with an MPI compiler wrapper).

file(REMOVE_RECURSE "${PREFIX}" "${PREFIX}-sources")
execute_process(COMMAND "${CMAKE_COMMAND}" --install "${BUILD_DIR}" --prefix "${PREFIX}"
                RESULT_VARIABLE result OUTPUT_QUIET)
if(NOT result EQUAL 0)
    message(FATAL_ERROR "cmake --install failed (${result})")
endif()

file(GLOB_RECURSE libraries "${PREFIX}/*/${LIBRARY}")
if(NOT libraries)
    message(FATAL_ERROR "${LIBRARY} not installed under ${PREFIX}")
endif()

set(flags -std=c++20 -fsyntax-only "-I${PREFIX}/include")
foreach(dir IN LISTS MPI_INCLUDE_DIRS)
    list(APPEND flags "-I${dir}")
endforeach()
foreach(header IN LISTS HEADERS)
    if(NOT EXISTS "${PREFIX}/include/EigenExa/${header}")
        message(FATAL_ERROR "include/EigenExa/${header} not installed under ${PREFIX}")
    endif()
    string(REPLACE "." "_" stem "${header}")
    set(source "${PREFIX}-sources/check_${stem}.cpp")
    file(WRITE "${source}" "#include \"EigenExa/${header}\"\n")
    execute_process(COMMAND "${CXX}" ${flags} "${source}" RESULT_VARIABLE result ERROR_VARIABLE errors)
    if(NOT result EQUAL 0)
        message(FATAL_ERROR "EigenExa/${header} does not compile on its own:\n${errors}")
    endif()
endforeach()
message(STATUS "install tree: ${LIBRARY} and ${HEADERS} installed; every header compiles on its own")
