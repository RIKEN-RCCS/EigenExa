/**
 * @file Reference.hpp
 * @brief C++ declarations of the wrappers around the Fortran reference EigenExa.
 *
 * Implemented in ReferenceShim.f90. Used only by tests and benchmarks, for
 * A/B comparison with the port (doc/C++PORT.md, section 3).
 *
 * All functions are collective over the communicator given to
 * eigenexa_reference_init(). Integers are 32-bit, as in the reference.
 */
#pragma once

extern "C" {

/**
 * @brief Initialises the reference (eigen_init).
 * @param commF  Fortran handle of the communicator, from MPI_Comm_c2f().
 * @param order  Process grid order: 'C' (column-major) or 'R' (row-major).
 */
void eigenexa_reference_init(int commF, char order);

/**
 * @brief Local array dimensions required by the reference (eigen_get_matdims).
 * @param n          Matrix size.
 * @param nx         Output: leading dimension of the local arrays.
 * @param ny         Output: column capacity of the local arrays.
 * @param mForward   Block size of the reduction (eigen_sx default: 48).
 * @param mBackward  Block size of the back-transformation (eigen_sx default: 128).
 * @param mode       Padding mode, 'O' for the performance-optimised layout.
 */
void eigenexa_reference_get_matdims(int n, int* nx, int* ny, int mForward, int mBackward,
                                    char mode);

/// @brief Releases the reference's resources (eigen_free).
void eigenexa_reference_free();

}
