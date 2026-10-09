/**
 * @file Lapack.hpp
 * @brief Declarations of the BLAS / LAPACK / ScaLAPACK / BLACS routines used.
 *
 * Library-internal. Only the routines actually used are declared here
 * (doc/C++PORT.md, D7), with their Fortran calling convention:
 *  - symbol names in lower case with a trailing underscore;
 *  - all arguments by pointer;
 *  - integers of type LapackInt (32-bit for LP64 libraries, 64-bit for ILP64);
 *  - for every CHARACTER argument, a hidden length argument of type
 *    std::size_t, appended after all regular arguments, in the same order.
 *    Several of these routines are written in Fortran (e.g. PDLANGE, DSYEVD)
 *    and modern gfortran relies on the hidden lengths. For routines written
 *    in C (e.g. PDGEMM in reference ScaLAPACK) the extra trailing arguments
 *    are harmless, so they are passed uniformly.
 */
#pragma once

#include "EigenExa/Config.hpp"
#include "EigenExa/Log.hpp"
#include "EigenExa/Types.hpp"

#include <mpi.h>

#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <string_view>

namespace EigenExa {

/**
 * @brief Integer type of the linked BLAS / LAPACK / ScaLAPACK / BLACS.
 *
 * 64-bit with ILP64 libraries (EIGENEXA_ILP64 = 1), 32-bit otherwise
 * (doc/C++PORT.md, D5).
 */
#if EIGENEXA_ILP64
using LapackInt = std::int64_t;
#else
using LapackInt = int;
#endif

/// Number of entries of a ScaLAPACK array descriptor.
inline constexpr int kDescriptorLength = 9;

/**
 * @brief Converts an Index to LapackInt, failing if it does not fit.
 *
 * With ILP64 libraries every Index fits. With LP64 libraries (32-bit
 * integers, e.g. the macOS development builds) a value outside the int range
 * is a fatal error (Log::fail) instead of a silent overflow.
 *
 * @param value Value to convert.
 * @param what  Short description of the value for the error message, e.g. "n".
 * @param comm  Communicator passed to Log::fail.
 * @return The value as LapackInt.
 */
inline LapackInt toLapackInt(Index value, std::string_view what, MPI_Comm comm)
{
    if constexpr (sizeof(LapackInt) < sizeof(Index)) {
        if (value < std::numeric_limits<LapackInt>::min() ||
            value > std::numeric_limits<LapackInt>::max()) {
            Log::fail(std::string(what) + " = " + std::to_string(value) +
                          " does not fit into the 32-bit integers of the linked "
                          "BLAS/LAPACK/ScaLAPACK (build with EIGENEXA_ILP64=ON)",
                      comm, 1);
        }
    }
    return static_cast<LapackInt>(value);
}

}  // namespace EigenExa

extern "C" {

using EigenExa::LapackInt;

// ---- BLACS -----------------------------------------------------------------

/// BLACS_GRIDINIT: creates a process grid in the system context `ictxt`.
void blacs_gridinit_(LapackInt* ictxt, const char* order, const LapackInt* nprow,
                     const LapackInt* npcol, std::size_t orderLength);

/// BLACS_GRIDINFO: grid shape and this process's coordinates.
void blacs_gridinfo_(const LapackInt* ictxt, LapackInt* nprow, LapackInt* npcol,
                     LapackInt* myrow, LapackInt* mycol);

/// BLACS_GRIDEXIT: releases a process grid.
void blacs_gridexit_(const LapackInt* ictxt);

// ---- ScaLAPACK tools -------------------------------------------------------

/// NUMROC: number of rows or columns of a distributed matrix owned by a process.
LapackInt numroc_(const LapackInt* n, const LapackInt* nb, const LapackInt* iproc,
                  const LapackInt* isrcproc, const LapackInt* nprocs);

/// DESCINIT: initialises an array descriptor.
void descinit_(LapackInt* desc, const LapackInt* m, const LapackInt* n, const LapackInt* mb,
               const LapackInt* nb, const LapackInt* irsrc, const LapackInt* icsrc,
               const LapackInt* ictxt, const LapackInt* lld, LapackInt* info);

// ---- PBLAS / ScaLAPACK -----------------------------------------------------

/// PDGEMM: sub(C) := alpha op(sub(A)) op(sub(B)) + beta sub(C).
void pdgemm_(const char* transa, const char* transb, const LapackInt* m, const LapackInt* n,
             const LapackInt* k, const double* alpha, const double* a, const LapackInt* ia,
             const LapackInt* ja, const LapackInt* desca, const double* b, const LapackInt* ib,
             const LapackInt* jb, const LapackInt* descb, const double* beta, double* c,
             const LapackInt* ic, const LapackInt* jc, const LapackInt* descc,
             std::size_t transaLength, std::size_t transbLength);

/// PDLANGE: norm of a distributed matrix ('M', '1', 'I' or 'F').
double pdlange_(const char* norm, const LapackInt* m, const LapackInt* n, const double* a,
                const LapackInt* ia, const LapackInt* ja, const LapackInt* desca, double* work,
                std::size_t normLength);

// ---- LAPACK ----------------------------------------------------------------

/// DSYEVD: all eigenvalues and (optionally) eigenvectors of a symmetric matrix.
void dsyevd_(const char* jobz, const char* uplo, const LapackInt* n, double* a,
             const LapackInt* lda, double* w, double* work, const LapackInt* lwork,
             LapackInt* iwork, const LapackInt* liwork, LapackInt* info,
             std::size_t jobzLength, std::size_t uploLength);

}  // extern "C"
