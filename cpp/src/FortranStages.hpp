/**
 * @file FortranStages.hpp
 * @brief The stages of the Fortran reference that are not ported yet
 *        (library-internal; doc/C++PORT.md, D14).
 *
 * PentaSolver::solve calls the stages through this class. Each stage is
 * replaced by C++ in a later step of the roadmap, and its function here is
 * removed; when none is left, the library no longer needs the reference
 * (roadmap, phase 7).
 *
 * The reference keeps its state (communicators, process grid) in Fortran
 * module variables, set up by init() and released by free(). Limitations
 * while any stage is Fortran (not checked; the intermediate library is for
 * testing only):
 *  - only one PentaSolver may exist at a time;
 *  - its communicator must contain all processes of MPI_COMM_WORLD in the
 *    same order (the reference's eigen_init fails on other communicators,
 *    doc/C++PORT.md, section 6);
 *  - all sizes are 32-bit Fortran integers, so the local arrays are limited
 *    to 2^31 - 1 elements (sizes and leading dimensions passed to the
 *    stages are checked).
 *
 * Available only in builds with the reference (EIGENEXA_HAVE_FORTRAN_STAGES).
 */
#pragma once

#include "EigenExa/Types.hpp"

#include <mpi.h>

#include <limits>

namespace EigenExa
{

/// The Fortran stages of the solver (stateless: static members only).
class FortranStages
{
private:
    /// Largest value of a Fortran integer.
    static constexpr Index kMaxInt = std::numeric_limits<int>::max();

    /// Converts @p value to a 32-bit Fortran integer; Log::fail if it does not fit.
    static int toInt(Index value, const char* what);

public:
    FortranStages() = delete;

    /**
     * @brief Sets up the reference's state (eigen_init). Collective.
     * @param comm  Communicator; must be congruent with MPI_COMM_WORLD.
     * @param order Rank order of the process grid.
     */
    static void init(MPI_Comm comm, GridOrder order);

    /// Releases the reference's state (eigen_free). Collective.
    static void free();

    /**
     * @brief Scaling (eigen_scaling, src/eigen_scaling.F): multiplies A by a
     *        factor that brings its largest element into a safe range.
     * @param n   Matrix size.
     * @param a   Local part of A (element-cyclic layout); scaled in place.
     * @param lda Leading dimension of @p a.
     * @return The factor applied (1 if none; NaN if A contains a NaN).
     */
    static double scaling(Index n, double* a, Index lda);

    /**
     * @brief Reduction to pentadiagonal form (eigen_prd, src/eigen_prd.F):
     *        A = Q T Q^T with T pentadiagonal (half-bandwidth 2).
     * @param n         Matrix size.
     * @param a         In: local part of A. Out: the Householder reflectors of Q.
     * @param lda       Leading dimension of @p a.
     * @param d         Out: diagonal of T, n elements (on every process).
     * @param e         Out: e[0 .. n-1] first subdiagonal, e[lde .. lde+n-1]
     *                  second subdiagonal of T, in the reference's indexing
     *                  (on every process); 2 lde elements.
     * @param lde       Offset of the second subdiagonal in @p e.
     * @param blockSize Block size of the reduction (m_forward).
     */
    static void reduction(Index n, double* a, Index lda, double* d, double* e, Index lde, Index blockSize);

    /**
     * @brief Divide-and-conquer for the pentadiagonal T (eigen_dcx, src/dcx.F).
     * @param n   Matrix size.
     * @param d   In: diagonal of T. Out: the eigenvalues, ascending.
     * @param e   Subdiagonals of T, shifted as eigen_sx prepares them
     *            (2 lde elements); destroyed.
     * @param lde Offset of the second subdiagonal in @p e.
     * @param z   Out: local part of the eigenvectors of T.
     * @param ldz Leading dimension of @p z.
     * @return LAPACK-style info: 0 on success.
     */
    static int divideAndConquer(Index n, double* d, double* e, Index lde, double* z, Index ldz);

    /**
     * @brief Back-transformation Z := Q Z (eigen_common_trbakwy, reference's
     *        C++ part, src/trbakwy4.F interface).
     * @param n             Matrix size.
     * @param a             Householder reflectors from reduction().
     * @param lda           Leading dimension of @p a.
     * @param z             In: eigenvectors of T. Out: eigenvectors of A.
     * @param ldz           Leading dimension of @p z.
     * @param beta          @p e + lde, with @p e as returned by reduction()
     *                      (the reference passes e(1+nme:)); modified.
     * @param blockSize     Block size of the back-transformation (m_backward).
     * @param halfBandwidth Half-bandwidth of T (2).
     */
    static void backTransformation(Index n, const double* a, Index lda, double* z, Index ldz, double* beta,
                                   Index blockSize, Index halfBandwidth);
};

}  // namespace EigenExa
