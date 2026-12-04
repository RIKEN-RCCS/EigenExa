/**
 * @file Lapack.hpp
 * @brief Declarations of the BLAS / LAPACK / ScaLAPACK / BLACS routines used.
 *
 * Library-internal. The class Lapack holds the integer type of the libraries
 * and the checked conversion to it. Only the routines actually used are
 * declared here (doc/C++PORT.md, D7), with their Fortran calling convention:
 *  - symbol names in lower case with a trailing underscore;
 *  - all arguments by pointer;
 *  - integers of type Lapack::Int (32-bit for LP64 libraries, 64-bit for ILP64);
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

namespace EigenExa
{

/// Connection to the linked BLAS / LAPACK / ScaLAPACK / BLACS (stateless).
class Lapack
{
public:
    Lapack() = delete;

    /**
     * @brief Integer type of the linked libraries.
     *
     * 64-bit with ILP64 libraries (EIGENEXA_ILP64 = 1), 32-bit otherwise
     * (doc/C++PORT.md, D5).
     */
#if EIGENEXA_ILP64
    using Int = std::int64_t;
#else
    using Int = int;
#endif

    /// Number of entries of a ScaLAPACK array descriptor.
    static constexpr int kDescriptorLength = 9;

    /**
     * @brief Converts an Index to Lapack::Int, failing if it does not fit.
     *
     * With ILP64 libraries every Index fits. With LP64 libraries (32-bit
     * integers, e.g. the macOS development builds) a value outside the int
     * range is a fatal error (Log::fail) instead of a silent overflow.
     *
     * @param value Value to convert.
     * @param what  Short description of the value for the error message, e.g. "n".
     * @param comm  Communicator passed to Log::fail.
     * @return The value as Lapack::Int.
     */
    static Int toInt(Index value, std::string_view what, MPI_Comm comm)
    {
        if constexpr (sizeof(Int) < sizeof(Index))
        {
            if (value < std::numeric_limits<Int>::min() || value > std::numeric_limits<Int>::max())
            {
                Log::fail(std::string(what) + " = " + std::to_string(value) +
                              " does not fit into the 32-bit integers of the linked "
                              "BLAS/LAPACK/ScaLAPACK (build with EIGENEXA_ILP64=ON)",
                          comm, 1);
            }
        }
        return static_cast<Int>(value);
    }
};

// Declarations of the external routines. They have C linkage (their symbol
// names are exactly the Fortran ones); declaring them inside the namespace
// only lets them use Lapack::Int.
extern "C"
{

// ---- BLACS -----------------------------------------------------------------

/// BLACS_PINFO: this process's number and the number of processes (IntegerWidth's BLACS probe).
void blacs_pinfo_(Lapack::Int *mypnum, Lapack::Int *nprocs);

/// BLACS_GRIDINIT: creates a process grid in the system context `ictxt`.
void blacs_gridinit_(Lapack::Int *ictxt, const char *order, const Lapack::Int *nprow,
                     const Lapack::Int *npcol, std::size_t orderLength);

/// BLACS_GRIDINFO: grid shape and this process's coordinates.
void blacs_gridinfo_(const Lapack::Int *ictxt, Lapack::Int *nprow, Lapack::Int *npcol,
                     Lapack::Int *myrow, Lapack::Int *mycol);

/// BLACS_GRIDEXIT: releases a process grid.
void blacs_gridexit_(const Lapack::Int *ictxt);

// ---- ScaLAPACK tools -------------------------------------------------------

/// NUMROC: number of rows or columns of a distributed matrix owned by a process.
Lapack::Int numroc_(const Lapack::Int *n, const Lapack::Int *nb, const Lapack::Int *iproc,
                    const Lapack::Int *isrcproc, const Lapack::Int *nprocs);

/// DESCINIT: initialises an array descriptor.
void descinit_(Lapack::Int *desc, const Lapack::Int *m, const Lapack::Int *n, const Lapack::Int *mb,
               const Lapack::Int *nb, const Lapack::Int *irsrc, const Lapack::Int *icsrc,
               const Lapack::Int *ictxt, const Lapack::Int *lld, Lapack::Int *info);

/// INFOG2L: local indices and owner coordinates of the global entry (grindx, gcindx) (1-based).
void infog2l_(const Lapack::Int *grindx, const Lapack::Int *gcindx, const Lapack::Int *desc,
              const Lapack::Int *nprow, const Lapack::Int *npcol, const Lapack::Int *myrow,
              const Lapack::Int *mycol, Lapack::Int *lrindx, Lapack::Int *lcindx, Lapack::Int *rsrc,
              Lapack::Int *csrc);

/// INDXG2P: the process owning the global index indxglob (1-based) in one dimension.
Lapack::Int indxg2p_(const Lapack::Int *indxglob, const Lapack::Int *nb, const Lapack::Int *iproc,
                     const Lapack::Int *isrcproc, const Lapack::Int *nprocs);

/// INDXG2L: the local index (1-based) of the global index indxglob on its owner.
Lapack::Int indxg2l_(const Lapack::Int *indxglob, const Lapack::Int *nb, const Lapack::Int *iproc,
                     const Lapack::Int *isrcproc, const Lapack::Int *nprocs);

/// INDXL2G: the global index (1-based) of the local index indxloc on process iproc.
Lapack::Int indxl2g_(const Lapack::Int *indxloc, const Lapack::Int *nb, const Lapack::Int *iproc,
                     const Lapack::Int *isrcproc, const Lapack::Int *nprocs);

/// INFOG1L: local index and owner of the global index gindx in one dimension (1-based).
void infog1l_(const Lapack::Int *gindx, const Lapack::Int *nb, const Lapack::Int *nprocs,
              const Lapack::Int *myroc, const Lapack::Int *isrcproc, Lapack::Int *lindx, Lapack::Int *rocsrc);

// ---- PBLAS / ScaLAPACK -----------------------------------------------------

/// PDLASET: sub(A) := alpha off the diagonal, beta on it ('U', 'L' or all).
void pdlaset_(const char *uplo, const Lapack::Int *m, const Lapack::Int *n, const double *alpha,
              const double *beta, double *a, const Lapack::Int *ia, const Lapack::Int *ja,
              const Lapack::Int *desca, std::size_t uploLength);

/// PDGEMM: sub(C) := alpha op(sub(A)) op(sub(B)) + beta sub(C).
void pdgemm_(const char *transa, const char *transb, const Lapack::Int *m, const Lapack::Int *n,
             const Lapack::Int *k, const double *alpha, const double *a, const Lapack::Int *ia,
             const Lapack::Int *ja, const Lapack::Int *desca, const double *b, const Lapack::Int *ib,
             const Lapack::Int *jb, const Lapack::Int *descb, const double *beta, double *c,
             const Lapack::Int *ic, const Lapack::Int *jc, const Lapack::Int *descc,
             std::size_t transaLength, std::size_t transbLength);

/// PDLANGE: norm of a distributed matrix ('M', '1', 'I' or 'F').
double pdlange_(const char *norm, const Lapack::Int *m, const Lapack::Int *n, const double *a,
                const Lapack::Int *ia, const Lapack::Int *ja, const Lapack::Int *desca, double *work,
                std::size_t normLength);

// ---- BLAS ------------------------------------------------------------------

/// DCOPY: y := x.
void dcopy_(const Lapack::Int *n, const double *x, const Lapack::Int *incx, double *y, const Lapack::Int *incy);

/// DSCAL: x := alpha x.
void dscal_(const Lapack::Int *n, const double *alpha, double *x, const Lapack::Int *incx);

/// DNRM2: the Euclidean norm of x.
double dnrm2_(const Lapack::Int *n, const double *x, const Lapack::Int *incx);

/// DDOT: x^T y.
double ddot_(const Lapack::Int *n, const double *x, const Lapack::Int *incx, const double *y,
             const Lapack::Int *incy);

/// DAXPY: y := alpha x + y.
void daxpy_(const Lapack::Int *n, const double *alpha, const double *x, const Lapack::Int *incx, double *y,
            const Lapack::Int *incy);

/// DGEMV: y := alpha op(A) x + beta y.
void dgemv_(const char *trans, const Lapack::Int *m, const Lapack::Int *n, const double *alpha, const double *a,
            const Lapack::Int *lda, const double *x, const Lapack::Int *incx, const double *beta, double *y,
            const Lapack::Int *incy, std::size_t transLength);

/// DGEMM: C := alpha op(A) op(B) + beta C.
void dgemm_(const char *transa, const char *transb, const Lapack::Int *m, const Lapack::Int *n,
            const Lapack::Int *k, const double *alpha, const double *a, const Lapack::Int *lda, const double *b,
            const Lapack::Int *ldb, const double *beta, double *c, const Lapack::Int *ldc, std::size_t transaLength,
            std::size_t transbLength);

/// DTRSM: B := alpha op(A)^-1 B or alpha B op(A)^-1 with triangular A.
void dtrsm_(const char *side, const char *uplo, const char *transa, const char *diag, const Lapack::Int *m,
            const Lapack::Int *n, const double *alpha, const double *a, const Lapack::Int *lda, double *b,
            const Lapack::Int *ldb, std::size_t sideLength, std::size_t uploLength, std::size_t transaLength,
            std::size_t diagLength);

/// IDAMAX: the (1-based) index of the first entry of largest magnitude of x.
Lapack::Int idamax_(const Lapack::Int *n, const double *x, const Lapack::Int *incx);

/// DROT: the plane rotation (x, y) := (c x + s y, c y - s x).
void drot_(const Lapack::Int *n, double *x, const Lapack::Int *incx, double *y, const Lapack::Int *incy,
           const double *c, const double *s);

/// DGER: A := alpha x y^T + A.
void dger_(const Lapack::Int *m, const Lapack::Int *n, const double *alpha, const double *x,
           const Lapack::Int *incx, const double *y, const Lapack::Int *incy, double *a, const Lapack::Int *lda);

// ---- LAPACK ----------------------------------------------------------------

/// ILAVER: LAPACK's version (IntegerWidth's LAPACK probe).
void ilaver_(Lapack::Int *major, Lapack::Int *minor, Lapack::Int *patch);

/// DLAMCH: machine parameters ('E': the relative machine precision, eps).
double dlamch_(const char *cmach, std::size_t cmachLength);

/// DLAPY2: sqrt(x^2 + y^2) without unnecessary overflow.
double dlapy2_(const double *x, const double *y);

/// DLAPST (ScaLAPACK): the (1-based) permutation that sorts d ('I': increasing, 'D': decreasing).
void dlapst_(const char *id, const Lapack::Int *n, const double *d, Lapack::Int *indx, Lapack::Int *info,
             std::size_t idLength);

/**
 * DLAED4: the i-th (1-based) root dlam of the secular equation
 * 1 + rho sum_j z_j^2 / (d_j - dlam) = 0 (d ascending, n >= 1), and
 * delta_j = d_j - dlam (for n <= 2: the eigenvector).
 */
void dlaed4_(const Lapack::Int *n, const Lapack::Int *i, const double *d, const double *z, double *delta,
             const double *rho, double *dlam, Lapack::Int *info);

/// DLANST: norm of a symmetric tridiagonal matrix (d, e): 'M', '1', 'I' or 'F'.
double dlanst_(const char *norm, const Lapack::Int *n, const double *d, const double *e, std::size_t normLength);

/// DLASCL: A := (cto / cfrom) A, without over- or underflow ('G': a full matrix).
void dlascl_(const char *type, const Lapack::Int *kl, const Lapack::Int *ku, const double *cfrom,
             const double *cto, const Lapack::Int *m, const Lapack::Int *n, double *a, const Lapack::Int *lda,
             Lapack::Int *info, std::size_t typeLength);

/// DGESVD: singular value decomposition A = U diag(s) V^T.
void dgesvd_(const char *jobu, const char *jobvt, const Lapack::Int *m, const Lapack::Int *n, double *a,
             const Lapack::Int *lda, double *s, double *u, const Lapack::Int *ldu, double *vt,
             const Lapack::Int *ldvt, double *work, const Lapack::Int *lwork, Lapack::Int *info,
             std::size_t jobuLength, std::size_t jobvtLength);

/// DGEQRF: the QR factorisation A = Q R by Householder reflections (Q in compact form below R).
void dgeqrf_(const Lapack::Int *m, const Lapack::Int *n, double *a, const Lapack::Int *lda, double *tau,
             double *work, const Lapack::Int *lwork, Lapack::Int *info);

/// DORGQR: the first n columns of Q from DGEQRF's reflectors.
void dorgqr_(const Lapack::Int *m, const Lapack::Int *n, const Lapack::Int *k, double *a, const Lapack::Int *lda,
             const double *tau, double *work, const Lapack::Int *lwork, Lapack::Int *info);

/// DSYEVD: all eigenvalues and (optionally) eigenvectors of a symmetric matrix.
void dsyevd_(const char *jobz, const char *uplo, const Lapack::Int *n, double *a,
             const Lapack::Int *lda, double *w, double *work, const Lapack::Int *lwork,
             Lapack::Int *iwork, const Lapack::Int *liwork, Lapack::Int *info,
             std::size_t jobzLength, std::size_t uploLength);

}  // extern "C"

}  // namespace EigenExa
