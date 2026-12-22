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

#include <mpi.h>

extern "C"
{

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
void eigenexa_reference_get_matdims(int n, int *nx, int *ny, int mForward, int mBackward,
                                    char mode);

/**
 * @brief Local array dimensions eigen_sx requires (eigen_get_matdims0, mode 'O').
 *
 * Unlike eigenexa_reference_get_matdims(), without the maximum with the FS
 * solver's requirement. nx = ny = -1 if the reference refuses n because of
 * its 32-bit size limit.
 */
void eigenexa_reference_get_matdims0(int n, int *nx, int *ny, int mForward, int mBackward);

/**
 * @brief The reference's padding search for leading dimensions
 *        (C++ implementation of CSTAB_get_optdim, src/CSTAB/CSTAB_C.cpp).
 */
void CSTAB_get_optdim_c(int nMin, int nUnroll, int deltaL1, int deltaL2, int *nOpt);

/**
 * @brief Process grid of the reference (eigen_get_procs, eigen_get_id).
 * @param rows   Output: number of grid rows.
 * @param cols   Output: number of grid columns.
 * @param myRow  Output: this process's grid row, 0-based.
 * @param myCol  Output: this process's grid column, 0-based.
 */
void eigenexa_reference_get_grid(int *rows, int *cols, int *myRow, int *myCol);

/**
 * @brief All eigenvalues and eigenvectors (eigen_sx with mode 'A', nvec = n).
 *
 * The local arrays are in the reference's element-cyclic layout; their
 * dimensions come from eigenexa_reference_get_matdims() with the same block
 * sizes. A is destroyed (eigen_sx even stores timing information in its
 * first local entries).
 *
 * @param n          Matrix size.
 * @param a          Local part of the symmetric matrix A (destroyed).
 * @param lda        Leading dimension of @p a (nx).
 * @param w          Output: all n eigenvalues in ascending order, on every process.
 * @param z          Output: local part of the eigenvectors.
 * @param ldz        Leading dimension of @p z (nx).
 * @param mForward   Block size of the reduction (default 48).
 * @param mBackward  Block size of the back-transformation (default 128).
 */
void eigenexa_reference_sx(int n, double *a, int lda, double *w, double *z, int ldz, int mForward,
                           int mBackward);

/**
 * @brief The reference's scaling stage, eigen_scaling(n, a, lda, sigma)
 *        (after eigenexa_reference_init): scales the upper triangle of A into
 *        a safe range.
 * @param n     Matrix size.
 * @param a     Local part of A (element-cyclic layout), scaled in place.
 * @param lda   Leading dimension of @p a.
 * @param sigma Output: the factor applied (1 if none; NaN if the upper
 *              triangle contains a NaN or an infinite element).
 */
void eigenexa_reference_scaling(int n, double *a, int lda, double *sigma);

/// @brief Releases the reference's resources (eigen_free and what it leaves behind).
void eigenexa_reference_free();

// ---- Index helpers and the row-to-column redistribution of the reduction ----
// They need the reference's state from eigen_init. 1-based indices.

/**
 * @brief The reference's eigen_diag_loop_info: this process's diagonal
 *        elements (g, g), @p lstart <= g <= @p lend, are at local column
 *        istart + k * istep and local row jstart + k * jstep for
 *        k = kstart .. kend (none if kend < kstart). The reference uses
 *        lstart = 1 only.
 */
void eigenexa_reference_diag_loop_info(int lstart, int lend, int *kstart, int *kend, int *istart, int *istep,
                                       int *jstart, int *jstep);

/// @brief The reference's eigen_vector_zeropad_x(v, length).
void eigenexa_reference_zeropad_x(double *v, int length);

/// @brief The reference's eigen_vector_zeropad_y(v, length).
void eigenexa_reference_zeropad_y(double *v, int length);

/**
 * @brief The reference's datacast_dbl2 (C++ in src/comm/comm.hpp: datacast2):
 *        copies the row-distributed vectors urX, uiX of global length *n to
 *        the column distribution in urY, uiY. uT and uS are work arrays of
 *        2 * *n doubles; *colId only selects a timer.
 */
void comm_datacast_dbl2(double *urY, double *uiY, double *urX, double *uiX, double *uT, double *uS, int *n,
                        int *colId);

/**
 * @brief The reference's reduction to pentadiagonal form as a whole,
 *        eigen_prd (src/eigen_prd.F), after eigen_init
 *        (eigenexa_reference_init).
 * @param n          Matrix size.
 * @param a          In: local part of A. Out: the Householder reflectors.
 * @param lda        Leading dimension of @p a.
 * @param d          Out: the diagonal of T, n elements (on every process).
 * @param e          Out: e[0 .. n-1] the first and e[lde .. lde+n-1] the
 *                   second subdiagonal of T (on every process); 2 lde elements.
 * @param lde        Offset of the second subdiagonal in @p e.
 * @param blockSize  Block size of the reduction (m_forward).
 */
void eigenexa_reference_prd(int n, double *a, int lda, double *d, double *e, int lde, int blockSize);

// ---- The parts of the divide-and-conquer (eigen_dcx, src/dcx.F and the files it calls) ----
// For a driver that mirrors eigen_dcx, my_pdsxedc, my_pdlaed0 and my_pdlaed1;
// they need the reference's state from eigen_init. Arguments as in the
// reference: 1-based global indices, ScaLAPACK descriptors (9 integers).
// pdlaedz and pdlaed3 must be called by all threads of an OpenMP parallel
// region, the others by one thread outside parallel regions.

/// @brief eigen_get_blacs_context(): the BLACS context of the reference's process grid.
int eigenexa_reference_blacs_context();

/// @brief my_pdlaedz: the vector z of a rank-one update of a merge (summed over all processes).
void eigenexa_reference_pdlaedz(int istage, int hbw, int n, int n1, int id, double *q, int iq, int jq, int ldq,
                                const int *descq, double *z, double *work, double *v);

/// @brief my_pdlaed2: deflation; k, rho (changed), nn, nn1, nn2, ib1, ib2 by reference.
void eigenexa_reference_pdlaed2(int ictxt, int *k, int n, int n1, int nb, double *d, int drow, int dcol, double *q,
                                int ldq, double *rho, double *z, double *w, double *dlamda, double *q2, int ldq2,
                                double *qbuf, int *ctot, int *psm, int npcol, int *indx, int *indxc, int *indxp,
                                int *indcol, int *coltyp, int *nn, int *nn1, int *nn2, int *ib1, int *ib2);

/// @brief my_pdlaed3: secular equation and eigenvectors of the rank-one problem; info is this thread's.
void eigenexa_reference_pdlaed3(int ictxt, int k, int n, int nb, double *d, int drow, int dcol, double rho,
                                double *dlamda, double *w, double *z, double *u, int ldu, double *buf, int *indx,
                                int *indcol, int *indrow, int *indxr, int *indxc, int *ctot, int npcol, int *info);

/// @brief lapack_eigen2: one leaf, the dense band block solved by dsyevd into q.
void eigenexa_reference_lapack_eigen2(int nGlobal, int n, int hbw, int id, double *d, double *e, int lde, double *q,
                                      int ldq);

/// @brief my_pdlasrt('I', ...): eigenvalues sorted ascending, the columns of Q with them.
void eigenexa_reference_pdlasrt(int n, double *d, double *q, int iq, int jq, const int *descq, double *work, int lwork,
                                int *iwork, int liwork, int *info);

/**
 * @brief The reference's divide-and-conquer as a whole, eigen_dcx(n, nvec, d,
 *        e, lde, z, ldz, info) (src/dcx.F; after eigenexa_reference_init):
 *        d := the eigenvalues of the pentadiagonal T (ascending), z := its
 *        eigenvectors (element-cyclic, leading dimension ldz).
 * @param e     T's subdiagonals as eigen_sx prepares them (2 lde); destroyed.
 * @param info  Output: eigen_dcx's info (always 0, see doc/C++PORT.md, D29).
 */
void eigenexa_reference_dcx(int n, int nvec, double *d, double *e, int lde, double *z, int ldz, int *info);

/// @brief dc_redist1: the first pass of the redistribution of Q (along the grid rows).
void eigenexa_reference_dc_redist1(int n, int nvec, int nb, double *a, double *b, int ldm, double *wk, int lwk);

/// @brief dc_redist2: the second pass, into the element-cyclic Z (along the grid columns).
void eigenexa_reference_dc_redist2(int n, int nvec, int nb, double *a, int lda, double *b, int ldb, double *wk,
                                   int lwk);

/**
 * @brief The reference's sum over a communicator (comm_reduce_dbl, C++ in
 *        src/comm/comm.hpp: reduce; the path depends on the compiler, D16):
 *        on return both @p buf and @p work hold the sum of @p buf over the
 *        processes of the communicator with Fortran handle @p fcomm.
 */
void comm_reduce_dbl(double *buf, double *work, int *n, int *colId, MPI_Fint *fcomm);

/**
 * @brief The reference's binary-tree sum (comm_allreduce_binary_sum_dbl,
 *        C++ in src/comm/comm.hpp: ALLREDUCE_binary_sum, with Kahan
 *        compensation): @p r0 := the sum of @p r over the processes of the
 *        communicator with Fortran handle @p fcomm (@p r is overwritten).
 */
void comm_allreduce_binary_sum_dbl(MPI_Fint *fcomm, int *s, double *r, double *r0);

/**
 * @brief The reference's binary-tree product (comm_allreduce_binary_prod_dbl,
 *        C++ in src/comm/comm.hpp: ALLREDUCE_binary_prod): @p r0 := the
 *        product of @p r over the processes of the communicator with Fortran
 *        handle @p fcomm (@p r is overwritten).
 */
void comm_allreduce_binary_prod_dbl(MPI_Fint *fcomm, int *s, double *r, double *r0);

}
