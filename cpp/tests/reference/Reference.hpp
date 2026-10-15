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
void eigenexa_reference_get_matdims(int n, int* nx, int* ny, int mForward, int mBackward,
                                    char mode);

/**
 * @brief Local array dimensions eigen_sx requires (eigen_get_matdims0, mode 'O').
 *
 * Unlike eigenexa_reference_get_matdims(), without the maximum with the FS
 * solver's requirement. nx = ny = -1 if the reference refuses n because of
 * its 32-bit size limit.
 */
void eigenexa_reference_get_matdims0(int n, int* nx, int* ny, int mForward, int mBackward);

/**
 * @brief The reference's padding search for leading dimensions
 *        (C++ implementation of CSTAB_get_optdim, src/CSTAB/CSTAB_C.cpp).
 */
void CSTAB_get_optdim_c(int nMin, int nUnroll, int deltaL1, int deltaL2, int* nOpt);

/**
 * @brief Process grid of the reference (eigen_get_procs, eigen_get_id).
 * @param rows   Output: number of grid rows.
 * @param cols   Output: number of grid columns.
 * @param myRow  Output: this process's grid row, 0-based.
 * @param myCol  Output: this process's grid column, 0-based.
 */
void eigenexa_reference_get_grid(int* rows, int* cols, int* myRow, int* myCol);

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
void eigenexa_reference_sx(int n, double* a, int lda, double* w, double* z, int ldz, int mForward,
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
void eigenexa_reference_scaling(int n, double* a, int lda, double* sigma);

/// @brief Releases the reference's resources (eigen_free and what it leaves behind).
void eigenexa_reference_free();

// ---- Parts of the reference's back-transformation (C++, src/trbakwy4/) ----
// Called directly; they need the reference's state from eigen_init
// (eigenexa_reference_init or FortranStages::init). 1-based indices.

/**
 * @brief The reference's back-transformation eigen_common_trbakwy: Z := Q Z
 *        with the reflectors that its reduction left in A and its beta (the
 *        second half of e), which it normalises in place. nvec = n here.
 */
void eigen_common_trbakwy_dbl(int n, int nvec, const double* a, int nma0, double* z, int nmz0, double* beta,
                              int m0, int iblk);

/**
 * @brief Allocates the reference's gather buffer trbk_buf (@p size doubles);
 *        trbakwy_datacast_dbl needs blockSize * ldv of them.
 */
void trbakwy_alloc_buffer(int size);

/**
 * @brief The reference's trbakwy_datacast: gathers the block of reflectors
 *        of global columns i .. i + m - 1 (1-based) into @p v (leading
 *        dimension @p nm) on every process of the grid row; also zeroes
 *        ss[0 .. iloopEnd * m + 65542).
 */
void trbakwy_datacast_dbl(int iloopEnd, int m, int i, const double* a, int nma, double* v, int nm, double* ss,
                          int iblk);

// ---- Index helpers and the row-to-column redistribution of the reduction ----
// They need the reference's state from eigen_init. 1-based indices.

/**
 * @brief The reference's eigen_diag_loop_info: this process's diagonal
 *        elements (g, g), @p lstart <= g <= @p lend, are at local column
 *        istart + k * istep and local row jstart + k * jstep for
 *        k = kstart .. kend (none if kend < kstart). The reference uses
 *        lstart = 1 only.
 */
void eigenexa_reference_diag_loop_info(int lstart, int lend, int* kstart, int* kend, int* istart, int* istep,
                                       int* jstart, int* jstep);

/// @brief The reference's eigen_vector_zeropad_x(v, length).
void eigenexa_reference_zeropad_x(double* v, int length);

/// @brief The reference's eigen_vector_zeropad_y(v, length).
void eigenexa_reference_zeropad_y(double* v, int length);

/**
 * @brief The reference's datacast_dbl2 (C++ in src/comm/comm.hpp: datacast2):
 *        copies the row-distributed vectors urX, uiX of global length *n to
 *        the column distribution in urY, uiY. uT and uS are work arrays of
 *        2 * *n doubles; *colId only selects a timer.
 */
void comm_datacast_dbl2(double* urY, double* uiY, double* urX, double* uiX, double* uT, double* uS, int* n,
                        int* colId);

/**
 * @brief The reference's reduction to pentadiagonal form as a whole,
 *        eigen_prd (src/eigen_prd.F), after eigen_init
 *        (eigenexa_reference_init or FortranStages::init).
 * @param n          Matrix size.
 * @param a          In: local part of A. Out: the Householder reflectors.
 * @param lda        Leading dimension of @p a.
 * @param d          Out: the diagonal of T, n elements (on every process).
 * @param e          Out: e[0 .. n-1] the first and e[lde .. lde+n-1] the
 *                   second subdiagonal of T (on every process); 2 lde elements.
 * @param lde        Offset of the second subdiagonal in @p e.
 * @param blockSize  Block size of the reduction (m_forward).
 */
void eigenexa_reference_prd(int n, double* a, int lda, double* d, double* e, int lde, int blockSize);

// ---- The parts of the pentadiagonal reduction (eigen_prd_body, src/eigen_prd.F) ----
// For a driver that mirrors eigen_prd_body; they need the reference's state
// from eigen_init. Arguments as in the reference: 1-based i and iBase,
// leading dimensions nm (A and the panel w) and nv (u_x, u_y, v_x, v_y);
// a column k of a buffer is passed as the address of its first element.
// computeU, au, computeV and common2update must be called by all threads of
// the OpenMP parallel region, the others by one thread (as in eigen_prd_body).
// c is the 2 x 2 matrix shared by compute_u and compute_v.

void eigenexa_reference_prd_init(double* a, int nm, int n, double* d, double* e, int ne, double* uT, double* vT,
                                 int nv);
void eigenexa_reference_prd_panel_load(double* a, double* w, int nm, double* dT, double* ux, double* uy,
                                       double* vx, double* vy, int nv, int m, int iBase, int iBlock);
void eigenexa_reference_prd_compute_u(double* w, int nm, double* ux, double* uy, int nv, double* uT, double* vT,
                                      int i, double* c, double* e, int ne);
void eigenexa_reference_prd_au(double* a, int nm, double* ux, double* uy, double* vx, int nv, double* uT,
                               double* vT, double* dT, int i, int iBase, int m);
void eigenexa_reference_prd_compute_v(double* ux, double* vx, double* vy, int nv, double* uT, double* vT,
                                      double* c, int i, int iBase, int m);
void eigenexa_reference_prd_local_2update(double* w, int nm, double* ux, double* uy, double* vx, double* vy,
                                          int nv, int iBase, int i);
void eigenexa_reference_prd_panel_store(double* a, double* w, int nm, double* dT, int m, int iBase);
void eigenexa_reference_common_2update(double* a, int nm, double* ux, double* uy, double* vx, double* vy, int nv,
                                       int m, int iBase);
void eigenexa_reference_prd_final(double* a, int nm, int n, double* d, double* e, int ne, double* uT);

}
