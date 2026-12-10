/**
 * @file PentadiagonalReduction.hpp
 * @brief Reduction of the symmetric A to pentadiagonal form, A = Q T Q^T
 *        (library-internal; roadmap phase 4).
 *
 * Replaces eigen_prd (src/eigen_prd.F and the files eigen_prd_t*.F,
 * eigen_t1.F it calls). The columns are reduced from the right, two at a
 * time, in panels of blockSize columns; doc/C++PORT.md, phase 4, describes
 * the algorithm. On exit, A holds the Householder reflectors of Q (read by
 * BackTransformation), d the diagonal of T and e its two subdiagonals.
 *
 * reduce() runs the whole stage. Its parts: the data movement around the
 * panels (initialise, loadPanel, storePanel, finalise; step 4.2), the pairs
 * of reflectors (computeReflectors, 4.3), v := A u (multiplyMatrix, 4.4),
 * its corrections and the update of the panel (computeUpdateVectors,
 * updatePanel, 4.5), and the update of the matrix left of the panel
 * (updateTrailingMatrix, 4.6).
 *
 * OpenMP: every member is called from one thread, outside parallel regions;
 * the members that compute in parallel open their own regions, and all
 * communication happens on the calling thread between them (as in
 * BackTransformation; the reference instead keeps one parallel region
 * around the whole stage, with its master thread communicating).
 *
 * All indices are 0-based. The reference's 1-based i_base, the number of
 * columns left of a panel, is the 0-based global column of the panel's
 * first column here ("base").
 *
 * Fortran / reference names: m_orig = blockSize, m = min(blockSize, n),
 * MBAND = kHalfBandwidth, w = m_panel, u_x, u_y, v_x, v_y = m_ux, m_uy,
 * m_vx, m_vy (leading dimension nv = m_ldv), d_t = m_diagonal, c = m_c,
 * i_base = base, m0 = width, i - 1 = column (the second column of a pair),
 * L = column - 1, TRD_COMM_WORLD = comm, x_COMM_WORLD = colComm,
 * y_COMM_WORLD = rowComm; in eigen_prd_au: x_pos = rowLength, y_pos =
 * columnLength, n2 (iloop_end) = columnCount, u0_z, u1_z, v0_z, v1_z =
 * m_threadProducts, DO_UNROLL = kUnroll, DO_ITR = kGroupsPerShare,
 * LX = kRowBlock, VLEN = kRowChunk.
 */
#pragma once

#include "EigenExa/Config.hpp"
#include "EigenExa/LocalLayout.hpp"
#include "EigenExa/PentaSolver.hpp"
#include "EigenExa/Types.hpp"
#include "Timer.hpp"
#include "VectorRedistribution.hpp"

#include <algorithm>
#include <limits>
#include <vector>

namespace EigenExa
{

class ProcessGrid;

/// Pentadiagonal reduction for one matrix size; owns its workspace.
class PentadiagonalReduction
{
protected:
    /// Half-bandwidth of T: the reflectors come in pairs (the reference's MBAND).
    static constexpr Index kHalfBandwidth = 2;

    const ProcessGrid &m_grid;
    LocalLayout m_layout;
    Index m_n = 0;

    /// Columns per panel: min(blockSize, n) (the reference's m).
    Index m_blockSize = 1;

    /// Leading dimension of the panel buffer m_panel: m_layout.ld().
    Index m_ldPanel = 1;

    /**
     * Leading dimension of the vector buffers (the reference's nv): the
     * local rows ceil(n / rows) plus 2, padded against cache thrashing
     * (CachePadding, unroll 6, windows 64 and 96). Also enough for the
     * column-distributed vectors (ceil(n / cols), cols >= rows).
     */
    Index m_ldv = 1;

    /// The panel's local columns, all local rows (the reference's w); m_ldPanel x m_blockSize.
    std::vector<double> m_panel;

    /// Reflectors u and the vectors v of the current panel, row and column distribution; m_ldv x m_blockSize each.
    std::vector<double> m_ux, m_uy, m_vx, m_vy;

    /// Diagonal of A by local column, while the panels are worked on (the reference's d_t); m_ldv.
    std::vector<double> m_diagonal;

    /**
     * The scalars of the current pair of reflectors, as a 2 x 2 matrix
     * (column-major; the reference's c): diag(1 / beta_0, 1 / beta_1), so
     * that H_k = I - u_k u_k^T / beta_k.
     */
    double m_c[4] = {0.0, 0.0, 0.0, 0.0};
    /// C12: a squared norm of a pair's vector at most this counts as zero: (eps max |a_ij|)^2, set by reduce().
    double m_negligible = 0.0;
    /**
     * C12: the dependent pairs of the current reduce() (a vector counted as
     * zero or dependent, or the first pass's s22 not positive), the same on
     * every process; a statistic (dependentPairs()). Only for such a pair
     * can the result differ from the reference's, which decides by exact
     * zeros and takes sqrt of a negative s22.
     */
    Index m_dependentPairs = 0;

    /// Copies the reflectors from the row to the column distribution.
    VectorRedistribution m_redistribution;

    /// Number of panels: ceil((n - firstBase()) / blockSize), 0 if n <= firstBase().
    Index panelCount() const;

    /**
     * Global column of the first column of panel @p panel (0 = the leftmost;
     * they are processed from the last to the first): the columns left of
     * the first panel, 2 + n mod 2, are already pentadiagonal.
     */
    Index panelBase(Index panel) const { return firstBase() + panel * m_blockSize; }

    /// Number of columns of panel @p panel: min(blockSize, n - base); even if blockSize is.
    Index panelWidth(Index panel) const { return std::min(m_blockSize, m_n - panelBase(panel)); }

    /// Columns before the first panel: 2 + n mod 2.
    Index firstBase() const { return kHalfBandwidth + m_n % kHalfBandwidth; }

    /**
     * @brief Before the panels (the reference's eigen_prd_init): d := the
     *        diagonal of A (summed over the processes in finalise()), e := 0,
     *        and the strictly lower triangle of A (its local rows) := 0. The
     *        reference also zeroes the padding rows up to lda, which nothing
     *        reads; the port leaves them alone (D31), so that a large lda
     *        costs no memory.
     * @param d   n elements.
     * @param e   Two parts of n elements, the second at e + lde.
     */
    void initialise(double *a, Index lda, double *d, double *e, Index lde) const;

    /**
     * @brief Loads the panel of global columns base .. base + width - 1
     *        (the reference's eigen_prd_panel_load): its local columns,
     *        local rows 0 .. localRowCount(base + width) - 1, into
     *        m_panel; the diagonal elements of A of the global columns
     *        0 .. base + width - 2 into m_diagonal (by local column) and
     *        := 0 in A; the first width columns of m_ux, m_vx (rows up to
     *        ceil((base + width) / rows)) and of m_uy, m_vy (rows up to
     *        ceil((base + width) / cols)) := 0.
     */
    void loadPanel(double *a, Index lda, Index base, Index width);

    /**
     * @brief Stores the panel back (the reference's eigen_prd_panel_store):
     *        for each of its local columns, global column g, the local rows
     *        of the global rows 0 .. g from m_panel into A; the diagonal of
     *        the global columns 0 .. base - 1 back from m_diagonal.
     */
    void storePanel(double *a, Index lda, Index base, Index width) const;

    /**
     * @brief After the panels (the reference's eigen_prd_final). Collective
     *        over the grid.
     *  - e(c) := A(c - 1, c) and e(lde + c) := A(c - 2, c) for the columns
     *    c = 1 .. 1 + n mod 2 left of the first panel, on the owner of the
     *    element (0 elsewhere), and the element := 0 in A;
     *  - on the owners of diagonal elements: d(g) and A(g, g) swapped (A
     *    gets back the original diagonal, d the diagonal of T);
     *  - d summed over all processes (each element has one owner, the
     *    others contribute 0);
     *  - the entries of e from the first step made known everywhere: for odd
     *    n, e(1), e(2), e(lde + 2) summed over all processes; for even n,
     *    e(1) broadcast from its owner along its grid column, then along the
     *    grid rows (as the reference: the same values, and signed zeros
     *    kept);
     *  - e(0), e(lde), e(lde + 1) := 0.
     * Only entries 0 .. n - 1 of each part of e are written. (For n = 1
     * the reference also sums e(1), e(2), e(lde + 2), which lie beyond n,
     * and so multiplies whatever they hold by the number of processes.)
     */
    void finalise(double *a, Index lda, double *d, double *e, Index lde);

    /**
     * @brief The pair of Householder reflectors for the global columns
     *        column - 1 and column of the panel that starts at @p base (the
     *        reference's eigen_prd_compute_u, src/eigen_prd_t4x.F). Collective
     *        over the grid; call from one thread.
     *
     * With L = column - 1, the pair's rows 0 .. L - 1 (the part above the
     * band) are reduced to the band in one step:
     *  1. the pair's panel columns (local rows up to ceil((L + 1) / rows))
     *     are broadcast along the grid row from their owners, so that every
     *     process of a grid row holds both;
     *  2. twice (re-orthogonalisation): the Gram matrix
     *     [t11 t12; t12 t22] of the pair (rows < L), computed by grid column
     *     0 (each process scales by its local maximum, sums over the grid
     *     column) and broadcast along the grid row; a modified Cholesky
     *     factorisation [1 0; s12 1] diag(s11, s22) [1 s12; 0 1] and the
     *     columns made orthogonal (u_0 := u_0 - s12 u_1); r12 accumulates
     *     s12. The rules for dependent pairs (C12, replacing D23 and the
     *     reference's tests for exact zeros):
     *     - u_1 counts as zero if t11 <= m_negligible = (eps max |a_ij|)^2
     *       (it is rounding residue); then there is no first reflector, and
     *       u_0(L - 1) is T's entry (L - 1, column - 1) as it is
     *       (taken out of u_0 in the first pass);
     *     - only the second pass decides whether u_0 is dependent: u_0 := 0
     *       and the second reflector dropped if s22 <= kDependence t22 of
     *       that pass ("twice is enough": the vector after the first pass
     *       was rounding residue in the span of u_1) or s22 <=
     *       m_negligible. The first pass's s22 cancels and decides nothing;
     *  3. the Householder vectors: sigma_1 = -sign(sqrt(s11), u_1(L - 1)),
     *     u_1(L - 1) -= sigma_1, beta_1 = -u_1(L - 1) sigma_1; u_0 corrected
     *     by u_1 (u_0 += sigma_1 u_0(L - 1) / beta_1 u_1); then sigma_0,
     *     beta_0 from u_0(L - 2) the same way; u_0(L - 1) := 0 and
     *     u_1(L) := 0 (also when u_1 = 0: the reflectors keep to the rows
     *     0 .. column - 3 and 0 .. column - 2 that the back-transformation
     *     reads);
     *  4. e(column - 1) = sigma_1 r12 (or u_0(L - 1) when u_1 = 0),
     *     e(column) = A(L, column) (the element just below the band),
     *     e(lde + column - 1) = sigma_0, e(lde + column) = sigma_1;
     *     m_c = diag(1 / beta_0, 1 / beta_1);
     *  5. u back into the panel columns, and to the column distribution
     *     (m_uy, length L + 1; VectorRedistribution), with zero padding.
     * The reflectors are kept in m_ux, m_uy at the panel slots of the two
     * columns. The arithmetic is the reference's, operation by operation;
     * the results equal the reference's except for dependent pairs
     * (those counted in m_dependentPairs).
     */
    void computeReflectors(Index base, Index column, double *e, Index lde);

    /**
     * @brief v := A_L u for the pair of reflectors of the global columns
     *        column - 1 and column of the panel that starts at @p base (the
     *        reference's eigen_prd_au, src/eigen_prd_t2.F). Collective over
     *        the grid; call from one thread (it opens its own parallel region).
     *
     * With L = column - 1, A_L = A(0 .. L - 1, 0 .. L - 1) is the part of A
     * still to be reduced, and u_0, u_1 are the pair's reflectors (rows
     * 0 .. L - 1; in m_ux, m_uy at the panel slot of column - 1, from
     * computeReflectors). A is read from its strictly upper triangle (its
     * diagonal is in m_diagonal while a panel is worked on; the lower
     * triangle is not read as data):
     * @f[
     *   v_k = U u_k + U^T u_k + D u_k, \qquad k = 0, 1,
     * @f]
     * with U the strictly upper triangle of A_L and D its diagonal.
     *  1. If column is the panel's last column (its first pair), A's local
     *     rows just below the diagonal that the unrolled kernel reads, global
     *     rows g + 1 .. g + (kShare - 1) cols of every local column g < L,
     *     := 0 (up to lda), as the reference.
     *  2. Each thread accumulates its share of U u_k (by local row, from u in
     *     the column distribution) and U^T u_k (by local column, column dot
     *     products with u in the row distribution) into its own vectors, in
     *     the reference's kernel (D20; its Intel or generic variant,
     *     kIntelKernel): row blocks of kRowBlock, local columns one by one
     *     up to a multiple of kShare, then shares of kShare columns (groups
     *     of kUnroll), dealt round-robin to the threads; chunks of kRowChunk
     *     rows.
     *  3. The threads' vectors summed in thread order, pairwise
     *     (sumOverThreads; the result depends on the number of threads, as
     *     in the reference).
     *  4. U^T u_k summed over the grid column (colComm), then added, with
     *     D u_k, at this process's diagonal elements g < L (where the
     *     column and the row distribution meet).
     *  5. v_k summed over the grid row (rowComm).
     * The result is in m_vx at the panel slots of the two columns: local
     * rows of the global rows < L, and zeros up to ceil(L / rows). Nothing
     * else of m_vx is written. The arithmetic is the reference's, operation
     * by operation, for the same number of threads.
     */
    void multiplyMatrix(double *a, Index lda, Index base, Index width, Index column);

    /**
     * @brief The vectors of the rank-2 update for the pair of reflectors of
     *        the global columns column - 1 and column (the reference's
     *        eigen_prd_compute_v, src/eigen_prd_t6_3.F). Collective over the
     *        grid column; call from one thread (it opens its own parallel
     *        regions).
     *
     * The panel's pairs are applied to the trailing matrix only after the
     * panel (A := A - U V^T - V U^T, step 4.6), so v = A_L u from
     * multiplyMatrix still lacks the updates of the panel's previous pairs
     * (the columns right of this pair, panel slots slot + 2 .. width - 1,
     * slot = column - 1 - base). With L = column - 1, u = [u_F u_S] the
     * pair's reflectors (first and second column) and v = [v_F v_S] in m_ux,
     * m_vx at the pair's slots, all rows < L:
     *  1. v's padding := 0 (VectorRedistribution::padRows, length L);
     *  2. G := the 2 x 2 matrix with g_FF = u_F^T v_F, g_SS = u_S^T v_S,
     *     g_FS = (u_F^T v_S + u_S^T v_F) / 2, and u_S^T u_F; for each previous
     *     column l the products v_l^T u_S, u_l^T u_S, v_l^T u_F, u_l^T u_F;
     *     summed over the rows in blocks of kProductBlock (each block's sum
     *     added to the total in order), then over the grid column
     *     (MPI_Allreduce in place: 5 values for the panel's first pair, else
     *     4 (previous + 2), as the reference's message);
     *  3. v := v - (U V^T + V U^T) u over the previous pairs, and G
     *     corrected accordingly (G := G - the previous pairs' terms; G is
     *     then u^T A' u for the updated matrix A');
     *  4. with C = [c_F, -c_S c_F u_S^T u_F; 0, c_S] (c = 1 / beta of the
     *     pair, m_c, from computeReflectors): S := C G C^T, halved on the
     *     diagonal and folded into its upper triangle; v := v C^T - U S
     *     (generalising v - (u^T v / 2 u^T u) u of a single reflector);
     *  5. v to the column distribution (m_vy; VectorRedistribution, length
     *     L), and v's padding := 0 again.
     * The arithmetic is the reference's, operation by operation; it does not
     * depend on the number of threads.
     */
    void computeUpdateVectors(Index base, Index width, Index column);

    /**
     * @brief The rank-2 update of the panel's columns left of the pair:
     *        W := W - u_S v_S^T - v_S u_S^T - u_F v_F^T - v_F u_F^T, on the
     *        panel buffer's local columns of the global columns
     *        base .. column - 2 and the local rows of the global rows < L =
     *        column - 1 (the reference's eigen_prd_local_2update,
     *        src/eigen_prd_t5.F). Local; call from one thread (it opens its
     *        own parallel region).
     *
     * Each element: w := (((w - u_S(r) v_S(c)) - v_S(r) u_S(c)) - u_F(r)
     * v_F(c)) - v_F(r) u_F(c), with u, v in the row distribution at row r and
     * in the column distribution at column c, as the reference; its unrolling
     * by 6 columns and blocks of 64 rows do not change the arithmetic, and
     * neither does the split over the threads here (the reference runs it on
     * one thread).
     */
    void updatePanel(Index base, Index column);

    /**
     * @brief After the panel of global columns base .. base + width - 1:
     *        A := A - U V^T - V U^T on the columns left of it (the
     *        reference's eigen_common_2update, src/eigen_t1.F). Local; call
     *        from one thread (it opens its own parallel region).
     *
     * U and V are the panel's width reflectors and update vectors (m_ux,
     * m_vx in the row distribution, m_uy, m_vy in the column distribution).
     * A is updated by blocks, as the reference (its loop type 2): the local
     * columns of the global columns < base in groups of
     * kTrailingColumnBlock; for each group, the local rows of the global
     * rows <= its last column in blocks of kTrailingRowBlock, and in each
     * row block the group's columns from the first whose global index is
     * >= that of the block's first row. So the blocks cover the upper
     * triangle and the diagonal, and also elements below the diagonal
     * within a block (their values are dead: nothing reads A's lower
     * triangle as data). Each block: A_b := A_b - U_b V_b^T, then
     * A_b := A_b - V_b U_b^T, two dgemm calls with k = width (the BLAS's
     * own rounding, so equal to the reference only with the same BLAS and
     * the same blocks); the blocks dealt round-robin to the threads in
     * this order, as the reference (which does not change the arithmetic).
     */
    void updateTrailingMatrix(double *a, Index lda, Index base, Index width);

private:
    /// C12: u0 counts as dependent on u1 if the second pass leaves it below this fraction of its squared norm.
    static constexpr double kDependence = 0.5;

    /**
     * Whether the matrix-vector kernel is the reference's Intel variant
     * (EIGENEXA_REDUCTION_KERNEL; D20): the reference compiles it with Intel
     * Fortran compilers (ifort, ifx: __INTEL_COMPILER), the generic variant
     * with others (gfortran). Both are ported, so that the port computes as
     * the reference it is compared with; they differ only in the constants
     * below (blocks of rows, columns per thread share).
     */
    static constexpr bool kIntelKernel = EIGENEXA_REDUCTION_KERNEL_INTEL != 0;

    /// Columns per unrolled group of the matrix-vector kernel (the reference's DO_UNROLL, 4 in both variants).
    static constexpr Index kUnroll = 4;

    /// Groups of kUnroll columns per thread share (the reference's DO_ITR: Intel 4, generic 1).
    static constexpr Index kGroupsPerShare = kIntelKernel ? 4 : 1;

    /// Consecutive local columns dealt to one thread at a time (DO_UNROLL * DO_ITR: Intel 16, generic 4).
    static constexpr Index kShare = kUnroll * kGroupsPerShare;

    /**
     * Local rows per block of the matrix-vector kernel (generic: the
     * reference's LX = VLEN * LX_ITR = 576, K_LOOP = 1; Intel: K_LOOP = 0,
     * all rows in one block, here the largest Index: the loop over the
     * blocks then ends after one block without overflowing).
     */
    static constexpr Index kRowBlock = kIntelKernel ? std::numeric_limits<Index>::max() : 576;

    /// Local rows per chunk within a block (the reference's VLEN: Intel 160, generic 96; no effect on the arithmetic).
    static constexpr Index kRowChunk = kIntelKernel ? 160 : 96;

    /// Vectors of m_ldv per thread in m_threadProducts.
    static constexpr Index kProductsPerThread = 4;

    /**
     * Per thread: its parts of U u_0, U u_1 (by local row) and of
     * U^T u_0, U^T u_1 (by local column), m_ldv each, in this order (the
     * reference's u0_z, u1_z, v0_z, v1_z). Sized for omp_get_max_threads().
     */
    std::vector<double> m_threadProducts;

    /// Two vectors packed for one reduction (the reference's u_t, v_t in eigen_prd_au); 2 m_ldv.
    std::vector<double> m_packed;

    /// Local rows per block of updateTrailingMatrix (the reference's BLAS_CHUNK_M; Fujitsu's not ported, D17).
    static constexpr Index kTrailingRowBlock = 96;

    /// Local columns per group of updateTrailingMatrix (the reference's BLAS_CHUNK_N).
    static constexpr Index kTrailingColumnBlock = 32;

    /// Rows per block of the sums in computeUpdateVectors (the reference's LX in eigen_prd_compute_v).
    static constexpr Index kProductBlock = 1024;

    /**
     * The products of computeUpdateVectors, 4 per column of the panel, as the
     * reference's u_t(1:4, *): column 0 the Gram terms u_F^T v_F, u_F^T v_S,
     * u_S^T v_F, u_S^T v_S, column 1 u_S^T u_F (and 3 zeros), column 2 + p
     * those of the p-th previous column; 4 (blockSize + 2).
     */
    std::vector<double> m_updateProducts;

    /// Whether reduce() measures the times of its parts (Options::logTimings; Q34).
    bool m_timed = false;
    /// The times of the parts of the last reduce() (all 0 unless m_timed).
    PentaSolver::ReductionTimings m_timings;
    /**
     * The timer of the parts in the current reduce(): each part laps it at
     * its end, a compute part (m_timings.multiply, .trailing, .panel)
     * before each MPI call, m_timings.communication after it, so that the
     * four add up to reduce(). Disabled outside reduce() (a part called
     * alone, as by the lockstep test, measures nothing).
     */
    Timer m_timer{false};

    /// The vectors of thread @p thread in m_threadProducts (kProductsPerThread x m_ldv).
    double *threadProducts(int thread)
    {
        return &m_threadProducts[static_cast<std::size_t>(thread * kProductsPerThread * m_ldv)];
    }

    /**
     * @brief One thread's share of the kernel of multiplyMatrix (step 2; the
     *        reference's eigen_prd_au_body1, after the zeroing): adds a(r, c) u_k(c) to the row vectors at r and
     *        a(r, c) u_k(r) to the column vectors at c of threadProducts(@p
     *        thread), for the local columns c < @p columnCount (global < L)
     *        and their local rows r above the diagonal.
     *
     * Columns and rows as the reference: per block of kRowBlock local rows,
     * the columns with global index >= that of the block's first row; the
     * first (count mod kShare) of them one by one, the k-th to thread
     * k mod threads, the rest in shares of kShare columns, the k-th share
     * to thread k mod threads; a share takes the rows above the diagonal of
     * its last column for all its columns (so it reads the zeros below the
     * others' diagonals). Each column, or each group of kUnroll columns of a
     * share, in chunks of kRowChunk rows (accumulateColumn,
     * accumulateGroup); per chunk the groups of a share one after the other
     * (as the reference's loop over DO_ITR inside the one over chunks).
     *
     * @param slot  Panel slot of the pair's first column (u in m_ux, m_uy).
     */
    void accumulateProducts(const double *a, Index lda, Index slot, Index columnCount, int thread, int threads);

    /**
     * @brief The kernel on one chunk of one column a (the reference's loops
     *        for single columns): w_k := w_k + sum_r a(r) u_k(r), in the order
     *        of r, then rows_k(r) := rows_k(r) + (0 + a(r) y_k), for
     *        r = 0 .. count - 1 and k = 0, 1.
     *
     * The arrays must not overlap. The kernel's loops are separate
     * functions so that their pointers can be declared __restrict (as the
     * reference's dummy arrays are, by Fortran's rules): only then do the
     * compilers vectorize them (GCC 13: the row updates, and the in-order
     * sums of the dot products, not reassociated).
     *
     * @param a       The column's local rows of the chunk.
     * @param u0, u1  The reflectors (row distribution) at the same rows.
     * @param y0, y1  The reflectors (column distribution) at the column.
     * @param rows0, rows1  The thread's U u_k at the same rows.
     * @param w0, w1  The thread's U^T u_k at the column.
     */
    static void accumulateColumn(const double *__restrict a, const double *__restrict u0,
                                 const double *__restrict u1, double y0, double y1, Index count,
                                 double *__restrict rows0, double *__restrict rows1, double &w0, double &w1);

    /**
     * @brief The kernel on one chunk of a group of kUnroll columns (the
     *        reference's unrolled loops): for each column j of the group,
     *        w_k(j) := w_k(j) + sum_r a(r, j) u_k(r) in the order of r; and
     *        rows_k(r) := rows_k(r) + ((((0 + a(r, 0) y_k(0)) + a(r, 1) y_k(1))
     *        + a(r, 2) y_k(2)) + a(r, 3) y_k(3)). As the reference, the dot
     *        products of columns 0 and 1 in a loop of their own, those of
     *        columns 2 and 3 together with the row updates. Parameters as
     *        accumulateColumn, with the group's columns at a + j lda, and
     *        y_k, w_k one value per column.
     */
    static void accumulateGroup(const double *__restrict a, Index lda, const double *__restrict u0,
                                const double *__restrict u1, const double (&y0)[kUnroll],
                                const double (&y1)[kUnroll], Index count, double *__restrict rows0,
                                double *__restrict rows1, double (&w0)[kUnroll], double (&w1)[kUnroll]);

    /**
     * @brief Sum of the @p threads values p_t = first[t stride] in the
     *        reference's order (eigen_prd_au_body2): for an odd count
     *        s = p_0, then s = (s + p_1) + p_2, s = (s + p_3) + p_4, ...;
     *        for an even count s = p_0 + p_1, then s = (s + p_2) + p_3, ...
     */
    static double sumOverThreads(const double *first, Index stride, int threads);

public:
    /**
     * @brief Prepares the reduction of n x n matrices on @p grid.
     * @param grid       Process grid; must outlive this object.
     * @param n          Matrix size, n >= 1.
     * @param blockSize  Columns per panel (the reduction block size, m_forward;
     *                   even, D22); capped at n.
     * @param timed      Whether reduce() measures the times of its parts
     *                   (timings(); Options::logTimings).
     */
    PentadiagonalReduction(const ProcessGrid &grid, Index n, Index blockSize, bool timed);

    PentadiagonalReduction(const PentadiagonalReduction &) = delete;
    PentadiagonalReduction &operator=(const PentadiagonalReduction &) = delete;

    /**
     * @brief Reduces A to pentadiagonal form (the reference's eigen_prd).
     *        Collective over the grid; call from one thread, outside
     *        parallel regions.
     *
     * initialise(); for each panel, from the last to the first: loadPanel(),
     * for each pair of its columns from the right computeReflectors(),
     * multiplyMatrix(), computeUpdateVectors() and updatePanel(), then
     * storePanel() and updateTrailingMatrix(); finally finalise().
     *
     * @param a    The local array of the symmetric A (its upper triangle
     *             and diagonal are read; distributed as m_layout, leading
     *             dimension @p lda). On exit: the Householder reflectors of
     *             Q (read by BackTransformation) and the original diagonal.
     * @param d    n elements: the diagonal of T, on every process.
     * @param e    The two subdiagonals of T, on every process: e(c) =
     *             T(c - 1, c) for c = 1 .. n - 1 and e(lde + c) = T(c - 2, c)
     *             for c = 2 .. n - 1; e(0), e(lde), e(lde + 1) = 0.
     * @param lde  Offset of the second subdiagonal in @p e, >= n.
     */
    void reduce(double *a, Index lda, double *d, double *e, Index lde);

    /// The dependent pairs of the last reduce() (C12; the same on every process): a statistic of the input.
    Index dependentPairs() const { return m_dependentPairs; }

    /// The times of the parts of the last reduce() on this process (all 0 unless timed).
    const PentaSolver::ReductionTimings &timings() const { return m_timings; }
};

}  // namespace EigenExa
