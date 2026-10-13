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
 * Built step by step: so far the workspace, the panel enumeration, the data
 * movement around the panels (step 4.2: initialise, loadPanel, storePanel,
 * finalise) and the pairs of reflectors (step 4.3: computeReflectors).
 * v := A u (4.4), the corrections (4.5), the trailing update and reduce()
 * (4.6) follow.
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
 * y_COMM_WORLD = rowComm.
 */
#pragma once

#include "EigenExa/LocalLayout.hpp"
#include "EigenExa/Types.hpp"
#include "VectorRedistribution.hpp"

#include <algorithm>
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

    const ProcessGrid& m_grid;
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
     *        and the strictly lower triangle of A, including the padding
     *        rows up to @p lda, := 0.
     * @param d   n elements.
     * @param e   Two parts of n elements, the second at e + lde.
     */
    void initialise(double* a, Index lda, double* d, double* e, Index lde) const;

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
    void loadPanel(double* a, Index lda, Index base, Index width);

    /**
     * @brief Stores the panel back (the reference's eigen_prd_panel_store):
     *        for each of its local columns, global column g, the local rows
     *        of the global rows 0 .. g from m_panel into A; the diagonal of
     *        the global columns 0 .. base - 1 back from m_diagonal.
     */
    void storePanel(double* a, Index lda, Index base, Index width) const;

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
    void finalise(double* a, Index lda, double* d, double* e, Index lde) const;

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
     *     columns made orthogonal (u_0 := u_0 - s12 u_1, or zero where s11 or
     *     s22 is 0); r12 accumulates s12. If the final s22 is negative
     *     (rounding residue of a rank-deficient pair), u_0 := 0 and the
     *     second reflector is dropped (D23; the reference takes
     *     sqrt(s22) = NaN there);
     *  3. the Householder vectors: sigma_1 = -sign(sqrt(s11), u_1(L - 1)),
     *     u_1(L - 1) -= sigma_1, beta_1 = -u_1(L - 1) sigma_1; u_0 corrected
     *     by u_1 (u_0 += sigma_1 u_0(L - 1) / beta_1 u_1); then sigma_0,
     *     beta_0 from u_0(L - 2) the same way; u_0(L - 1) := 0 and
     *     u_1(L) := 0;
     *  4. e(column - 1) = sigma_1 r12, e(column) = A(L, column) (the
     *     element just below the band), e(lde + column - 1) = sigma_0,
     *     e(lde + column) = sigma_1; m_c = diag(1 / beta_0, 1 / beta_1);
     *  5. u back into the panel columns, and to the column distribution
     *     (m_uy, length L + 1; VectorRedistribution), with zero padding.
     * The reflectors are kept in m_ux, m_uy at the panel slots of the two
     * columns. The arithmetic is the reference's, operation by operation.
     */
    void computeReflectors(Index base, Index column, double* e, Index lde);

public:
    /**
     * @brief Prepares the reduction of n x n matrices on @p grid.
     * @param grid       Process grid; must outlive this object.
     * @param n          Matrix size, n >= 1.
     * @param blockSize  Columns per panel (the reduction block size, m_forward;
     *                   even, D22); capped at n.
     */
    PentadiagonalReduction(const ProcessGrid& grid, Index n, Index blockSize);

    PentadiagonalReduction(const PentadiagonalReduction&) = delete;
    PentadiagonalReduction& operator=(const PentadiagonalReduction&) = delete;
};

}  // namespace EigenExa
