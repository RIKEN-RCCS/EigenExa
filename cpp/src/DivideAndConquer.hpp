/**
 * @file DivideAndConquer.hpp
 * @brief Eigenvalues and eigenvectors of the pentadiagonal T by divide and
 *        conquer, T = Z_T diag(w) Z_T^T (library-internal; roadmap phase 5).
 *
 * Replaces eigen_dcx (src/dcx.F) and the routines it calls (my_pdsxedc,
 * my_pdlaed0 .. my_pdlaed3, my_pdlaedz, my_pdlasrt, lapack_eigen2,
 * dc_redist1, dc_redist2); doc/C++PORT.md, phase 5, describes the
 * algorithm. During the stage the eigenvectors live in Q, a 2D
 * block-cyclic matrix (block size min(64, n)) on the solver's process grid,
 * stored in the memory of Z; at the end they are redistributed to the
 * element-cyclic Z (D25, D28).
 *
 * Built step by step: so far the layout of Q, its ScaLAPACK descriptor and
 * the workspace, with the reference's sizes (step 5.1); the scaling of T,
 * the subproblem tree, the tearing of T into leaves and the leaves'
 * eigensystems (step 5.2); the vectors of a merge's rank-one updates and
 * their z (step 5.3); the deflation of a rank-one update (step 5.4); its
 * secular equation (step 5.5); the whole update and the merges of the
 * subproblem tree (step 5.6); the sort and the whole stage in Q (step 5.7);
 * the redistribution to Z and the whole stage, solve (step 5.8).
 *
 * OpenMP: as PentadiagonalReduction (D24): every member is called from one
 * thread, outside parallel regions; the members that compute in parallel
 * open their own regions.
 *
 * Fortran / reference names: eigen_NB = kLeafSize, HBW = kHalfBandwidth,
 * nb = m_blockSize, np, nq = m_localRows, m_localCols, lddz = m_ldq,
 * lddw = m_qColumns, descz = m_descQ, work, iwork = m_work, m_iwork;
 * my_pdlaed2's K, NN, NN1, NN2, IB1, IB2, INDX, INDXC, INDXP, INDCOL,
 * COLTYP, CTOT, PSM = m_deflation.k, nn, nn1, nn2, ib1, ib2, placed,
 * grouped, order, owners, types, counts, positions (0-based), QBUF =
 * m_exchangeColumn.
 */
#pragma once

#include "BlockCyclic.hpp"
#include "EigenExa/PentaSolver.hpp"
#include "EigenExa/Types.hpp"
#include "Lapack.hpp"
#include "QLayout.hpp"
#include "Timer.hpp"

#include <algorithm>
#include <array>
#include <memory>
#include <string>
#include <vector>

namespace EigenExa
{

class ProcessGrid;
struct GridPlace;

/// Divide-and-conquer for one matrix size; owns its workspace.
class DivideAndConquer
{
protected:
    /// Half-bandwidth of T (the reference's HBW).
    static constexpr Index kHalfBandwidth = 2;

    /// Block size of Q and size of the leaves (the reference's eigen_NB).
    static constexpr Index kLeafSize = QLayout::kBlockSize;

public:
    /**
     * @brief The deflation of the last solve()'s merges (optimisation.md,
     *        N4), per level of the merge tree: levels[0] the merges of two
     *        leaves, the last the merge of the whole T. The same on every
     *        process (the deflation is decided on all of them alike).
     */
    struct DeflationStatistics
    {
        /// One level's merges, summed.
        struct Level
        {
            Index merges = 0;                          ///< the level's merges
            Index size = 0;                            ///< their sizes m, summed
            std::array<Index, kHalfBandwidth> kept{};  ///< per rank-one update: the non-deflated k, summed
            /// The updates' work by the model of optimisation.md 5.2.1, m k^2 for the first update and 2 m k^2
            /// for the second, summed; and the same without deflation (k = m), 3 m^3.
            double work = 0.0;
            double workUndeflated = 0.0;
        };
        std::vector<Level> levels;

        /// One line for the log: per level the merges, their mean size, the kept fraction of each update and the
        /// work against that without deflation; the same over all levels.
        std::string describe() const;
    };

protected:
    /// Block size of Q for n x n matrices: min(kLeafSize, n) (the reference's nb).
    static Index blockSizeFor(Index n) { return QLayout::blockSize(n); }

    /// Leading dimension of Q: the reference's lddz, padded (QLayout::leadingDimension, step C9b).
    static Index qLeadingDimension(const ProcessGrid &grid, Index n);

    /// Storage columns of Q: ceil(n / cols) rounded up to a multiple of the block size (lddw).
    static Index qColumnCount(const ProcessGrid &grid, Index n);

    const ProcessGrid &m_grid;
    Index m_n = 0;

    /// Leading dimension of Z (element-cyclic, the caller's).
    Index m_ldz = 1;

    /// Block size of Q: min(kLeafSize, n) (the reference's nb).
    Index m_blockSize = 1;

    /// The distribution of Q's rows over the grid rows and of its columns over the grid columns.
    BlockCyclic m_rowDistribution;
    BlockCyclic m_colDistribution;

    /// Q's local rows and columns on this process (the reference's np, nq).
    Index m_localRows = 0;
    Index m_localCols = 0;

    /**
     * Leading dimension of Q: ceil(n / rows) rounded up to a multiple of
     * the block size, the same on every process (the reference's lddz).
     */
    Index m_ldq = 1;

    /// Columns of Q's storage: ceil(n / cols) rounded up to a multiple of the block size (the reference's lddw).
    Index m_qColumns = 1;

    /// ScaLAPACK descriptor of Q (on the grid's BLACS context).
    Lapack::Int m_descQ[Lapack::kDescriptorLength] = {};

    /**
     * Workspace, with the reference's sizes (eigen_dcx) but one:
     * max(1 + 6 n + 2 np (nq + max(nq, nb)), lddz lddw) doubles
     * (m_workSize) and 2 + 7 n + 8 cols integers. The reference's third
     * term, ldz ceil(n / cols), grows with the caller's padding (11.6 GiB in
     * step 6.3's test); the port's redistribution needs at most lddz lddw
     * on the copy path and has a fallback for its buffers otherwise. The
     * doubles are not initialised: every part writes its share before
     * reading it, and untouched pages stay unmapped, as with the reference's
     * ALLOCATE (the largest term, about 4 local blocks, is used only in
     * part: zero-filling it cost about 390 MiB of peak memory per process at
     * n = 10000 on 2 x 2, step 5.9).
     */
    std::unique_ptr<double[]> m_work;
    Index m_workSize = 0;

    /// m_work's doubles (m_workSize) for Q's local rows and columns and Q's storage of @p qDoubles (qSize()).
    static Index workDoubles(Index n, Index blockSize, Index localRows, Index localCols, Index qDoubles);
    std::vector<Index> m_iwork;

    /**
     * The subproblem tree (my_pdlaed0, as ScaLAPACK's pdlaed0): the
     * ceil(n / blockSize) leaves halved recursively (the first half gets
     * the smaller part) until no part has more than one leaf; entry j is
     * the number of leaves in the parts 0 .. j (the reference's
     * IWORK(1 .. SUBPBS) after its prefix sums). Its size, a power of 2, is
     * the reference's SUBPBS; parts may be empty.
     */
    std::vector<Index> m_subproblemEnds;

    /// Workspace of dsyevd for the leaves (sized by a query per leaf, as the reference).
    std::vector<double> m_leafWork;
    std::vector<Lapack::Int> m_leafIwork;

    /**
     * The outputs of deflate() (my_pdlaed2) for one rank-one update of a
     * merged subproblem of size n, indices 0-based within the subproblem
     * (the reference's are 1-based): the tables that the secular equation
     * and the merge's update of Q use. Sized for the largest subproblem
     * (n) in the constructor and reused.
     */
    struct Deflation
    {
        /// Column types (the reference's COLTYP 1 .. 4).
        static constexpr int kUpper = 0;     ///< nonzero in the first half's rows only
        static constexpr int kDense = 1;     ///< nonzero in both halves (after a rotation)
        static constexpr int kLower = 2;     ///< nonzero in the second half's rows only
        static constexpr int kDeflated = 3;  ///< deflated
        static constexpr int kTypes = 4;

        Index k = 0;    ///< the number of non-deflated eigenvalues (K)
        Index nn = 0;   ///< the order of the update's U (NN)
        Index nn1 = 0;  ///< the columns of the first half's update (NN1)
        Index nn2 = 0;  ///< the columns of the second half's update (NN2)
        Index ib1 = 0;  ///< the first column of the first half's update (IB1)
        Index ib2 = 0;  ///< the first column of the second half's update (IB2)

        /// INDX: entry j the column of Q2 that column order[j] goes to (for the deflated ones also
        /// the place of their eigenvalues in d).
        std::vector<Index> placed;
        /// INDXC: the columns of Q2 grouped by type (upper, dense, lower, deflated).
        std::vector<Index> grouped;
        /// INDXP: the non-deflated columns (ascending eigenvalue), then the deflated (ascending as well).
        std::vector<Index> order;
        /// INDCOL: the grid column that owns each column of the subproblem.
        std::vector<int> owners;
        /// COLTYP: the type of each column.
        std::vector<int> types;
        /// CTOT(col, type): the columns of each type on each grid column, at col + type * cols.
        std::vector<Index> counts;
        /// PSM(col, type): after deflate, the next free local column of each type on each grid column.
        std::vector<Index> positions;
    };

    Deflation m_deflation;

    /// dlapst's permutation (1-based, Lapack::Int) before it goes into m_deflation.placed.
    std::vector<Lapack::Int> m_sortPermutation;

    /// A column of Q received from another grid column in deflate (the reference's QBUF).
    std::vector<double> m_exchangeColumn;

    /**
     * solveSecular's buffers (the reference's BUF, 3 n): this process's
     * new eigenvalues, those of its grid column, those of all (n each).
     */
    std::vector<double> m_secularWork;

    /// Whether solve() measures the times of its parts (Options::logTimings; Q34).
    bool m_timed = false;
    /// The times of the parts of the last solve() and its pdgemm flops (all 0 unless m_timed).
    PentaSolver::DivideAndConquerTimings m_timings;
    /// The timer of the parts in the current solve(): each phase laps it at its end (disabled outside solve()).
    Timer m_timer{false};
    /// The deflation of the merges in the last solve() (N4): a statistic of T, counted always.
    DeflationStatistics m_statistics;

    /**
     * @brief Scales T by its largest magnitude (my_pdsxedc):
     *        norm = dlanst('M') of d and the first subdiagonal e[0 .. n - 2]
     *        (as the reference: the second subdiagonal is not looked at), 0
     *        if NaN; if norm != 0, d and both subdiagonals scaled by
     *        1 / norm with dlascl. For n >= 2.
     * @param e  The subdiagonals: e[i] = T(i, i + 1), e[lde + i] = T(i, i + 2).
     * @return   norm (0: T was not scaled).
     *
     * The reference also calls dlascl on the second subdiagonal for n = 2,
     * where it is empty (m = lda = 0): LAPACK rejects that call ("parameter
     * number 9 had an illegal value") and changes nothing; here it is skipped.
     */
    double scaleT(double *d, double *e, Index lde) const;

    /**
     * @brief The SVD of T's coupling block at a leaf boundary (my_pdlaed0):
     *        C (kHalfBandwidth x kHalfBandwidth, column-major) the block
     *        T(boundary .. boundary + 1, boundary - 2 .. boundary - 1)
     *        transposed as the reference arranges it from e (C(hbw + k - j,
     *        k) = E(im1 - j + k, j), 1-based, im1 = boundary), C = U S V^T
     *        (dgesvd), then u := U sqrt(S) and vt := sqrt(S) V^T.
     * @param boundary  Global row (0-based) where the lower block starts.
     * @return dgesvd's info.
     */
    Lapack::Int splitCoupling(const double *e, Index lde, Index boundary, double (&u)[4], double (&vt)[4]) const;

    /**
     * @brief Tears T into its leaves (my_pdlaed0): at every leaf boundary
     *        b = blockSize, 2 blockSize, ... < n, the corrections U U^T and
     *        V V^T of splitCoupling (dgemm) subtracted from the last
     *        diagonal entries and first subdiagonal entry of the block above
     *        and from the first of the block below, in the reference's order.
     */
    void tear(double *d, double *e, Index lde) const;

    /**
     * @brief The leaves' eigensystems (my_pdlaed0, lapack_eigen2): the
     *        owner of each diagonal block of Q builds the dense band block
     *        of the torn T in it and solves it with dsyevd('V', 'U')
     *        (workspace from a query, as the reference); then d := the
     *        leaves' eigenvalues on every process (summed over all
     *        processes, only the owners contributing; MPI::allreduceIdentical).
     *        dsyevd's info is not checked, as in the reference.
     * @param q  Q's local array (leading dimension m_ldq); only the leaves'
     *           diagonal blocks are written.
     */
    void solveLeaves(double *d, const double *e, Index lde, double *q);

    /**
     * @brief The vectors of a merge's rank-one updates (my_pdlaed0): the
     *        coupling block at @p boundary split as in tear()
     *        (splitCoupling), v = [U; V] column by column: v[0 .. 3] for the
     *        first update, v[4 .. 7] for the second (the reference's
     *        V(HBW + HBW, HBW), with V(j, k) = U(j, k) and V(HBW + j, k) =
     *        VT(k, j)).
     * @param boundary  Global row (0-based) where the merge's second half starts.
     * @return dgesvd's info (the merge's info starts from it, as the reference's IINFO).
     */
    Lapack::Int mergeVectors(const double *e, Index lde, Index boundary, double (&v)[8]) const;

    /**
     * @brief The vector z of one rank-one update of a merge (my_pdlaedz):
     *        z = Q^T x restricted to the merge's columns, for the x that is
     *        zero but at the rows next to the merge's boundary. The merged
     *        subproblem has the global rows and columns first .. first +
     *        size - 1, its first half the first @p firstHalf of them.
     *  - stage 1 (the first update): z_j = v[0] Q(b - 2, j) + v[1] Q(b - 1, j)
     *    for the columns j of the first half and v[2] Q(b, j) + v[3]
     *    Q(b + 1, j) for those of the second (b = first + firstHalf);
     *  - stage 2 (the second): z_j = v[0] Q(b - 2, j) + v[1] Q(b - 1, j) +
     *    v[2] Q(b, j) + v[3] Q(b + 1, j) for all columns j.
     * Each process adds the terms of its rows of Q, in this order, for its
     * columns (the first term assigned, the others added; a process without
     * the first row of a sum starts from 0, as the reference), then z is
     * summed over all processes with the reference's tree
     * (TreeReduction::sum; an entry has at most two nonzero terms, from the
     * grid rows of b - 1 and b, but the tree's Kahan compensation can still
     * change their rounded sum, so MPI_Allreduce would not do: step 5.3).
     * @param q  Q's local array.
     * @param z  Output: size entries, on every process.
     */
    void formZ(Index stage, Index first, Index size, Index firstHalf, const double *q, const double *v,
               double *z) const;

    /**
     * @brief z := z / |z| (dnrm2, dscal as my_pdlaed0); returns rho = |z|^2,
     *        or 0 with z unchanged if |z| = 0 (the reference then skips the
     *        update). Collective: |z| is rank 0's, broadcast (Q42a).
     *
     * Every process holds the same z (formZ's sum is broadcast) and
     * decides the deflation and its secular equations from |z|, so |z|
     * must be the same bits everywhere: one ulp of difference on one
     * process costs the orthogonality 1e-8 (cluster_1e-10, n = 1000,
     * 2 x 2). dnrm2 does not promise that: MKL sums in an order that
     * depends on the alignment of z, which differs between the processes'
     * heaps (MKL_CBWR=COMPATIBLE hides it). Rank 0's dnrm2 keeps the
     * bits of the reference's own (the lockstep test, with MKL_CBWR).
     */
    double normaliseZ(Index size, double *z) const;

    /**
     * @brief Deflation of one rank-one update (my_pdlaed2), on the merged
     *        subproblem of the global rows and columns first .. first +
     *        size - 1 (first a multiple of the block size), its first half
     *        the first @p firstHalf of them; fills m_deflation.
     *  - z (normalised by normaliseZ) gets its second half negated if
     *    rho < 0 and is scaled by 1 / sqrt(2); rho := |2 rho|;
     *    tol = 8 eps max(|d|_max, |z|_max).
     *  - If rho |z|_max <= tol: k = 0, nothing else changes (the update
     *    is skipped).
     *  - Otherwise, in the order of ascending d (dlapst): a column with
     *    rho |z_j| <= tol is deflated; of two successive non-deflated
     *    columns p, j with |t c s| <= tol (c, s the rotation that zeroes
     *    z_p: tau = dlapy2(z_j, z_p), c = z_j / tau, s = -z_p / tau, t =
     *    d_j - d_p), p is deflated after rotating columns p, j of Q
     *    (drot; when they live on different grid columns, the two
     *    processes of a grid row exchange their parts of the columns and
     *    both rotate), d_p, d_j rotated likewise and p inserted into the
     *    deflated ones in ascending order; the others give dlamda and w
     *    (the first k entries).
     *  - The columns of Q are copied into q2 (the subproblem's local
     *    columns, leading dimension @p ldq2), grouped by type within each
     *    grid column; z := d; the deflated eigenvalues are moved to their
     *    places in d; the column ranges of the update (nn, nn1, nn2, ib1,
     *    ib2).
     * All in the reference's order of operations, so bit for bit equal.
     * Every process does the same on its copy of d and z (identical on
     * all processes); only the rotations and copies of Q are local.
     * @param d      The subproblem's d (size entries).
     * @param q      Q's local array (the whole; leading dimension m_ldq).
     * @param rho    The update's rho (normaliseZ's), changed as above.
     * @param z      The normalised z (size entries); on return a copy of d
     *               before the deflated eigenvalues were moved (if k > 0).
     * @param dlamda Output: the k non-deflated eigenvalues.
     * @param w      Output: their z entries.
     * @param q2     Output: the subproblem's local rows and columns of Q,
     *               regrouped (if k > 0).
     */
    void deflate(Index first, Index size, Index firstHalf, double *d, double *q, double &rho, double *z,
                 double *dlamda, double *w, double *q2, Index ldq2);

    /// Tag of deflate's column exchanges along a grid row.
    static constexpr int kExchangeTag = 1;

    /**
     * @brief deflate's rotation of the subproblem's columns @p p and @p j
     *        of Q (drot with @p c, @p s; p takes c q_p + s q_j, j takes
     *        c q_j - s q_p), on the processes that own either: within one
     *        grid column directly, across two by exchanging the local parts
     *        (m_exchangeColumn) along the grid row, each process rotating
     *        both and keeping its own, as the reference.
     * @param cols  The subproblem's column distribution.
     * @param qSub  The subproblem's first local row and column of Q.
     * @param np    The subproblem's local rows.
     */
    void rotateColumns(const BlockCyclic &cols, Index p, Index j, double c, double s, double *qSub, Index np);

    /**
     * @brief deflate's grouping of the columns (my_pdlaed2): counts and
     *        positions per grid column and type, placed and grouped (for
     *        each column, in the order of m_deflation.order, the next free
     *        local column of its type on its grid column), and the copy of
     *        the own columns of Q into q2 (OpenMP over the columns).
     */
    void groupColumns(const BlockCyclic &cols, Index n, const double *qSub, Index np, double *q2, Index ldq2);

    /// The first position of each type in m_deflation.grouped (the reference's PTT, 0-based), from counts.
    void typeStarts(Index (&starts)[Deflation::kTypes]) const;

    /// deflate's column ranges of the two halves' updates: ib1, ib2, nn1, nn2, nn (from grouped and counts).
    void updateRanges();

    /**
     * @brief The secular equation of one rank-one update and the
     *        eigenvectors of its rank-one problem (my_pdlaed3), after
     *        deflate (its m_deflation; k > 0, else nothing happens), on the
     *        same subproblem.
     *  - dlamda := (dlamda + dlamda) - dlamda (dlamc3, as the reference).
     *  - The k roots are dealt to the processes: those of the non-deflated
     *    columns of a grid column to its grid rows (the subproblem's first
     *    grid row also gets the remainder), grid columns from the
     *    subproblem's first, in the order of the roots. Each process
     *    solves its roots (dlaed4) on the threads of a parallel region,
     *    round-robin (schedule(static, 1)), each thread multiplying its
     *    factors of Loewner's z (delta_j / (dlamda_j - dlamda_i), delta_i
     *    for j = i) into its own vector; the threads' vectors are
     *    multiplied in thread order (D27), the processes' with the
     *    reference's tree (TreeReduction::product, D26); then
     *    z_j := sign(w_j) sqrt(-z_j).
     *  - The new eigenvalues gathered: along the grid column, then along
     *    the grid row (TreeReduction::sum, every entry from one process);
     *    the i-th goes to d[placed[i]].
     *  - For each root whose column of U this process owns: delta again
     *    (dlaed4), the eigenvector z / delta normalised (dnrm2; for k <= 2
     *    delta itself) into its own rows of U (rows and columns placed[i]),
     *    on the threads of a parallel region.
     * All with the reference's operations and order, so bit for bit equal
     * for the same number of threads.
     * @param d       The subproblem's d (size entries).
     * @param rho     deflate's rho.
     * @param dlamda  deflate's dlamda (k entries), changed as above.
     * @param w       deflate's w (k entries).
     * @param z       Output: the k entries of Loewner's z.
     * @param u       The update's U, the subproblem's local rows and columns
     *                (leading dimension @p ldu), the identity on entry
     *                (pdlaset); the non-deflated columns are written.
     * @return The largest (1-based) index of a root whose dlaed4 failed
     *         among this process's (as the reference's INFO), or 0.
     */
    Index solveSecular(Index first, Index size, double *d, double rho, double *dlamda, const double *w, double *z,
                       double *u, Index ldu);

    /**
     * @brief solveSecular's roots firstRoot .. firstRoot + roots - 1
     *        (0-based, roots >= 1) into @p eigenvalues and this process's
     *        factors of Loewner's z into @p z (k entries), on the threads
     *        of a parallel region as the reference (see solveSecular).
     * @return The largest failing root (1-based), or 0.
     */
    Index loewnerFactors(Index k, Index firstRoot, Index roots, double rho, const double *dlamda, const double *w,
                         double *eigenvalues, double *z) const;

    /**
     * @brief solveSecular's eigenvectors of the rank-one problem: for the
     *        roots @p columns (0-based, those whose column of U is local),
     *        the rows @p rows (those whose row of U is local), on the
     *        threads of a parallel region.
     */
    void rankOneVectors(Index k, const BlockCyclic &rowDistribution, const BlockCyclic &colDistribution,
                        const std::vector<Index> &columns, const std::vector<Index> &rows, double rho,
                        const double *dlamda, const double *w, const double *z, double *u, Index ldu) const;

    /**
     * @brief One rank-one update of a merge (my_pdlaed1), on the merged
     *        subproblem of the global rows and columns first .. first +
     *        size - 1, its first half the first @p firstHalf of them:
     *        deflate; if k > 0, U := I (pdlaset), solveSecular, the
     *        eigenvectors updated, Q := Q2 U (pdgemm; stage 1: the first
     *        half's rows from the upper and dense columns of Q2, the second
     *        half's rows from the dense and lower ones; stage 2: all rows
     *        from all non-deflated columns), and the deflated columns
     *        copied back from Q2 (an OpenMP loop). Q2 and U live in m_work
     *        after the first 3 n entries (dlamda at n, w at 2 n); the
     *        descriptors of Q2 and U are those of the subproblem
     *        (ScaLAPACK, the grid's BLACS context).
     * @param stage  1 or 2 (the reference's ISTAGE).
     * @param d      The subproblem's d (size entries).
     * @param q      Q's local array (the whole).
     * @param rho    normaliseZ's rho (> 0).
     * @param z      normaliseZ's z (size entries); destroyed.
     * @return solveSecular's info (0 if k = 0).
     */
    Index rankOneUpdate(Index stage, Index first, Index size, Index firstHalf, double *d, double *q, double rho,
                        double *z);

    /**
     * @brief The merges of my_pdlaed0, after tear and solveLeaves: the
     *        subproblem tree (m_subproblemEnds) merged pairwise bottom-up,
     *        as the reference (the first pair of a level from the counts
     *        of its first two parts, the others halving the pair's leaves;
     *        a pair whose first part is empty is skipped). For each merge
     *        mergeVectors, then for its two updates formZ, normaliseZ (an
     *        update with rho = 0 is skipped) and rankOneUpdate; z lives in
     *        m_work[0 .. n).
     * @param d  The leaves' eigenvalues (n); on return those of the torn T
     *           after all merges (unsorted).
     * @param e  The torn subdiagonals (tear's).
     * @param q  Q's local array: the leaves' eigenvectors; on return the
     *           eigenvectors.
     * @return The reference's INFO: for the last merge (in the order of
     *         the merges) whose last info was nonzero, info (n + 1) + its
     *         first column (1-based), where a merge's info is dgesvd's,
     *         overwritten by each update that is not skipped; 0 if none.
     */
    Index mergeSubproblems(double *d, const double *e, Index lde, double *q);

    /**
     * @brief The eigenpairs sorted by ascending eigenvalue (my_pdlasrt):
     *        the permutation of dlapst('I'), d sorted; then, for each block
     *        of blockSize columns of Q in turn, its grid column sends each
     *        column to the grid column of its new place, along each grid
     *        row (the columns for each destination packed in their order,
     *        one message per destination; its own copied directly), and
     *        all processes put what they receive at the new places in a
     *        local copy of Q in m_work; finally Q := that copy.
     * @param d  The eigenvalues (n), sorted on return.
     * @param q  Q's local array; on return its columns permuted alike.
     */
    void sortEigenpairs(double *d, double *q);

    /**
     * @brief The eigenpairs of T in Q (my_pdsxedc): for n = 1 Q(0, 0) := 1
     *        (on its owner); otherwise scaleT, tear, solveLeaves,
     *        mergeSubproblems, sortEigenpairs, and d scaled back (dlascl,
     *        if T was scaled).
     * @param d  T's diagonal (n); on return the eigenvalues, ascending.
     * @param e  T's subdiagonals (e[i] = T(i, i + 1), e[lde + i] = T(i, i +
     *           2)); scaled and torn on return.
     * @param q  Q's local array, zero on entry; on return the eigenvectors.
     * @return mergeSubproblems' info on this process (D29: the reference's
     *         INFO is overwritten by my_pdlasrt and the unscaling, so it
     *         always returns 0 here; the port keeps the merges' info).
     */
    Index solveBlockCyclic(double *d, double *e, Index lde, double *q);

    /**
     * @brief Q, in the memory of Z, to the element-cyclic Z (eigen_dcx's
     *        redistribution; D28). Writes Z's local part (its local rows of
     *        its local columns) only; the other entries of Z's local array
     *        keep what Q left there or what they held before (D31: the
     *        reference also writes some of them, see below):
     *  - block size 1 or one process: Q's layout already is the element-
     *    cyclic one; if m_ldq != m_ldz, the local columns are re-laid with
     *    leading dimension m_ldz, through m_work (the reference copies
     *    min(m_ldq, m_ldz) rows of the first ceil(n / cols) columns and
     *    zeroes rows m_ldq .. m_ldz - 1);
     *  - otherwise one MPI::alltoallv over the grid: every process packs
     *    each entry (i, j) of Q (i, j < n) for its owner in Z, (i mod rows,
     *    j mod cols), in the order of its local columns and rows; each
     *    receiver unpacks them in the same order to local position (i /
     *    rows, j / cols). Send and receive buffers in m_work, the receive
     *    buffer in a temporary vector if both do not fit. (The reference
     *    also zeroes, in the first ceil(n / cols) local columns, the rows
     *    below n of a column whose global column is n or more.)
     * @param z  Z's local array (leading dimension m_ldz), holding Q.
     */
    void redistribute(double *z);

    /// Adds the flops of a pdgemm, 2 m n k (C m x n, inner dimension k), to m_timings.pdgemmFlops if timed.
    void countFlops(Lapack::Int m, Lapack::Int n, Lapack::Int k)
    {
        if (m_timed)
        {
            m_timings.pdgemmFlops += 2.0 * static_cast<double>(m) * static_cast<double>(n) * static_cast<double>(k);
        }
    }

public:
    /**
     * @brief Prepares the divide-and-conquer for n x n matrices on @p grid.
     * @param grid  Process grid; must outlive this object.
     * @param n     Matrix size, n >= 1.
     * @param ldz   Leading dimension of the element-cyclic Z (LocalLayout::ld()).
     * @param timed Whether solve() measures the times of its parts
     *              (timings(); Options::logTimings).
     */
    DivideAndConquer(const ProcessGrid &grid, Index n, Index ldz, bool timed);

    /**
     * @brief The bytes this process's divide-and-conquer of n x n matrices
     *        on @p grid allocates, besides Q (which lives in Z's memory,
     *        QLayout) (PentaSolver::memoryEstimate, S13a2). m_work counts
     *        whole, though only part of it is ever touched (about 2.3 of its
     *        4 local blocks, see m_work); the transient vectors of the
     *        merges with their largest sizes. Not the MPI's, the BLAS's and
     *        ScaLAPACK's own memory (pdgemm's buffers).
     * @param threads The OpenMP threads per process.
     */
    static std::size_t workspaceBytes(const GridPlace &grid, Index n, int threads);

    DivideAndConquer(const DivideAndConquer &) = delete;
    DivideAndConquer &operator=(const DivideAndConquer &) = delete;

    /**
     * @brief Fails (Log::fail) where the divide-and-conquer for n x n
     *        matrices on @p grid exceeds the integers of the linked
     *        libraries (LP64): n, Q's leading dimension, and Q's local
     *        array, which PBLAS (pdgemm, pdlaset) addresses as a + (i + j *
     *        lld) in Lapack::Int, so that it must have fewer than 2^31
     *        elements (step 6.0). Every other size the stage passes to BLAS,
     *        LAPACK or ScaLAPACK is at most n or Q's leading dimension.
     *        Also the message tags of TreeReduction, the receivers' ranks
     *        in the grid, against the MPI's MPI_TAG_UB (at least 32767 by
     *        the standard; S13a3).
     *        The constructor checks it; PentaSolver::solve checks it before
     *        the solve starts, so that an LP64 build fails at once instead
     *        of after the reduction (step 6.4). Collective over the grid.
     */
    static void checkIntegerLimits(const ProcessGrid &grid, Index n);

    /// Doubles of Z's memory that Q occupies during the stage: m_ldq m_qColumns (at most ld() colCapacity()).
    Index qSize() const { return m_ldq * m_qColumns; }

    /**
     * @brief T = Z_T diag(d) Z_T^T for the pentadiagonal T (eigen_dcx with
     *        nvec = n): Q := 0 in Z's memory (qSize() doubles),
     *        solveBlockCyclic, redistribute to the element-cyclic Z, and d
     *        broadcast from rank 0. Collective over the grid.
     * @param d  T's diagonal (n, the same on every process); on return the
     *           eigenvalues in ascending order, rank 0's on every process.
     * @param e  T's subdiagonals, e[i] = T(i, i + 1) and e[lde + i] = T(i,
     *           i + 2); overwritten (scaled and torn).
     * @param z  Z's local array (leading dimension ldz, at least
     *           ld() colCapacity() of its LocalLayout); on return the
     *           eigenvectors, element-cyclic.
     * @return The merges' info on this process (D29), 0 on success.
     */
    Index solve(double *d, double *e, Index lde, double *z);

    /// The times of the parts of the last solve() on this process, and its pdgemm flops (all 0 unless timed).
    const PentaSolver::DivideAndConquerTimings &timings() const { return m_timings; }

    /// The deflation of the last solve()'s merges (N4).
    const DeflationStatistics &statistics() const { return m_statistics; }
};

}  // namespace EigenExa
