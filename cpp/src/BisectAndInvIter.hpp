/**
 * @file BisectAndInvIter.hpp
 * @brief Eigenvalues and eigenvectors of the pentadiagonal T by bisection
 *        and inverse iteration, B&II: route P (library-internal;
 *        optimisation.md, 6.4).
 *
 * The stage beside DivideAndConquer, chosen by an option of PentaSolver
 * (decision L1). Built step by step (optimisation.md, 6.4.5): so far the
 * splitting, the bisection, the grouping, the vectors of the separated
 * eigenvalues and of the groups, by the block path or in 212 bits with the
 * safety net (steps S3 to S9), and their distribution over the processes
 * into an element-cyclic Z, its columns in the order of the eigenvalues
 * (S10a, S10b).
 *
 * Splitting (S5, L13). T is cut between rows i and i+1 where all three
 * couplings across the cut, e_i = T(i, i+1), f_i = T(i, i+2) and
 * f_{i-1} = T(i-1, i+1), are at most eps ||T|| in magnitude. The stage keeps
 * a copy of T with these couplings set to zero (T changes by at most about
 * 2 eps ||T|| in norm); every block of consecutive rows between two cuts is
 * then a pentadiagonal matrix of its own, zero-padded as the kernels
 * require, and is solved on its own, with all thresholds relative to its
 * own norm ||B||. Eigenvalues and brackets are kept block by block: position
 * p of block [a, b) holds the block's eigenvalue p - a (ascending within the
 * block); the eigenvalues of all blocks are merged in ascending order only
 * at the end (L17). Without the splitting, a T with exactly decoupled parts
 * (identity, exact zeros) would give groups of equal eigenvalues.
 *
 * Bisection (S3). Eigenvalue i of a block B (0-based, ascending) gets a
 * bracket [lower_i, upper_i) with
 *     count(lower_i) <= i < count(upper_i),
 * count(x) the number of eigenvalues of B below x by
 * PentadiagonalKernels::count in double precision. The count is exact for a
 * matrix within a few eps ||B|| of B (PentadiagonalKernels.hpp), so the
 * bracket holds the eigenvalue of that matrix, i.e. it is certified up to
 * that backward error.
 *  - Every bracket starts as Gershgorin's interval of B, widened by
 *    2 n eps ||B|| + pivmin on both sides (as LAPACK's dstebz), and is halved
 *    at its midpoint lower + (upper - lower) / 2 until it is at most
 *    2 eps ||B|| wide, or until no double lies strictly between its ends
 *    (only for B = 0, where the width 0 is never reached). ||B|| is the
 *    larger magnitude of the ends of Gershgorin's interval: at least the
 *    spectral radius, at most the largest row sum of |B|. About
 *    log2(1 / eps) + 1 = 53 midpoints per eigenvalue.
 *  - The bisection tree (S12a). Every index of a block bisects the same
 *    intervals as long as they hold it (the midpoints follow from the
 *    starting interval), so the counts are made per interval, not per
 *    index: an interval with the indices first .. end - 1 counts its
 *    midpoint once, then splits into the interval below it (the indices
 *    below the count) and the one above (the others); an interval that is
 *    final gives its ends to all its indices. The brackets are those of
 *    bisecting each index on its own, bit for bit; the counts are fewer:
 *    the first log2(n) levels are shared by all indices of a block, and a
 *    cluster shares the levels until it splits (about 53 - log2(n) counts
 *    per eigenvalue for a spread spectrum).
 *  - pivmin, which replaces a pivot that is exactly zero, is eps^2 ||B||
 *    (at least the smallest normal double), as in the prototype: for a count
 *    any tiny value will do.
 *  - The two counts at the ends of each block's widened interval must give 0
 *    and the block's size; otherwise T has non-finite entries or the
 *    arithmetic is broken, and the stage fails (as dstebz's info = 4).
 *
 * The brackets depend on T and the position alone, not on the numbers of
 * processes and threads (the property of decision L5): the splitting is a
 * function of T, the midpoints follow from the block's starting interval by
 * the same operations, and count(x) is a function of x. The positions are
 * split into contiguous ranges over the processes; each process bisects
 * the tree of its range level by level, its threads over the midpoints of a
 * level (all blocks at once); the brackets of all n positions are gathered
 * on every process. The midpoints of a level are counted kCountBatch at a
 * time (PentadiagonalKernels::countBatch, S12b) where so many lie in one
 * block, the rest one by one; countBatch gives count's counts, so which
 * midpoints share a batch (which depends on the ranges) does not matter.
 *
 * Within a block, two brackets are identical or disjoint and in order: for
 * i < j, upper_i <= lower_j unless the two brackets are the same. Both
 * indices see the same midpoints as long as they share an interval, and at
 * a midpoint with count c, index i goes up if c <= i, so j > i goes up too;
 * once i goes down and j up, they never meet again. This holds even if the
 * computed count is not monotone in x. The grouping relies on it.
 *
 * Grouping (S4, S5: rule 1 alone, optimisation.md, B3.7). The positions of
 * each block are split into runs of consecutive indices: a run of one index
 * is a separated eigenvalue, whose vector is computed on its own; a run of
 * two or more is a group, whose vectors are computed together (steps S8,
 * S9). Neighbours i, i+1 of a block are in the same run if their brackets
 * are at most kGroupGap eps ||B|| apart (lower_{i+1} - upper_i, negative
 * for identical brackets): such eigenvalues are too close for vectors
 * computed independently in double-double to be orthogonal. A run never
 * crosses the end of a block. The earlier rule 2 (a group absorbs
 * neighbours closer than 1000 times its shift distance) is gone: it
 * cascaded on graded spectra (Q23); its purpose, a margin for the block
 * iteration, is now a condition for choosing the block path (L7). All
 * processes have the same brackets (L5), so they get the same runs.
 *
 * Separated eigenvalues (S6; optimisation.md, B3.4). The vector of a run of
 * one position p, eigenvalue i of block B with bracket [lower, upper), is
 * computed in B alone and is zero outside B's rows:
 *  1. two steps of inverse iteration in double precision with T - sigma I,
 *     sigma the bracket's midpoint, from the start vector of L10
 *     (startValue(p, row), a hash of the position and the row of T, so that
 *     the vector depends on T and p only), normalised after each;
 *  2. Rayleigh quotient iteration in double-double: rho = z^T T z / z^T z;
 *     stop when ||T z - rho z|| / ||z|| <= kRayleighResidual ||B||
 *     (2^-96 ||B||; the iteration reaches about 2^-102 ||B||, the
 *     double-double level); otherwise solve with T - mu I and normalise,
 *     mu = rho if rho lies within the bracket widened by its width and
 *     2 eps ||B|| on both sides (else mu stays: at first the midpoint), so
 *     that the shift never leaves its eigenvalue. At most
 *     kMaxRayleighSteps solves; a vector that does not reach the residual
 *     is kept and counted (none in the tests). B3.4 did two solves always;
 *     the residual test guards against a start vector nearly orthogonal to
 *     the eigenvector (B3.7, 1b), and usually stops after two.
 * The eigenvalue is the last rho, rounded to double; the vector is rounded
 * to double. Since every vector is a function of T and p, the result does
 * not depend on the numbers of processes and threads (L10). A block of one
 * row is solved exactly: eigenvalue d, vector 1. Every block B = 0 is such a
 * block (zero couplings are cut), where the iteration would overflow (S10a:
 * NaN before).
 *
 * The path of a group (S9; L7). A group of c eigenvalues with brackets
 * spanning [low, high), W = high - low, takes the block path if
 *  - it is well separated: with the shift distance
 *    delta = shiftDistance = max(4 W, 16 eps ||B||) and the gap
 *    g = min(below, above, 4 ||B||) to the next brackets of the block (none:
 *    infinite), rho = (delta + W) / (g - delta) <= kBlockRho (B3.5);
 *  - c <= kBlockPathCap (128: above, the Gram-Schmidt in double-double
 *    below makes it dearer than the 212-bit path; Q28);
 *  - its block rows times c doubles fit kBlockBudget (512 MiB): the block
 *    path holds the group's vectors on one process, as one item of a
 *    round (in place in the round's buffer, Q43);
 * every other group takes the 212-bit path.
 *
 * The block path (S9; B3.5, L8). One shift mu = low - delta for the whole
 * group, T - mu I factorised in double-double; block inverse iteration
 * from the start vectors of L10: per step each vector solved in
 * double-double, normalised and rounded to double, then the c vectors
 * orthonormalised by Householder QR (LAPACK's DGEQRF, DORGQR); each step
 * reduces their part outside the group's subspace by rho, so
 * min(kBlockMaxSteps, max(2, ceil(ln kBlockDamping / ln rho))) + 1 steps,
 * i.e. min(12, max(2, ceil(ln 1e-18 / ln rho))) + 1 (the first QR sees
 * badly scaled columns). Then Rayleigh-Ritz: H = V^T (T - mu I) V, each
 * column of (T - mu I) V formed in double-double (its entries are small
 * differences), H's eigenvectors Y by DSYEVD, the vectors V Y (DGEMM)
 * straight into Z and the eigenvalues mu + theta. Finally (Q28) Gram-Schmidt
 * twice in double-double on these columns of Z: column j, held in
 * double-double, loses its parts along columns 0 .. j-1 (dot products and
 * updates in double-double), is normalised and rounded. Householder QR in
 * double precision leaves pairs of up to about 3e-15 (the D&C's level);
 * after it they are about 1e-16, as on the other paths. Memory: V (block
 * rows x c doubles), H, and one vector in double-double.
 *
 * Groups in 212 bits (S8a; L15; optimisation.md, B3.7, 1d). Every position p
 * of a group (eigenvalue i of block B) is isolated on its own, from its
 * bracket, by bisection with the counts of B in double-double, below
 * kIsolationLimit ||B|| (2^-88 ||B||, where double-double counts are no longer
 * safe) in quad-double, keeping count(lo) <= i < count(hi) (where the counts
 * of the more precise type disagree with the ends, the interval is widened
 * until they agree), until
 *  - eigenvalue i is alone in [lo, hi) (count(lo) = i, count(hi) = i + 1),
 *  - and so is it in [lo - w, hi + w), w = hi - lo: the other eigenvalues are
 *    at least w away, so w is a lower bound of its distance d to them
 *    (usually within a small factor of the true one: one halving earlier the
 *    test failed).
 * The interval is a function of T and p alone: no other position's work
 * enters (L10), and no gather is needed (L15 planned rounds with gathers;
 * the margin test makes them unnecessary). Counts made for an earlier
 * position on the same thread are taken from its CountMemo instead of
 * being made again (S12c): the same counts, fewer of them. Below kIsolationFloor ||B||
 * (2^-154 ||B||, a quarter of quad-double's grouping gap) a position that is
 * not isolated belongs to the safety net (below). Exact double eigenvalues
 * occur: a pentadiagonal T with f != 0 can have eigenvalues of multiplicity
 * 2 (zero diagonal, n = 3: -1, -1, 2).
 * Then the vector, as the separated ones zero outside B's rows:
 *  - d >= kRefineGap ||B|| (2^-80 ||B||): residual inverse iteration. The
 *    interval is narrowed with double-double counts to kRefineNarrowing d
 *    (2^-20 d, but not below 2^-100 ||B||); M = T - sigma I is factorised once
 *    in double-double at its midpoint; then x := x - M^-1 (T x - rho x) with
 *    T x, rho and the residual in quad-double, the solve in double-double.
 *    Each step contracts by about (|lambda - sigma| + c u_dd ||B||) / d;
 *  - d < kRefineGap ||B||: the interval narrowed to kRefineNarrowing d
 *    (with quad-double counts below kIsolationLimit ||B||), then Rayleigh
 *    quotient iteration in quad-double from its midpoint, the shift
 *    following rho while it lies within the interval widened by its width
 *    (nearer to eigenvalue i than to any other). Without the narrowing the
 *    midpoint of the isolation's interval (w about d) can lie as near to a
 *    neighbour as to eigenvalue i, and the iteration need not converge
 *    (found in S8b on the adversarial T);
 *  - both from the start vector of L10 in quad-double, until ||T x - rho x||
 *    / ||x|| <= max(kStopAngle d, 2^-205 ||B||) (an angle of 2^-58 to the
 *    eigenvector; at most kMaxSteps212 solves).
 * The eigenvalue is the last rho, rounded to double.
 *
 * The safety net (S8b; L16; Q24, Q26; optimisation.md, B3.7, 1e). Within a
 * group, after the isolation of all its positions:
 *  1. sub-groups: consecutive intervals are joined while the next one's
 *     upper end lies within kNetGap ||B|| of the last one's lower end (their
 *     eigenvalues closer than quad-double separates, judged by distance even
 *     where the counts split them); a position not isolated that is still
 *     alone is joined to its nearer neighbour;
 *  2. margins (Q24 (a)): a sub-group [lo, hi) of width W gets the shift
 *     sigma = lo - delta, delta = shiftDistance = max(4 W, 16 eps_qd ||B||); the block
 *     iteration damps the other eigenvalues per step by
 *         rho = max((delta + W) / (below - delta), (delta + W) / (above + W + delta)),
 *     below and above the distances to the next intervals (beyond the
 *     group: the next brackets of the block, or none). While rho >
 *     kBlockRho, the sub-group absorbs its nearer neighbour (a single or
 *     another sub-group) and looks again;
 *  3. a sub-group that cannot get its margin (rho > kBlockRho with no
 *     neighbour left in its group), or is wider than eps ||B|| (its vectors
 *     are a basis of the subspace, whose residuals grow with W), makes the
 *     stage fail with a clear message (Q26: such inputs are built against
 *     the library; the D&C solves them);
 *  4. each sub-group: T - sigma I factorised in quad-double, block inverse
 *     iteration in blocks of kNetBlock vectors from the start vectors of L10,
 *     each vector after its solve orthogonalised twice (Gram-Schmidt in
 *     quad-double) against the vectors of the earlier blocks (as stored in
 *     Z, rounded to double) and those of its own block, max(2,
 *     ceil(ln kNetDamping / ln rho)) steps (rho^steps <= 2^-60). Its eigenvalues
 *     are the Rayleigh quotients of its vectors. Memory: kNetBlock vectors in
 *     quad-double besides Z.
 * Debug builds (without NDEBUG) check every sub-group's vectors against all
 * vectors of their group: |z_i^T z_j - delta_ij| <= kNetCheck (Q24 (c)).
 *
 * The order of the eigenvalues (L17): the positions sorted by eigenvalue,
 * ties in the order of the positions (ascendingOrder()).
 *
 * The distribution (S10a, S10b; L6, L17, Q29). Z is element-cyclic
 * (LocalLayout): row i on grid row i mod rows, column j on grid column
 * j mod cols.
 *  1. Columns. Position p goes to column m_column[p], its rank in the order
 *     of the brackets' midpoints (ties by position; the same on every
 *     process, L5). Within a block this is the order of the positions; the
 *     final eigenvalues of different blocks within a few eps ||T|| can come
 *     out in the other order, which step 6 repairs.
 *  2. Items. The work is cut into items of consecutive positions, computed
 *     on one thread each: a separated eigenvalue, a position of the 212-bit
 *     path, a sub-group of the net, a group of the block path.
 *  3. Isolations (S12c, Q32). The positions of the 212-bit path, in their
 *     order, are cut into p contiguous ranges of equal size (+-1), one per
 *     process, so that a cluster's positions mostly lie on one process and
 *     share their counts (CountMemo); the threads take chunks of
 *     kIsolationChunk positions. The isolations are gathered on every
 *     process (ten doubles each), which then all build the same sub-groups
 *     of the net (L5).
 *  4. Rounds (Q31). The items, in the order of their positions, are cut
 *     into rounds of about p m_roundBatch vectors (an item that would
 *     exceed it opens the next round). Within a round, the items in the
 *     order of their estimated cost (cost(): vectors x block rows x a
 *     weight of the path), largest first, each go to the process with the
 *     least estimated work in the round (ties: the lower rank) among those
 *     with fewer than kRoundShare m_roundBatch vectors of it, so that the
 *     rounds are balanced and a process's buffers bounded. Each process
 *     computes its items of the round on its threads into a buffer of the
 *     blocks' rows and sends each vector's rows to their processes, in one
 *     alltoallv over the grid per round. Every process knows the whole
 *     plan, so the counts of every round are computed, not exchanged. Only a
 *     vector's block rows travel; Z is zero elsewhere. (S10a gave an item to
 *     the owner of its first column, L6: all pairs then fell to one grid
 *     column, Kon's run of S11.)
 *  5. Eigenvalues. Gathered on every process (m_w), as the D&C.
 *  6. Order (L17, Q29). Every process sorts the positions by their final
 *     eigenvalues, ties by position (ascendingOrder()), and m_column
 *     becomes that rank: w ascends with the column, as the D&C's. The
 *     columns whose place changes move to it; a move keeps a column's rows,
 *     so it stays within a grid row (rowComm). Many columns can move: where
 *     many blocks have eigenvalues within a few eps ||T|| of each other
 *     (in the tests up to 190 of 200), in long cycles. A cycle
 *     a_0 -> a_1 -> ... -> a_(L-1) -> a_0 is taken from its end, so that
 *     every column is sent before its place is overwritten: a_(L-1) -> a_0,
 *     which its receiver holds until the cycle's last move, then
 *     a_(L-2) -> a_(L-1), ..., a_0 -> a_1. Rounds of one alltoallv over the
 *     grid row take kExchangeBatch moves each, across cycles. Nothing
 *     moves, and nothing is exchanged, when midpoints and final
 *     eigenvalues agree in order.
 * Memory per process: the round's vectors and the packed send buffer,
 * each at most kRoundShare m_roundBatch vectors plus one item, times n
 * doubles, and the receive buffer, this grid column's share of a round:
 * m_roundBatch is kExchangeBatch, or fewer from n of about 262000 on, so
 * that the two hold at most about the option's bytes (256 MiB by default)
 * plus an item each (Q43: before, 64 vectors of n doubles whatever p, 2.4
 * GB at n = 575000); the block path computes in its item's part of the
 * round's vectors, the other paths need some n doubles per thread; the
 * isolations of all positions of the 212-bit path (ten doubles each). The
 * result does not depend on m_roundBatch (the tests take 1). The largest item is
 * a group of the block path (within kBlockBudget) or a sub-group of the
 * net, which its owner holds whole: unbounded, as it depends on the input
 * (Q30 (b): such sub-groups are improbable, and where memory runs out the
 * operating system stops the run; no limit of the stage's own refuses an
 * input that would fit). The moves of step 6: two buffers of
 * kExchangeBatch local columns, and at most two held columns. The result does not
 * depend on the numbers of processes and threads (L10): every vector is a
 * function of T and its position, and computed on one thread (the block
 * path: a group, on one thread).
 * Debug builds check every sub-group of the net against all vectors of its
 * group (Q24 (c)) in the distributed Z: the group's columns are gathered.
 *
 * OpenMP: as DivideAndConquer (D24): every member is called from one
 * thread, outside parallel regions; the members that compute in parallel
 * open their own regions.
 */
#pragma once

#include "PentadiagonalKernels.hpp"
#include "QuadDouble.hpp"
#include "Timer.hpp"

#include "EigenExa/PentaSolver.hpp"
#include "EigenExa/Types.hpp"

#include <mpi.h>

#include <array>
#include <compare>
#include <cstdint>
#include <limits>
#include <map>
#include <string>
#include <vector>

namespace EigenExa
{

class ProcessGrid;
struct GridPlace;

/// Bisection and inverse iteration (B&II) for one matrix size: route P.
class BisectAndInvIter
{
public:
    // ---- What a solve did: the types of statistics(), and its times.

    /// How the vector of one separated eigenvalue went (S6).
    struct VectorStatistics
    {
        int steps = 0;           ///< solves in double-double
        bool converged = false;  ///< the residual reached kRayleighResidual ||B||
        double residual = 0.0;   ///< ||T z - rho z|| / (||z|| ||B||) in double-double, before rounding
    };

    /// The statistics of the separated eigenvalues (S6), summed over their vectors.
    struct SeparatedStatistics
    {
        Index vectors = 0;
        Index steps = 0;         ///< solves in double-double, all vectors
        int mostSteps = 0;
        Index unconverged = 0;
        double worstResidual = 0.0;  ///< in units of ||B||, before rounding

        void add(const VectorStatistics &vector);
        void add(const SeparatedStatistics &other);
    };

    /// The work of the 212-bit path and the safety net (S8), summed over their vectors.
    struct GroupStatistics
    {
        Index vectors = 0;
        Index countsDD = 0, countsQD = 0;      ///< counts in double-double and quad-double
        Index countsShared = 0;                ///< counts of the isolations taken from a CountMemo (S12c)
        Index widenings = 0;                   ///< intervals widened for the counts of a more precise type
        Index factorisationsDD = 0, solvesDD = 0;
        Index products = 0;                    ///< T x with rho and the residual in quad-double
        Index factorisationsQD = 0;            ///< factorisation and solve in quad-double
        Index quadDoubleVectors = 0;           ///< vectors by Rayleigh quotient iteration in quad-double
        int mostSteps = 0;
        Index unconverged = 0;
        Index notIsolated = 0;                 ///< positions not isolated above kIsolationFloor ||B||
        Index nets = 0, netVectors = 0, largestNet = 0;  ///< sub-groups of the safety net and their vectors
        Index absorbed = 0;                    ///< neighbours absorbed by a sub-group for its margin
        int netSteps = 0;                      ///< the most steps of a sub-group
        Index blockGroups = 0, blockVectors = 0, largestBlock = 0;  ///< groups of the block path, their vectors
        int blockSteps = 0;                    ///< the most steps of a group on the block path

        void add(const GroupStatistics &other);
    };

    /// The statistics of vectors(), summed (or the largest) over all processes.
    struct Statistics
    {
        SeparatedStatistics separated;
        GroupStatistics groups;
        Index blocks = 0;        ///< blocks of T after the splitting
        Index items = 0;         ///< items of all processes
        Index rounds = 0;        ///< rounds of the exchange
        Index largestRound = 0;  ///< the most vectors one process computed in one round
        Index moved = 0;         ///< columns moved into the order of the eigenvalues (S10b)
        Index orderRounds = 0;   ///< rounds of those moves

        /// Sums (or the largest values) over the processes of @p comm, on every process. Collective.
        void reduce(MPI_Comm comm);

        /// One line for the log: the blocks, the paths and their work, the rounds, the moved columns.
        std::string describe() const;
    };

    /// The times of the parts of one solve() (PentaSolver reports them).
    using Timings = PentaSolver::BisectAndInvIterTimings;

protected:
    // ---- Precisions. Powers of two are written as hexadecimal literals: 0x1p-105 is 2^-105 exactly.

    /// The machine epsilon of double, 2^(1 - 53) = 2^-52.
    static constexpr double kEps = std::numeric_limits<double>::epsilon();
    /// The same of double-double (106 significant bits): 2^-105.
    static constexpr double kEpsDD = 0x1p-105;
    /// The same of quad-double (212 significant bits): 2^-211 (QD's eps_qd).
    static constexpr double kEpsQD = 0x1p-211;

    // ---- The bisection (S3, S12).

    /**
     * Midpoints of one block counted at once by PentadiagonalKernels::countBatch
     * (S12b): 8 fills a vector register of AVX-512 and two of AVX2 where the
     * compiler vectorises the loops over the shifts, and gives the processor
     * eight independent chains of divisions where it does not.
     */
    static constexpr int kCountBatch = 8;

    // ---- Grouping and the separated eigenvalues (S4 to S6).

    /**
     * Rule 1 of the grouping, in units of eps ||T|| (L12): from the bound
     * eps_dd ||T|| C / gap on the angle of a vector computed in
     * double-double (optimisation.md, 6.2.2), with a factor of about 100 for
     * the constant C of the band solve.
     */
    static constexpr double kGroupGap = 64.0;

    /// Steps of inverse iteration in double precision before the Rayleigh quotient iteration (B3.4).
    static constexpr int kDoubleSteps = 2;

    /// The residual at which the Rayleigh quotient iteration stops, in units of ||B|| (S6): 2^-96.
    static constexpr double kRayleighResidual = 0x1p-96;

    /// The most solves in double-double for a separated eigenvalue (S6); about 2 are needed.
    static constexpr int kMaxRayleighSteps = 6;

    /// The seed of the start vectors (L10).
    static constexpr std::uint64_t kStartSeed = 0x5EED5EED;

    // ---- The shift of a group (S8b, S9; B3.5).

    /// The shift lies at least this many widths of the group below it: all of the group is amplified alike ...
    static constexpr double kShiftWidths = 4.0;
    /// ... and at least this many eps ||B|| of its precision: distinguishable from the group in the factorisation.
    static constexpr double kShiftFloor = 16.0;
    /// The damping per step that a group must have for one shift (B3.5's rho): the block path, a sub-group of the net.
    static constexpr double kBlockRho = 1e-3;
    /// Without a neighbour in its block, a group's gap is taken as this times ||B||: beyond the spectrum.
    static constexpr double kNoNeighbour = 4.0;
    /// Every iteration of a group takes at least this many steps.
    static constexpr int kMinSteps = 2;

    // ---- The block path (S9; L7, L8, Q27, Q28).

    /**
     * The largest group of the block path (Q28): above about this size its
     * Gram-Schmidt in double-double (about 20 to 40 c ns per row and vector)
     * makes it dearer than the 212-bit path (about 6400 ns); an estimate, to
     * be settled with the timings of S11. (Also bounds its c x c
     * Rayleigh-Ritz problem, L8.)
     */
    static constexpr Index kBlockPathCap = 128;
    /// The memory for a group's vectors on the block path, in bytes (L7; Q27): its part of the round's buffer.
    static constexpr double kBlockBudget = 512.0 * 1024.0 * 1024.0;
    /// The block iteration runs until rho^steps <= this: the vectors' parts outside the group below eps^2 ...
    static constexpr double kBlockDamping = 1e-18;
    /// ... but at most this many steps (and one more for the start).
    static constexpr int kBlockMaxSteps = 12;

    // ---- The 212-bit path (S8; L12's table; optimisation.md, B3.7), in units of ||B|| unless said otherwise.

    /// Below this width the isolation counts in quad-double: double-double counts are not safe there.
    static constexpr double kIsolationLimit = 0x1p-88;
    /// Below this width a position not yet isolated belongs to the safety net: a quarter of kNetGap.
    static constexpr double kIsolationFloor = 0x1p-154;
    /// Quad-double's grouping gap, 64 eps u_dd: closer neighbours cannot be separated in 212 bits (S8b).
    static constexpr double kNetGap = 0x1p-152;
    /// Vectors at a distance below this take the Rayleigh quotient iteration in quad-double.
    static constexpr double kRefineGap = 0x1p-80;
    /// The shift of residual inverse iteration: the interval narrowed to this times the distance (no unit) ...
    static constexpr double kRefineNarrowing = 0x1p-20;
    /// ... but not below this width.
    static constexpr double kRefineFloor = 0x1p-100;
    /// In the Rayleigh quotient iteration in quad-double, the shift stays within this times the distance.
    static constexpr double kShiftSlack = 0.25;
    /// Stop at a residual of this times the distance (no unit): an angle of 2^-58 to the eigenvector ...
    static constexpr double kStopAngle = 0x1p-58;
    /// ... or at this residual.
    static constexpr double kResidual212 = 0x1p-205;
    /// The most solves of a vector in 212 bits (3 needed in B3.7).
    static constexpr int kMaxSteps212 = 10;

    // ---- The safety net (S8b; L16, Q24, Q26).

    /// The vectors of a sub-group computed at a time (memory: so many vectors in quad-double).
    static constexpr Index kNetBlock = 8;
    /// A sub-group's iteration runs until rho^steps <= this.
    static constexpr double kNetDamping = 0x1p-60;
    /// The largest |z_i^T z_j - delta_ij| of a sub-group's vectors that the check of debug builds accepts (Q24 (c)).
    static constexpr double kNetCheck = 1e-14;

    // ---- The distribution (S10a; L6).

    /**
     * Vectors per process in one round of the exchange (L6): the size of
     * the rounds' buffers. At most: m_roundBatch takes fewer where
     * kRoundShare of them would exceed the round's bytes (Q43).
     */
    static constexpr Index kExchangeBatch = 64;
    /// An isolation travels as this many doubles: lo and hi (four each), the distance, isolated (1 or 0).
    static constexpr Index kIsolationDoubles = 10;
    /// Positions a thread isolates in a row with one CountMemo (S12c): neighbours in a cluster share their counts.
    static constexpr Index kIsolationChunk = 32;
    /// A thread's CountMemo is emptied before the next position once it holds more points (about 0.5 MB).
    static constexpr std::size_t kCountMemoLimit = 4096;
    /// A process takes items of a round while it holds fewer than this times m_roundBatch of its vectors (Q31).
    static constexpr Index kRoundShare = 2;
    /// Rows of V := V Y at a time on the block path (blockVectors(), in place: a buffer of this many rows).
    static constexpr Index kInPlaceRows = 256;
    // The estimated cost of a vector per row of its block, by path, relative to a separated eigenvalue, to balance
    // the rounds (Q31): from Kon's run at n = 10000 (S11; core-seconds per vector).
    static constexpr double kCostSeparated = 1.0;
    static constexpr double kCostBlock = 1.3;  ///< per vector of a group of the block path (pairs)
    static constexpr double kCost212 = 21.0;   ///< per vector of the 212-bit path and of the net

    /// A run of consecutive positions first .. end - 1 of one block: a separated eigenvalue (size 1) or a group.
    struct Run
    {
        Index first = 0;
        Index end = 0;

        Index size() const { return end - first; }
    };

    /// The interval in which every bracket of a matrix starts, and the norm that its thresholds use.
    struct Interval
    {
        double low = 0.0;   ///< Gershgorin's lower end, widened by 2 n eps ||B|| + pivmin
        double high = 0.0;  ///< Gershgorin's upper end, widened the same
        double norm = 0.0;  ///< ||B||: the larger magnitude of Gershgorin's (unwidened) ends
    };

    /// Rows first .. end - 1 of T between two cuts: a pentadiagonal matrix of its own (S5).
    struct Block
    {
        Index first = 0;
        Index end = 0;
        Interval start;  ///< startInterval() of the block (in the split copy of T)

        Index size() const { return end - first; }
    };

    /**
     * @brief Gershgorin's interval of a band B, widened by 2 n eps ||B|| +
     *        pivmin on both sides, and ||B|| (see the file comment). The row
     *        sums are formed in a fixed order, so every process gets the same
     *        bits. For n = 0: all zero.
     */
    static Interval startInterval(const PentadiagonalBand &band);

    /**
     * @brief Whether T is cut between rows i and i+1 (0 <= i < n - 1): the
     *        couplings e_i, f_i and f_{i-1} (if i >= 1) are all at most
     *        @p tau in magnitude. False for NaN.
     */
    static bool isCut(const PentadiagonalBand &band, Index i, double tau);

    /**
     * @brief The splitting (see the file comment): m_norm := ||T||, the
     *        blocks into m_blocks, and the copy of T with the couplings
     *        across the cuts set to zero into m_d, m_e, m_f. Local: every
     *        process gets the same.
     */
    void split(const PentadiagonalBand &band);

    /// The kernels' view of a block, in the split copy of T.
    PentadiagonalBand blockBand(const Block &block) const;

    /// The index in m_blocks of the block that holds position @p position (0 <= position < n).
    Index blockOf(Index position) const;

    /**
     * pivmin, which replaces a pivot that is exactly zero
     * (PentadiagonalKernels::eliminate), for the precision of machine epsilon
     * @p eps and a matrix of norm ||B||, at least the smallest normal double:
     * for counts any tiny value will do, eps^2 ||B||; for factorisations that
     * are solved with, eps ||B||, below the backward error of the solve (S2).
     */
    static double countPivmin(double eps, double norm);
    static double solvePivmin(double eps, double norm);

    /// The width at which a bracket is final: 2 eps ||B||.
    static double bracketWidth(double norm);

    /// An interval of the bisection tree (S12a): it holds the indices first .. end - 1 of block `block`.
    struct Branch
    {
        Index block = 0;
        Index first = 0;
        Index end = 0;
        double low = 0.0;
        double high = 0.0;
    };

    /// The counts of the bisection on a process (those at the ends of the starting intervals not included).
    struct BisectionCounts
    {
        Index counts = 0;   ///< all
        Index batched = 0;  ///< of them, those made kCountBatch at a time (S12b)
    };

    /**
     * @brief The brackets of positions first .. last - 1 on this process,
     *        on all its threads, each in its block (after split), by the
     *        bisection tree (see the file comment).
     * @param lower  lower[p - first]: the lower ends (last - first entries).
     * @param upper  upper[p - first]: the upper ends.
     * @return The counts done, for the tests.
     */
    BisectionCounts bisectRange(Index first, Index last, double *lower, double *upper) const;

    /**
     * @brief The splitting, then the brackets of all n positions into
     *        m_lower and m_upper on every process. Process k of p does the
     *        positions n k / p .. n (k + 1) / p - 1. Fails (Log::fail) if
     *        ||T|| is not finite or too large for the midpoints (more than
     *        a quarter of the largest double: the pipeline's scaling keeps
     *        it far below), or if the counts at the ends of a block's
     *        starting interval are not 0 and its size. Collective over the
     *        grid.
     * @param band  T, the same bits on every process; band.n = n.
     */
    void bisect(const PentadiagonalBand &band);

    /**
     * @brief The runs of rule 1 (see the file comment) for the brackets
     *        [lower[i], upper[i]), i = 0 .. n-1, of one block of norm
     *        @p norm, in the order of bisect's result.
     * @return The runs in ascending order; together they cover 0 .. n-1.
     */
    static std::vector<Run> findGroups(const double *lower, const double *upper, Index n, double norm);

    /// m_runs := the runs of every block, in positions of T (after bisect). Local: every process gets the same.
    void group();

    /**
     * @brief Element @p row of the start vector of position @p position
     *        (L10): SplitMix64 of the seed, the position and the row (the
     *        formula of the test matrices, TestMatrix::value), in [-1, 1).
     */
    static double startValue(Index position, Index row);

    /**
     * @brief The vector of the separated eigenvalue at position @p p (see
     *        the file comment), in its block: @p z gets the block's rows
     *        (block size entries), @p w its eigenvalue.
     */
    VectorStatistics separatedVector(Index p, double *z, double &w) const;

    /// The interval of an isolated position (S8a; see the file comment).
    struct Isolation
    {
        QuadDouble lo, hi;       ///< eigenvalue i is alone in [lo, hi)
        double distance = 0.0;   ///< a lower bound of its distance to the other eigenvalues (at least hi - lo)
        bool isolated = false;   ///< false: not isolated above kIsolationFloor ||B|| (the safety net, S8b)
    };

    /// A point counted by an isolation: its block, the type of the count, the point (a double-double in x[0 .. 1]).
    struct CountPoint
    {
        Index block = 0;
        bool quad = false;  ///< counted in quad-double, otherwise in double-double
        std::array<double, 4> x{};

        auto operator<=>(const CountPoint &) const = default;
    };

    /**
     * The counts of the isolations a thread did (S12c, Q32): count(x) is a
     * function of the block, the type and x, so a count taken from here is
     * the one isolate() would have made, and the isolations do not depend
     * on what the memo holds. Neighbours in a cluster share most of their
     * counts (the points of their bisection above the level where they part,
     * and the ends of the margin test).
     */
    using CountMemo = std::map<CountPoint, Index>;

    /**
     * @brief The isolation of position @p p (in a group; after group; see the
     *        file comment), with the counts of @p memo, to which its own are
     *        added.
     */
    Isolation isolate(Index p, CountMemo &memo, GroupStatistics &statistics) const;

    /**
     * @brief The vector of position @p p of a group, isolated in
     *        @p isolation, in its block (block size entries into @p z), and its
     *        eigenvalue @p w (see the file comment).
     */
    void groupVector(Index p, const Isolation &isolation, double *z, double &w, GroupStatistics &statistics) const;

    /// Consecutive positions first .. end - 1 of a group computed together (end - first > 1: a sub-group of the net).
    struct NetGroup
    {
        Index first = 0;
        Index end = 0;
        double rho = 0.0;  ///< the damping per step (sub-groups only)
    };

    /**
     * @brief The sub-groups of the safety net of one group (see the file
     *        comment, 1 to 3), from the isolations of its positions
     *        (@p isolations[p - run.first]). Every position of the run is
     *        in exactly one returned NetGroup, in order. Fails (Log::fail)
     *        where a sub-group cannot be computed (3).
     */
    std::vector<NetGroup> netGroups(const Run &run, const std::vector<Isolation> &isolations,
                                    GroupStatistics &statistics) const;

    /**
     * @brief The vectors of a sub-group of the safety net, @p net with the
     *        interval [lo, hi) of its isolations, into columns 0 .. size - 1
     *        of @p z (the block's rows, leading dimension @p ldz), their
     *        eigenvalues into m_w (see the file comment, 4).
     */
    void netVectors(const NetGroup &net, const QuadDouble &lo, const QuadDouble &hi, double *z, Index ldz,
                    GroupStatistics &statistics);

    /**
     * How far below a group of width @p width its shift lies:
     * max(kShiftWidths width, kShiftFloor eps ||B||), @p eps the machine
     * epsilon of its factorisation's precision (see the file comment).
     */
    static double shiftDistance(double width, double norm, double eps);

    /**
     * @brief The block path's damping per step for group @p run (see the
     *        file comment), from the brackets: rho = (delta + W) / (g - delta);
     *        infinite if g <= delta.
     */
    double blockRho(const Run &run) const;

    /// Whether group @p run takes the block path (see the file comment).
    bool takesBlockPath(const Run &run) const;

    /**
     * @brief The block path for group @p run (see the file comment): its
     *        vectors into columns 0 .. size - 1 of @p z (the block's rows,
     *        leading dimension @p ldz), its eigenvalues into m_w. On the
     *        calling thread (LAPACK and BLAS called from it).
     */
    void blockVectors(const Run &run, double *z, Index ldz, GroupStatistics &statistics);

    /// How an item computes its vectors (S10a).
    enum class Path
    {
        Separated,  ///< a separated eigenvalue: separatedVector (S6)
        Bits212,    ///< one position of a group, isolated: groupVector (S8a)
        Net,        ///< a sub-group of the safety net: netVectors (S8b)
        Block       ///< a group of the block path: blockVectors (S9)
    };

    /// Consecutive positions first .. end - 1 of one block whose vectors one process computes on one thread (S10a).
    struct Item
    {
        Index first = 0;
        Index end = 0;
        Path path = Path::Separated;
        double rho = 0.0;     ///< Net: the damping per step
        Index isolation = 0;  ///< Bits212, Net: the index of the first position's isolation (see plan())

        Index size() const { return end - first; }
    };

    /// A column of Z that moves into the order of the eigenvalues (S10b; see arrange()).
    struct Move
    {
        Index from = 0;
        Index to = 0;
        Index cycleEnd = 0;    ///< the end of its cycle's moves in the list of moves
        bool closing = false;  ///< the cycle's move to its first column, held until the cycle's last move
    };

    /// The local rows of a column received by a closing move, until its cycle's last move.
    struct Held
    {
        Index column = 0;
        Index cycleEnd = 0;
        std::vector<double> rows;
    };

    /// m_column := the column of Z of every position (see the file comment, distribution 1; after group).
    void order();

    /// The estimated cost of @p item (see kCostSeparated): vectors x block rows x the weight of its path.
    double cost(const Item &item) const;

    /**
     * @brief The rounds of @p items (in the order of their positions) and the
     *        process of every item (see the file comment, distribution 4;
     *        the same on every process).
     * @param roundStarts  := the first item of every round, then
     *                     items.size().
     * @return The rank of the process of every item.
     */
    std::vector<int> assign(const std::vector<Item> &items, std::vector<Index> &roundStarts) const;

    /// The smallest i >= @p first (>= 0) with i mod @p period = @p residue (0 <= residue < period).
    static Index firstOf(Index first, Index residue, Index period);

    /// The number of rows i, first <= i < end, with i mod @p period = @p residue (0 <= residue < period).
    static Index rowsIn(Index first, Index end, Index residue, Index period);

    /**
     * @brief The items of all processes, in the order of their positions
     *        (see the file comment, distribution 2 and 3; after order): the
     *        paths of the groups (takesBlockPath; all by the 212-bit path if
     *        m_blockPath is false), this process's isolations, the gather of
     *        all isolations into @p isolations (by the order of the
     *        positions of the 212-bit path) and the sub-groups of the net.
     *        Fails (Log::fail) as netGroups(). Collective.
     * @param work      += the isolations' work on this process (counts, and
     *                  positions not isolated).
     * @param absorbed  += the absorptions of the net (the same on every
     *                  process).
     */
    std::vector<Item> plan(std::vector<Isolation> &isolations, GroupStatistics &work, Index &absorbed);

    /**
     * @brief The vectors of @p item into columns 0 .. size - 1 of @p z (its
     *        block's rows, leading dimension the block's size), their
     *        eigenvalues into m_w. On the calling thread.
     */
    void computeItem(const Item &item, const std::vector<Isolation> &isolations, double *z, Statistics &statistics);

    /**
     * @brief S10b: m_column := the rank of every position by its eigenvalue
     *        (ascendingOrder(m_w)), and the columns of the element-cyclic Z
     *        (local array @p z, leading dimension @p ldz) moved accordingly
     *        (see the file comment, distribution 6; after the eigenvalues are
     *        gathered). Collective.
     * @param moved   := the number of columns moved.
     * @param rounds  := the rounds of the moves.
     */
    void arrange(double *z, Index ldz, Index &moved, Index &rounds);

    /**
     * @brief S10a, S10b: the vectors of all positions into the element-cyclic
     *        Z (local array @p z, leading dimension @p ldz, at least the local
     *        rows; LocalLayout), column m_column[p] for position p, and all
     *        eigenvalues into m_w on every process; w ascends with the column
     *        (see the file comment, distribution). After group; on all
     *        threads. Collective.
     */
    Statistics vectors(double *z, Index ldz);

    /**
     * @brief Column @p column of the element-cyclic Z, whole (n doubles), on
     *        every process: for the check of the net. Collective.
     */
    std::vector<double> wholeColumn(const double *z, Index ldz, Index column) const;

    /**
     * @brief Q24 (c), debug builds: every sub-group of the net in @p items
     *        against all vectors of its group, in the element-cyclic Z
     *        (Log::fail beyond kNetCheck). Collective.
     */
    void checkNets(const std::vector<Item> &items, const double *z, Index ldz) const;

    /**
     * @brief The positions in the order of their eigenvalues @p w, ties in
     *        the order of the positions (L17).
     */
    static std::vector<Index> ascendingOrder(const std::vector<double> &w);

    const ProcessGrid &m_grid;
    Index m_n = 0;

    /// Whether solve() measures the times of its parts (Options::logTimings; Q34).
    bool m_timed = false;

    /// ||T|| as startInterval() gives it for the whole T (after split); the threshold of the cuts is eps ||T||.
    double m_norm = 0.0;

    /// The blocks of the splitting, in order; they cover 0 .. n-1 (after split).
    std::vector<Block> m_blocks;

    /// T with the couplings across the cuts set to zero (after split; n each).
    std::vector<double> m_d;
    std::vector<double> m_e;
    std::vector<double> m_f;

    /// The brackets [m_lower[p], m_upper[p]) of all positions, block by block (after bisect; n each, on every process).
    std::vector<double> m_lower;
    std::vector<double> m_upper;

    /// The counts this process did in bisect (bisectRange's result).
    BisectionCounts m_bisectionCounts;

    /// The runs of all positions, block by block (after group; the same on every process).
    std::vector<Run> m_runs;

    /// The eigenvalues of all positions, block by block (after vectors(), on every process).
    std::vector<double> m_w;

    /// The column of Z of every position (after order()).
    std::vector<Index> m_column;

    /// Whether groups may take the block path (true); the tests set it false to send all to the 212-bit path.
    bool m_blockPath = true;

    /// Vectors per process in a round of the exchange: roundBatch() of n and the round's bytes (Q43; the tests
    /// set it to 1 to check that the result does not depend on it).
    Index m_roundBatch = kExchangeBatch;

    /// The times of the parts of the last solve() (all 0 unless m_timed); vectors() adds those of its parts.
    Timings m_timings;

    /// The timer of the parts in the current solve().
    Timer m_timer{false};

    /// What the last solve() did.
    Statistics m_statistics;

public:
    /**
     * @brief Prepares the stage for n x n matrices on @p grid.
     * @param grid   Process grid; must outlive this object.
     * @param n      Matrix size, n >= 0.
     * @param timed  Whether solve() measures the times of its parts
     *               (timings(); Options::logTimings).
     * @param roundBytes  The bytes of a process's vectors in one round of
     *               the exchange, about (roundBatch(); Q43).
     */
    BisectAndInvIter(const ProcessGrid &grid, Index n, bool timed, std::size_t roundBytes = kRoundBytes);

    /**
     * The default of a process's vectors' bytes in one round of the
     * exchange (PentaSolver::Options::bisectAndInvIterRoundBytes; Q43).
     */
    static constexpr std::size_t kRoundBytes = std::size_t{256} << 20;

    /**
     * @brief Vectors per process in a round of the exchange: kExchangeBatch,
     *        or fewer where kRoundShare of them, of n doubles each, would
     *        exceed @p roundBytes (from n of about roundBytes / 1024 on), at
     *        least 1 (Q43).
     */
    static Index roundBatch(Index n, std::size_t roundBytes);

    /**
     * @brief An estimate of the bytes this process's stage for n x n
     *        matrices on @p grid allocates (PentaSolver::memoryEstimate,
     *        S13a2): a bound of its parts that do not depend on the input
     *        (see the file comment's "Memory per process") under two
     *        assumptions: the largest item is a group of the block path
     *        (kBlockPathCap vectors within kBlockBudget; a larger sub-group
     *        of the net adds its vectors, Q30), and every thread computes
     *        the dearest item at once. The isolations count for every
     *        position. Not the MPI's, the BLAS's and LAPACK's own memory,
     *        and not the check of the nets in debug builds (checkNets()).
     * @param threads    The OpenMP threads per process.
     * @param roundBytes As the constructor's.
     */
    static std::size_t workspaceBytes(const GridPlace &grid, Index n, int threads,
                                      std::size_t roundBytes = kRoundBytes);

    BisectAndInvIter(const BisectAndInvIter &) = delete;
    BisectAndInvIter &operator=(const BisectAndInvIter &) = delete;

    /**
     * @brief All eigenvalues and eigenvectors of T (S11): bisect, group,
     *        vectors (see the file comment). Fails (Log::fail) as bisect()
     *        and plan(). Collective over the grid; on all threads.
     * @param band  T, the same bits on every process; band.n = n.
     * @param w     Out: the n eigenvalues in ascending order, on every process.
     * @param z     Out: the local part of the eigenvectors, element-cyclic
     *              (LocalLayout of the grid), column j belonging to w[j].
     * @param ldz   Leading dimension of @p z, at least the local rows.
     */
    void solve(const PentadiagonalBand &band, double *w, double *z, Index ldz);

    /// The times of the parts of the last solve() on this process (all 0 unless timed).
    const Timings &timings() const { return m_timings; }

    /// What the last solve() did, summed over the processes (on every process).
    const Statistics &statistics() const { return m_statistics; }
};

}  // namespace EigenExa
