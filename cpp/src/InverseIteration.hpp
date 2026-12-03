/**
 * @file InverseIteration.hpp
 * @brief Eigenvalues and eigenvectors of the pentadiagonal T by bisection
 *        and inverse iteration: route P (library-internal; optimisation.md,
 *        6.4).
 *
 * The stage beside DivideAndConquer, chosen by an option of PentaSolver
 * (decision L1). Built step by step (optimisation.md, 6.4.5): so far the
 * splitting, the bisection, the grouping and, on one process, the vectors of
 * the separated eigenvalues (steps S3 to S6); the groups and the
 * distribution follow.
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
 *    log2(1 / eps) + 1 = 53 counts per eigenvalue.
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
 * split into contiguous ranges over the processes and over the threads of
 * each, and the brackets of all n positions are gathered on every process.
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
 * not depend on the numbers of processes and threads (L10).
 *
 * The order of the eigenvalues (L17): the positions sorted by eigenvalue,
 * ties in the order of the positions (ascendingOrder()).
 *
 * OpenMP: as DivideAndConquer (D24): every member is called from one
 * thread, outside parallel regions; the members that compute in parallel
 * open their own regions.
 */
#pragma once

#include "PentadiagonalKernels.hpp"

#include "EigenExa/Types.hpp"

#include <cstdint>
#include <limits>
#include <vector>

namespace EigenExa
{

class ProcessGrid;

/// Bisection and inverse iteration for one matrix size: route P.
class InverseIteration
{
protected:
    /// The machine epsilon of double, 2^-52.
    static constexpr double kEps = std::numeric_limits<double>::epsilon();

    /**
     * Rule 1 of the grouping, in units of eps ||T|| (L12): from the bound
     * eps_dd ||T|| C / gap on the angle of a vector computed in
     * double-double (optimisation.md, 6.2.2), with a factor of about 100 for
     * the constant C of the band solve.
     */
    static constexpr double kGroupGap = 64.0;

    /// The residual at which the Rayleigh quotient iteration stops, in units of ||B|| (S6): 2^-96.
    static constexpr double kRayleighResidual = 0x1p-96;

    /// The most solves in double-double for a separated eigenvalue (S6); about 2 are needed.
    static constexpr int kMaxRayleighSteps = 6;

    /// The seed of the start vectors (L10).
    static constexpr std::uint64_t kStartSeed = 0x5EED5EED;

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

    /// pivmin of the bisection's counts: eps^2 ||T||, at least the smallest normal double.
    static double bisectionPivmin(double norm);

    /// The width at which a bracket is final: 2 eps ||B||.
    static double bracketWidth(double norm);

    /**
     * @brief The bracket of eigenvalue i of the band B, which starts in
     *        @p start (startInterval(B); see the file comment).
     * @return The number of counts done.
     */
    static Index bracket(const PentadiagonalBand &band, const Interval &start, Index i, double &lower,
                         double &upper);

    /**
     * @brief The brackets of positions first .. last - 1 on this process,
     *        on all its threads, each in its block (after split).
     * @param lower  lower[p - first]: the lower ends (last - first entries).
     * @param upper  upper[p - first]: the upper ends.
     * @return The number of counts done (those at the ends of the starting
     *         intervals not included), for the tests and timings.
     */
    Index bisectRange(Index first, Index last, double *lower, double *upper) const;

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

    /// How the vector of one separated eigenvalue went (S6).
    struct VectorStatistics
    {
        int steps = 0;           ///< solves in double-double
        bool converged = false;  ///< the residual reached kRayleighResidual ||B||
        double residual = 0.0;   ///< ||T z - rho z|| / (||z|| ||B||) in double-double, before rounding
    };

    /// The statistics of all separated eigenvalues of one call of separated().
    struct SeparatedStatistics
    {
        Index vectors = 0;
        Index steps = 0;         ///< solves in double-double, all vectors
        int mostSteps = 0;
        Index unconverged = 0;
        double worstResidual = 0.0;  ///< in units of ||B||, before rounding
    };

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

    /**
     * @brief S6, on this process alone: the vectors of all runs of one
     *        position into column p of @p z (n x n, leading dimension
     *        @p ldz; zero outside the block), their eigenvalues into m_w[p];
     *        the columns of positions in groups are left as they are, and
     *        their m_w are the brackets' midpoints (until S8, S9). On all
     *        threads (after group).
     */
    SeparatedStatistics separated(double *z, Index ldz);

    /**
     * @brief The positions in the order of their eigenvalues @p w, ties in
     *        the order of the positions (L17).
     */
    static std::vector<Index> ascendingOrder(const std::vector<double> &w);

    const ProcessGrid &m_grid;
    Index m_n = 0;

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
    Index m_bisectionCounts = 0;

    /// The runs of all positions, block by block (after group; the same on every process).
    std::vector<Run> m_runs;

    /// The eigenvalues of all positions, block by block (after separated; see there).
    std::vector<double> m_w;

public:
    /**
     * @brief Prepares the stage for n x n matrices on @p grid.
     * @param grid  Process grid; must outlive this object.
     * @param n     Matrix size, n >= 0.
     */
    InverseIteration(const ProcessGrid &grid, Index n);

    InverseIteration(const InverseIteration &) = delete;
    InverseIteration &operator=(const InverseIteration &) = delete;
};

}  // namespace EigenExa
