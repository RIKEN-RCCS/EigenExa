/**
 * @file InverseIteration.hpp
 * @brief Eigenvalues and eigenvectors of the pentadiagonal T by bisection
 *        and inverse iteration: route P (library-internal; optimisation.md,
 *        6.4).
 *
 * The stage beside DivideAndConquer, chosen by an option of PentaSolver
 * (decision L1). Built step by step (optimisation.md, 6.4.5): so far the
 * bisection (step S3) and the grouping (S4); the vectors and their
 * distribution follow.
 *
 * Bisection (S3). Eigenvalue i of T (0-based, ascending) gets a bracket
 * [lower_i, upper_i) with
 *     count(lower_i) <= i < count(upper_i),
 * count(x) the number of eigenvalues below x by PentadiagonalKernels::count
 * in double precision. The count is exact for a matrix within a few
 * eps ||T|| of T (PentadiagonalKernels.hpp), so the bracket holds the
 * eigenvalue of that matrix, i.e. it is certified up to that backward error.
 *  - Every bracket starts as Gershgorin's interval of T, widened by
 *    2 n eps ||T|| + pivmin on both sides (as LAPACK's dstebz), and is halved
 *    at its midpoint lower + (upper - lower) / 2 until it is at most
 *    2 eps ||T|| wide, or until no double lies strictly between its ends
 *    (only for T = 0, where the width 0 is never reached). ||T|| is the
 *    larger magnitude of the ends of Gershgorin's interval: at least the
 *    spectral radius, at most the largest row sum of |T|. About
 *    log2(1 / eps) + 1 = 53 counts per eigenvalue.
 *  - pivmin, which replaces a pivot that is exactly zero, is eps^2 ||T||
 *    (at least the smallest normal double), as in the prototype: for a count
 *    any tiny value will do.
 *  - The two counts at the ends of the widened interval must give 0 and n;
 *    otherwise T has non-finite entries or the arithmetic is broken, and the
 *    stage fails (as dstebz's info = 4).
 *
 * The brackets depend on T and i alone, not on the numbers of processes and
 * threads (the property of decision L5): the midpoints follow from the
 * common starting interval by the same operations, and count(x) is a
 * function of x. The indices are split into contiguous blocks over the
 * processes and over the threads of each, and the brackets of all n
 * indices are gathered on every process.
 *
 * Two brackets are identical or disjoint and in order: for i < j,
 * upper_i <= lower_j unless the two brackets are the same. Both indices
 * see the same midpoints as long as they share an interval, and at a
 * midpoint with count c, index i goes up if c <= i, so j > i goes up too;
 * once i goes down and j up, they never meet again. This holds even if the
 * computed count is not monotone in x. The grouping (step S4) relies on it.
 *
 * Grouping (S4), the prototype's find_groups (optimisation.md, B3.5). The
 * indices 0 .. n-1 are split into runs of consecutive indices: a run of one
 * index is a separated eigenvalue, whose vector is computed on its own; a
 * run of two or more is a group, whose vectors are computed together and
 * orthonormalised (steps S5, S6). Two rules (L12):
 *  1. Neighbours i, i+1 are in the same run if their brackets are at most
 *     kGroupGap eps ||T|| apart (lower_{i+1} - upper_i, negative for
 *     identical brackets): such eigenvalues are too close for vectors
 *     computed independently to be orthogonal.
 *  2. A group must be well separated for its block iteration: while a
 *     neighbouring run is closer than kGroupSeparation times the group's
 *     shift distance (max(4 width, 16 eps ||T||), width = upper of its last
 *     index - lower of its first), the group absorbs it, and is looked at
 *     again. Clusters inside clusters thus end up as one group.
 * The prototype applied rule 2 by a loop over a list from which it deleted
 * absorbed runs: O(n^2) when many runs merge. Here it is one pass from left
 * to right with the settled runs on a stack, which does the same merges in
 * the same order (each step looks at the left neighbour first, then the
 * right one), in O(n). All processes have the same brackets (L5), so they
 * get the same runs.
 *
 * OpenMP: as DivideAndConquer (D24): every member is called from one
 * thread, outside parallel regions; the members that compute in parallel
 * open their own regions.
 */
#pragma once

#include "PentadiagonalKernels.hpp"

#include "EigenExa/Types.hpp"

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

    /**
     * Rule 2 of the grouping, in units of the group's shift distance (L12):
     * gives a convergence ratio of at most 1.25e-3 for the group's block
     * iteration, so at most 7 steps.
     */
    static constexpr double kGroupSeparation = 1000.0;

    /// A run of consecutive indices first .. end - 1: a separated eigenvalue (size 1) or a group.
    struct Run
    {
        Index first = 0;
        Index end = 0;

        Index size() const { return end - first; }
    };

    /// The interval in which every bracket starts, and the norm that all thresholds use.
    struct Interval
    {
        double low = 0.0;   ///< Gershgorin's lower end, widened by margin()
        double high = 0.0;  ///< Gershgorin's upper end, widened by margin()
        double norm = 0.0;  ///< ||T||: the larger magnitude of Gershgorin's (unwidened) ends
    };

    /**
     * @brief Gershgorin's interval of T, widened by 2 n eps ||T|| + pivmin on
     *        both sides, and ||T|| (see the file comment). The row sums are
     *        formed in a fixed order, so every process gets the same bits.
     *        For n = 0: all zero.
     */
    static Interval startInterval(const PentadiagonalBand &band);

    /// pivmin of the bisection's counts: eps^2 ||T||, at least the smallest normal double.
    static double bisectionPivmin(double norm);

    /// The width at which a bracket is final: 2 eps ||T||.
    static double bracketWidth(double norm);

    /**
     * @brief The brackets of the eigenvalues first .. last - 1 on this
     *        process, on all its threads (each index on its own; see the
     *        file comment).
     * @param start  startInterval(band).
     * @param lower  lower[i - first]: the lower ends (last - first entries).
     * @param upper  upper[i - first]: the upper ends.
     * @return The number of counts done (the starting interval's two not
     *         included), for the tests and timings.
     */
    static Index bisectRange(const PentadiagonalBand &band, const Interval &start, Index first, Index last,
                             double *lower, double *upper);

    /**
     * @brief The brackets of all n eigenvalues into m_lower and m_upper on
     *        every process, and ||T|| into m_norm. Process k of p does the
     *        indices n k / p .. n (k + 1) / p - 1. Fails (Log::fail) if
     *        ||T|| is not finite or too large for the midpoints (more than
     *        a quarter of the largest double: the pipeline's scaling keeps
     *        it far below), or if the counts at the ends of the starting
     *        interval are not 0 and n. Collective over the grid.
     * @param band  T, the same bits on every process; band.n = n.
     */
    void bisect(const PentadiagonalBand &band);

    /**
     * @brief How far below a group [low, high] its shift is placed (the
     *        prototype's shift_distance): beyond the group's width and
     *        beyond the brackets' uncertainty, max(4 (high - low),
     *        16 eps ||T||).
     */
    static double shiftDistance(double low, double high, double norm);

    /**
     * @brief The runs of the grouping (see the file comment) for the
     *        brackets [lower[i], upper[i]), i = 0 .. n-1, in the order of
     *        bisect's result.
     * @return The runs in ascending order; together they cover 0 .. n-1.
     */
    static std::vector<Run> findGroups(const double *lower, const double *upper, Index n, double norm);

    /// m_runs := findGroups of m_lower, m_upper, m_norm (after bisect). Local: every process gets the same.
    void group();

    const ProcessGrid &m_grid;
    Index m_n = 0;

    /// ||T|| as startInterval() gives it (after bisect).
    double m_norm = 0.0;

    /// The brackets [m_lower[i], m_upper[i]) of all eigenvalues (after bisect; n each, on every process).
    std::vector<double> m_lower;
    std::vector<double> m_upper;

    /// The counts this process did in bisect (bisectRange's result).
    Index m_bisectionCounts = 0;

    /// The runs of all indices (after group; the same on every process).
    std::vector<Run> m_runs;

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
