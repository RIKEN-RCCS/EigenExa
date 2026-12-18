/**
 * @file test_bisect_and_inv_iter.cpp
 * @brief Tests of route P's stage (src/BisectAndInvIter.hpp; optimisation.md,
 *        6.4), part by part as the stage is built: so far the splitting,
 *        the bisection, the grouping, and the vectors of the separated
 *        eigenvalues and of the groups (the block path, 212 bits, the safety
 *        net), distributed over the processes in the order of the
 *        eigenvalues (steps S3 to S10b).
 *
 * The test class derives from BisectAndInvIter: the stage's parts and
 * buffers are its protected members.
 *
 * Matrices: every T of TestBands::all (23 kinds, reduced and direct) for
 * n = 1, 2, 3, 7, 64, 200, with T's own eigenvalues (LAPACK's DSYEVD of the
 * dense T). Every process builds them on a grid of its own (MPI_COMM_SELF),
 * so all processes have the same bits; the stage runs on MPI_COMM_WORLD in
 * both grid orders.
 *
 * Splitting (S5), with tau = eps ||T||, ||T|| = m_norm:
 *  - the blocks cover 0 .. n-1 in order, and a block ends after row i < n-1
 *    exactly where |e_i|, |f_i| and |f_{i-1}| are at most tau (recomputed
 *    here);
 *  - the split copy equals T but for e_i, f_i, f_{i-1} at the cuts, which
 *    are zero, so every block is zero-padded;
 *  - constructed T: the identity and T = 0 (blocks of one row), couplings
 *    of exactly eps ||T|| (cut) and of twice that (no cut), a coupling by f
 *    alone across a zero e (no cut, on both sides).
 *
 * Bisection (S3), per block B of the split T, ||B|| = the block's norm:
 *  1. certified: count(lower_i) <= i < count(upper_i) by the kernel on B,
 *     with the bisection's pivmin;
 *  2. narrow: upper_i - lower_i at most 2 eps ||B|| (or no double strictly
 *     between the ends), and lower_i < upper_i;
 *  3. in order within the block: brackets identical or disjoint,
 *     upper_{i-1} <= lower_i;
 *  4. close to B's exact eigenvalue: the bracket widened by delta on both
 *     sides is certified by counts in double-double (exact for a matrix
 *     within about u_dd ||B|| of B, u_dd = 2^-106), for some delta of 0,
 *     1/8, 1/4, 1/2, 1, 2 eps ||B||; at most 2 eps ||B||;
 *  5. LAPACK's eigenvalues of the unsplit T (DSYEVD), ascending, against
 *     the brackets of all blocks in the order of their midpoints: each
 *     within 64 eps ||T|| of its bracket. A loose check: DSYEVD is less
 *     accurate than the bisection (21 eps ||T|| at n = 200), and the
 *     splitting changes T by about 2 eps ||T||;
 *  6. the same bits as the brackets of all positions computed on this
 *     process alone with one thread (bisectRange): the brackets do not
 *     depend on the numbers of processes and threads (L5);
 *  7. the same bits as bisecting every index on its own (bracketAlone, the
 *     bisection of S3 to S11): the bisection tree (S12a) changes the counts,
 *     not the brackets. The counts per eigenvalue are printed. Since S12b
 *     most counts are made kCountBatch at a time (countBatch, tested
 *     against count in test_pentadiagonal_kernels), the rest one by one:
 *     the share is printed, and some must have been batched.
 *
 * Grouping (S4, S5: rule 1 alone), on the brackets of every T above, on
 * constructed brackets (no group; one tight group; the glued case, a group
 * with a single next to it at the distance of its own width; nested
 * clusters; a chain of neighbours each 60 eps apart; all identical, T = 0;
 * n = 0 and 1) with the expected run sizes, and on 2000 sets of random
 * brackets (n up to 60, gaps of random scale from 1e-17 to 1, some brackets
 * identical, widths up to 4 eps): the runs cover the block in order, and
 * neighbours i, i+1 are in the same run exactly when their brackets are at
 * most kGroupGap eps ||B|| apart.
 *
 * The vectors (S6, S8, S9, S10a), on the same T and grids: vectors() into an
 * element-cyclic Z on the grid (filled with NaN before), gathered whole on
 * every process, twice: the paths free (S9) and all groups in 212 bits (S8);
 * measured against the unsplit T as the stage test of the eigensolvers
 * measures them (test_band_eigensolver, A0.1f), over the separated
 * eigenvalues, over the vectors of the block path and over all vectors (the
 * sub-groups of the safety net found are listed):
 *  - every entry of Z set and finite, every eigenvalue finite (the maxima
 *    below would pass over a NaN);
 *  - worst residual max ||T z_j - w_j z_j||_2 / ||T||_F at most 8e-15, worst
 *    pair max |z_i^T z_j - delta_ij| at most 5e-14 (A0.1f's tolerances),
 *    with the sums in double-double (measure(): in double precision a dot
 *    product of length 200 is itself off by up to about 1e-15);
 *  - eigenvalues: in the order of ascendingOrder(), each within
 *    max(2 n, 32) eps max |lambda| of DSYEVD's eigenvalue of the same rank;
 *  - every vector computed once (the statistics, summed over the processes)
 *    and reached its residual (kRayleighResidual ||B|| in double-double; for
 *    the groups max(kStopAngle d, 2^-205 ||B||) in quad-double);
 *  - w ascending with the column, equal eigenvalues in the order of their
 *    positions (S10b: the D&C's order); the T whose columns were moved into
 *    it are listed, and the moves must have run over more than one round
 *    somewhere (deflating and reduced rank 1 move most of their columns);
 *  - assign() (Q31, checkAssignment): every item and every process served,
 *    a process's share of a round bounded, the rounds balanced up to the
 *    largest item;
 *  - the memo of counts (S12c; all groups in 212 bits, rank 0): every
 *    position of a group isolated with one memo for all positions in order
 *    and with a fresh memo gives the same bits, and the counts made plus
 *    those taken from the memo are the same both ways (a fresh memo serves
 *    points that one isolation reaches twice); the share taken from the
 *    shared memo is printed, and some must have been;
 *  - the same bits, Z and w, as the stage on one process (MPI_COMM_SELF)
 *    with one thread (L10), and the same digests (Digest::ofDistributedMatrix
 *    of Z on the grid, Digest::ofDoubles of w). Rank 0 prints a digest of
 *    those of the direct T (paths free, both grid orders), the same for
 *    every grid and number of threads of a build (the reduced T depend on
 *    the reduction's number of threads).
 * With the argument "--adversarial" (CTest bisect_and_inv_iter.adversarial,
 * one process): instead of all the above, the whole adversarial matrices of
 * B3.7 1e, sawtooth 30 x 8 (n = 481) and dimerised 24 peaks (n = 1073),
 * grid order C, all checks but the run on one process with one thread:
 * their clusters below quad-double's grouping gap go to the safety net, the
 * dimerised one's only after absorbing neighbours for its margin (Q24 (a));
 * the sub-groups found are printed. (Their isolation counts in quad-double far
 * below 2^-88 ||B||: minutes, not seconds.)
 * At n = 200 (grid order C) the D&C runs on the same T (on one process),
 * measured the same way over all its vectors, for the table of rank 0; the
 * work of the 212-bit path per vector is summed over all T and printed.
 *
 * Rank 0 prints the worst values, the counts per eigenvalue, the blocks and
 * groups of the T at n = 200, the rounds of the exchange, and the measures
 * of the separated eigenvalues against the D&C's at n = 200. Returns 0 if
 * all checks pass.
 */
#include "Checks.hpp"
#include "Digest.hpp"
#include "DivideAndConquer.hpp"
#include "DoubleDouble.hpp"
#include "BisectAndInvIter.hpp"
#include "Math.hpp"
#include "PentadiagonalKernels.hpp"
#include "ProcessGrid.hpp"
#include "TestBands.hpp"
#include "TestMatrix.hpp"
#include "Verification.hpp"

#include "EigenExa/LocalLayout.hpp"

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <map>
#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// The tests of BisectAndInvIter; one object per run of the stage.
class BisectAndInvIterTest : public BisectAndInvIter
{
private:
    using Band = TestBands::Band;

    /// The widenings of check 4, in units of eps ||T||; the last is the bound.
    static constexpr double kWidenings[] = {0.0, 0.125, 0.25, 0.5, 1.0, 2.0};

    /// The bound of check 5, in units of eps ||T||.
    static constexpr double kLapack = 64.0;

    /// The tolerances of the stage test for the worst residual and the worst pair (A0.1f).
    static constexpr double kWorstResidualTolerance = 8e-15;
    static constexpr double kWorstPairTolerance = 5e-14;

    /// The worst values over all T of one way of computing the groups (S8, S9).
    struct Paths
    {
        double residual = 0.0;       ///< worst residual over all vectors
        double pair = 0.0;           ///< worst pair over all vectors
        double residualBlock = 0.0;  ///< the same over the vectors of the block path
        double pairBlock = 0.0;
        double eigenvalue = 0.0;     ///< worst eigenvalue error, in units of max(2 n, 32) eps
        GroupStatistics groups;      ///< the work of the paths, all T
    };

    /// The worst values over all matrices and grids, for the summary.
    struct Worst
    {
        double width = 0.0;        ///< widest bracket, in units of eps ||T||
        double exact = 0.0;        ///< widening needed for the double-double counts (check 4), in eps ||T||
        double lapack = 0.0;       ///< farthest LAPACK eigenvalue outside its bracket, in units of eps ||T||
        double countsPerEigenvalue = 0.0;
        Index counts = 0;          ///< counts of all cases (all processes)
        Index batched = 0;         ///< of them, made kCountBatch at a time
        Index eigenvalues = 0;     ///< eigenvalues of all cases
        int cases = 0;
        // S6
        double residual = 0.0;     ///< worst residual of a separated eigenvalue's vector (A0.1f's measure)
        double pair = 0.0;         ///< worst pair among them
        double ddResidual = 0.0;   ///< worst residual in double-double before rounding, in units of ||B||
        Index vectors = 0;
        Index steps = 0;           ///< solves in double-double, all vectors
        int mostSteps = 0;
        // S10a
        Index rounds = 0;          ///< the most rounds of the exchange
        Index largestRound = 0;    ///< the most vectors one process computed in one round
        // S10b
        Index orderRounds = 0;     ///< the most rounds of the moves into the order of the eigenvalues
        // S12c
        Index isolationCounts = 0; ///< counts of the isolations, made or taken from a memo (rank 0)
        Index sharedCounts = 0;    ///< of them, taken from the memo when one memo serves all positions in order
        // S8, S9
        Paths free;                ///< the paths chosen by the stage
        Paths all212;              ///< all groups in 212 bits
    };

    /// The measures of one T at n = 200 against the D&C's, for the summary.
    struct Accuracy
    {
        Index singles = 0;
        double residual = 0.0;     ///< separated eigenvalues
        double pair = 0.0;
        Index grouped = 0;         ///< vectors in 212 bits (paths free)
        Index block = 0;           ///< vectors on the block path
        double residualAll = 0.0;  ///< all vectors (paths free)
        double pairAll = 0.0;
        double pair212 = 0.0;      ///< all vectors, all groups in 212 bits
        double residualDC = 0.0;
        double pairDC = 0.0;
    };

    /// The groups of one T (S4), for the summary.
    struct Groups
    {
        Index blocks = 0;   ///< blocks of the splitting
        Index groups = 0;   ///< runs of two or more
        Index grouped = 0;  ///< indices in groups
        Index largest = 0;  ///< size of the largest group
    };

    static Worst m_worst;
    static int m_rank;

    /// The groups of every T at n = 200 (grid order C), by name, and the names in order.
    static std::map<std::string, Groups> m_groups;
    static std::vector<std::string> m_names;
    static int m_groupingCases;
    static std::map<std::string, Accuracy> m_accuracy;
    static std::vector<std::string> m_nets;
    /// The T whose columns were moved into the order of the eigenvalues (S10b), grid order C, paths free.
    static std::vector<std::string> m_moved;
    /// The digests of Z and w of the direct T, paths free, both grid orders (S10b): the same on every grid.
    static std::uint64_t m_digest;
    static bool m_adversarial;  ///< "--adversarial": the whole adversarial matrices only

    static std::string format(const char *pattern, double value)
    {
        char text[96];
        std::snprintf(text, sizeof(text), pattern, value);
        return text;
    }

    /// The eigenvalues of the dense T, for the matrices whose reference eigenvalues are those of A.
    static Band withOwnEigenvalues(Band band)
    {
        band.lambda = TestBands::eigenvalues(band);
        return band;
    }

public:
    BisectAndInvIterTest(const ProcessGrid &grid, Index n) :
        BisectAndInvIter(grid, n, false)
    {
        // nop.
    }

    // ---- S5. Splitting ---------------------------------------------------------------

    /// The checks of the splitting (see the file comment) on the stage's blocks and split copy of @p band.
    static void checkSplit(const BisectAndInvIterTest &stage, const PentadiagonalBand &band, const std::string &where)
    {
        const Index n = band.n;
        const double tau = kEps * stage.m_norm;
        Checks::check(stage.m_norm == startInterval(band).norm, where + ": ||T|| differs from startInterval's");
        Index next = 0;
        bool covering = true;
        for (const Block &block : stage.m_blocks)
        {
            covering = covering && block.first == next && block.end > block.first;
            next = block.end;
        }
        Checks::check(covering && next == n, where + ": the blocks do not cover 0 .. n-1 in order");
        if (!(covering && next == n))
        {
            return;
        }
        std::vector<bool> cut(static_cast<std::size_t>(std::max<Index>(n, 1)), false);  // a block ends after row i
        for (const Block &block : stage.m_blocks)
        {
            cut[static_cast<std::size_t>(block.end - 1)] = true;
        }
        int wrong = 0, altered = 0;
        for (Index i = 0; i < n; ++i)
        {
            const auto k = static_cast<std::size_t>(i);
            if (i + 1 < n)
            {
                const bool small = std::fabs(band.e[i]) <= tau && std::fabs(band.f[i]) <= tau &&
                                   (i == 0 || std::fabs(band.f[i - 1]) <= tau);
                if (small != cut[k])
                {
                    ++wrong;
                }
            }
            // The copy: e_i, f_i zero after a cut, and f_i zero before one (as f_{i-1} of the next row's cut).
            const bool cutAfter = cut[k];
            const bool cutBehind = i + 1 < n && cut[k + 1] && i + 1 < n - 1;
            const double e = cutAfter ? 0.0 : band.e[i];
            const double f = (cutAfter || cutBehind) ? 0.0 : band.f[i];
            if (!Checks::sameBits(stage.m_d[k], band.d[i]) || !Checks::sameBits(stage.m_e[k], e) ||
                !Checks::sameBits(stage.m_f[k], f))
            {
                ++altered;
            }
        }
        Checks::check(wrong == 0, where + ": " + std::to_string(wrong) + " cuts where the couplings are not small, "
                      "or the reverse");
        Checks::check(altered == 0, where + ": the split copy differs from T in " + std::to_string(altered) + " rows");
    }

    /// One constructed T (rows of d, e, f; zero-padded): split gives blocks of the sizes @p expected.
    static void checkSplitCase(const std::string &name, const std::vector<double> &d, const std::vector<double> &e,
                               const std::vector<double> &f, const std::string &expected)
    {
        const ProcessGrid alone(MPI_COMM_SELF, GridOrder::ColumnMajor);
        const Index n = static_cast<Index>(d.size());
        BisectAndInvIterTest stage(alone, n);
        const PentadiagonalBand band{n, d.data(), e.data(), f.data()};
        stage.split(band);
        std::string sizes;
        for (const Block &block : stage.m_blocks)
        {
            sizes += (sizes.empty() ? "" : " ") + std::to_string(block.size());
        }
        Checks::check(sizes == expected, "splitting, " + name + ": blocks " + sizes + " instead of " + expected);
        checkSplit(stage, band, "splitting, " + name);
    }

    static void checkSplitCases()
    {
        const double e = kEps;
        checkSplitCase("identity", {1, 1, 1, 1, 1}, {0, 0, 0, 0, 0}, {0, 0, 0, 0, 0}, "1 1 1 1 1");
        checkSplitCase("T = 0", {0, 0, 0}, {0, 0, 0}, {0, 0, 0}, "1 1 1");
        // ||T|| = 1.5 + eps: a coupling of eps is at most eps ||T||, one of 2 eps is not.
        checkSplitCase("coupling eps", {1, 1, 1, 1}, {0.5, e, 0.5, 0}, {0, 0, 0, 0}, "2 2");
        checkSplitCase("coupling 2 eps", {1, 1, 1, 1}, {0.5, 2 * e, 0.5, 0}, {0, 0, 0, 0}, "4");
        // e_1 = 0, but f_0 = T(0, 2) and f_1 = T(1, 3) couple across the cut after row 1.
        checkSplitCase("f on the left", {1, 1, 1, 1}, {0.5, 0, 0.5, 0}, {0.25, 0, 0, 0}, "4");
        checkSplitCase("f on the right", {1, 1, 1, 1}, {0.5, 0, 0.5, 0}, {0, 0.25, 0, 0}, "4");
        checkSplitCase("no f", {1, 1, 1, 1}, {0.5, 0, 0.5, 0}, {0, 0, 0, 0}, "2 2");
        checkSplitCase("n = 1", {3}, {0}, {0}, "1");
        checkSplitCase("n = 0", {}, {}, {}, "");
    }

    // ---- S3. Bisection, and S4, S5 on its brackets -----------------------------------------

    /// The splitting, the checks 1 to 6 of the bisection for one T on @p grid, then the grouping on its brackets.
    /**
     * The bracket of eigenvalue @p i of the band @p band (starting interval
     * @p start), by bisecting it alone: the definition of the brackets (S3)
     * that the bisection tree of S12a reproduces.
     */
    static void bracketAlone(const PentadiagonalBand &band, const Interval &start, Index i, double &lower,
                             double &upper)
    {
        const double pivmin = countPivmin(kEps, start.norm);
        const double width = bracketWidth(start.norm);
        // Invariant: count(low) <= i < count(high).
        double low = start.low;
        double high = start.high;
        while (high - low > width)
        {
            const double middle = low + 0.5 * (high - low);
            if (!(low < middle && middle < high))
            {
                break;  // no double between low and high (B = 0)
            }
            if (PentadiagonalKernels::count<double>(band, middle, pivmin) <= i)
            {
                low = middle;
            }
            else
            {
                high = middle;
            }
        }
        lower = low;
        upper = high;
    }

    static void checkBand(const ProcessGrid &grid, const Band &band, const std::string &where)
    {
        const Index n = band.n;
        const PentadiagonalBand view = band.view();
        BisectAndInvIterTest stage(grid, n);
        stage.bisect(view);
        checkSplit(stage, view, where);
        const std::vector<double> &lower = stage.m_lower;
        const std::vector<double> &upper = stage.m_upper;
        const double norm = stage.m_norm;
        Checks::check(static_cast<Index>(lower.size()) == n && static_cast<Index>(upper.size()) == n,
                      where + ": brackets of the wrong size");
        if (static_cast<Index>(lower.size()) != n || static_cast<Index>(upper.size()) != n)
        {
            return;
        }

        // 6. The same bits as on this process alone, with one thread.
        std::vector<double> lowerAlone(static_cast<std::size_t>(n));
        std::vector<double> upperAlone(static_cast<std::size_t>(n));
        const int threads = omp_get_max_threads();
        omp_set_num_threads(1);
        stage.bisectRange(0, n, lowerAlone.data(), upperAlone.data());
        omp_set_num_threads(threads);
        Checks::check(Checks::sameBits(lower, lowerAlone) && Checks::sameBits(upper, upperAlone),
                      where + ": brackets differ from those on one process with one thread");

        // 7. The same bits as bisecting every index on its own.
        std::vector<double> lowerEach(static_cast<std::size_t>(n));
        std::vector<double> upperEach(static_cast<std::size_t>(n));
        for (const Block &block : stage.m_blocks)
        {
            for (Index p = block.first; p < block.end; ++p)
            {
                bracketAlone(stage.blockBand(block), block.start, p - block.first,
                             lowerEach[static_cast<std::size_t>(p)], upperEach[static_cast<std::size_t>(p)]);
            }
        }
        Checks::check(Checks::sameBits(lower, lowerEach) && Checks::sameBits(upper, upperEach),
                      where + ": the bisection tree's brackets differ from bisecting each index on its own");

        int uncertified = 0, wide = 0, disordered = 0, inexact = 0;
        for (const Block &block : stage.m_blocks)
        {
            const PentadiagonalBand blockView = stage.blockBand(block);
            const double blockNorm = block.start.norm;
            const double pivmin = countPivmin(kEps, blockNorm);
            const double unit = kEps * blockNorm;  // eps ||B||
            const DoubleDouble pivminDD(std::max(0x1p-106 * blockNorm, std::numeric_limits<double>::min()));
            for (Index p = block.first; p < block.end; ++p)
            {
                const Index i = p - block.first;  // the index in the block
                const double low = lower[static_cast<std::size_t>(p)];
                const double high = upper[static_cast<std::size_t>(p)];
                // 1. Certified.
                if (!(PentadiagonalKernels::count<double>(blockView, low, pivmin) <= i &&
                      i < PentadiagonalKernels::count<double>(blockView, high, pivmin)))
                {
                    ++uncertified;
                }
                // 2. Narrow.
                const bool adjacent = std::nextafter(low, high) == high;
                if (!(low < high) || !(high - low <= bracketWidth(blockNorm) || adjacent))
                {
                    ++wide;
                }
                if (unit > 0.0)
                {
                    m_worst.width = std::max(m_worst.width, (high - low) / unit);
                }
                // 3. In order within the block.
                if (p > block.first)
                {
                    const double previousLow = lower[static_cast<std::size_t>(p - 1)];
                    const double previousHigh = upper[static_cast<std::size_t>(p - 1)];
                    const bool same = previousLow == low && previousHigh == high;
                    if (!same && !(previousHigh <= low))
                    {
                        ++disordered;
                    }
                }
                // 4. Close to B's exact eigenvalue (B = 0: its eigenvalues are 0, check 5 is exact).
                if (unit > 0.0)
                {
                    double widening = -1.0;
                    for (const double c : kWidenings)
                    {
                        const DoubleDouble delta(c * unit);
                        if (PentadiagonalKernels::count<DoubleDouble>(blockView, DoubleDouble(low) - delta, pivminDD) <=
                                i &&
                            i < PentadiagonalKernels::count<DoubleDouble>(blockView, DoubleDouble(high) + delta,
                                                                          pivminDD))
                        {
                            widening = c;
                            break;
                        }
                    }
                    if (widening < 0.0)
                    {
                        ++inexact;
                    }
                    m_worst.exact = std::max(m_worst.exact, widening < 0.0 ? HUGE_VAL : widening);
                }
            }
        }

        // 5. LAPACK's eigenvalues of T against the brackets in the order of their midpoints.
        std::vector<Index> order(static_cast<std::size_t>(n));
        for (Index p = 0; p < n; ++p)
        {
            order[static_cast<std::size_t>(p)] = p;
        }
        const auto middle = [&](Index p) {
            return lower[static_cast<std::size_t>(p)] +
                   0.5 * (upper[static_cast<std::size_t>(p)] - lower[static_cast<std::size_t>(p)]);
        };
        std::stable_sort(order.begin(), order.end(), [&](Index p, Index q) { return middle(p) < middle(q); });
        const double unit = kEps * norm;  // eps ||T||
        int outside = 0;
        for (Index k = 0; k < n; ++k)
        {
            const auto p = static_cast<std::size_t>(order[static_cast<std::size_t>(k)]);
            const double lambda = band.lambda[static_cast<std::size_t>(k)];
            const double distance = std::max({lower[p] - lambda, lambda - upper[p], 0.0});
            const double relative = unit > 0.0 ? distance / unit : (distance > 0.0 ? HUGE_VAL : 0.0);
            m_worst.lapack = std::max(m_worst.lapack, relative);
            if (!(relative <= kLapack))
            {
                ++outside;
            }
        }
        const std::string of = " of " + std::to_string(n);
        Checks::check(uncertified == 0, where + ": " + std::to_string(uncertified) + of + " brackets not certified");
        Checks::check(wide == 0, where + ": " + std::to_string(wide) + of + " brackets wider than 2 eps ||B||");
        Checks::check(disordered == 0, where + ": " + std::to_string(disordered) + of + " brackets out of order");
        Checks::check(inexact == 0, where + ": " + std::to_string(inexact) + of +
                      " brackets farther than 2 eps ||B|| from B's eigenvalues (double-double counts)");
        Checks::check(outside == 0, where + ": " + std::to_string(outside) + of +
                      " LAPACK eigenvalues farther than 64 eps ||T|| from their brackets");

        // The counts of all processes.
        Index counts = stage.m_bisectionCounts.counts;
        Index batched = stage.m_bisectionCounts.batched;
        MPI_Allreduce(MPI_IN_PLACE, &counts, 1, MPI_INT64_T, MPI_SUM, grid.comm());
        MPI_Allreduce(MPI_IN_PLACE, &batched, 1, MPI_INT64_T, MPI_SUM, grid.comm());
        m_worst.counts += counts;
        m_worst.batched += batched;
        m_worst.eigenvalues += n;
        if (n > 0)
        {
            m_worst.countsPerEigenvalue =
                std::max(m_worst.countsPerEigenvalue, static_cast<double>(counts) / static_cast<double>(n));
        }
        ++m_worst.cases;

        // The grouping on these brackets, block by block.
        stage.group();
        checkStageRuns(stage, where);
        if (n == 200 && grid.order() == GridOrder::ColumnMajor)
        {
            Groups groups;
            groups.blocks = static_cast<Index>(stage.m_blocks.size());
            for (const Run &run : stage.m_runs)
            {
                if (run.size() > 1)
                {
                    ++groups.groups;
                    groups.grouped += run.size();
                    groups.largest = std::max(groups.largest, run.size());
                }
            }
            if (m_groups.count(band.name) == 0)
            {
                m_names.push_back(band.name);
            }
            m_groups[band.name] = groups;
        }

        checkVectorsBothWays(grid, stage, band, where);
    }

    // ---- S6. Separated eigenvalues ------------------------------------------------------------

    /// ||T||_F of the band.
    static double frobeniusNorm(const PentadiagonalBand &band)
    {
        double squares = 0.0;
        for (Index r = 0; r < band.n; ++r)
        {
            squares += band.d[r] * band.d[r] + 2.0 * (band.e[r] * band.e[r] + band.f[r] * band.f[r]);
        }
        return std::sqrt(squares);
    }

    /**
     * The worst residual max ||T z_j - w_j z_j||_2 / ||T||_F and the worst pair
     * max |z_i^T z_j - delta_ij| over the columns j in @p columns of @p z
     * (n rows, leading dimension @p ldz): A0.1f's measures, but with T z_j,
     * the residuals and the dot products accumulated in double-double, so
     * that they measure the vectors and not the rounding of the measurement
     * (a dot product of length 200 in double precision is off by up to about
     * 1e-15 itself).
     */
    static void measure(const PentadiagonalBand &view, const double *z, Index ldz, const double *w,
                        const std::vector<Index> &columns, double &residual, double &pair)
    {
        const Index n = view.n;
        const double normF = frobeniusNorm(view);
        residual = 0.0;
        pair = 0.0;
        std::vector<DoubleDouble> x(static_cast<std::size_t>(n)), y(static_cast<std::size_t>(n));
        for (const Index j : columns)
        {
            const double *zj = &z[j * ldz];
            for (Index r = 0; r < n; ++r)
            {
                x[static_cast<std::size_t>(r)] = DoubleDouble(zj[r]);
            }
            PentadiagonalKernels::apply<DoubleDouble>(view, x.data(), y.data());
            DoubleDouble squares(0.0);
            for (Index r = 0; r < n; ++r)
            {
                const auto k = static_cast<std::size_t>(r);
                const DoubleDouble value = y[k] - DoubleDouble(w[j]) * x[k];
                squares += value * value;
            }
            const double length = DoubleDouble::sqrt(squares).toDouble();
            residual = std::max(residual, normF > 0.0 ? length / normF : length);
        }
        for (std::size_t a = 0; a < columns.size(); ++a)
        {
            const double *za = &z[columns[a] * ldz];
            for (std::size_t b = a; b < columns.size(); ++b)
            {
                const double *zb = &z[columns[b] * ldz];
                DoubleDouble dot(0.0);
                for (Index r = 0; r < n; ++r)
                {
                    dot += DoubleDouble::twoProduct(za[r], zb[r]);
                }
                if (a == b)
                {
                    dot -= DoubleDouble(1.0);
                }
                pair = std::max(pair, std::fabs(dot.toDouble()));
            }
        }
    }

    /// The D&C's worst residual and worst pair on @p band (all its vectors), on one process, by measure().
    static void measureDivideAndConquer(const Band &band, double &residual, double &pair)
    {
        const ProcessGrid alone(MPI_COMM_SELF, GridOrder::ColumnMajor);
        const Index n = band.n;
        const LocalLayout layout(n, 1, 1, 0, 0, TestBands::kBackTransformBlockSize);
        const Index ld = layout.ld();
        const Index lde = Math::roundUp(n, 4);
        std::vector<double> w = band.d;
        std::vector<double> e = band.subdiagonals(lde);
        std::vector<double> z(static_cast<std::size_t>(ld * layout.colCapacity()), 0.0);
        DivideAndConquer divideAndConquer(alone, n, ld, false);
        divideAndConquer.solve(w.data(), e.data(), lde, z.data());
        std::vector<Index> all(static_cast<std::size_t>(n));
        for (Index j = 0; j < n; ++j)
        {
            all[static_cast<std::size_t>(j)] = j;
        }
        measure(band.view(), z.data(), ld, w.data(), all, residual, pair);
    }

    /// The vectors of a run of the stage (S10a), gathered on every process.
    struct Gathered
    {
        std::vector<double> z;  ///< Z whole: n x n, column j of Z at j n
        std::vector<double> w;  ///< the eigenvalue of column j of Z
        Statistics statistics;
        std::uint64_t digestZ = 0;  ///< Digest::ofDistributedMatrix of Z on the grid
        std::uint64_t digestW = 0;  ///< Digest::ofDoubles of w
    };

    /**
     * stage.vectors() on its grid (after group), the paths free (@p blockPath)
     * or all groups in 212 bits, into an element-cyclic Z filled with NaN
     * before, then gathered whole on every process.
     */
    static Gathered solveVectors(const ProcessGrid &grid, BisectAndInvIterTest &stage, bool blockPath)
    {
        const Index n = stage.m_n;
        const LocalLayout layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(),
                                 TestBands::kBackTransformBlockSize);
        std::vector<double> local(static_cast<std::size_t>(layout.localSize()),
                                  std::numeric_limits<double>::quiet_NaN());
        stage.m_blockPath = blockPath;
        Gathered result;
        result.statistics = stage.vectors(local.data(), layout.ld());
        stage.m_blockPath = true;
        result.digestZ = Digest::ofDistributedMatrix(local.data(), layout.ld(), layout, grid.comm());
        // Every entry from its one process; a NaN left in Z stays NaN in the sum.
        result.z.assign(static_cast<std::size_t>(n * n), 0.0);
        for (Index c = 0; c < layout.localCols(); ++c)
        {
            for (Index r = 0; r < layout.localRows(); ++r)
            {
                result.z[static_cast<std::size_t>(layout.globalRow(r) + layout.globalCol(c) * n)] =
                    local[static_cast<std::size_t>(r + c * layout.ld())];
            }
        }
        MPI_Allreduce(MPI_IN_PLACE, result.z.data(), static_cast<int>(n * n), MPI_DOUBLE, MPI_SUM, grid.comm());
        result.w.assign(static_cast<std::size_t>(n), 0.0);
        for (Index p = 0; p < n; ++p)
        {
            result.w[static_cast<std::size_t>(stage.m_column[static_cast<std::size_t>(p)])] =
                stage.m_w[static_cast<std::size_t>(p)];
        }
        result.digestW = Digest::ofDoubles(result.w.data(), n);
        return result;
    }

    /**
     * The checks of S6, S8, S9 and S10a (see the file comment) after
     * stage.group(): the paths free (@p blockPath) or all groups in 212 bits.
     */
    static void checkVectors(const ProcessGrid &grid, BisectAndInvIterTest &stage, const Band &band,
                             const std::string &where, bool blockPath, Accuracy &accuracy)
    {
        const Index n = band.n;
        const PentadiagonalBand view = band.view();
        const Gathered result = solveVectors(grid, stage, blockPath);
        const Statistics &statistics = result.statistics;
        const GroupStatistics &groups = statistics.groups;
        const std::vector<double> &z = result.z;
        const std::vector<double> &w = result.w;
        bool finite = true;
        for (const double value : z)
        {
            finite = finite && std::isfinite(value);
        }
        Checks::check(finite, where + ": entries of Z not set or not finite");
        Checks::check(std::all_of(w.begin(), w.end(), [](double value) { return std::isfinite(value); }),
                      where + ": eigenvalues not finite");

        // The columns of the separated eigenvalues, of the block path, and all.
        std::vector<Index> singles, blockColumns, all;
        for (const Run &run : stage.m_runs)
        {
            for (Index p = run.first; p < run.end; ++p)
            {
                const Index column = stage.m_column[static_cast<std::size_t>(p)];
                if (run.size() == 1)
                {
                    singles.push_back(column);
                }
                else if (blockPath && stage.takesBlockPath(run))
                {
                    blockColumns.push_back(column);
                }
            }
        }
        for (Index j = 0; j < n; ++j)
        {
            all.push_back(j);
        }

        // Residuals and pairs, against the unsplit T.
        double residual = 0.0, pair = 0.0, residualAll = 0.0, pairAll = 0.0, residualBlock = 0.0, pairBlock = 0.0;
        measure(view, z.data(), n, w.data(), singles, residual, pair);
        measure(view, z.data(), n, w.data(), all, residualAll, pairAll);
        measure(view, z.data(), n, w.data(), blockColumns, residualBlock, pairBlock);
        Checks::check(residual <= kWorstResidualTolerance,
                      where + format(": worst residual of the separated eigenvalues %.2e", residual));
        Checks::check(pair <= kWorstPairTolerance,
                      where + format(": worst pair of the separated eigenvalues %.2e", pair));
        Checks::check(residualAll <= kWorstResidualTolerance,
                      where + format(": worst residual of all vectors %.2e", residualAll));
        Checks::check(pairAll <= kWorstPairTolerance, where + format(": worst pair of all vectors %.2e", pairAll));

        // Every vector computed once, and converged.
        const auto singleCount = static_cast<Index>(singles.size());
        Checks::check(statistics.separated.vectors == singleCount, where + ": separated vectors missing");
        Checks::check(groups.vectors + groups.netVectors + groups.blockVectors == n - singleCount &&
                          groups.blockVectors == static_cast<Index>(blockColumns.size()),
                      where + ": vectors of the groups missing");
        Checks::check(statistics.separated.unconverged == 0,
                      where + ": " + std::to_string(statistics.separated.unconverged) +
                          " separated vectors did not reach the residual in double-double");
        Checks::check(groups.unconverged == 0, where + ": " + std::to_string(groups.unconverged) +
                                                   " vectors in 212 bits did not reach their residual");

        // The memo of counts (S12c): every position of a group isolated with one memo for all, in order, and with a
        // fresh one: the same bits. Rank 0, all groups in 212 bits, not for the adversarial matrices (their time).
        if (!blockPath && !m_adversarial && grid.rank() == 0)
        {
            CountMemo shared;
            GroupStatistics withShared, alone;
            int differ = 0;
            for (const Run &run : stage.m_runs)
            {
                for (Index p = run.first; run.size() > 1 && p < run.end; ++p)
                {
                    CountMemo fresh;
                    const Isolation a = stage.isolate(p, shared, withShared);
                    const Isolation b = stage.isolate(p, fresh, alone);
                    const bool same = Checks::sameBits(a.lo.x, b.lo.x, 4) && Checks::sameBits(a.hi.x, b.hi.x, 4) &&
                                      Checks::sameBits(a.distance, b.distance) && a.isolated == b.isolated;
                    differ += same ? 0 : 1;
                }
            }
            Checks::check(differ == 0, where + ": " + std::to_string(differ) +
                                           " isolations differ with a shared memo of counts from a fresh one");
            Checks::check(withShared.countsDD + withShared.countsQD + withShared.countsShared ==
                              alone.countsDD + alone.countsQD + alone.countsShared,
                          where + ": the isolations with a shared memo made other counts than with fresh ones");
            m_worst.isolationCounts += alone.countsDD + alone.countsQD + alone.countsShared;
            m_worst.sharedCounts += withShared.countsShared;
        }

        // The order (S10b): w ascends with the column, equal eigenvalues in the order of their positions.
        std::vector<Index> positionOf(static_cast<std::size_t>(n));
        for (Index p = 0; p < n; ++p)
        {
            positionOf[static_cast<std::size_t>(stage.m_column[static_cast<std::size_t>(p)])] = p;
        }
        int disordered = 0;
        for (Index j = 1; j < n; ++j)
        {
            const auto k = static_cast<std::size_t>(j);
            if (!(w[k - 1] < w[k] || (w[k - 1] == w[k] && positionOf[k - 1] < positionOf[k])))
            {
                ++disordered;
            }
        }
        Checks::check(disordered == 0, where + ": " + std::to_string(disordered) + " columns out of order");

        // Eigenvalues: in the order of ascendingOrder(), against DSYEVD's of the same rank.
        const std::vector<Index> order = ascendingOrder(stage.m_w);
        double largest = 0.0;
        for (const double lambda : band.lambda)
        {
            largest = std::max(largest, std::fabs(lambda));
        }
        const double unit = static_cast<double>(std::max<Index>(2 * n, 32)) * kEps * (largest > 0.0 ? largest : 1.0);
        double eigenvalue = 0.0;
        for (Index k = 0; k < n; ++k)
        {
            const auto p = static_cast<std::size_t>(order[static_cast<std::size_t>(k)]);
            eigenvalue =
                std::max(eigenvalue, std::fabs(stage.m_w[p] - band.lambda[static_cast<std::size_t>(k)]) / unit);
        }
        Checks::check(eigenvalue <= 1.0, where + format(": eigenvalue error %.2f times the tolerance", eigenvalue));

        // The same bits as on one process with one thread (not for the adversarial matrices: their time).
        if (!m_adversarial)
        {
            const ProcessGrid alone(MPI_COMM_SELF, GridOrder::ColumnMajor);
            BisectAndInvIterTest single(alone, n);
            single.bisect(view);
            single.group();
            const int threads = omp_get_max_threads();
            omp_set_num_threads(1);
            const Gathered reference = solveVectors(alone, single, blockPath);
            omp_set_num_threads(threads);
            Checks::check(Checks::sameBits(w, reference.w) && Checks::sameBits(z, reference.z),
                          where + ": eigenvalues or vectors differ from those on one process with one thread");
            Checks::check(result.digestZ == reference.digestZ && result.digestW == reference.digestW,
                          where + ": digests differ from those on one process with one thread");
        }

        // The summary.
        if (blockPath)
        {
            m_worst.residual = std::max(m_worst.residual, residual);
            m_worst.pair = std::max(m_worst.pair, pair);
            m_worst.ddResidual = std::max(m_worst.ddResidual, statistics.separated.worstResidual);
            m_worst.vectors += statistics.separated.vectors;
            m_worst.steps += statistics.separated.steps;
            m_worst.mostSteps = std::max(m_worst.mostSteps, statistics.separated.mostSteps);
            m_worst.rounds = std::max(m_worst.rounds, statistics.rounds);
            m_worst.largestRound = std::max(m_worst.largestRound, statistics.largestRound);
            m_worst.orderRounds = std::max(m_worst.orderRounds, statistics.orderRounds);
            if (!band.name.starts_with("reduced"))
            {
                for (const std::uint64_t digest : {result.digestZ, result.digestW})
                {
                    m_digest = Digest::ofBytes(reinterpret_cast<const unsigned char *>(&digest), sizeof(digest),
                                               m_digest);
                }
            }
        }
        if (statistics.moved > 0 && blockPath && grid.order() == GridOrder::ColumnMajor)
        {
            m_moved.push_back(band.name + " (n = " + std::to_string(n) + "): " + std::to_string(statistics.moved) +
                              " columns in " + std::to_string(statistics.orderRounds) + " rounds");
        }
        if (groups.nets > 0 && grid.order() == GridOrder::ColumnMajor)
        {
            m_nets.push_back(band.name + " (n = " + std::to_string(n) + (blockPath ? "" : ", all in 212 bits") +
                             "): " + std::to_string(groups.nets) + " sub-groups, " +
                             std::to_string(groups.netVectors) + " vectors, largest " +
                             std::to_string(groups.largestNet) + ", " + std::to_string(groups.absorbed) +
                             " absorbed, " + std::to_string(groups.netSteps) + " steps at most");
        }
        Paths &worst = blockPath ? m_worst.free : m_worst.all212;
        worst.residual = std::max(worst.residual, residualAll);
        worst.pair = std::max(worst.pair, pairAll);
        worst.residualBlock = std::max(worst.residualBlock, residualBlock);
        worst.pairBlock = std::max(worst.pairBlock, pairBlock);
        worst.eigenvalue = std::max(worst.eigenvalue, eigenvalue);
        worst.groups.add(groups);
        if (blockPath)
        {
            accuracy.singles = singleCount;
            accuracy.residual = residual;
            accuracy.pair = pair;
            accuracy.grouped = groups.vectors + groups.netVectors;
            accuracy.block = groups.blockVectors;
            accuracy.residualAll = residualAll;
            accuracy.pairAll = pairAll;
        }
        else
        {
            accuracy.pair212 = pairAll;
        }
    }

    /**
     * Q31: assign() on items made up over T's positions (after stage.group()):
     * pairs on the block path, every seventh item one position of the 212-bit
     * path. Every item has a process, every process items (if there are as
     * many items as processes; S10a gave all pairs to one grid column), a
     * process holds fewer than kRoundShare kExchangeBatch vectors of a round
     * before its last item, and in a round where no process reached that,
     * the estimated work of the busiest and the least busy process differs
     * by at most the largest item's (the greedy choice of the least busy).
     */
    static void checkAssignment(const ProcessGrid &grid, const BisectAndInvIterTest &stage, const std::string &where)
    {
        const Index n = stage.m_n;
        std::vector<Item> items;
        for (Index p = 0; p < n;)
        {
            const bool single = items.size() % 7 == 6 || p + 1 == n || stage.blockOf(p) != stage.blockOf(p + 1);
            const Index size = single ? 1 : 2;
            items.push_back({.first = p, .end = p + size, .path = single ? Path::Bits212 : Path::Block});
            p += size;
        }
        std::vector<Index> roundStarts;
        const std::vector<int> assignment = stage.assign(items, roundStarts);
        const int processes = grid.size();
        const Index share = kRoundShare * stage.m_roundBatch;
        bool valid = roundStarts.front() == 0 && roundStarts.back() == static_cast<Index>(items.size());
        bool bounded = true, balanced = true;
        std::vector<Index> itemsOfProcess(static_cast<std::size_t>(processes), 0);
        for (std::size_t r = 0; r + 1 < roundStarts.size(); ++r)
        {
            std::vector<double> load(static_cast<std::size_t>(processes), 0.0);
            std::vector<Index> held(static_cast<std::size_t>(processes), 0);
            double largest = 0.0;
            for (Index k = roundStarts[r]; k < roundStarts[r + 1]; ++k)
            {
                const int q = assignment[static_cast<std::size_t>(k)];
                if (q < 0 || q >= processes)
                {
                    valid = false;
                    continue;
                }
                const Item &item = items[static_cast<std::size_t>(k)];
                bounded = bounded && held[static_cast<std::size_t>(q)] < share;
                held[static_cast<std::size_t>(q)] += item.size();
                load[static_cast<std::size_t>(q)] += stage.cost(item);
                largest = std::max(largest, stage.cost(item));
                ++itemsOfProcess[static_cast<std::size_t>(q)];
            }
            if (*std::max_element(held.begin(), held.end()) < share)
            {
                const auto [least, most] = std::minmax_element(load.begin(), load.end());
                balanced = balanced && *most - *least <= largest;
            }
        }
        // Every process some item, where the rounds are large enough (with m_roundBatch = 1 a round of pairs has
        // fewer items than processes, and every round begins again with the lowest ranks).
        const bool everyone = static_cast<Index>(items.size()) < processes || stage.m_roundBatch < kExchangeBatch ||
                              std::count(itemsOfProcess.begin(), itemsOfProcess.end(), 0) == 0;
        Checks::check(valid && everyone, where + ": assign() left items or processes without one");
        Checks::check(bounded, where + ": assign() gave a process more than kRoundShare m_roundBatch vectors");
        Checks::check(balanced, where + ": assign() unbalanced beyond the largest item");
    }

    /// The vectors of @p band (after stage.group()), the paths free and all groups in 212 bits.
    static void checkVectorsBothWays(const ProcessGrid &grid, BisectAndInvIterTest &stage, const Band &band,
                                     const std::string &where)
    {
        Accuracy accuracy;
        checkAssignment(grid, stage, where);
        checkVectors(grid, stage, band, where, true, accuracy);
        checkRoundBatch(grid, stage, where);
        checkVectors(grid, stage, band, where + ", all groups in 212 bits", false, accuracy);
        if (band.n == 200 && grid.order() == GridOrder::ColumnMajor)
        {
            measureDivideAndConquer(band, accuracy.residualDC, accuracy.pairDC);
            m_accuracy[band.name] = accuracy;
        }
    }

    /**
     * Q43: one vector per process and round (m_roundBatch = 1, the most
     * rounds) gives the same bits of Z and w as the default, and assign()
     * keeps its bounds; the paths free.
     */
    static void checkRoundBatch(const ProcessGrid &grid, BisectAndInvIterTest &stage, const std::string &where)
    {
        const Gathered reference = solveVectors(grid, stage, true);
        const Index saved = stage.m_roundBatch;
        stage.m_roundBatch = 1;
        checkAssignment(grid, stage, where + ", one vector per round");
        const Gathered one = solveVectors(grid, stage, true);
        stage.m_roundBatch = saved;
        Checks::check(one.digestZ == reference.digestZ && one.digestW == reference.digestW,
                      where + ": Z or w differ with one vector per process and round");
        // A process takes items while it holds fewer than kRoundShare vectors: at most kRoundShare - 1 and an item.
        const Index largestItem = std::max({Index{1}, one.statistics.groups.largestBlock,
                                            one.statistics.groups.largestNet});
        Checks::check(one.statistics.rounds >= reference.statistics.rounds &&
                          one.statistics.largestRound <= kRoundShare - 1 + largestItem,
                      where + ": one vector per round: fewer rounds than with the default, or more vectors in one");
    }

    /// Q43: roundBatch() of n and the round's bytes.
    static void checkRoundBatchSizes()
    {
        Checks::check(roundBatch(1000, kRoundBytes) == kExchangeBatch && roundBatch(0, kRoundBytes) == kExchangeBatch &&
                          roundBatch(262144, kRoundBytes) == kExchangeBatch &&
                          roundBatch(262145, kRoundBytes) == kExchangeBatch - 1 &&
                          roundBatch(575000, kRoundBytes) == 29 && roundBatch(10, 0) == 1,
                      "roundBatch(): kExchangeBatch up to n = 262144 at 256 MiB, 29 at 575000, at least 1");
    }

    // ---- S4, S5. Grouping -----------------------------------------------------------

    /// The runs' sizes, e.g. "1 1 5 1".
    static std::string sizes(const std::vector<Run> &runs)
    {
        std::string text;
        for (const Run &run : runs)
        {
            text += (text.empty() ? "" : " ") + std::to_string(run.size());
        }
        return text;
    }

    /**
     * The properties of rule 1 for the runs of one block (positions offset ..
     * offset + n - 1, brackets lower[0 .. n-1], upper, norm ||B||): the runs
     * cover the block in order, and neighbours are in the same run exactly
     * when their brackets are at most kGroupGap eps ||B|| apart.
     */
    static void checkRuns(const Run *runs, std::size_t count, Index offset, const double *lower, const double *upper,
                          Index n, double norm, const std::string &where)
    {
        Index next = offset;
        bool covering = true;
        for (std::size_t k = 0; k < count; ++k)
        {
            covering = covering && runs[k].first == next && runs[k].end > runs[k].first;
            next = runs[k].end;
        }
        Checks::check(covering && next == offset + n, where + ": the runs do not cover the block in order");
        if (!(covering && next == offset + n))
        {
            return;
        }
        int wrong = 0;
        std::size_t k = 0;
        for (Index i = 0; i + 1 < n; ++i)
        {
            while (runs[k].end <= offset + i)
            {
                ++k;
            }
            const bool together = offset + i + 1 < runs[k].end;
            const bool close = lower[i + 1] - upper[i] <= kGroupGap * kEps * norm;
            if (together != close)
            {
                ++wrong;
            }
        }
        Checks::check(wrong == 0, where + ": " + std::to_string(wrong) + " neighbours not grouped by rule 1");
        ++m_groupingCases;
    }

    /// checkRuns for every block of the stage: its runs are those of the block, and none crosses a block's end.
    static void checkStageRuns(const BisectAndInvIterTest &stage, const std::string &where)
    {
        const std::vector<Run> &runs = stage.m_runs;
        std::size_t k = 0;
        for (const Block &block : stage.m_blocks)
        {
            const std::size_t first = k;
            while (k < runs.size() && runs[k].end <= block.end)
            {
                ++k;
            }
            const auto at = static_cast<std::size_t>(block.first);
            checkRuns(&runs[first], k - first, block.first, &stage.m_lower[at], &stage.m_upper[at],
                      block.size(), block.start.norm, where + ", block at row " + std::to_string(block.first));
        }
        Checks::check(k == runs.size(), where + ": runs beyond the last block");
    }

    /// Brackets [p_i, p_i + width) at the points p (ascending; equal points give identical brackets).
    static void bracketsAt(const std::vector<double> &points, double width, std::vector<double> &lower,
                           std::vector<double> &upper)
    {
        lower = points;
        upper.resize(points.size());
        for (std::size_t i = 0; i < points.size(); ++i)
        {
            upper[i] = points[i] + width;
        }
    }

    /// One constructed case: findGroups gives runs of the sizes @p expected, and checkRuns passes.
    static void checkConstructed(const std::string &name, const std::vector<double> &points,
                                 const std::string &expected)
    {
        std::vector<double> lower, upper;
        bracketsAt(points, 2.0 * kEps, lower, upper);
        const Index n = static_cast<Index>(points.size());
        const std::vector<Run> runs = findGroups(lower.data(), upper.data(), n, 1.0);
        Checks::check(sizes(runs) == expected,
                      "grouping, " + name + ": runs " + sizes(runs) + " instead of " + expected);
        checkRuns(runs.data(), runs.size(), 0, lower.data(), upper.data(), n, 1.0, "grouping, " + name);
    }

    static void checkConstructedCases()
    {
        const double e = kEps;
        // No group: gaps of 0.01.
        std::vector<double> points;
        for (int i = 0; i < 20; ++i)
        {
            points.push_back(0.01 * i);
        }
        checkConstructed("no group", points, "1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1");
        // One tight group: five eigenvalues 1e-15 apart, far from the others.
        checkConstructed("one tight group", {0.0, 0.1, 0.2, 0.3, 0.3 + 1e-15, 0.3 + 2e-15, 0.3 + 3e-15, 0.3 + 4e-15, 0.5,
                                             0.6},
                         "1 1 1 5 1 1");
        // Glued: ten eigenvalues 30 eps apart, width about 270 eps; a single at that distance on the right stays
        // single (rule 2 absorbed it; now the choice of the group's path takes care: L7).
        points = {-1e-6};
        for (int i = 0; i < 10; ++i)
        {
            points.push_back(30.0 * e * i);
        }
        points.push_back(points.back() + 2.0 * e + 270.0 * e);
        points.push_back(0.1);
        checkConstructed("glued", points, "1 10 1 1");
        // Nested clusters right of a double eigenvalue: only the double is a group (rule 2 made one group of 5).
        checkConstructed("nested", {0.0, 0.0, 1e-12, 1e-9, 1e-6, 0.5}, "2 1 1 1 1");
        // A chain: neighbours 60 eps apart (brackets 2 eps wide: gaps of 58 eps), however long, are one group.
        points.clear();
        for (int i = 0; i < 12; ++i)
        {
            points.push_back(60.0 * e * i);
        }
        points.push_back(points.back() + 70.0 * e);  // a gap of 68 eps: not grouped
        checkConstructed("chain", points, "12 1");
        // All identical (T = 0): one group.
        checkConstructed("identical", {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, "7");
        checkConstructed("n = 1", {0.0}, "1");
        checkConstructed("n = 0", {}, "");
    }

    /// Random brackets (see the file comment), from the portable hash of TestMatrix.
    static void checkRandomBrackets()
    {
        for (std::uint64_t trial = 0; trial < 2000; ++trial)
        {
            const auto random = [trial](std::uint64_t k) {  // in [0, 1)
                return 0.5 * (TestMatrix::value(17, trial, k) + 1.0);
            };
            const Index n = 1 + static_cast<Index>(60.0 * random(0));
            std::vector<double> lower(static_cast<std::size_t>(n)), upper(static_cast<std::size_t>(n));
            double point = 0.0;
            for (Index i = 0; i < n; ++i)
            {
                const auto k = static_cast<std::uint64_t>(3 * i + 1);
                if (i > 0 && random(k) < 0.1)
                {
                    lower[static_cast<std::size_t>(i)] = lower[static_cast<std::size_t>(i - 1)];  // identical
                    upper[static_cast<std::size_t>(i)] = upper[static_cast<std::size_t>(i - 1)];
                    continue;
                }
                if (i > 0)
                {
                    point = upper[static_cast<std::size_t>(i - 1)] + std::pow(10.0, -17.0 * random(k + 1));
                }
                lower[static_cast<std::size_t>(i)] = point;
                upper[static_cast<std::size_t>(i)] = point + 4.0 * kEps * random(k + 2);
            }
            const std::vector<Run> runs = findGroups(lower.data(), upper.data(), n, 1.0);
            checkRuns(runs.data(), runs.size(), 0, lower.data(), upper.data(), n, 1.0,
                      "grouping, random brackets " + std::to_string(trial));
        }
    }

    /// Runs all checks; returns the exit code.
    static int run(int argc, char **argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
        MPI_Comm_rank(MPI_COMM_WORLD, &m_rank);
        for (int i = 1; i < argc; ++i)
        {
            m_adversarial = m_adversarial || std::strcmp(argv[i], "--adversarial") == 0;
        }
        if (m_adversarial)
        {
            // The whole adversarial matrices of B3.7 1e (prototype/adversary.py), on one grid order.
            const ProcessGrid grid(MPI_COMM_WORLD, GridOrder::ColumnMajor);
            for (const Band &band : {TestBands::sawtooth(30, 8), TestBands::dimerised(24)})
            {
                checkBand(grid, band, band.name + ", n = " + std::to_string(band.n));
            }
        }
        else
        {
            const ProcessGrid alone(MPI_COMM_SELF, GridOrder::ColumnMajor);
            for (const Index n : {1, 2, 3, 7, 64, 200})
            {
                std::vector<Band> bands;
                for (const Band &band : TestBands::all(alone, n))
                {
                    // T's own eigenvalues: those of A differ by the reduction's rounding errors.
                    bands.push_back(withOwnEigenvalues(band));
                }
                for (const GridOrder order : {GridOrder::ColumnMajor, GridOrder::RowMajor})
                {
                    const ProcessGrid grid(MPI_COMM_WORLD, order);
                    for (const Band &band : bands)
                    {
                        const std::string where = band.name + ", n = " + std::to_string(n) + ", grid order " +
                                                  (order == GridOrder::ColumnMajor ? "C" : "R");
                        checkBand(grid, band, where);
                    }
                }
            }
            checkSplitCases();
            checkRoundBatchSizes();
            checkConstructedCases();
            checkRandomBrackets();
            Checks::check(m_worst.batched > 0, "no count of the bisection made kCountBatch at a time");
            Checks::check(m_rank != 0 || m_worst.sharedCounts > 0,
                          "no count of the isolations taken from a shared memo (rank 0 checks the memo)");
            // The moves of S10b happen on their own (blocks with eigenvalues within a few eps ||T||: deflating,
            // reduced rank 1); they must have run over several rounds, or the test no longer covers them.
            Checks::check(m_worst.orderRounds >= 2, "the moves into the order of the eigenvalues not exercised over "
                                                    "several rounds");
        }
        if (m_rank == 0)
        {
            std::printf("bisection: %d cases, %lld eigenvalues; worst values:\n", m_worst.cases,
                        static_cast<long long>(m_worst.eigenvalues));
            std::printf("  bracket width                    %6.3f eps ||B||   (bound 2)\n", m_worst.width);
            std::printf("  from B's eigenvalue (dd counts)  %6.3f eps ||B||   (bound 2)\n", m_worst.exact);
            std::printf("  LAPACK's eigenvalue outside      %6.3f eps ||T||   (bound %.0f)\n", m_worst.lapack, kLapack);
            std::printf("  counts per eigenvalue            %6.2f on average, %6.2f at most\n",
                        static_cast<double>(m_worst.counts) / static_cast<double>(std::max<Index>(m_worst.eigenvalues, 1)),
                        m_worst.countsPerEigenvalue);
            std::printf("  isolations: counts shared by a memo %6.1f %% (%lld of %lld)\n",
                        100.0 * static_cast<double>(m_worst.sharedCounts) /
                            static_cast<double>(std::max<Index>(m_worst.isolationCounts, 1)),
                        static_cast<long long>(m_worst.sharedCounts), static_cast<long long>(m_worst.isolationCounts));
            std::printf("  counts made %d at a time         %6.1f %%\n", BisectAndInvIter::kCountBatch,
                        100.0 * static_cast<double>(m_worst.batched) /
                            static_cast<double>(std::max<Index>(m_worst.counts, 1)));
            std::printf("grouping: %d blocks and sets of brackets checked; the blocks and groups at n = 200:\n",
                        m_groupingCases);
            std::printf("  %-28s %6s %6s %8s %8s\n", "matrix", "blocks", "groups", "in them", "largest");
            for (const std::string &name : m_names)
            {
                const Groups &groups = m_groups[name];
                std::printf("  %-28s %6lld %6lld %8lld %8lld\n", name.c_str(), static_cast<long long>(groups.blocks),
                            static_cast<long long>(groups.groups), static_cast<long long>(groups.grouped),
                            static_cast<long long>(groups.largest));
            }
            std::printf("separated eigenvalues: %lld vectors, %.2f solves in double-double on average, %d at most;\n"
                        "  worst residual %.2e (tolerance %.0e), worst pair %.2e (tolerance %.0e),\n"
                        "  residual in double-double %.2e ||B||\n",
                        static_cast<long long>(m_worst.vectors),
                        static_cast<double>(m_worst.steps) / static_cast<double>(std::max<Index>(m_worst.vectors, 1)),
                        m_worst.mostSteps, m_worst.residual, kWorstResidualTolerance, m_worst.pair, kWorstPairTolerance,
                        m_worst.ddResidual);
            std::printf("distribution: %lld rounds at most, %lld vectors in one process's round at most; %lld rounds "
                        "of moves into the order at most\n",
                        static_cast<long long>(m_worst.rounds), static_cast<long long>(m_worst.largestRound),
                        static_cast<long long>(m_worst.orderRounds));
            std::printf("digest of Z and w of the direct T, paths free (the same on every grid and number of "
                        "threads of this build): %016llx\n",
                        static_cast<unsigned long long>(m_digest));
            for (const bool blockPath : {true, false})
            {
                const Paths &paths = blockPath ? m_worst.free : m_worst.all212;
                const GroupStatistics &g = paths.groups;
                const double v = static_cast<double>(std::max<Index>(g.vectors, 1));
                std::printf("groups, %s:\n", blockPath ? "the paths chosen by the stage" : "all in 212 bits");
                std::printf("  over all vectors: worst residual %.2e, worst pair %.2e, eigenvalue error %.3f times the "
                            "tolerance\n",
                            paths.residual, paths.pair, paths.eigenvalue);
                if (blockPath)
                {
                    std::printf("  block path: %lld groups, %lld vectors, largest %lld, %d steps at most; worst "
                                "residual %.2e, worst pair %.2e\n",
                                static_cast<long long>(g.blockGroups), static_cast<long long>(g.blockVectors),
                                static_cast<long long>(g.largestBlock), g.blockSteps, paths.residualBlock,
                                paths.pairBlock);
                }
                std::printf("  212 bits: %lld vectors; per vector %.1f counts in double-double, %.2f in quad-double, "
                            "%.2f factorisations\n  and %.2f solves in double-double, %.2f products T x in "
                            "quad-double; %lld vectors by Rayleigh quotient\n  iteration in quad-double (%lld "
                            "factorisations); %lld widenings; %d solves at most, %lld not converged\n",
                            static_cast<long long>(g.vectors), static_cast<double>(g.countsDD) / v,
                            static_cast<double>(g.countsQD) / v, static_cast<double>(g.factorisationsDD) / v,
                            static_cast<double>(g.solvesDD) / v, static_cast<double>(g.products) / v,
                            static_cast<long long>(g.quadDoubleVectors), static_cast<long long>(g.factorisationsQD),
                            static_cast<long long>(g.widenings), g.mostSteps, static_cast<long long>(g.unconverged));
                std::printf("  the safety net: %lld positions not isolated\n", static_cast<long long>(g.notIsolated));
            }
            std::printf("sub-groups of the safety net, grid order C:%s\n", m_nets.empty() ? " none" : "");
            for (const std::string &text : m_nets)
            {
                std::printf("  %s\n", text.c_str());
            }
            std::printf("columns moved into the order of the eigenvalues, grid order C, paths free:%s\n",
                        m_moved.empty() ? " none" : "");
            for (const std::string &text : m_moved)
            {
                std::printf("  %s\n", text.c_str());
            }
            std::printf("at n = 200, against the D&C (all its vectors); \"212\": vectors in 212 bits, \"block\": on "
                        "the block path,\n\"pair 212\": all groups in 212 bits:\n");
            std::printf("  %-28s %7s %9s %9s %5s %5s %9s %9s %9s %9s %9s\n", "matrix", "singles", "residual", "pair",
                        "212", "block", "res. all", "pair all", "pair 212", "res. D&C", "pair D&C");
            for (const std::string &name : m_names)
            {
                const Accuracy &a = m_accuracy[name];
                std::printf("  %-28s %7lld %9.2e %9.2e %5lld %5lld %9.2e %9.2e %9.2e %9.2e %9.2e\n", name.c_str(),
                            static_cast<long long>(a.singles), a.residual, a.pair, static_cast<long long>(a.grouped),
                            static_cast<long long>(a.block), a.residualAll, a.pairAll, a.pair212, a.residualDC,
                            a.pairDC);
            }
        }
        const int result = Checks::summarise("B&II");
        MPI_Finalize();
        return result;
    }
};

BisectAndInvIterTest::Worst BisectAndInvIterTest::m_worst;
int BisectAndInvIterTest::m_rank = 0;
std::map<std::string, BisectAndInvIterTest::Groups> BisectAndInvIterTest::m_groups;
std::vector<std::string> BisectAndInvIterTest::m_names;
int BisectAndInvIterTest::m_groupingCases = 0;
std::map<std::string, BisectAndInvIterTest::Accuracy> BisectAndInvIterTest::m_accuracy;
std::vector<std::string> BisectAndInvIterTest::m_nets;
std::vector<std::string> BisectAndInvIterTest::m_moved;
std::uint64_t BisectAndInvIterTest::m_digest = Digest::empty();
bool BisectAndInvIterTest::m_adversarial = false;

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::BisectAndInvIterTest::run(argc, argv);
}
