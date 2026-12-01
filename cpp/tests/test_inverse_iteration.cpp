/**
 * @file test_inverse_iteration.cpp
 * @brief Tests of route P's stage (src/InverseIteration.hpp; optimisation.md,
 *        6.4), part by part as the stage is built: so far the bisection
 *        (step S3) and the grouping (S4).
 *
 * The test class derives from InverseIteration: the stage's parts and
 * buffers are its protected members.
 *
 * Matrices: every T of TestBands::all (23 kinds, reduced and direct) for
 * n = 1, 2, 3, 7, 64, 200, with T's own eigenvalues (LAPACK's DSYEVD of the
 * dense T). Every process builds them on a grid of its own (MPI_COMM_SELF),
 * so all processes have the same bits; the stage runs on MPI_COMM_WORLD in
 * both grid orders.
 *
 * Bisection (S3), with ||T|| = m_norm, eps = 2^-52:
 *  1. certified: count(lower_i) <= i < count(upper_i) by the kernel, with
 *     the bisection's pivmin;
 *  2. narrow: upper_i - lower_i at most 2 eps ||T|| (or no double strictly
 *     between the ends), and lower_i < upper_i;
 *  3. in order: brackets identical or disjoint, upper_{i-1} <= lower_i;
 *  4. close to T's exact eigenvalue: the bracket widened by delta on both
 *     sides is certified by counts in double-double (exact for a matrix
 *     within about u_dd ||T|| of T, u_dd = 2^-106), for some delta of 0,
 *     1/8, 1/4, 1/2, 1, 2 eps ||T||; at most 2 eps ||T|| (the counts in
 *     double are exact for a matrix within a few eps ||T||);
 *  5. LAPACK's eigenvalue lambda_i (DSYEVD) lies within 64 eps ||T|| of
 *     the bracket: a loose check, because DSYEVD is less accurate than the
 *     bisection (21 eps ||T|| at n = 200, where the double-double counts
 *     put lambda_i on the wrong side of a bracket end);
 *  6. the same bits as the brackets of all indices computed on this
 *     process alone with one thread (bisectRange): the brackets do not
 *     depend on the numbers of processes and threads (L5).
 *
 * Grouping (S4), findGroups:
 *  - on constructed brackets (||T|| = 1, brackets 2 eps wide unless said
 *    otherwise), the expected run sizes: no group; one tight group; a group
 *    next to a single at the distance of its own width (the glued case:
 *    absorbed by rule 2); nested clusters to the right and to the left of a
 *    double eigenvalue (absorbed one after the other, each absorption
 *    widening the group); a left neighbour absorbed only after a right one
 *    widened the group; two groups that absorb each other; all brackets
 *    identical (T = 0); n = 0 and 1;
 *  - on 2000 sets of random brackets (n up to 60, gaps of random scale from
 *    1e-17 to 1, some brackets identical, widths up to 4 eps), and on the
 *    brackets of every T above: the same runs as a literal port of the
 *    prototype's loop (penta.py, find_groups), and the properties of the
 *    result: the runs cover 0 .. n-1 in order; neighbouring runs are more
 *    than kGroupGap eps ||T|| apart (rule 1); every group is at least
 *    kGroupSeparation shift distances from its neighbours (rule 2).
 * Rank 0 prints the worst values, the counts per eigenvalue, and the groups
 * of the T at n = 200. Returns 0 if all checks pass.
 */
#include "Checks.hpp"
#include "DoubleDouble.hpp"
#include "InverseIteration.hpp"
#include "PentadiagonalKernels.hpp"
#include "ProcessGrid.hpp"
#include "TestBands.hpp"
#include "TestMatrix.hpp"

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// The tests of InverseIteration; one object per run of the stage.
class InverseIterationTest : public InverseIteration
{
private:
    using Band = TestBands::Band;

    /// The widenings of check 4, in units of eps ||T||; the last is the bound.
    static constexpr double kWidenings[] = {0.0, 0.125, 0.25, 0.5, 1.0, 2.0};

    /// The bound of check 5, in units of eps ||T||.
    static constexpr double kLapack = 64.0;

    /// The worst values over all matrices and grids, for the summary.
    struct Worst
    {
        double width = 0.0;        ///< widest bracket, in units of eps ||T||
        double exact = 0.0;        ///< widening needed for the double-double counts (check 4), in eps ||T||
        double lapack = 0.0;       ///< farthest LAPACK eigenvalue outside its bracket, in units of eps ||T||
        double countsPerEigenvalue = 0.0;
        Index counts = 0;          ///< counts of all cases (all processes)
        Index eigenvalues = 0;     ///< eigenvalues of all cases
        int cases = 0;
    };

    /// The groups of one T (S4), for the summary.
    struct Groups
    {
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
    InverseIterationTest(const ProcessGrid &grid, Index n) :
        InverseIteration(grid, n)
    {
        // nop.
    }

    // ---- S3. Bisection, and S4 on its brackets ------------------------------------------

    /// The checks 1 to 6 of the bisection for one T on @p grid, then those of the grouping on its brackets.
    static void checkBand(const ProcessGrid &grid, const Band &band, const std::string &where)
    {
        const Index n = band.n;
        const PentadiagonalBand view = band.view();
        InverseIterationTest stage(grid, n);
        stage.bisect(view);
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
        const Interval start = startInterval(view);
        std::vector<double> lowerAlone(static_cast<std::size_t>(n));
        std::vector<double> upperAlone(static_cast<std::size_t>(n));
        const int threads = omp_get_max_threads();
        omp_set_num_threads(1);
        bisectRange(view, start, 0, n, lowerAlone.data(), upperAlone.data());
        omp_set_num_threads(threads);
        Checks::check(start.norm == norm, where + ": ||T|| differs from startInterval's");
        Checks::check(Checks::sameBits(lower, lowerAlone) && Checks::sameBits(upper, upperAlone),
                      where + ": brackets differ from those on one process with one thread");

        const double pivmin = bisectionPivmin(norm);
        const double unit = kEps * norm;  // eps ||T||
        const DoubleDouble pivminDD(std::max(0x1p-106 * norm, std::numeric_limits<double>::min()));
        int uncertified = 0, wide = 0, disordered = 0, inexact = 0, outside = 0;
        for (Index i = 0; i < n; ++i)
        {
            const double low = lower[static_cast<std::size_t>(i)];
            const double high = upper[static_cast<std::size_t>(i)];
            // 1. Certified.
            if (!(PentadiagonalKernels::count<double>(view, low, pivmin) <= i &&
                  i < PentadiagonalKernels::count<double>(view, high, pivmin)))
            {
                ++uncertified;
            }
            // 2. Narrow.
            const bool adjacent = std::nextafter(low, high) == high;
            if (!(low < high) || !(high - low <= bracketWidth(norm) || adjacent))
            {
                ++wide;
            }
            if (unit > 0.0)
            {
                m_worst.width = std::max(m_worst.width, (high - low) / unit);
            }
            // 3. In order.
            if (i > 0)
            {
                const double previousLow = lower[static_cast<std::size_t>(i - 1)];
                const double previousHigh = upper[static_cast<std::size_t>(i - 1)];
                const bool same = previousLow == low && previousHigh == high;
                if (!same && !(previousHigh <= low))
                {
                    ++disordered;
                }
            }
            // 4. Close to T's exact eigenvalue (T = 0: the eigenvalues are 0, check 5 is exact).
            if (unit > 0.0)
            {
                double widening = -1.0;
                for (const double c : kWidenings)
                {
                    const DoubleDouble delta(c * unit);
                    if (PentadiagonalKernels::count<DoubleDouble>(view, DoubleDouble(low) - delta, pivminDD) <= i &&
                        i < PentadiagonalKernels::count<DoubleDouble>(view, DoubleDouble(high) + delta, pivminDD))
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
            // 5. LAPACK's eigenvalue near the bracket.
            const double lambda = band.lambda[static_cast<std::size_t>(i)];
            const double distance = std::max({low - lambda, lambda - high, 0.0});
            const double relative = unit > 0.0 ? distance / unit : (distance > 0.0 ? HUGE_VAL : 0.0);
            m_worst.lapack = std::max(m_worst.lapack, relative);
            if (!(relative <= kLapack))
            {
                ++outside;
            }
        }
        const std::string of = " of " + std::to_string(n);
        Checks::check(uncertified == 0, where + ": " + std::to_string(uncertified) + of + " brackets not certified");
        Checks::check(wide == 0, where + ": " + std::to_string(wide) + of + " brackets wider than 2 eps ||T||");
        Checks::check(disordered == 0, where + ": " + std::to_string(disordered) + of + " brackets out of order");
        Checks::check(inexact == 0, where + ": " + std::to_string(inexact) + of +
                      " brackets farther than 2 eps ||T|| from T's eigenvalues (double-double counts)");
        Checks::check(outside == 0, where + ": " + std::to_string(outside) + of +
                      " LAPACK eigenvalues farther than 64 eps ||T|| from their brackets");

        // The counts of all processes.
        Index counts = stage.m_bisectionCounts;
        MPI_Allreduce(MPI_IN_PLACE, &counts, 1, MPI_INT64_T, MPI_SUM, grid.comm());
        m_worst.counts += counts;
        m_worst.eigenvalues += n;
        if (n > 0)
        {
            m_worst.countsPerEigenvalue =
                std::max(m_worst.countsPerEigenvalue, static_cast<double>(counts) / static_cast<double>(n));
        }
        ++m_worst.cases;

        // S4 on these brackets.
        stage.group();
        checkRuns(stage.m_runs, lower.data(), upper.data(), n, norm, where);
        if (n == 200 && grid.order() == GridOrder::ColumnMajor)
        {
            Groups groups;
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
    }

    // ---- S4. Grouping ---------------------------------------------------------------

    /// The prototype's find_groups (penta.py), literally: rule 2 by deleting from a list.
    static std::vector<Run> prototypeFindGroups(const double *lower, const double *upper, Index n, double norm)
    {
        std::vector<Run> runs;
        Index first = 0;
        for (Index i = 1; i <= n; ++i)
        {
            if (i == n || !((lower[i] - upper[i - 1]) <= kGroupGap * kEps * norm))
            {
                runs.push_back({first, i});
                first = i;
            }
        }
        std::size_t k = 0;
        while (k < runs.size())
        {
            const Index a = runs[k].first;
            const Index b = runs[k].end;
            if (b - a > 1)
            {
                const double need = kGroupSeparation * shiftDistance(lower[a], upper[b - 1], norm);
                if (k > 0 && lower[a] - upper[a - 1] < need)
                {
                    runs[k - 1].end = b;  // absorb the left neighbour ...
                    runs.erase(runs.begin() + static_cast<std::ptrdiff_t>(k));
                    k -= 1;  // ... and look at the larger group again
                    continue;
                }
                if (k + 1 < runs.size() && lower[b] - upper[b - 1] < need)
                {
                    runs[k].end = runs[k + 1].end;
                    runs.erase(runs.begin() + static_cast<std::ptrdiff_t>(k + 1));
                    continue;
                }
            }
            k += 1;
        }
        return runs;
    }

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

    /// The prototype's runs and the properties of the result (see the file comment).
    static void checkRuns(const std::vector<Run> &runs, const double *lower, const double *upper, Index n,
                          double norm, const std::string &where)
    {
        const std::vector<Run> prototype = prototypeFindGroups(lower, upper, n, norm);
        Checks::check(sizes(runs) == sizes(prototype) &&
                      (runs.empty() || (runs.front().first == prototype.front().first)),
                      where + ": runs " + sizes(runs) + ", the prototype's " + sizes(prototype));

        // The runs cover 0 .. n-1 in order.
        Index next = 0;
        bool covering = true;
        for (const Run &run : runs)
        {
            covering = covering && run.first == next && run.end > run.first;
            next = run.end;
        }
        Checks::check(covering && next == n, where + ": the runs do not cover 0 .. n-1 in order");
        if (!(covering && next == n))
        {
            return;
        }

        int rule1 = 0, rule2 = 0;
        for (std::size_t k = 0; k < runs.size(); ++k)
        {
            const Run &run = runs[k];
            const double leftGap = k > 0 ? lower[run.first] - upper[run.first - 1] : HUGE_VAL;
            const double rightGap = k + 1 < runs.size() ? lower[run.end] - upper[run.end - 1] : HUGE_VAL;
            if (k > 0 && !(leftGap > kGroupGap * kEps * norm))
            {
                ++rule1;
            }
            if (run.size() > 1)
            {
                const double need = kGroupSeparation * shiftDistance(lower[run.first], upper[run.end - 1], norm);
                if (!(leftGap >= need && rightGap >= need))
                {
                    ++rule2;
                }
            }
        }
        Checks::check(rule1 == 0, where + ": " + std::to_string(rule1) + " neighbouring runs too close (rule 1)");
        Checks::check(rule2 == 0, where + ": " + std::to_string(rule2) + " groups not separated (rule 2)");
        ++m_groupingCases;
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
        checkRuns(runs, lower.data(), upper.data(), n, 1.0, "grouping, " + name);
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
        // One tight group: five eigenvalues 1e-15 apart (rule 1), far from the others.
        checkConstructed("one tight group", {0.0, 0.1, 0.2, 0.3, 0.3 + 1e-15, 0.3 + 2e-15, 0.3 + 3e-15, 0.3 + 4e-15, 0.5,
                                             0.6},
                         "1 1 1 5 1 1");
        // Glued: ten eigenvalues 30 eps apart (rule 1), width about 270 eps; a single at that distance on the
        // right (more than 64 eps: not rule 1, but rule 2), one at 1e-6 on the left (kept).
        points = {-1e-6};
        for (int i = 0; i < 10; ++i)
        {
            points.push_back(30.0 * e * i);
        }
        points.push_back(points.back() + 2.0 * e + 270.0 * e);
        points.push_back(0.1);
        checkConstructed("glued", points, "1 11 1");
        // Nested to the right of a double eigenvalue: each absorption widens the group enough for the next.
        checkConstructed("nested, right", {0.0, 0.0, 1e-12, 1e-9, 1e-6, 0.5}, "5 1");
        // The same mirrored: the group comes last, and absorbs its left neighbours one by one.
        checkConstructed("nested, left", {-0.5, -1e-6, -1e-9, -1e-12, 0.0, 0.0}, "1 5");
        // The left neighbour (1e-9 away) is absorbed only after the right one (1e-12) widened the group.
        checkConstructed("right, then left", {-0.5, -1e-9, 0.0, 0.0, 1e-12, 0.5}, "1 4 1");
        // Two groups 1e-12 apart (not rule 1) absorb each other (rule 2).
        checkConstructed("two groups", {-0.5, 0.0, 0.0, 1e-12, 1e-12, 0.5}, "1 4 1");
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
            checkRuns(runs, lower.data(), upper.data(), n, 1.0, "grouping, random brackets " + std::to_string(trial));
        }
    }

    /// Runs all checks; returns the exit code.
    static int run(int argc, char **argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
        MPI_Comm_rank(MPI_COMM_WORLD, &m_rank);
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
            checkConstructedCases();
            checkRandomBrackets();
        }
        if (m_rank == 0)
        {
            std::printf("bisection: %d cases, %lld eigenvalues; worst values:\n", m_worst.cases,
                        static_cast<long long>(m_worst.eigenvalues));
            std::printf("  bracket width                    %6.3f eps ||T||   (bound 2)\n", m_worst.width);
            std::printf("  from T's eigenvalue (dd counts)  %6.3f eps ||T||   (bound 2)\n", m_worst.exact);
            std::printf("  LAPACK's eigenvalue outside      %6.3f eps ||T||   (bound %.0f)\n", m_worst.lapack, kLapack);
            std::printf("  counts per eigenvalue            %6.2f on average, %6.2f at most\n",
                        static_cast<double>(m_worst.counts) / static_cast<double>(std::max<Index>(m_worst.eigenvalues, 1)),
                        m_worst.countsPerEigenvalue);
            std::printf("grouping: %d cases checked; the groups at n = 200:\n", m_groupingCases);
            std::printf("  %-28s %6s %8s %8s\n", "matrix", "groups", "in them", "largest");
            for (const std::string &name : m_names)
            {
                const Groups &groups = m_groups[name];
                std::printf("  %-28s %6lld %8lld %8lld\n", name.c_str(), static_cast<long long>(groups.groups),
                            static_cast<long long>(groups.grouped), static_cast<long long>(groups.largest));
            }
        }
        const int result = Checks::summarise("inverse iteration");
        MPI_Finalize();
        return result;
    }
};

InverseIterationTest::Worst InverseIterationTest::m_worst;
int InverseIterationTest::m_rank = 0;
std::map<std::string, InverseIterationTest::Groups> InverseIterationTest::m_groups;
std::vector<std::string> InverseIterationTest::m_names;
int InverseIterationTest::m_groupingCases = 0;

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::InverseIterationTest::run(argc, argv);
}
