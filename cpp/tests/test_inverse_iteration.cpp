/**
 * @file test_inverse_iteration.cpp
 * @brief Tests of route P's stage (src/InverseIteration.hpp; optimisation.md,
 *        6.4), part by part as the stage is built: so far the bisection
 *        (step S3).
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
 * Rank 0 prints the worst values and the counts per eigenvalue. Returns 0
 * if all checks pass.
 */
#include "Checks.hpp"
#include "DoubleDouble.hpp"
#include "InverseIteration.hpp"
#include "PentadiagonalKernels.hpp"
#include "ProcessGrid.hpp"
#include "TestBands.hpp"

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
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
        Index counts = 0;          ///< counts of all runs (all processes)
        Index eigenvalues = 0;     ///< eigenvalues of all runs
        int runs = 0;
    };

    static Worst m_worst;
    static int m_rank;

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

    // ---- S3. Bisection -------------------------------------------------------------

    /// Checks 1 to 5 for one T on @p grid.
    static void checkBisection(const ProcessGrid &grid, const Band &band, const std::string &where)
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
        ++m_worst.runs;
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
                        checkBisection(grid, band, where);
                    }
                }
            }
        }
        if (m_rank == 0)
        {
            std::printf("bisection: %d runs, %lld eigenvalues; worst values:\n", m_worst.runs,
                        static_cast<long long>(m_worst.eigenvalues));
            std::printf("  bracket width                    %6.3f eps ||T||   (bound 2)\n", m_worst.width);
            std::printf("  from T's eigenvalue (dd counts)  %6.3f eps ||T||   (bound 2)\n", m_worst.exact);
            std::printf("  LAPACK's eigenvalue outside      %6.3f eps ||T||   (bound %.0f)\n", m_worst.lapack, kLapack);
            std::printf("  counts per eigenvalue            %6.2f on average, %6.2f at most\n",
                        static_cast<double>(m_worst.counts) / static_cast<double>(std::max<Index>(m_worst.eigenvalues, 1)),
                        m_worst.countsPerEigenvalue);
        }
        const int result = Checks::summarise("inverse iteration");
        MPI_Finalize();
        return result;
    }
};

InverseIterationTest::Worst InverseIterationTest::m_worst;
int InverseIterationTest::m_rank = 0;

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::InverseIterationTest::run(argc, argv);
}
