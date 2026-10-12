/**
 * @file test_scaling.cpp
 * @brief Tests of the scaling stage (src/Scaling.hpp; roadmap phase 2).
 *
 * Test matrices multiplied by magnitudes from 0 and a subnormal 4e-320 to
 * 1e300 (some inside the bounds [2^-200, 8.2e76], most outside), plus
 * matrices whose largest element lies exactly at the lower bound or just
 * below; n = 1 .. 257, both grid orders, padded leading dimension:
 *  - the exponent k is the expected one: 0 inside the bounds (and for the
 *    zero matrix), otherwise the one that brings max |a_ij| into [1, 2);
 *  - the upper triangle (global row <= global column) is multiplied by 2^k,
 *    bit for bit; the lower triangle and the padding are unchanged;
 *  - with the Fortran reference, for matrices inside the bounds: the matrix
 *    is bit for bit that of the reference's eigen_scaling (which does not
 *    scale them either);
 *  - a NaN in the lower triangle is ignored (as in the reference: only the
 *    upper triangle is read);
 *  - unscaleEigenvalues multiplies by 2^-k, and does nothing for k = 0.
 *
 * Mode --inf: an infinite element in the upper triangle; ends the job through
 * Log::fail (CTest checks the message).
 *
 * Returns 0 on every rank if all checks pass.
 */
#include "EigenExa/Config.hpp"
#include "EigenExa/LocalLayout.hpp"
#include "ProcessGrid.hpp"
#include "Scaling.hpp"
#include "TestMatrix.hpp"

#if EIGENEXA_HAVE_FORTRAN_STAGES
#include "Reference.hpp"
#endif

#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <initializer_list>
#include <limits>
#include <string>
#include <vector>

using namespace EigenExa;
using namespace EigenExa::Testing;

namespace
{

int failures = 0;
int rank = 0;

void check(bool condition, const std::string& what)
{
    if (!condition)
    {
        std::printf("rank %d: FAILED: %s\n", rank, what.c_str());
        ++failures;
    }
}

/// Bitwise equality of two doubles.
bool same(double x, double y)
{
    return std::memcmp(&x, &y, sizeof(double)) == 0;
}

/// Marker in the padding rows, which no stage may touch.
constexpr double kPadding = 7.0;

/// magnitude * test matrix in the local layout; padding rows hold kPadding.
std::vector<double> scaledTestMatrix(Index n, double magnitude, const LocalLayout& layout)
{
    std::vector<double> a(static_cast<std::size_t>(layout.ld() * std::max<Index>(layout.localCols(), 1)),
                          kPadding);
    TestMatrix::fillLocal(n, 17, layout.gridRows(), layout.gridCols(), layout.myGridRow(), layout.myGridCol(),
                          a.data(), layout.ld());
    for (Index j = 0; j < layout.localCols(); ++j)
    {
        for (Index i = 0; i < layout.localRows(); ++i)
        {
            a[static_cast<std::size_t>(i + j * layout.ld())] *= magnitude;
        }
    }
    return a;
}

/// Largest max |a_ij| that is not scaled (the reference's RMAX; Scaling.hpp, D15).
double upperBound()
{
    const double safeMinimum = std::numeric_limits<double>::min();
    const double precision = std::numeric_limits<double>::epsilon();
    return std::min(std::sqrt(precision / safeMinimum), 1.0 / std::sqrt(std::sqrt(safeMinimum)));
}

/// The exponent k that Scaling should choose for a matrix with largest absolute element @p maxAbs.
int expectedExponent(double maxAbs)
{
    if (maxAbs == 0.0 || (maxAbs >= 0x1p-200 && maxAbs <= upperBound()))
    {
        return 0;
    }
    // The k with 2^k maxAbs in [1, 2), found by halving / doubling.
    int k = 0;
    double x = maxAbs;
    while (x >= 2.0)
    {
        x /= 2.0;
        --k;
    }
    while (x < 1.0)
    {
        x *= 2.0;
        ++k;
    }
    return k;
}

/// Largest absolute element of the upper triangle (all processes).
double upperMaxAbs(const LocalLayout& layout, const std::vector<double>& a)
{
    double maxAbs = 0.0;
    for (Index j = 0; j < layout.localCols(); ++j)
    {
        for (Index i = 0; i < layout.localRows() && layout.globalRow(i) <= layout.globalCol(j); ++i)
        {
            maxAbs = std::max(maxAbs, std::abs(a[static_cast<std::size_t>(i + j * layout.ld())]));
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, &maxAbs, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    return maxAbs;
}

/// Scales @p original and checks the result; returns the exponent.
int checkOne(const ProcessGrid& grid, Index n, const LocalLayout& layout, const std::vector<double>& original,
             const std::string& where)
{
    std::vector<double> a = original;
    const int exponent = Scaling::scaleMatrix(grid, n, a.data(), layout.ld());
    const int expected = expectedExponent(upperMaxAbs(layout, original));
    check(exponent == expected,
          where + ": exponent " + std::to_string(exponent) + ", expected " + std::to_string(expected));

    // Upper triangle times 2^k, the rest untouched.
    bool upperOk = true, restOk = true;
    for (Index j = 0; j < layout.localCols(); ++j)
    {
        for (Index i = 0; i < layout.ld(); ++i)
        {
            const std::size_t k = static_cast<std::size_t>(i + j * layout.ld());
            const bool upper = i < layout.localRows() && layout.globalRow(i) <= layout.globalCol(j);
            if (upper)
            {
                upperOk = upperOk && same(a[k], std::ldexp(original[k], exponent));
            }
            else
            {
                restOk = restOk && same(a[k], original[k]);
            }
        }
    }
    check(upperOk, where + ": upper triangle not scaled by 2^k");
    check(restOk, where + ": lower triangle or padding changed");
    if (exponent != 0)
    {
        const double maxAbs = upperMaxAbs(layout, a);
        check(maxAbs >= 1.0 && maxAbs < 2.0, where + ": max |a| after scaling " + std::to_string(maxAbs));
    }

#if EIGENEXA_HAVE_FORTRAN_STAGES
    if (exponent == 0)
    {
        // Inside the bounds: as the reference's eigen_scaling, which does not scale either.
        eigenexa_reference_init(static_cast<int>(MPI_Comm_c2f(MPI_COMM_WORLD)),
                                grid.order() == GridOrder::RowMajor ? 'R' : 'C');
        std::vector<double> reference = original;
        double referenceFactor = 0.0;
        eigenexa_reference_scaling(static_cast<int>(n), reference.data(), static_cast<int>(layout.ld()),
                                   &referenceFactor);
        eigenexa_reference_free();
        check(referenceFactor == 1.0, where + ": the reference scales by " + std::to_string(referenceFactor));
        check(std::memcmp(a.data(), reference.data(), a.size() * sizeof(double)) == 0,
              where + ": matrix differs from the reference's");
    }
#endif
    return exponent;
}

void checkMatrices()
{
    int cases = 0, scaled = 0;
    for (const GridOrder order : {GridOrder::ColumnMajor, GridOrder::RowMajor})
    {
        const ProcessGrid grid(MPI_COMM_WORLD, order);
        for (const Index n : {1, 2, 3, 10, 100, 257})
        {
            const LocalLayout layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), 128);
            const std::string at = std::string("order ") + (order == GridOrder::RowMajor ? 'R' : 'C') +
                                   ", n = " + std::to_string(n);
            for (const double magnitude :
                 {0.0, 1.0, 1e-50, 1e70, 1e-70, 1e-100, 1e-150, 1e-300, 4e-320, 1e77, 1e100, 1e200, 1e300})
            {
                const std::vector<double> original = scaledTestMatrix(n, magnitude, layout);
                const std::string where = at + ", magnitude " + std::to_string(magnitude);
                scaled += checkOne(grid, n, layout, original, where) != 0;
                ++cases;
            }

            // Largest element exactly at the lower bound (not scaled), and just below (scaled).
            for (const double top : {0x1p-200, std::nextafter(0x1p-200, 0.0)})
            {
                std::vector<double> a = scaledTestMatrix(n, 0x1p-201, layout);
                if (layout.rowOwner(0) == layout.myGridRow() && layout.colOwner(0) == layout.myGridCol())
                {
                    a[0] = top;
                }
                scaled += checkOne(grid, n, layout, a, at + ", largest element " + std::to_string(top)) != 0;
                ++cases;
            }
        }
    }
    if (rank == 0)
    {
        std::printf("%d scaling cases checked, %d of them scaled%s\n", cases, scaled,
                    EIGENEXA_HAVE_FORTRAN_STAGES ? " (the others compared with eigen_scaling)" : "");
    }
}

/// A NaN in the lower triangle is not looked at (as in the reference).
void checkNanInLowerTriangle()
{
    const ProcessGrid grid(MPI_COMM_WORLD, GridOrder::ColumnMajor);
    const Index n = 10;
    const LocalLayout layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), 128);
    std::vector<double> a = scaledTestMatrix(n, 1e100, layout);
    if (layout.rowOwner(n - 1) == layout.myGridRow() && layout.colOwner(0) == layout.myGridCol())
    {
        a[static_cast<std::size_t>(layout.localRow(n - 1) + layout.localCol(0) * layout.ld())] = std::nan("");
    }
    const int exponent = Scaling::scaleMatrix(grid, n, a.data(), layout.ld());
    check(exponent < 0, "NaN in the lower triangle: exponent " + std::to_string(exponent));
}

void checkUnscaling()
{
    const Index n = 5;
    const double original[n] = {-3.5, 0.0, 1e-200, 2.0 / 3.0, 7e200};
    for (const int exponent : {0, 1, -1, 200, -250, 1074})
    {
        double w[n];
        std::copy(original, original + n, w);
        Scaling::unscaleEigenvalues(exponent, n, w);
        for (Index i = 0; i < n; ++i)
        {
            check(same(w[i], std::ldexp(original[i], -exponent)),
                  "unscaling with exponent " + std::to_string(exponent) + ", element " + std::to_string(i));
        }
    }
}

/// Mode --inf: an infinite element in the upper triangle (expected to fail).
void runInfinity()
{
    const ProcessGrid grid(MPI_COMM_WORLD, GridOrder::ColumnMajor);
    const Index n = 10;
    const LocalLayout layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), 128);
    std::vector<double> a = scaledTestMatrix(n, 1.0, layout);
    if (layout.rowOwner(0) == layout.myGridRow() && layout.colOwner(n - 1) == layout.myGridCol())
    {
        a[static_cast<std::size_t>(layout.localRow(0) + layout.localCol(n - 1) * layout.ld())] =
            -std::numeric_limits<double>::infinity();
    }
    Scaling::scaleMatrix(grid, n, a.data(), layout.ld());
    std::printf("rank %d: mode --inf did not fail\n", rank);
}

}  // namespace

int main(int argc, char** argv)
{
    int provided = MPI_THREAD_SINGLE;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    if (argc > 1 && std::strcmp(argv[1], "--inf") == 0)
    {
        runInfinity();
        MPI_Finalize();
        return 1;
    }

    checkMatrices();
    checkNanInLowerTriangle();
    checkUnscaling();

    int totalFailures = 0;
    MPI_Allreduce(&failures, &totalFailures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (rank == 0)
    {
        std::printf("Scaling: %s\n", totalFailures == 0 ? "all checks passed" : "FAILED");
    }
    MPI_Finalize();
    return totalFailures == 0 ? 0 : 1;
}
