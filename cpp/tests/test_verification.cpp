/**
 * @file test_verification.cpp
 * @brief Tests of the accuracy measures in support/Verification.hpp.
 *
 * For both grid orders ('C' and 'R') and several matrix sizes, with padded
 * local arrays:
 *  1. Known answer: for arbitrary A and Z (two test matrices) and arbitrary w,
 *     the distributed residual and orthogonality agree with a direct serial
 *     computation on the full matrices (relative difference below 1e-12).
 *  2. Exact eigendecomposition: with w and Z from LAPACK DSYEVD of the full
 *     test matrix, the residual and the orthogonality error are at the level
 *     of rounding errors.
 * The sampled estimates (sampledResidual, sampledOrthogonalityError, with
 * kSamples random vectors) in both cases: within a factor of 2 of the
 * computed measures in case 1, at the level of rounding errors in case 2.
 *
 * The worst cases (worstResidual, worstPair, and their sampled versions):
 *  - in case 1, the distributed values agree with the serial ones (relative
 *    difference below 1e-12); the sampled versions over all n columns agree
 *    with them as well, and over a third of the columns they are at most as
 *    large;
 *  - in case 2, they are at the level of rounding errors;
 *  3. Spoilt (n >= 7): in the LAPACK eigenvectors, z_5 := z_5 + 1e-6 z_6.
 *     Then (Z^T Z - I)_{56} = 1e-6 and A z_5 - w_5 z_5 = 1e-6 (w_6 - w_5)
 *     z_6, up to rounding errors: the worst pair must be 1e-6 and the worst
 *     residual 1e-6 |w_6 - w_5| / ||A||_F, each within a relative 1e-6, while
 *     the Frobenius measures see only a fraction of it (printed for n = 100);
 *     the sampled versions over all columns find the same;
 *  4. NaN (n >= 7): one NaN in Z makes the worst residual and the worst pair
 *     NaN, also in their sampled versions over all columns.
 * ascending and eigenvalueError, without MPI: LAPACK's eigenvalues are
 * ascending, with two of them exchanged or a NaN they are not; the error of
 * eigenvalues shifted by 2^-30 at one index is exactly 2^-30 / max |lambda|;
 * NaN gives NaN.
 * Returns 0 on every rank if all checks pass.
 */
#include "Checks.hpp"
#include "Lapack.hpp"
#include "Math.hpp"
#include "ProcessGrid.hpp"
#include "TestMatrix.hpp"
#include "Verification.hpp"

#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace EigenExa::Testing
{

/// The tests of Verification (static members only).
class VerificationTest
{
private:
    /// Random vectors of the sampled estimates; their relative standard deviation is at most (2 / 64)^{1/2}.
    static constexpr Index kSamples = 64;

    /// Whether @p estimate is within a factor of 2 of @p value.
    static bool withinFactorTwo(double estimate, double value)
    {
        return estimate >= 0.5 * value && estimate <= 2.0 * value;
    }

    /// Local part of a full column-major n x n matrix, with leading dimension ld.
    static std::vector<double> localPart(const ProcessGrid &grid, Index n, const std::vector<double> &full, Index ld)
    {
        const Index localRows = Math::cyclicCount(n, grid.rows(), grid.myRow());
        const Index localCols = Math::cyclicCount(n, grid.cols(), grid.myCol());
        std::vector<double> local(static_cast<std::size_t>(ld * std::max<Index>(localCols, 1)), 0.0);
        for (Index lj = 0; lj < localCols; ++lj)
        {
            const Index j = lj * grid.cols() + grid.myCol();
            for (Index li = 0; li < localRows; ++li)
            {
                const Index i = li * grid.rows() + grid.myRow();
                local[static_cast<std::size_t>(li + lj * ld)] = full[static_cast<std::size_t>(i + j * n)];
            }
        }
        return local;
    }

    /// Serial residual, orthogonality and their worst cases on full matrices, by the definitions.
    static void serialMeasures(Index n, const std::vector<double> &a, const std::vector<double> &w,
                               const std::vector<double> &z, double &residual, double &orthogonality,
                               double &worstResidual, double &worstPair)
    {
        double sumR = 0.0, sumA = 0.0, sumG = 0.0;
        worstResidual = 0.0;
        worstPair = 0.0;
        for (Index j = 0; j < n; ++j)
        {
            double sumColumn = 0.0;  // ||A z_j - w_j z_j||^2
            for (Index i = 0; i < n; ++i)
            {
                double az = 0.0, ztz = 0.0;
                for (Index k = 0; k < n; ++k)
                {
                    az += a[static_cast<std::size_t>(i + k * n)] * z[static_cast<std::size_t>(k + j * n)];
                    ztz += z[static_cast<std::size_t>(k + i * n)] * z[static_cast<std::size_t>(k + j * n)];
                }
                const double rij = az - z[static_cast<std::size_t>(i + j * n)] * w[static_cast<std::size_t>(j)];
                const double gij = ztz - (i == j ? 1.0 : 0.0);
                const double aij = a[static_cast<std::size_t>(i + j * n)];
                sumR += rij * rij;
                sumG += gij * gij;
                sumA += aij * aij;
                sumColumn += rij * rij;
                worstPair = std::max(worstPair, std::abs(gij));
            }
            worstResidual = std::max(worstResidual, std::sqrt(sumColumn));
        }
        residual = std::sqrt(sumR) / std::sqrt(sumA);
        orthogonality = std::sqrt(sumG) / static_cast<double>(n);
        worstResidual /= std::sqrt(sumA);
    }

    /// Whether @p value is within a relative @p tolerance of @p expected.
    static bool close(double value, double expected, double tolerance)
    {
        return std::abs(value - expected) <= tolerance * std::abs(expected);
    }

    /// "<name> <value> vs <expected>", for the failure lines.
    static std::string versus(const std::string &name, double value, double expected)
    {
        char text[160];
        std::snprintf(text, sizeof(text), "%s %.6e vs %.6e", name.c_str(), value, expected);
        return text;
    }

    /// ascending and eigenvalueError, on this process (no MPI involved).
    static void runPlainChecks()
    {
        const Index n = 37;
        std::vector<double> lambda, w;
        Checks::check(Verification::serialEigensystem(n, TestMatrix::full(n, 31), lambda, nullptr) == 0,
                      "plain checks: DSYEVD failed");
        Checks::check(Verification::ascending(lambda.data(), n), "ascending: LAPACK's eigenvalues are not");
        Checks::check(Verification::ascending(lambda.data(), 0) && Verification::ascending(lambda.data(), 1),
                      "ascending: n = 0 or 1 must be ascending");
        w = lambda;
        std::swap(w[3], w[4]);
        Checks::check(!Verification::ascending(w.data(), n), "ascending: two exchanged eigenvalues not found");
        w = lambda;
        w[n - 1] = std::numeric_limits<double>::quiet_NaN();
        Checks::check(!Verification::ascending(w.data(), n), "ascending: a NaN not found");

        Checks::check(Verification::eigenvalueError(lambda.data(), lambda.data(), n) == 0.0,
                      "eigenvalueError: not 0 for equal eigenvalues");
        double scale = 0.0;
        for (const double value : lambda)
        {
            scale = std::max(scale, std::abs(value));
        }
        const double shift = std::ldexp(1.0, -30);  // lambda_2 + 2^-30 is exact for |lambda_2| < 2^22
        w = lambda;
        w[2] += shift;
        const double error = Verification::eigenvalueError(w.data(), lambda.data(), n);
        Checks::check(error == shift / scale, versus("eigenvalueError:", error, shift / scale));
        w[2] = std::numeric_limits<double>::quiet_NaN();
        Checks::check(std::isnan(Verification::eigenvalueError(w.data(), lambda.data(), n)),
                      "eigenvalueError: NaN not propagated");
    }

    /// Both checks for one grid order and several matrix sizes.
    static void runCases(GridOrder order, int rank)
    {
        const ProcessGrid grid(MPI_COMM_WORLD, order);
        const std::string where0 = std::string("order ") + ProcessGrid::orderLetter(order) + ", grid " +
                                   std::to_string(grid.rows()) + " x " + std::to_string(grid.cols());

        for (const Index n : {1, 7, 37, 100})
        {
            const std::string where = where0 + ", n = " + std::to_string(n);
            const Index localRows = Math::cyclicCount(n, grid.rows(), grid.myRow());
            const Index ld = localRows + 5;  // padded

            // 1. Known answer for arbitrary A, Z, w.
            {
                const std::vector<double> a = TestMatrix::full(n, 11);
                const std::vector<double> z = TestMatrix::full(n, 12);
                std::vector<double> w(static_cast<std::size_t>(n));
                for (Index j = 0; j < n; ++j)
                {
                    w[static_cast<std::size_t>(j)] = 0.25 * static_cast<double>(j) - 1.0;
                }
                double serialResidual = 0.0, serialOrthogonality = 0.0, serialWorstResidual = 0.0,
                       serialWorstPair = 0.0;
                serialMeasures(n, a, w, z, serialResidual, serialOrthogonality, serialWorstResidual,
                               serialWorstPair);

                const std::vector<double> aLocal = localPart(grid, n, a, ld);
                const std::vector<double> zLocal = localPart(grid, n, z, ld);
                const double residual =
                    Verification::relativeResidual(grid, n, aLocal.data(), ld, w.data(), zLocal.data(), ld);
                const double orthogonality = Verification::orthogonalityError(grid, n, zLocal.data(), ld);

                const double dr = std::abs(residual - serialResidual) / serialResidual;
                const double dg = std::abs(orthogonality - serialOrthogonality) / serialOrthogonality;
                Checks::check(dr < 1e-12, where + ": residual " + std::to_string(residual) + " vs serial " +
                                              std::to_string(serialResidual));
                Checks::check(dg < 1e-12, where + ": orthogonality " + std::to_string(orthogonality) + " vs serial " +
                                              std::to_string(serialOrthogonality));

                const double sampledResidual = Verification::sampledResidual(grid, n, aLocal.data(), ld, w.data(),
                                                                             zLocal.data(), ld, kSamples);
                const double sampledOrthogonality =
                    Verification::sampledOrthogonalityError(grid, n, zLocal.data(), ld, kSamples);
                Checks::check(withinFactorTwo(sampledResidual, residual),
                              where + ": sampled residual " + std::to_string(sampledResidual) + " vs " +
                                  std::to_string(residual));
                Checks::check(withinFactorTwo(sampledOrthogonality, orthogonality),
                              where + ": sampled orthogonality " + std::to_string(sampledOrthogonality) + " vs " +
                                  std::to_string(orthogonality));

                const double worstResidual =
                    Verification::worstResidual(grid, n, aLocal.data(), ld, w.data(), zLocal.data(), ld);
                const double worstPair = Verification::worstPair(grid, n, zLocal.data(), ld);
                Checks::check(close(worstResidual, serialWorstResidual, 1e-12),
                              where + versus(": worst residual", worstResidual, serialWorstResidual));
                Checks::check(close(worstPair, serialWorstPair, 1e-12),
                              where + versus(": worst pair", worstPair, serialWorstPair));

                const double allResidual =
                    Verification::sampledWorstResidual(grid, n, aLocal.data(), ld, w.data(), zLocal.data(), ld, n);
                const double allPair = Verification::sampledWorstPair(grid, n, zLocal.data(), ld, n);
                Checks::check(close(allResidual, worstResidual, 1e-12),
                              where + versus(": sampled worst residual, all columns,", allResidual, worstResidual));
                Checks::check(close(allPair, worstPair, 1e-12),
                              where + versus(": sampled worst pair, all columns,", allPair, worstPair));

                const Index third = std::max<Index>(n / 3, 1);
                const double partResidual = Verification::sampledWorstResidual(grid, n, aLocal.data(), ld, w.data(),
                                                                               zLocal.data(), ld, third);
                const double partPair = Verification::sampledWorstPair(grid, n, zLocal.data(), ld, third);
                Checks::check(partResidual > 0.0 && partResidual <= worstResidual * (1.0 + 1e-12),
                              where + versus(": sampled worst residual, a third,", partResidual, worstResidual));
                Checks::check(partPair > 0.0 && partPair <= worstPair * (1.0 + 1e-12),
                              where + versus(": sampled worst pair, a third,", partPair, worstPair));
            }

            // 2. Exact eigendecomposition from LAPACK.
            {
                const std::vector<double> a = TestMatrix::full(n, 21);
                std::vector<double> w, z;
                const Lapack::Int info = Verification::serialEigensystem(n, a, w, &z);
                Checks::check(info == 0, where + ": DSYEVD info " + std::to_string(info));

                const std::vector<double> aLocal = localPart(grid, n, a, ld);
                const std::vector<double> zLocal = localPart(grid, n, z, ld);
                const double residual =
                    Verification::relativeResidual(grid, n, aLocal.data(), ld, w.data(), zLocal.data(), ld);
                const double orthogonality = Verification::orthogonalityError(grid, n, zLocal.data(), ld);

                Checks::check(residual < 1e-13, where + ": LAPACK residual " + std::to_string(residual));
                Checks::check(orthogonality < 1e-14, where + ": LAPACK orthogonality " + std::to_string(orthogonality));
                const double sampledResidual = Verification::sampledResidual(grid, n, aLocal.data(), ld, w.data(),
                                                                             zLocal.data(), ld, kSamples);
                const double sampledOrthogonality =
                    Verification::sampledOrthogonalityError(grid, n, zLocal.data(), ld, kSamples);
                Checks::check(sampledResidual < 1e-13,
                              where + ": LAPACK sampled residual " + std::to_string(sampledResidual));
                Checks::check(sampledOrthogonality < 1e-14,
                              where + ": LAPACK sampled orthogonality " + std::to_string(sampledOrthogonality));
                const double worstResidual =
                    Verification::worstResidual(grid, n, aLocal.data(), ld, w.data(), zLocal.data(), ld);
                const double worstPair = Verification::worstPair(grid, n, zLocal.data(), ld);
                Checks::check(worstResidual < 1e-13, where + ": LAPACK worst residual " + std::to_string(worstResidual));
                Checks::check(worstPair < 1e-13, where + ": LAPACK worst pair " + std::to_string(worstPair));
                if (rank == 0 && n == 100)
                {
                    std::printf("%s: DSYEVD residual %.2e, orthogonality %.2e (sampled %.2e, %.2e); "
                                "worst residual %.2e, worst pair %.2e\n",
                                where.c_str(), residual, orthogonality, sampledResidual, sampledOrthogonality,
                                worstResidual, worstPair);
                }

                if (n < 7)
                {
                    continue;
                }

                // 3. Spoilt: z_5 := z_5 + 1e-6 z_6.
                constexpr double kSpoil = 1e-6;
                std::vector<double> spoilt = z;
                for (Index i = 0; i < n; ++i)
                {
                    spoilt[static_cast<std::size_t>(i + 5 * n)] += kSpoil * z[static_cast<std::size_t>(i + 6 * n)];
                }
                const std::vector<double> sLocal = localPart(grid, n, spoilt, ld);
                double sumA = 0.0;
                for (const double value : a)
                {
                    sumA += value * value;
                }
                const double expectedResidual = kSpoil * std::abs(w[6] - w[5]) / std::sqrt(sumA);

                const double spoiltResidual =
                    Verification::worstResidual(grid, n, aLocal.data(), ld, w.data(), sLocal.data(), ld);
                const double spoiltPair = Verification::worstPair(grid, n, sLocal.data(), ld);
                Checks::check(close(spoiltPair, kSpoil, 1e-6), where + versus(": spoilt worst pair", spoiltPair, kSpoil));
                Checks::check(close(spoiltResidual, expectedResidual, 1e-6),
                              where + versus(": spoilt worst residual", spoiltResidual, expectedResidual));
                const double allResidual =
                    Verification::sampledWorstResidual(grid, n, aLocal.data(), ld, w.data(), sLocal.data(), ld, n);
                const double allPair = Verification::sampledWorstPair(grid, n, sLocal.data(), ld, n);
                Checks::check(close(allPair, kSpoil, 1e-6),
                              where + versus(": spoilt sampled worst pair, all columns,", allPair, kSpoil));
                Checks::check(close(allResidual, expectedResidual, 1e-6),
                              where + versus(": spoilt sampled worst residual, all columns,", allResidual,
                                             expectedResidual));
                // Collective: on every process, printed by rank 0.
                const double spoiltOrthogonality = Verification::orthogonalityError(grid, n, sLocal.data(), ld);
                const double spoiltFrobenius =
                    Verification::relativeResidual(grid, n, aLocal.data(), ld, w.data(), sLocal.data(), ld);
                if (rank == 0 && n == 100)
                {
                    std::printf("%s: z_5 += 1e-6 z_6: worst pair %.2e, orthogonality %.2e; worst residual %.2e, "
                                "residual %.2e\n",
                                where.c_str(), spoiltPair, spoiltOrthogonality, spoiltResidual, spoiltFrobenius);
                }

                // 4. A NaN in Z.
                std::vector<double> withNaN = z;
                withNaN[static_cast<std::size_t>(2 + 3 * n)] = std::numeric_limits<double>::quiet_NaN();
                const std::vector<double> nLocal = localPart(grid, n, withNaN, ld);
                Checks::check(std::isnan(Verification::worstResidual(grid, n, aLocal.data(), ld, w.data(),
                                                                      nLocal.data(), ld)),
                              where + ": NaN in Z, worst residual not NaN");
                Checks::check(std::isnan(Verification::worstPair(grid, n, nLocal.data(), ld)),
                              where + ": NaN in Z, worst pair not NaN");
                Checks::check(std::isnan(Verification::sampledWorstResidual(grid, n, aLocal.data(), ld, w.data(),
                                                                             nLocal.data(), ld, n)),
                              where + ": NaN in Z, sampled worst residual not NaN");
                Checks::check(std::isnan(Verification::sampledWorstPair(grid, n, nLocal.data(), ld, n)),
                              where + ": NaN in Z, sampled worst pair not NaN");
            }
        }
    }

public:
    VerificationTest() = delete;

    /// Runs all checks; returns the exit code.
    static int run(int argc, char **argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
        int rank = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);

        runPlainChecks();
        runCases(GridOrder::ColumnMajor, rank);
        runCases(GridOrder::RowMajor, rank);

        const int result = Checks::summarise("verification tools");
        MPI_Finalize();
        return result;
    }
};

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::VerificationTest::run(argc, argv);
}
