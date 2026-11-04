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
#include <string>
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

    /// Serial residual and orthogonality on full matrices, by the definitions.
    static void serialMeasures(Index n, const std::vector<double> &a, const std::vector<double> &w,
                               const std::vector<double> &z, double &residual, double &orthogonality)
    {
        double sumR = 0.0, sumA = 0.0, sumG = 0.0;
        for (Index j = 0; j < n; ++j)
        {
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
            }
        }
        residual = std::sqrt(sumR) / std::sqrt(sumA);
        orthogonality = std::sqrt(sumG) / static_cast<double>(n);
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
                double serialResidual = 0.0, serialOrthogonality = 0.0;
                serialMeasures(n, a, w, z, serialResidual, serialOrthogonality);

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
                if (rank == 0 && n == 100)
                {
                    std::printf("%s: DSYEVD residual %.2e, orthogonality %.2e (sampled %.2e, %.2e)\n", where.c_str(),
                                residual, orthogonality, sampledResidual, sampledOrthogonality);
                }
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
