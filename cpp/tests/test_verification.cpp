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
 * Returns 0 on every rank if all checks pass.
 */
#include "Lapack.hpp"
#include "ProcessGrid.hpp"
#include "TestMatrix.hpp"
#include "Verification.hpp"

#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

using namespace EigenExa;
using namespace EigenExa::Testing;

namespace
{

int failures = 0;

void check(bool condition, const std::string& what, int rank)
{
    if (!condition)
    {
        std::fprintf(stderr, "rank %d: FAILED: %s\n", rank, what.c_str());
        ++failures;
    }
}

/// Local part of a full column-major n x n matrix, with leading dimension ld.
std::vector<double> localPart(const ProcessGrid& grid, Index n, const std::vector<double>& full,
                              Index ld)
{
    const Index localRows = TestMatrix::cyclicLocalCount(n, grid.rows(), grid.myRow());
    const Index localCols = TestMatrix::cyclicLocalCount(n, grid.cols(), grid.myCol());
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

std::vector<double> fullTestMatrix(Index n, std::uint64_t seed)
{
    std::vector<double> a(static_cast<std::size_t>(n * n));
    for (Index j = 0; j < n; ++j)
    {
        for (Index i = 0; i < n; ++i)
        {
            a[static_cast<std::size_t>(i + j * n)] = TestMatrix::element(seed, i, j);
        }
    }
    return a;
}

/// Serial residual and orthogonality on full matrices, by the definitions.
void serialMeasures(Index n, const std::vector<double>& a, const std::vector<double>& w,
                    const std::vector<double>& z, double& residual, double& orthogonality)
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

/// All eigenvalues (ascending) and eigenvectors of a full symmetric matrix (DSYEVD).
void eigendecomposition(Index n, std::vector<double> a, std::vector<double>& w,
                        std::vector<double>& z)
{
    const Lapack::Int nn = n;
    w.assign(static_cast<std::size_t>(n), 0.0);
    Lapack::Int lwork = -1, liwork = -1, info = 0, iworkQuery = 0;
    double workQuery = 0.0;
    dsyevd_("V", "L", &nn, a.data(), &nn, w.data(), &workQuery, &lwork, &iworkQuery, &liwork, &info,
            1, 1);
    lwork = static_cast<Lapack::Int>(workQuery);
    liwork = iworkQuery;
    std::vector<double> work(static_cast<std::size_t>(lwork));
    std::vector<Lapack::Int> iwork(static_cast<std::size_t>(liwork));
    dsyevd_("V", "L", &nn, a.data(), &nn, w.data(), work.data(), &lwork, iwork.data(), &liwork,
            &info, 1, 1);
    if (info != 0)
    {
        std::fprintf(stderr, "dsyevd failed with info = %lld\n", static_cast<long long>(info));
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    z = std::move(a);
}

void runCases(GridOrder order, int rank)
{
    const ProcessGrid grid(MPI_COMM_WORLD, order);
    const std::string where0 = std::string("order ") + (order == GridOrder::RowMajor ? 'R' : 'C') +
                               ", grid " +
                               std::to_string(grid.rows()) + " x " + std::to_string(grid.cols());

    for (const Index n : {1, 7, 37, 100})
    {
        const std::string where = where0 + ", n = " + std::to_string(n);
        const Index localRows = TestMatrix::cyclicLocalCount(n, grid.rows(), grid.myRow());
        const Index ld = localRows + 5;  // padded

        // 1. Known answer for arbitrary A, Z, w.
        {
            const std::vector<double> a = fullTestMatrix(n, 11);
            const std::vector<double> z = fullTestMatrix(n, 12);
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
            check(dr < 1e-12, where + ": residual " + std::to_string(residual) + " vs serial " +
                                  std::to_string(serialResidual), rank);
            check(dg < 1e-12, where + ": orthogonality " + std::to_string(orthogonality) +
                                  " vs serial " + std::to_string(serialOrthogonality), rank);
        }

        // 2. Exact eigendecomposition from LAPACK.
        {
            const std::vector<double> a = fullTestMatrix(n, 21);
            std::vector<double> w, z;
            eigendecomposition(n, a, w, z);

            const std::vector<double> aLocal = localPart(grid, n, a, ld);
            const std::vector<double> zLocal = localPart(grid, n, z, ld);
            const double residual =
                Verification::relativeResidual(grid, n, aLocal.data(), ld, w.data(), zLocal.data(), ld);
            const double orthogonality = Verification::orthogonalityError(grid, n, zLocal.data(), ld);

            check(residual < 1e-13, where + ": LAPACK residual " + std::to_string(residual), rank);
            check(orthogonality < 1e-14, where + ": LAPACK orthogonality " + std::to_string(orthogonality), rank);
            if (rank == 0 && n == 100)
            {
                std::printf("%s: DSYEVD residual %.2e, orthogonality %.2e\n", where.c_str(), residual,
                            orthogonality);
            }
        }
    }
}

}  // namespace

int main(int argc, char** argv)
{
    int provided = MPI_THREAD_SINGLE;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    runCases(GridOrder::ColumnMajor, rank);
    runCases(GridOrder::RowMajor, rank);

    int totalFailures = 0;
    MPI_Allreduce(&failures, &totalFailures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (rank == 0 && totalFailures == 0)
    {
        std::printf("verification tools: all checks passed\n");
    }
    MPI_Finalize();
    return totalFailures == 0 ? 0 : 1;
}
