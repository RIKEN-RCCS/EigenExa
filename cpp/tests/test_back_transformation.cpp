/**
 * @file test_back_transformation.cpp
 * @brief Tests of the back-transformation (src/BackTransformation.hpp;
 *        roadmap phase 3) against the reference's eigen_common_trbakwy.
 *
 * Step 3.1: matrices whose reflectors are all applied one by one
 * (n < blockSize + 2). For both grid orders, block sizes 256, 64 and 8 and
 * n = 1 .. 257: the reflectors come from the reference's own reduction of a
 * test matrix, Z is another test matrix; the reference and BackTransformation
 * run on identical copies, and
 *  - Z is bit for bit the reference's (also the padding rows);
 *  - beta, normalised in place, is bit for bit the reference's;
 *  - Z has changed (for n >= 4; up to n = 3 the matrix is already
 *    pentadiagonal and Q = I).
 * CTest also runs it with 2 OpenMP threads per process.
 *
 * Needs the Fortran stages (builds with the reference). Returns 0 on every
 * rank if all checks pass.
 */
#include "BackTransformation.hpp"
#include "EigenExa/LocalLayout.hpp"
#include "FortranStages.hpp"
#include "ProcessGrid.hpp"
#include "TestMatrix.hpp"

#include <mpi.h>
#include <omp.h>

#include <cstdio>
#include <cstring>
#include <initializer_list>
#include <string>
#include <utility>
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

/// Whether @p condition holds on every process.
bool everywhere(bool condition)
{
    int value = condition ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &value, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    return value == 1;
}

/// Test matrix with seed @p seed in the local layout (padding rows 0).
std::vector<double> testMatrix(Index n, std::uint64_t seed, const LocalLayout& layout)
{
    std::vector<double> a(static_cast<std::size_t>(layout.localSize()), 0.0);
    TestMatrix::fillLocal(n, seed, layout.gridRows(), layout.gridCols(), layout.myGridRow(), layout.myGridCol(),
                          a.data(), layout.ld());
    return a;
}

/// One comparison with the reference for matrix size @p n and block size @p blockSize.
void checkOne(const ProcessGrid& grid, char order, Index n, Index blockSize)
{
    constexpr Index halfBandwidth = 2;
    const std::string where =
        "order " + std::string(1, order) + ", n = " + std::to_string(n) + ", block size " + std::to_string(blockSize);
    const LocalLayout layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), blockSize);
    const Index ld = layout.ld();

    // Reflectors and beta from the reference's reduction (as in eigen_sx).
    std::vector<double> a = testMatrix(n, 3, layout);
    const Index lde = ((n - 1) / 4 + 1) * 4;
    std::vector<double> d(static_cast<std::size_t>(n));
    std::vector<double> e(static_cast<std::size_t>(2 * lde));
    FortranStages::reduction(n, a.data(), ld, d.data(), e.data(), lde, 48);
    const std::vector<double> beta(e.begin() + lde, e.begin() + lde + n);
    const std::vector<double> z = testMatrix(n, 11, layout);

    std::vector<double> zReference = z;
    std::vector<double> betaReference = beta;
    FortranStages::backTransformation(n, a.data(), ld, zReference.data(), ld, betaReference.data(), blockSize,
                                      halfBandwidth);

    std::vector<double> zPort = z;
    std::vector<double> betaPort = beta;
    BackTransformation backTransformation(grid, n, blockSize, halfBandwidth);
    backTransformation.apply(a.data(), ld, betaPort.data(), zPort.data(), ld);

    check(std::memcmp(zPort.data(), zReference.data(), zPort.size() * sizeof(double)) == 0,
          where + ": Z differs from the reference's");
    check(std::memcmp(betaPort.data(), betaReference.data(), betaPort.size() * sizeof(double)) == 0,
          where + ": beta differs from the reference's");
    const bool changed = std::memcmp(zPort.data(), z.data(), z.size() * sizeof(double)) != 0;
    if (n >= 4)
    {
        const bool changedSomewhere = !everywhere(!changed);
        check(changedSomewhere, where + ": Z unchanged");
    }
}

}  // namespace

int main(int argc, char** argv)
{
    int provided = MPI_THREAD_SINGLE;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // n < blockSize + 2: all reflectors are single (step 3.1).
    const std::vector<std::pair<Index, std::vector<Index>>> cases = {
        {256, {1, 2, 3, 4, 5, 8, 9, 16, 17, 33, 64, 100, 129, 200, 257}},
        {64, {3, 10, 63, 65}},
        {8, {3, 5, 9}},
    };
    int count = 0;
    for (const char order : {'C', 'R'})
    {
        const GridOrder gridOrder = order == 'R' ? GridOrder::RowMajor : GridOrder::ColumnMajor;
        FortranStages::init(MPI_COMM_WORLD, gridOrder);
        {
            const ProcessGrid grid(MPI_COMM_WORLD, gridOrder);
            for (const auto& [blockSize, sizes] : cases)
            {
                for (const Index n : sizes)
                {
                    checkOne(grid, order, n, blockSize);
                    ++count;
                }
            }
        }
        FortranStages::free();
    }

    int totalFailures = 0;
    MPI_Allreduce(&failures, &totalFailures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (rank == 0)
    {
        std::printf("BackTransformation: %d cases with %d thread(s): %s\n", count, omp_get_max_threads(),
                    totalFailures == 0 ? "all bit for bit equal to the reference" : "FAILED");
    }
    MPI_Finalize();
    return totalFailures == 0 ? 0 : 1;
}
