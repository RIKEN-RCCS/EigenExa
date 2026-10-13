/**
 * @file test_penta_solver.cpp
 * @brief Tests of EigenExa::PentaSolver (step 1.5: the C++ driver around the
 *        Fortran stages).
 *
 * Default mode, in builds with the Fortran stages: for both grid orders,
 * several block sizes and matrix sizes n = 1 .. 400 (test matrices), with
 * leading dimensions larger than layout(n).ld(), and with small and large
 * matrices (magnitudes 1e-150 .. 1e100):
 *  - PentaSolver::solve gives bit-for-bit the eigenvalues and eigenvectors
 *    of the reference's eigen_sx on the same input, except for matrices that
 *    the port's scaling scales (outside [2^-200, 8.2e76], D15);
 *  - the residual and the orthogonality error are below 1e-12;
 *  - layout(n) equals a LocalLayout built from the solver's process grid;
 *  - the stage times (lastTimings()) are non-negative and add up to at most
 *    the total.
 * Without the Fortran stages (ILP64 builds): only the layout check.
 *
 * --log-timings: one solve with Options::logTimings (CTest checks the INFO line).
 *
 * Other modes end the job through Log::fail; CTest checks the message:
 *   --solve-unavailable  solve() in a build without the Fortran stages;
 *   --nan                a NaN in the matrix;
 *   --small-lda          lda below layout(n).ld();
 *   --odd-block-size     an odd reduction block size (D22);
 *   --threads            a different number of OpenMP threads per process
 *                        (2+ processes).
 *
 * Returns 0 on every rank if all checks pass.
 */
#include "EigenExa/Config.hpp"
#include "EigenExa/PentaSolver.hpp"
#include "ProcessGrid.hpp"
#include "TestMatrix.hpp"
#include "Verification.hpp"

#if EIGENEXA_HAVE_FORTRAN_STAGES
#include "Reference.hpp"
#endif

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <initializer_list>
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

/// @p magnitude times the test matrix with seed @p seed in the local layout, leading dimension @p ld.
std::vector<double> testMatrix(Index n, std::uint64_t seed, const LocalLayout& layout, Index ld,
                               double magnitude = 1.0)
{
    std::vector<double> a(static_cast<std::size_t>(ld * layout.colCapacity()), 0.0);
    TestMatrix::fillLocal(n, seed, layout.gridRows(), layout.gridCols(), layout.myGridRow(), layout.myGridCol(),
                          a.data(), ld);
    if (magnitude != 1.0)
    {
        for (double& value : a)
        {
            value *= magnitude;
        }
    }
    return a;
}

/// layout(n) of the solver equals the LocalLayout of its process grid.
void checkLayout(const PentaSolver& solver, const ProcessGrid& grid)
{
    for (const Index n : {1, 2, 5, 100, 1000, 12345})
    {
        const LocalLayout got = solver.layout(n);
        const LocalLayout expected(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(),
                                   solver.options().backTransformBlockSize);
        check(got.ld() == expected.ld() && got.colCapacity() == expected.colCapacity() &&
                  got.localRows() == expected.localRows() && got.localCols() == expected.localCols(),
              "layout(" + std::to_string(n) + ")");
    }
}

#if EIGENEXA_HAVE_FORTRAN_STAGES

/// Result of one solve: eigenvalues and the local part of the eigenvectors.
struct Solution
{
    std::vector<double> w;
    std::vector<double> z;
};

/// Solves with PentaSolver (a solver alive only during this call).
Solution solveWithPentaSolver(Index n, std::uint64_t seed, const PentaSolver::Options& options, Index extraLd,
                              double magnitude, double& residual, double& orthogonality)
{
    PentaSolver solver(MPI_COMM_WORLD, options);
    const LocalLayout layout = solver.layout(n);
    const Index ld = layout.ld() + extraLd;
    std::vector<double> a = testMatrix(n, seed, layout, ld, magnitude);
    Solution s{std::vector<double>(static_cast<std::size_t>(n)),
               std::vector<double>(static_cast<std::size_t>(ld * layout.colCapacity()))};
    solver.solve(n, a.data(), ld, s.w.data(), s.z.data(), ld);

    // Stage times: non-negative, and together not more than the total.
    const PentaSolver::Timings& t = solver.lastTimings();
    check(t.scaling >= 0.0 && t.reduction >= 0.0 && t.divideAndConquer >= 0.0 && t.backTransformation >= 0.0 &&
              t.scaling + t.reduction + t.divideAndConquer + t.backTransformation <= t.total,
          "stage times, n = " + std::to_string(n));

    const ProcessGrid grid(MPI_COMM_WORLD, options.gridOrder);
    a = testMatrix(n, seed, layout, ld, magnitude);
    residual = Verification::relativeResidual(grid, n, a.data(), ld, s.w.data(), s.z.data(), ld);
    orthogonality = Verification::orthogonalityError(grid, n, s.z.data(), ld);
    return s;
}

/// Solves with the reference's eigen_sx (eigen_init / eigen_free around it).
Solution solveWithReference(Index n, std::uint64_t seed, const PentaSolver::Options& options, Index extraLd,
                            double magnitude, const LocalLayout& layout)
{
    eigenexa_reference_init(static_cast<int>(MPI_Comm_c2f(MPI_COMM_WORLD)),
                            options.gridOrder == GridOrder::RowMajor ? 'R' : 'C');
    const Index ld = layout.ld() + extraLd;
    std::vector<double> a = testMatrix(n, seed, layout, ld, magnitude);
    Solution s{std::vector<double>(static_cast<std::size_t>(n)),
               std::vector<double>(static_cast<std::size_t>(ld * layout.colCapacity()))};
    eigenexa_reference_sx(static_cast<int>(n), a.data(), static_cast<int>(ld), s.w.data(), s.z.data(),
                          static_cast<int>(ld), static_cast<int>(options.reductionBlockSize),
                          static_cast<int>(options.backTransformBlockSize));
    eigenexa_reference_free();
    return s;
}

/// PentaSolver and eigen_sx agree bit for bit; accuracy as the reference.
void compareWithReference()
{
    struct Case
    {
        GridOrder order;
        Index reductionBlockSize;
        Index backTransformBlockSize;
        Index extraLd;
        double magnitude;  // the matrix is the test matrix times this (scaling stage)
        bool sameAsReference;  // compared bit for bit with eigen_sx (false where the scaling differs, D15)
    };
    const Case cases[] = {
        {GridOrder::ColumnMajor, 48, 128, 0, 1.0, true},
        {GridOrder::RowMajor, 48, 128, 0, 1.0, true},
        {GridOrder::ColumnMajor, 32, 64, 0, 1.0, true},
        // Extra padding by a multiple of 8: the reference's Intel-compiled
        // code assumes 64-byte aligned columns (doc/C++PORT.md, D14).
        {GridOrder::ColumnMajor, 48, 128, 32, 1.0, true},
        // Small and large matrices inside the scaling bounds [2^-200, 8.2e76]:
        // neither the port nor the reference scales them.
        {GridOrder::ColumnMajor, 48, 128, 0, 1e-50, true},
        {GridOrder::RowMajor, 48, 128, 0, 1e70, true},
        // Outside the bounds the port scales by a power of two (D15), so the
        // results differ from eigen_sx; only the accuracy is checked. For
        // 1e-150 the reference returns NaN, for 1e-70 it does not scale.
        {GridOrder::ColumnMajor, 48, 128, 0, 1e-70, false},
        {GridOrder::ColumnMajor, 48, 128, 0, 1e-150, false},
        {GridOrder::RowMajor, 48, 128, 0, 1e100, false},
    };
    int compared = 0;
    for (const Case& c : cases)
    {
        PentaSolver::Options options;
        options.gridOrder = c.order;
        options.reductionBlockSize = c.reductionBlockSize;
        options.backTransformBlockSize = c.backTransformBlockSize;
        for (const Index n : {1, 2, 3, 4, 5, 8, 16, 47, 100, 211, 400})
        {
            const std::uint64_t seed = 1000 + static_cast<std::uint64_t>(n);
            const std::string where = std::string("order ") + (c.order == GridOrder::RowMajor ? 'R' : 'C') +
                                      ", blocks " + std::to_string(c.reductionBlockSize) + "/" +
                                      std::to_string(c.backTransformBlockSize) + ", ld + " +
                                      std::to_string(c.extraLd) +
                                      (c.magnitude != 1.0 ? ", magnitude " + std::to_string(c.magnitude) : "") +
                                      ", n = " + std::to_string(n);

            // Progress, so that the output of a crashed run shows the case.
            if (rank == 0)
            {
                std::printf("%s: PentaSolver\n", where.c_str());
                std::fflush(stdout);
            }
            double residual = 0.0, orthogonality = 0.0;
            const Solution port = solveWithPentaSolver(n, seed, options, c.extraLd, c.magnitude, residual,
                                                       orthogonality);

            check(residual < 1e-12, where + ": residual " + std::to_string(residual));
            check(orthogonality < 1e-12, where + ": orthogonality " + std::to_string(orthogonality));
            if (!c.sameAsReference)
            {
                continue;
            }

            const ProcessGrid grid(MPI_COMM_WORLD, c.order);
            const LocalLayout layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(),
                                     c.backTransformBlockSize);
            if (rank == 0)
            {
                std::printf("%s: eigen_sx\n", where.c_str());
                std::fflush(stdout);
            }
            const Solution reference = solveWithReference(n, seed, options, c.extraLd, c.magnitude, layout);

            // Bit-for-bit comparison; the largest difference is reported if any.
            double maxDiffW = 0.0;
            for (std::size_t i = 0; i < port.w.size(); ++i)
            {
                if (std::memcmp(&port.w[i], &reference.w[i], sizeof(double)) != 0)
                {
                    maxDiffW = std::max(maxDiffW, std::isnan(port.w[i] - reference.w[i])
                                                      ? HUGE_VAL
                                                      : std::abs(port.w[i] - reference.w[i]));
                }
            }
            const Index ld = layout.ld() + c.extraLd;
            double maxDiffZ = 0.0;
            for (Index j = 0; j < layout.localCols(); ++j)
            {
                for (Index i = 0; i < layout.localRows(); ++i)
                {
                    const double p = port.z[static_cast<std::size_t>(i + j * ld)];
                    const double r = reference.z[static_cast<std::size_t>(i + j * ld)];
                    if (std::memcmp(&p, &r, sizeof(double)) != 0)
                    {
                        maxDiffZ = std::max(maxDiffZ, std::isnan(p - r) ? HUGE_VAL : std::abs(p - r));
                    }
                }
            }
            check(maxDiffW == 0.0, where + ": eigenvalues differ from eigen_sx (max difference " +
                                       std::to_string(maxDiffW) + ")");
            check(maxDiffZ == 0.0, where + ": eigenvectors differ from eigen_sx (max difference " +
                                       std::to_string(maxDiffZ) + ")");
            ++compared;
        }
    }
    if (rank == 0)
    {
        std::printf("%d solves compared with eigen_sx (the others checked for accuracy)\n", compared);
    }
}

#endif  // EIGENEXA_HAVE_FORTRAN_STAGES

/// Runs one of the modes that are expected to end in Log::fail.
void runFailureMode(const std::string& mode)
{
    if (mode == "--odd-block-size")
    {
        PentaSolver::Options options;
        options.reductionBlockSize = 47;
        PentaSolver solver(MPI_COMM_WORLD, options);
        std::printf("rank %d: mode %s did not fail\n", rank, mode.c_str());
        return;
    }
    const Index n = 10;
    PentaSolver solver(MPI_COMM_WORLD);
    const LocalLayout layout = solver.layout(n);
    std::vector<double> a = testMatrix(n, 1, layout, layout.ld());
    std::vector<double> w(static_cast<std::size_t>(n));
    std::vector<double> z(a.size());
    Index ld = layout.ld();
    if (mode == "--small-lda")
    {
        ld = layout.ld() - 1;
    }
    else if (mode == "--threads")
    {
        omp_set_num_threads(1 + rank % 2);
    }
    else if (mode == "--nan")
    {
        // Global element (0, n-1): the scaling checks the upper triangle.
        if (layout.rowOwner(0) == layout.myGridRow() && layout.colOwner(n - 1) == layout.myGridCol())
        {
            a[static_cast<std::size_t>(layout.localRow(0) + layout.localCol(n - 1) * ld)] = std::nan("");
        }
    }
    solver.solve(n, a.data(), ld, w.data(), z.data(), ld);
    std::printf("rank %d: mode %s did not fail\n", rank, mode.c_str());
}

}  // namespace

int main(int argc, char** argv)
{
    int provided = MPI_THREAD_SINGLE;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    if (argc > 1 && std::strcmp(argv[1], "--log-timings") == 0)
    {
        // One solve with Options::logTimings; CTest checks the INFO line.
        {
            PentaSolver::Options options;
            options.logTimings = true;
            PentaSolver solver(MPI_COMM_WORLD, options);
            const Index n = 100;
            const LocalLayout layout = solver.layout(n);
            std::vector<double> a = testMatrix(n, 1, layout, layout.ld());
            std::vector<double> w(static_cast<std::size_t>(n));
            std::vector<double> z(a.size());
            solver.solve(n, a.data(), layout.ld(), w.data(), z.data(), layout.ld());
        }
        MPI_Finalize();
        return 0;
    }
    else if (argc > 1)
    {
        runFailureMode(argv[1]);
        MPI_Finalize();
        return 1;
    }

    {
        const PentaSolver solver(MPI_COMM_WORLD);
        const ProcessGrid grid(MPI_COMM_WORLD, GridOrder::ColumnMajor);
        checkLayout(solver, grid);
    }
#if EIGENEXA_HAVE_FORTRAN_STAGES
    compareWithReference();
#endif

    int totalFailures = 0;
    MPI_Allreduce(&failures, &totalFailures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (rank == 0)
    {
        std::printf("PentaSolver: %s\n", totalFailures == 0 ? "all checks passed" : "FAILED");
    }
    MPI_Finalize();
    return totalFailures == 0 ? 0 : 1;
}
