/**
 * @file test_large_leading_dimension.cpp
 * @brief PentaSolver with leading dimensions so large that the local arrays
 *        hold more than 2^31 doubles (doc/C++PORT.md, step 6.3).
 *
 * A and Z get the leading dimension ld = max(layout.ld(), ceil(2^31 /
 * (columns - 1))), columns = layout.colCapacity(): the last local column
 * starts at or beyond 2^31 doubles, so any 32-bit offset j * ld overflows.
 * The arrays are mapped without being touched (LargeArray: about 16 GiB each
 * per process for the default n); only the pages the solver reads or writes
 * become resident. Checks:
 *  - the residual and the orthogonality error below 1e-12, computed on
 *    compact copies (Verification uses PBLAS, whose LP64 offsets would
 *    overflow with this ld);
 *  - the peak resident memory below kPeakLimitMiB on every process: the
 *    solver touches the local parts of A and Z, not their padding (D31);
 *    one array touched throughout would be about 16 times more.
 * Runs on 1, 2 and 4 processes, with each method for T (one process: the
 * divide-and-conquer's copy path of DivideAndConquer::redistribute; more:
 * its alltoallv path).
 *
 * "--n N": matrix size N instead of kDefaultN (ld follows from N).
 * "--penta-eigensolver dc|bii": the method for T (Options::pentaEigensolver;
 * default: the library's default, B&II).
 *
 * Exit code 77 (CTest: skipped) on every rank if the arrays cannot be mapped
 * (e.g. Linux with vm.overcommit_memory = 2); otherwise 0 if all checks pass.
 */
#include "Checks.hpp"
#include "EigenExa/PentaSolver.hpp"
#include "LargeArray.hpp"
#include "Math.hpp"
#include "ProcessGrid.hpp"
#include "ResidentMemory.hpp"
#include "TestMatrix.hpp"
#include "Verification.hpp"

#include <mpi.h>

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// The test of large leading dimensions (static members only).
class LargeLeadingDimensionTest
{
private:
    /// Default matrix size: few local columns, so that the touched pages stay
    /// few even with transparent huge pages (one 2 MiB page per column).
    static constexpr Index kDefaultN = 200;

    /// The seed of the test matrix.
    static constexpr std::uint64_t kSeed = 63;

    /// The local arrays exceed this many doubles (2^31).
    static constexpr Index kElements = Index{1} << 31;

    /// Upper limit of the peak resident memory per process, MiB.
    static constexpr double kPeakLimitMiB = 1024.0;

    /// Exit code of a skipped test (CTest's SKIP_RETURN_CODE).
    static constexpr int kSkipped = 77;

    /// Matrix size from the command line ("--n N"), or kDefaultN.
    static Index matrixSize(int argc, char **argv)
    {
        for (int k = 1; k + 1 < argc; ++k)
        {
            if (std::string(argv[k]) == "--n")
            {
                return static_cast<Index>(std::stoll(argv[k + 1]));
            }
        }
        return kDefaultN;
    }

    /// The leading dimension: the last local column starts at or beyond kElements.
    static Index largeLd(const LocalLayout &layout)
    {
        const Index columns = std::max<Index>(layout.colCapacity() - 1, 1);
        return std::max(layout.ld(), Math::ceilDiv(kElements, columns));
    }

    /// The method for T from the command line ("--penta-eigensolver dc|bii"), or the library's default.
    static PentaSolver::PentaEigensolver pentaEigensolver(int argc, char **argv)
    {
        PentaSolver::PentaEigensolver method = PentaSolver::Options{}.pentaEigensolver;
        for (int k = 1; k + 1 < argc; ++k)
        {
            if (std::string(argv[k]) == "--penta-eigensolver")
            {
                const std::string value = argv[k + 1];
                Checks::check(value == "dc" || value == "bii", "--penta-eigensolver must be dc or bii");
                method = value == "dc" ? PentaSolver::PentaEigensolver::DivideAndConquer
                                       : PentaSolver::PentaEigensolver::BisectAndInvIter;
            }
        }
        return method;
    }

    /// Solves with ld, checks accuracy and resident memory; false if the arrays could not be mapped.
    static bool solve(Index n, PentaSolver::PentaEigensolver method, int rank)
    {
        PentaSolver::Options options;
        options.pentaEigensolver = method;
        PentaSolver solver(MPI_COMM_WORLD, options);
        const LocalLayout layout = solver.layout(n);
        const Index ld = largeLd(layout);
        const Index count = ld * layout.colCapacity();
        LargeArray a(count), z(count);
        if (!Checks::everywhere(a.data() != nullptr && z.data() != nullptr))
        {
            if (rank == 0)
            {
                std::printf("SKIPPED: could not map two arrays of %lld doubles per process\n",
                            static_cast<long long>(count));
            }
            return false;
        }

        TestMatrix::fillLocal(n, kSeed, layout.gridRows(), layout.gridCols(), layout.myGridRow(), layout.myGridCol(),
                              a.data(), ld);
        std::vector<double> w(static_cast<std::size_t>(n));
        solver.solve(n, a.data(), ld, w.data(), z.data(), ld);

        double peak = ResidentMemory::peakMiB();
        MPI_Allreduce(MPI_IN_PLACE, &peak, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        Checks::check(peak < kPeakLimitMiB, "peak resident memory " + std::to_string(peak) + " MiB");

        // Compact copies for the verification (the local part of Z; A anew).
        const Index compactLd = layout.ld();
        std::vector<double> zCompact(static_cast<std::size_t>(compactLd * layout.colCapacity()));
        for (Index j = 0; j < layout.localCols(); ++j)
        {
            std::copy_n(&z.data()[j * ld], layout.localRows(), &zCompact[static_cast<std::size_t>(j * compactLd)]);
        }
        const std::vector<double> aCompact = TestMatrix::local(n, kSeed, layout, compactLd);
        const ProcessGrid grid(MPI_COMM_WORLD, solver.options().gridOrder);
        const double residual =
            Verification::relativeResidual(grid, n, aCompact.data(), compactLd, w.data(), zCompact.data(), compactLd);
        const double orthogonality = Verification::orthogonalityError(grid, n, zCompact.data(), compactLd);
        Checks::check(residual < 1e-12, "residual " + std::to_string(residual));
        Checks::check(orthogonality < 1e-12, "orthogonality " + std::to_string(orthogonality));

        if (rank == 0)
        {
            const double gib = static_cast<double>(count) * sizeof(double) / (1024.0 * 1024.0 * 1024.0);
            std::printf("n = %lld on a %d x %d grid, %s, ld = %lld: two arrays of %.1f GiB per process (last column "
                        "at %lld doubles); peak resident memory %.0f MiB (maximum over the processes); residual "
                        "%.1e, orthogonality %.1e\n",
                        static_cast<long long>(n), layout.gridRows(), layout.gridCols(),
                        method == PentaSolver::PentaEigensolver::DivideAndConquer ? "D&C" : "B&II",
                        static_cast<long long>(ld),
                        gib, static_cast<long long>(ld * (layout.colCapacity() - 1)), peak, residual, orthogonality);
        }
        return true;
    }

public:
    LargeLeadingDimensionTest() = delete;

    /// Runs the test; returns the exit code.
    static int run(int argc, char **argv)
    {
        MPI_Init(&argc, &argv);
        int rank = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        const Index n = matrixSize(argc, argv);
        const bool mapped = solve(n, pentaEigensolver(argc, argv), rank);
        const int result = mapped ? Checks::summarise("PentaSolver with large leading dimensions")
                                  : kSkipped;
        MPI_Finalize();
        return result;
    }
};

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::LargeLeadingDimensionTest::run(argc, argv);
}
