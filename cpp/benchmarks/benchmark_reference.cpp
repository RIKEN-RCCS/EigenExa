/**
 * @file benchmark_reference.cpp
 * @brief Runs the Fortran reference eigen_sx on a test matrix: time, memory, accuracy.
 *
 * Usage (under mpiexec):
 *   benchmark_reference [--n N] [--seed S] [--order C|R] [--mf M] [--mb M]
 *                       [--repeat R] [--check] [--eigenvalues FILE]
 *                       [--tol-residual T] [--tol-orthogonality T]
 *
 *   --n, --seed      test matrix (support/TestMatrix.hpp); default 1000, 1
 *   --order          process grid order; default C
 *   --mf, --mb       block sizes of reduction / back-transformation; default 48, 128
 *   --repeat         number of timed solves (A is refilled before each); default 1
 *   --check          compute residual and orthogonality (support/Verification.hpp)
 *                    and fail if they exceed the tolerances
 *   --eigenvalues    write the eigenvalues (raw little-endian doubles) to FILE,
 *                    for tests/python/eigenexa_check.py
 *
 * The last line of the output is a machine-readable summary, e.g.
 *   RESULT impl=reference n=1000 p=4 grid=2x2 threads=1 time=0.84 ...
 *
 * time: wall-clock time of eigen_sx (minimum over the repeats), measured
 * between barriers. nominal_gflops: (10/3) n^3 / time, i.e. the reduction
 * (4/3 n^3) and the back-transformation (2 n^3), without the data-dependent
 * D&C, so that it is comparable between implementations. peak_rss_mib: peak
 * resident memory of the largest process, measured right after the solves
 * (before the accuracy check).
 */
#include "Reference.hpp"
#include "ProcessGrid.hpp"
#include "TestMatrix.hpp"
#include "Verification.hpp"

#include <mpi.h>
#include <omp.h>
#include <sys/resource.h>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

using EigenExa::Index;
using namespace EigenExa::Testing;

namespace
{

struct Options
{
    Index n = 1000;
    std::uint64_t seed = 1;
    char order = 'C';
    int mForward = 48;
    int mBackward = 128;
    int repeat = 1;
    bool check = false;
    std::string eigenvaluesFile;
    double tolResidual = 1e-12;
    double tolOrthogonality = 1e-12;
};

Options parse(int argc, char** argv, int rank)
{
    Options o;
    for (int i = 1; i < argc; ++i)
    {
        const std::string arg = argv[i];
        const bool hasValue = i + 1 < argc;
        if (arg == "--n" && hasValue)
        {
            o.n = std::strtoll(argv[++i], nullptr, 10);
        }
        else if (arg == "--seed" && hasValue)
        {
            o.seed = std::strtoull(argv[++i], nullptr, 10);
        }
        else if (arg == "--order" && hasValue)
        {
            o.order = argv[++i][0];
        }
        else if (arg == "--mf" && hasValue)
        {
            o.mForward = std::atoi(argv[++i]);
        }
        else if (arg == "--mb" && hasValue)
        {
            o.mBackward = std::atoi(argv[++i]);
        }
        else if (arg == "--repeat" && hasValue)
        {
            o.repeat = std::max(1, std::atoi(argv[++i]));
        }
        else if (arg == "--check")
        {
            o.check = true;
        }
        else if (arg == "--eigenvalues" && hasValue)
        {
            o.eigenvaluesFile = argv[++i];
        }
        else if (arg == "--tol-residual" && hasValue)
        {
            o.tolResidual = std::strtod(argv[++i], nullptr);
        }
        else if (arg == "--tol-orthogonality" && hasValue)
        {
            o.tolOrthogonality = std::strtod(argv[++i], nullptr);
        }
        else
        {
            if (rank == 0)
            {
                std::fprintf(stderr, "unknown or incomplete option: %s\n", arg.c_str());
            }
            MPI_Abort(MPI_COMM_WORLD, 2);
        }
    }
    if (o.n <= 0 || o.n > std::numeric_limits<int>::max())
    {
        if (rank == 0)
        {
            std::fprintf(stderr, "--n must be in [1, 2^31) for the reference\n");
        }
        MPI_Abort(MPI_COMM_WORLD, 2);
    }
    return o;
}

/// Peak resident memory of this process in MiB.
double peakRssMiB()
{
    rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
#if defined(__APPLE__)
    return static_cast<double>(usage.ru_maxrss) / (1024.0 * 1024.0);  // bytes
#else
    return static_cast<double>(usage.ru_maxrss) / 1024.0;  // kilobytes
#endif
}

}  // namespace

int main(int argc, char** argv)
{
    int provided = MPI_THREAD_SINGLE;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    int rank = 0;
    int size = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    const Options o = parse(argc, argv, rank);
    const int n = static_cast<int>(o.n);

    eigenexa_reference_init(MPI_Comm_c2f(MPI_COMM_WORLD), o.order);
    int gridRows = 0, gridCols = 0, myRow = 0, myCol = 0;
    eigenexa_reference_get_grid(&gridRows, &gridCols, &myRow, &myCol);

    int nx = 0, ny = 0;
    eigenexa_reference_get_matdims(n, &nx, &ny, o.mForward, o.mBackward, 'O');
    if (nx <= 0 || ny <= 0)
    {
        if (rank == 0)
        {
            std::fprintf(stderr, "eigen_get_matdims refused n = %d (nx = %d, ny = %d)\n", n, nx, ny);
        }
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    const std::size_t localSize = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    std::vector<double> a(localSize);
    std::vector<double> z(localSize);
    std::vector<double> w(static_cast<std::size_t>(n));

    if (rank == 0)
    {
        std::printf("reference eigen_sx: n = %d, seed = %llu, p = %d (grid %d x %d, order %c), "
                    "%d thread(s), nx = %d, ny = %d, mf = %d, mb = %d\n",
                    n, static_cast<unsigned long long>(o.seed), size, gridRows, gridCols, o.order,
                    omp_get_max_threads(), nx, ny, o.mForward, o.mBackward);
        std::fflush(stdout);
    }

    double bestTime = std::numeric_limits<double>::infinity();
    double sumTime = 0.0;
    for (int r = 0; r < o.repeat; ++r)
    {
        TestMatrix::fillLocal(o.n, o.seed, gridRows, gridCols, myRow, myCol, a.data(), nx);
        MPI_Barrier(MPI_COMM_WORLD);
        const double t0 = MPI_Wtime();
        eigenexa_reference_sx(n, a.data(), nx, w.data(), z.data(), nx, o.mForward, o.mBackward);
        MPI_Barrier(MPI_COMM_WORLD);
        const double t = MPI_Wtime() - t0;
        bestTime = std::min(bestTime, t);
        sumTime += t;
        if (rank == 0 && o.repeat > 1)
        {
            std::printf("  solve %d: %.3f s\n", r + 1, t);
        }
    }

    double peakRss = peakRssMiB();
    MPI_Allreduce(MPI_IN_PLACE, &peakRss, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);

    double residual = -1.0, orthogonality = -1.0;
    bool passed = true;
    if (o.check)
    {
        const EigenExa::ProcessGrid grid(MPI_COMM_WORLD, o.order == 'R' ? EigenExa::GridOrder::RowMajor
                                                                       : EigenExa::GridOrder::ColumnMajor);
        if (grid.rows() != gridRows || grid.cols() != gridCols || grid.myRow() != myRow ||
            grid.myCol() != myCol)
        {
            std::fprintf(stderr, "rank %d: ProcessGrid differs from the reference grid\n", rank);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        TestMatrix::fillLocal(o.n, o.seed, gridRows, gridCols, myRow, myCol, a.data(), nx);  // A was destroyed
        residual = Verification::relativeResidual(grid, o.n, a.data(), nx, w.data(), z.data(), nx);
        orthogonality = Verification::orthogonalityError(grid, o.n, z.data(), nx);
        passed = residual <= o.tolResidual && orthogonality <= o.tolOrthogonality;
        if (rank == 0)
        {
            std::printf("residual %.3e (tolerance %.0e), orthogonality %.3e (tolerance %.0e): %s\n",
                        residual, o.tolResidual, orthogonality, o.tolOrthogonality,
                        passed ? "ok" : "FAILED");
        }
    }

    if (rank == 0 && !o.eigenvaluesFile.empty())
    {
        std::FILE* file = std::fopen(o.eigenvaluesFile.c_str(), "wb");
        if (file == nullptr || std::fwrite(w.data(), sizeof(double), w.size(), file) != w.size())
        {
            std::fprintf(stderr, "cannot write %s\n", o.eigenvaluesFile.c_str());
            passed = false;
        }
        if (file != nullptr)
        {
            std::fclose(file);
        }
    }

    eigenexa_reference_free();

    if (rank == 0)
    {
        const double nominalFlops = 10.0 / 3.0 * static_cast<double>(o.n) * static_cast<double>(o.n) *
                                    static_cast<double>(o.n);
        std::printf("RESULT impl=reference n=%d seed=%llu p=%d grid=%dx%d order=%c threads=%d "
                    "time=%.6f mean_time=%.6f nominal_gflops=%.3f peak_rss_mib=%.1f "
                    "residual=%.3e orthogonality=%.3e\n",
                    n, static_cast<unsigned long long>(o.seed), size, gridRows, gridCols, o.order,
                    omp_get_max_threads(), bestTime, sumTime / o.repeat,
                    1e-9 * nominalFlops / bestTime, peakRss, residual, orthogonality);
    }

    int ok = passed ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    MPI_Finalize();
    return ok ? 0 : 1;
}
