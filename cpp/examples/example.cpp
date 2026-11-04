/**
 * @file example.cpp
 * @brief The smallest complete program with EigenExa::PentaSolver: all
 *        eigenvalues and eigenvectors of a symmetric matrix on all
 *        processes of MPI_COMM_WORLD (the former benchmark_sorbus/main.cpp,
 *        which called eigen_init, eigen_get_matdims, eigen_sx, eigen_free).
 *
 * Usage: mpiexec -n P example [n]        (default n = 10000)
 *
 * Steps:
 *  1. a PentaSolver on the communicator (it builds its process grid);
 *  2. layout(n): the local array this process must provide (its leading
 *     dimension and number of columns, padding included) and which global
 *     row and column each local row and column is;
 *  3. this process's part of the symmetric matrix A, through the layout's
 *     global indices (the element-cyclic distribution);
 *  4. solve(): all n eigenvalues on every process, this process's part of
 *     the eigenvectors in Z; A is destroyed;
 *  5. the time, and a cheap check that needs no second solver: the sum of
 *     the eigenvalues equals the trace of A, and the sum of their squares
 *     equals ||A||_F^2, up to rounding.
 *
 * Every process must run the same number of OpenMP threads (OMP_NUM_THREADS).
 * Returns 0 if the check passes, 1 otherwise.
 */
#include "EigenExa/PentaSolver.hpp"
#include "EigenExa/Version.hpp"

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

/// The example (static members only).
class Example
{
private:
    /// Relative tolerance of the check (the invariants hold to about n eps).
    static constexpr double kTolerance = 1e-10;

    /**
     * Element (i, j) of the symmetric test matrix: a hash of the pair {i, j}
     * mapped to [0, 1), so that A(i, j) = A(j, i) (splitmix64's finaliser).
     */
    static double element(EigenExa::Index i, EigenExa::Index j)
    {
        std::uint64_t x = static_cast<std::uint64_t>(std::min(i, j)) * 0x9E3779B97F4A7C15ULL +
                          static_cast<std::uint64_t>(std::max(i, j));
        x ^= x >> 30;
        x *= 0xBF58476D1CE4E5B9ULL;
        x ^= x >> 27;
        x *= 0x94D049BB133111EBULL;
        x ^= x >> 31;
        return static_cast<double>(x >> 11) * 0x1.0p-53;
    }

public:
    Example() = delete;

    /// Runs the example; returns the exit code.
    static int run(int argc, char **argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
        const MPI_Comm comm = MPI_COMM_WORLD;
        int rank = 0, processes = 1;
        MPI_Comm_rank(comm, &rank);
        MPI_Comm_size(comm, &processes);
        const EigenExa::Index n = argc > 1 ? std::strtoll(argv[1], nullptr, 10) : 10000;
        if (n < 1)
        {
            if (rank == 0)
            {
                std::fprintf(stderr, "usage: example [n], n >= 1\n");
            }
            MPI_Finalize();
            return 2;
        }

        int result = 0;
        {
            // 1. The solver; 2. the local array this process provides.
            EigenExa::PentaSolver solver(comm);
            const EigenExa::LocalLayout layout = solver.layout(n);
            const EigenExa::Index ld = layout.ld();
            std::vector<double> a(static_cast<std::size_t>(layout.localSize()));
            std::vector<double> z(static_cast<std::size_t>(layout.localSize()));
            std::vector<double> w(static_cast<std::size_t>(n));

            // The build (LP64 or ILP64) first, so that it shows even if the
            // solve fails.
            if (rank == 0)
            {
                std::printf("%s: n = %lld on %d process(es) (grid %d x %d), %d thread(s) each\n",
                            EigenExa::Version::buildInfo().c_str(), static_cast<long long>(n), processes,
                            layout.gridRows(), layout.gridCols(), omp_get_max_threads());
                std::fflush(stdout);
            }

            // 3. This process's part of A; on the way, its share of the
            //    trace and of the squared Frobenius norm.
            double sums[2] = {0.0, 0.0};
            for (EigenExa::Index j = 0; j < layout.localCols(); ++j)
            {
                const EigenExa::Index column = layout.globalCol(j);
                for (EigenExa::Index i = 0; i < layout.localRows(); ++i)
                {
                    const EigenExa::Index row = layout.globalRow(i);
                    const double value = element(row, column);
                    a[static_cast<std::size_t>(i + j * ld)] = value;
                    sums[0] += row == column ? value : 0.0;
                    sums[1] += value * value;
                }
            }
            MPI_Allreduce(MPI_IN_PLACE, sums, 2, MPI_DOUBLE, MPI_SUM, comm);

            // 4. All eigenvalues (ascending, on every process) and this
            //    process's part of the eigenvectors.
            MPI_Barrier(comm);
            const double start = MPI_Wtime();
            solver.solve(n, a.data(), ld, w.data(), z.data(), ld);
            MPI_Barrier(comm);
            const double seconds = MPI_Wtime() - start;

            // 5. The time and the check.
            double sum = 0.0, squares = 0.0, largest = 0.0;
            for (const double lambda : w)
            {
                sum += lambda;
                squares += lambda * lambda;
                largest = std::max(largest, std::abs(lambda));
            }
            const double scale = static_cast<double>(n) * std::max(largest, 1.0);
            const double traceError = std::abs(sum - sums[0]) / scale;
            const double normError = std::abs(squares - sums[1]) / (scale * std::max(largest, 1.0));
            const bool passed = traceError <= kTolerance && normError <= kTolerance;
            result = passed ? 0 : 1;
            if (rank == 0)
            {
                std::printf("Time elapsed: %.0f ms\n", 1e3 * seconds);
                std::printf("Eigenvalues: smallest %.15g, largest %.15g\n", w.front(), w.back());
                std::printf("Check: sum of eigenvalues vs trace %.1e, sum of squares vs ||A||_F^2 %.1e "
                            "(relative, tolerance %.0e): %s\n",
                            traceError, normError, kTolerance, passed ? "ok" : "FAILED");
            }
        }  // the solver is released before MPI_Finalize

        MPI_Finalize();
        return result;
    }
};

int main(int argc, char **argv)
{
    return Example::run(argc, argv);
}
