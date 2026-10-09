/**
 * @file test_reference_smoke.cpp
 * @brief Smoke test of the Fortran reference: it links, initialises and answers.
 *
 * Calls eigen_init, eigen_get_matdims and eigen_free of the reference through
 * the wrappers in reference/ and checks that the returned local dimensions
 * are plausible: positive, and the local array (nx * ny) at least as large
 * as an equal share n^2 / p of the matrix. Exact values are compared with the
 * C++ port in step 1.3.
 *
 * Returns 0 on every rank if all checks pass.
 */
#include "Reference.hpp"

#include <mpi.h>

#include <cstdio>
#include <vector>

int main(int argc, char** argv)
{
    int provided = MPI_THREAD_SINGLE;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);

    int rank = 0;
    int size = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    eigenexa_reference_init(MPI_Comm_c2f(MPI_COMM_WORLD), 'C');

    int failures = 0;
    for (const int n : {1, 10, 1000, 10000})
    {
        int nx = 0;
        int ny = 0;
        eigenexa_reference_get_matdims(n, &nx, &ny, 48, 128, 'O');

        const bool plausible = nx > 0 && ny > 0 &&
                               static_cast<long long>(nx) * ny >=
                                   static_cast<long long>(n) * n / size;
        if (!plausible)
        {
            std::fprintf(stderr, "rank %d: n = %d: implausible nx = %d, ny = %d\n",
                         rank, n, nx, ny);
            ++failures;
        }
        if (rank == 0)
        {
            std::printf("reference eigen_get_matdims: p = %d, n = %d -> nx = %d, ny = %d\n",
                        size, n, nx, ny);
        }
    }

    eigenexa_reference_free();

    int totalFailures = 0;
    MPI_Allreduce(&failures, &totalFailures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Finalize();
    return totalFailures == 0 ? 0 : 1;
}
