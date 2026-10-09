/**
 * @file test_mpi_smoke.cpp
 * @brief Toolchain smoke test: MPI, OpenMP and the EigenExa library link and run.
 *
 * Checks:
 *  - MPI initialises with MPI_THREAD_FUNNELED or better (what the solver will need);
 *  - a collective works: the sum of all ranks equals p (p - 1) / 2;
 *  - an OpenMP parallel region runs;
 *  - the library is linked (EigenExa::Version::buildInfo()).
 *
 * Returns 0 on every rank if all checks pass.
 */
#include <EigenExa/Version.hpp>

#include <mpi.h>
#include <omp.h>

#include <cstdio>

int main(int argc, char** argv)
{
    int provided = MPI_THREAD_SINGLE;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);

    int rank = 0;
    int size = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    int failures = 0;

    if (provided < MPI_THREAD_FUNNELED)
    {
        std::fprintf(stderr, "rank %d: MPI provides thread level %d < MPI_THREAD_FUNNELED\n",
                     rank, provided);
        ++failures;
    }

    long long rankSum = 0;
    long long myRank = rank;
    MPI_Allreduce(&myRank, &rankSum, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    const long long expectedSum = static_cast<long long>(size) * (size - 1) / 2;
    if (rankSum != expectedSum)
    {
        std::fprintf(stderr, "rank %d: sum of ranks %lld, expected %lld\n",
                     rank, rankSum, expectedSum);
        ++failures;
    }

    int threadsSeen = 0;
#pragma omp parallel reduction(+ : threadsSeen)
    threadsSeen += 1;
    if (threadsSeen != omp_get_max_threads())
    {
        std::fprintf(stderr, "rank %d: OpenMP ran %d threads, expected %d\n",
                     rank, threadsSeen, omp_get_max_threads());
        ++failures;
    }

    if (rank == 0)
    {
        std::printf("%s: %d processes, %d OpenMP thread(s) per process\n",
                    EigenExa::Version::buildInfo().c_str(), size, omp_get_max_threads());
    }

    int totalFailures = 0;
    MPI_Allreduce(&failures, &totalFailures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Finalize();
    return totalFailures == 0 ? 0 : 1;
}
