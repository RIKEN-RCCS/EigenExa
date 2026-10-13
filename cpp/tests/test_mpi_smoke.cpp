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
#include "Checks.hpp"
#include "EigenExa/Version.hpp"

#include <mpi.h>
#include <omp.h>

#include <cstdio>
#include <string>

using EigenExa::Testing::Checks;

int main(int argc, char** argv)
{
    int provided = MPI_THREAD_SINGLE;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);

    int rank = 0;
    int size = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    Checks::check(provided >= MPI_THREAD_FUNNELED,
                  "MPI provides thread level " + std::to_string(provided) + " < MPI_THREAD_FUNNELED");

    long long rankSum = 0;
    long long myRank = rank;
    MPI_Allreduce(&myRank, &rankSum, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    const long long expectedSum = static_cast<long long>(size) * (size - 1) / 2;
    Checks::check(rankSum == expectedSum,
                  "sum of ranks " + std::to_string(rankSum) + ", expected " + std::to_string(expectedSum));

    int threadsSeen = 0;
#pragma omp parallel reduction(+ : threadsSeen)
    threadsSeen += 1;
    Checks::check(threadsSeen == omp_get_max_threads(), "OpenMP ran " + std::to_string(threadsSeen) +
                                                            " threads, expected " +
                                                            std::to_string(omp_get_max_threads()));

    if (rank == 0)
    {
        std::printf("%s: %d processes, %d OpenMP thread(s) per process\n", EigenExa::Version::buildInfo().c_str(), size,
                    omp_get_max_threads());
    }

    const int result = Checks::summarise("MPI smoke test");
    MPI_Finalize();
    return result;
}
