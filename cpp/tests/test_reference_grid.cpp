/**
 * @file test_reference_grid.cpp
 * @brief Checks that TestGrid reproduces the reference's process grid exactly.
 *
 * For both orders ('C' and 'R'), initialises the reference and compares its
 * grid shape and this process's coordinates with TestGrid. This guarantees
 * that local arrays filled for a TestGrid are laid out as the reference expects.
 * Returns 0 on every rank if all checks pass.
 */
#include "Reference.hpp"
#include "TestGrid.hpp"

#include <mpi.h>

#include <cstdio>
#include <vector>

using EigenExa::Testing::TestGrid;

int main(int argc, char** argv)
{
    int provided = MPI_THREAD_SINGLE;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    int failures = 0;
    for (const char order : {'C', 'R'}) {
        eigenexa_reference_init(MPI_Comm_c2f(MPI_COMM_WORLD), order);
        int rows = 0, cols = 0, myRow = 0, myCol = 0;
        eigenexa_reference_get_grid(&rows, &cols, &myRow, &myCol);
        eigenexa_reference_free();

        const TestGrid grid(MPI_COMM_WORLD, order);
        if (rows != grid.rows() || cols != grid.cols() || myRow != grid.myRow() ||
            myCol != grid.myCol()) {
            std::fprintf(stderr,
                         "rank %d, order %c: reference grid %d x %d at (%d, %d), "
                         "TestGrid %d x %d at (%d, %d)\n",
                         rank, order, rows, cols, myRow, myCol, grid.rows(), grid.cols(),
                         grid.myRow(), grid.myCol());
            ++failures;
        }
        if (rank == 0) {
            std::printf("order %c: grid %d x %d\n", order, rows, cols);
        }
    }

    int totalFailures = 0;
    MPI_Allreduce(&failures, &totalFailures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Finalize();
    return totalFailures == 0 ? 0 : 1;
}
