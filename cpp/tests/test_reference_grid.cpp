/**
 * @file test_reference_grid.cpp
 * @brief Checks that ProcessGrid reproduces the reference's process grid exactly.
 *
 * For both orders ('C' and 'R'), initialises the reference and compares its
 * grid shape and this process's coordinates with ProcessGrid. This guarantees
 * that local arrays laid out for a ProcessGrid are what the reference expects.
 * (On MPI_COMM_WORLD only: the reference cannot run on a sub-communicator,
 * see doc/C++PORT.md, section 6.)
 * Returns 0 on every rank if all checks pass.
 */
#include "Checks.hpp"
#include "ProcessGrid.hpp"
#include "Reference.hpp"

#include <mpi.h>

#include <cstdio>
#include <string>

using EigenExa::GridOrder;
using EigenExa::ProcessGrid;
using EigenExa::Testing::Checks;

int main(int argc, char** argv)
{
    int provided = MPI_THREAD_SINGLE;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    for (const char order : {'C', 'R'})
    {
        eigenexa_reference_init(MPI_Comm_c2f(MPI_COMM_WORLD), order);
        int rows = 0, cols = 0, myRow = 0, myCol = 0;
        eigenexa_reference_get_grid(&rows, &cols, &myRow, &myCol);
        eigenexa_reference_free();

        const ProcessGrid grid(MPI_COMM_WORLD, ProcessGrid::orderFromLetter(order));
        const auto position = [](int r, int c, int i, int j)
        {
            return std::to_string(r) + " x " + std::to_string(c) + " at (" + std::to_string(i) + ", " +
                   std::to_string(j) + ")";
        };
        Checks::check(rows == grid.rows() && cols == grid.cols() && myRow == grid.myRow() && myCol == grid.myCol(),
                      std::string("order ") + order + ": reference grid " + position(rows, cols, myRow, myCol) +
                          ", ProcessGrid " + position(grid.rows(), grid.cols(), grid.myRow(), grid.myCol()));
        if (rank == 0)
        {
            std::printf("order %c: grid %d x %d\n", order, rows, cols);
        }
    }

    const int result = Checks::summarise("ProcessGrid against the reference's grid");
    MPI_Finalize();
    return result;
}
