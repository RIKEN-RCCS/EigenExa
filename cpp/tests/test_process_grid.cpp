/**
 * @file test_process_grid.cpp
 * @brief Tests of ProcessGrid (src/ProcessGrid.hpp).
 *
 * For both grid orders, on several communicators:
 *  - MPI_COMM_WORLD;
 *  - all ranks in reversed order (ranks differ from the world ranks);
 *  - the even and the odd ranks as two separate sub-communicators (used
 *    concurrently; the odd one does not start at world rank 0);
 * checks that
 *  - comm() is a duplicate (congruent, not identical) with the same size and rank;
 *  - the shape is rowsFor(p) x p/rowsFor(p) and the position follows the order;
 *    rankOf() inverts it; all positions are distinct;
 *  - colComm() contains exactly my grid column, ordered by grid row, and
 *    rowComm() my grid row, ordered by grid column;
 *  - the BLACS context works on this communicator: a ScaLAPACK computation
 *    (Verification::orthogonalityError of a test matrix, support/Verification.hpp) gives
 *    the same result as on a single process.
 * Also checks rowsFor() for a table of process counts.
 * Returns 0 on every rank if all checks pass.
 */
#include "Checks.hpp"
#include "Math.hpp"
#include "ProcessGrid.hpp"
#include "TestMatrix.hpp"
#include "Verification.hpp"

#include <mpi.h>

#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace EigenExa::Testing
{

/// The tests of ProcessGrid (static members only).
class ProcessGridTest
{
private:
    /// True if @p value is the same on all processes of @p comm.
    static bool sameEverywhere(int value, MPI_Comm comm)
    {
        int lo = value, hi = value;
        MPI_Allreduce(MPI_IN_PLACE, &lo, 1, MPI_INT, MPI_MIN, comm);
        MPI_Allreduce(MPI_IN_PLACE, &hi, 1, MPI_INT, MPI_MAX, comm);
        return lo == hi;
    }

    /// Verification::orthogonalityError of the n x n test matrix with the given seed, distributed on @p grid.
    static double distributedOrthogonality(const ProcessGrid &grid, Index n, std::uint64_t seed)
    {
        const Index localRows = Math::cyclicCount(n, grid.rows(), grid.myRow());
        const Index localCols = Math::cyclicCount(n, grid.cols(), grid.myCol());
        const Index ld = std::max<Index>(localRows, 1) + 2;
        std::vector<double> z(static_cast<std::size_t>(ld * std::max<Index>(localCols, 1)), 0.0);
        TestMatrix::fillLocal(n, seed, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), z.data(), ld);
        return Verification::orthogonalityError(grid, n, z.data(), ld);
    }

    static void checkGrid(MPI_Comm userComm, GridOrder order, const std::string &name)
    {
        const std::string where = name + (order == GridOrder::RowMajor ? ", order R" : ", order C");
        int userRank = 0, userSize = 0;
        MPI_Comm_rank(userComm, &userRank);
        MPI_Comm_size(userComm, &userSize);

        const ProcessGrid grid(userComm, order);

        // The communicator is a duplicate.
        int comparison = MPI_UNEQUAL;
        MPI_Comm_compare(userComm, grid.comm(), &comparison);
        Checks::check(comparison == MPI_CONGRUENT, where + ": comm() is not a congruent duplicate");
        Checks::check(grid.size() == userSize && grid.rank() == userRank, where + ": size/rank differ");

        // Shape and position.
        Checks::check(grid.rows() == ProcessGrid::rowsFor(userSize) && grid.rows() * grid.cols() == userSize,
                      where + ": shape " + std::to_string(grid.rows()) + " x " + std::to_string(grid.cols()));
        const int expectedRow = order == GridOrder::RowMajor ? userRank / grid.cols() : userRank % grid.rows();
        const int expectedCol = order == GridOrder::RowMajor ? userRank % grid.cols() : userRank / grid.rows();
        Checks::check(grid.myRow() == expectedRow && grid.myCol() == expectedCol,
                      where + ": position (" + std::to_string(grid.myRow()) + ", " + std::to_string(grid.myCol()) +
                          ")");
        Checks::check(grid.rankOf(grid.myRow(), grid.myCol()) == userRank,
                      where + ": rankOf does not invert the position");

        std::vector<int> positions(static_cast<std::size_t>(2 * userSize));
        const int mine[2] = {grid.myRow(), grid.myCol()};
        MPI_Allgather(mine, 2, MPI_INT, positions.data(), 2, MPI_INT, userComm);
        std::set<std::pair<int, int>> distinct;
        for (int r = 0; r < userSize; ++r)
        {
            distinct.emplace(positions[2 * r], positions[2 * r + 1]);
        }
        Checks::check(static_cast<int>(distinct.size()) == userSize, where + ": positions are not distinct");

        // Column and row communicators.
        int colSize = 0, colRank = 0, rowSize = 0, rowRank = 0;
        MPI_Comm_size(grid.colComm(), &colSize);
        MPI_Comm_rank(grid.colComm(), &colRank);
        MPI_Comm_size(grid.rowComm(), &rowSize);
        MPI_Comm_rank(grid.rowComm(), &rowRank);
        Checks::check(colSize == grid.rows() && colRank == grid.myRow(), where + ": colComm size/rank");
        Checks::check(sameEverywhere(grid.myCol(), grid.colComm()), where + ": colComm spans several grid columns");
        Checks::check(rowSize == grid.cols() && rowRank == grid.myCol(), where + ": rowComm size/rank");
        Checks::check(sameEverywhere(grid.myRow(), grid.rowComm()), where + ": rowComm spans several grid rows");

        // The BLACS context works: same result as on one process.
        const Index n = 23;
        const double distributed = distributedOrthogonality(grid, n, 9);
        const ProcessGrid single(MPI_COMM_SELF, order);
        const double serial = distributedOrthogonality(single, n, 9);
        Checks::check(std::abs(distributed - serial) <= 1e-12 * serial,
                      where + ": ScaLAPACK result " + std::to_string(distributed) + " differs from serial " +
                          std::to_string(serial));

        if (userRank == 0)
        {
            std::printf("%s: %d processes, grid %d x %d: ok\n", where.c_str(), userSize, grid.rows(), grid.cols());
        }
    }

    static void checkRowsFor()
    {
        const int table[][2] = {{1, 1}, {2, 1},  {3, 1},  {4, 2},  {5, 1},  {6, 2},  {7, 1},  {8, 2},
                                {9, 3}, {12, 3}, {16, 4}, {18, 3}, {24, 4}, {36, 6}, {64, 8}, {256, 16}};
        for (const auto &entry : table)
        {
            Checks::check(ProcessGrid::rowsFor(entry[0]) == entry[1],
                          "rowsFor(" + std::to_string(entry[0]) +
                              ") = " + std::to_string(ProcessGrid::rowsFor(entry[0])));
        }
    }

public:
    ProcessGridTest() = delete;

    /// Runs all checks; returns the exit code.
    static int run(int argc, char **argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
        int worldRank = 0, worldSize = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &worldRank);
        MPI_Comm_size(MPI_COMM_WORLD, &worldSize);

        checkRowsFor();

        MPI_Comm reversed = MPI_COMM_NULL;
        MPI_Comm_split(MPI_COMM_WORLD, 0, worldSize - 1 - worldRank, &reversed);
        MPI_Comm half = MPI_COMM_NULL;
        MPI_Comm_split(MPI_COMM_WORLD, worldRank % 2, worldRank, &half);

        for (const GridOrder order : {GridOrder::ColumnMajor, GridOrder::RowMajor})
        {
            checkGrid(MPI_COMM_WORLD, order, "MPI_COMM_WORLD");
            checkGrid(reversed, order, "reversed ranks");
            checkGrid(half, order, worldRank % 2 == 0 ? "even ranks" : "odd ranks");
        }

        MPI_Comm_free(&half);
        MPI_Comm_free(&reversed);

        const int result = Checks::summarise("ProcessGrid");
        MPI_Finalize();
        return result;
    }
};

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::ProcessGridTest::run(argc, argv);
}
