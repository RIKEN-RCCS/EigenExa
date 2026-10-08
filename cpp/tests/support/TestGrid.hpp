/**
 * @file TestGrid.hpp
 * @brief A 2D process grid with a BLACS context, for tests.
 *
 * Reproduces the reference's grid exactly (eigen_init in src/eigen_libs0.F):
 *  - shape: gridRows = the largest divisor of p not above sqrt(p),
 *    gridCols = p / gridRows;
 *  - order 'C' (column-major): rank = myRow + myCol * gridRows;
 *    order 'R' (row-major):    rank = myRow * gridCols + myCol.
 *
 * Temporary: the library's own ProcessGrid (roadmap step 1.2) replaces this.
 */
#pragma once

#include "Lapack.hpp"

#include <mpi.h>

namespace EigenExa::Testing {

/// Process grid over a communicator, with a BLACS context for ScaLAPACK.
class TestGrid {
public:
    /**
     * @brief Creates the grid. Collective over @p comm.
     * @param comm  Communicator of all processes of the grid.
     * @param order 'C' (column-major, default) or 'R' (row-major).
     */
    explicit TestGrid(MPI_Comm comm, char order = 'C');

    /// Releases the BLACS context. Collective.
    ~TestGrid();

    TestGrid(const TestGrid&) = delete;
    TestGrid& operator=(const TestGrid&) = delete;

    /**
     * @brief Number of grid rows the reference uses for @p nProcs processes:
     *        the largest divisor of nProcs not above sqrt(nProcs).
     */
    static int rowsFor(int nProcs);

    MPI_Comm comm() const { return comm_; }        ///< Communicator.
    int rows() const { return rows_; }              ///< Number of grid rows.
    int cols() const { return cols_; }              ///< Number of grid columns.
    int myRow() const { return myRow_; }            ///< This process's grid row (0-based).
    int myCol() const { return myCol_; }            ///< This process's grid column (0-based).
    LapackInt blacsContext() const { return context_; }  ///< BLACS context of the grid.

private:
    MPI_Comm comm_;
    int rows_ = 0;
    int cols_ = 0;
    int myRow_ = 0;
    int myCol_ = 0;
    LapackInt context_ = -1;
};

}  // namespace EigenExa::Testing
