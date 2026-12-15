/**
 * @file ProcessGrid.hpp
 * @brief The 2D process grid of the solver (library-internal).
 *
 * Replaces the grid part of the reference's eigen_init (src/eigen_libs0.F:
 * eigen_init_comm_setup, eigen_init_cartesian_check; src/eigen_blacs.F).
 *
 * The p processes of the caller's communicator form a gridRows x gridCols
 * grid, where gridRows is the largest divisor of p not above sqrt(p) (as in
 * the reference) and gridCols = p / gridRows. The rank order is set by
 * GridOrder. Unlike the reference, the grid shape is never taken from a
 * Cartesian topology of the communicator (D12).
 *
 * Fortran names: comm = TRD_COMM_WORLD, rows/cols = x_nnod/y_nnod,
 * myRow/myCol = x_inod-1/y_inod-1, colComm = x_COMM_WORLD,
 * rowComm = y_COMM_WORLD.
 */
#pragma once

#include "EigenExa/Types.hpp"
#include "Lapack.hpp"

#include <mpi.h>

namespace EigenExa
{

/**
 * A process's place in a process grid, without communicators: what the
 * stages' sizes depend on (their workspaceBytes(), PentaSolver's memory
 * estimate, S13a2), also for a grid that does not exist.
 */
struct GridPlace
{
    int rows = 1;
    int cols = 1;
    int myRow = 0;
    int myCol = 0;

    int size() const { return rows * cols; }  ///< Number of processes.
};

/// Process grid over a duplicate of the caller's communicator, with a BLACS context.
class ProcessGrid
{
private:
    MPI_Comm m_comm = MPI_COMM_NULL;
    MPI_Comm m_colComm = MPI_COMM_NULL;
    MPI_Comm m_rowComm = MPI_COMM_NULL;
    int m_size = 0;
    int m_rank = 0;
    int m_rows = 0;
    int m_cols = 0;
    int m_myRow = 0;
    int m_myCol = 0;
    GridOrder m_order = GridOrder::ColumnMajor;
    Lapack::Int m_blacsContext = -1;

public:
    /**
     * @brief Creates the grid. Collective over @p comm.
     *
     * Duplicates @p comm, so that the solver's messages never mix with the
     * caller's (with Intel MPI, the duplicate gets the info "I_MPI_CBWR=2"
     * for reproducible collectives, as in the reference), and creates the
     * row and column communicators and the BLACS grid.
     *
     * Fails (Log::fail) for MPI_COMM_NULL and for an intercommunicator.
     *
     * @param comm  Communicator of the processes that solve together. Any
     *              intracommunicator, e.g. a part of MPI_COMM_WORLD.
     * @param order Order in which ranks fill the grid.
     */
    ProcessGrid(MPI_Comm comm, GridOrder order);

    /// Releases the BLACS grid and the communicators. Collective; before MPI_Finalize.
    ~ProcessGrid();

    ProcessGrid(const ProcessGrid &) = delete;
    ProcessGrid &operator=(const ProcessGrid &) = delete;

    /// Number of grid rows for @p nProcs processes: largest divisor not above sqrt(nProcs).
    static int rowsFor(int nProcs);

    /// The reference's letter for a grid order: 'R' (row-major) or 'C' (column-major), as in eigen_init.
    static char orderLetter(GridOrder order) { return order == GridOrder::RowMajor ? 'R' : 'C'; }

    /// The grid order of the reference's letter: RowMajor for 'R', ColumnMajor otherwise.
    static GridOrder orderFromLetter(char letter)
    {
        return letter == 'R' ? GridOrder::RowMajor : GridOrder::ColumnMajor;
    }

    MPI_Comm comm() const { return m_comm; }        ///< Duplicate of the caller's communicator.
    MPI_Comm colComm() const { return m_colComm; }  ///< Processes of my grid column; my rank there is myRow().
    MPI_Comm rowComm() const { return m_rowComm; }  ///< Processes of my grid row; my rank there is myCol().
    int size() const { return m_size; }             ///< Number of processes.
    int rank() const { return m_rank; }             ///< My rank in comm().
    int rows() const { return m_rows; }             ///< Number of grid rows.
    int cols() const { return m_cols; }             ///< Number of grid columns.
    int myRow() const { return m_myRow; }           ///< My grid row, 0-based.
    int myCol() const { return m_myCol; }           ///< My grid column, 0-based.
    GridPlace place() const { return {.rows = m_rows, .cols = m_cols, .myRow = m_myRow, .myCol = m_myCol}; }
    GridOrder order() const { return m_order; }     ///< Rank order of the grid.
    Lapack::Int blacsContext() const { return m_blacsContext; }  ///< BLACS context of the grid.

    /// Rank in comm() of the process at grid position (@p row, @p col).
    int rankOf(int row, int col) const;
};

}  // namespace EigenExa
