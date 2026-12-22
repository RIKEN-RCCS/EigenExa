/**
 * @file LocalLayout.hpp
 * @brief Where each process keeps its part of an n x n matrix (doc/C++PORT.md, D9).
 *
 * The matrix is distributed element-cyclically over a gridRows x gridCols
 * process grid: global row i belongs to grid row i mod gridRows, as local row
 * i div gridRows, and global column j to grid column j mod gridCols, as local
 * column j div gridCols (all 0-based).
 *
 * Each process stores its part column-major in an array of
 * ld() * colCapacity() doubles. The leading dimension ld() is at least the
 * number of local rows, padded to avoid cache thrashing; colCapacity() is at
 * least the number of local columns, chosen so that the array is also large
 * enough for the solver's internal use of it as workspace.
 *
 * A program needs localSize() (the doubles of each array), ld(),
 * localRows(), localCols() and globalRow() / globalCol() to fill its part
 * of A (README, section 3); rowOwner() / colOwner() and localRow() /
 * localCol() map the other way, from global indices to the owner and the
 * local position.
 *
 * A program normally gets its layout from PentaSolver::layout(n). The
 * constructor gives the same layout for a grid the program describes
 * itself, for example to plan memory or input and output before the solver
 * exists.
 *
 * Replaces eigen_get_matdims0 in mode 'O' (src/eigen_libs0.F), the layout
 * eigen_sx requires: ld() = nx, colCapacity() = ny. (The public
 * eigen_get_matdims additionally takes the maximum with the requirement of
 * the FS solver behind eigen_s, which is not ported.) Unlike the reference,
 * there is no 32-bit size limit.
 */
#pragma once

#include "EigenExa/Types.hpp"

namespace EigenExa
{

/// Local storage and index mapping of one process for an n x n matrix.
class LocalLayout
{
private:
    Index m_n = 0;
    int m_gridRows = 1;
    int m_gridCols = 1;
    int m_myGridRow = 0;
    int m_myGridCol = 0;
    Index m_localRows = 0;
    Index m_localCols = 0;
    Index m_ld = 0;
    Index m_colCapacity = 0;

    /// Block size the reference uses at least for the workspace estimate (eigen_NB).
    static constexpr Index kMinimumBlockSize = 64;

    /**
     * Rows (or columns) per process that the internal workspace needs along one
     * grid dimension with nProcs processes: the larger of
     *  - the local size rounded up to a multiple of the block size, plus 1, and
     *  - the number of blocks per process times the block size
     * (eigen_get_matdims0: nmz, nmw; the maximum is the "fix on version 2.2b").
     */
    static Index workspaceExtent(Index n, Index nProcs, Index blockSize);

public:
    /**
     * @brief Layout of this process's part; PentaSolver::layout(n) is
     *        LocalLayout(n, its grid's rows and columns, the process's grid
     *        row and column, Options::backTransformBlockSize).
     *
     * Preconditions (not checked here; PentaSolver checks its arguments):
     * n >= 1, gridRows, gridCols >= 1, 0 <= myGridRow < gridRows,
     * 0 <= myGridCol < gridCols, backTransformBlockSize >= 1.
     *
     * @param n                      Matrix size.
     * @param gridRows               Number of process grid rows.
     * @param gridCols               Number of process grid columns.
     * @param myGridRow              This process's grid row.
     * @param myGridCol              This process's grid column.
     * @param backTransformBlockSize Block size of the back-transformation
     *                               (m_backward; default 128). It enters the
     *                               workspace size.
     */
    LocalLayout(Index n, int gridRows, int gridCols, int myGridRow, int myGridCol,
                Index backTransformBlockSize);

    Index n() const { return m_n; }                        ///< Matrix size.
    int gridRows() const { return m_gridRows; }            ///< Number of process grid rows.
    int gridCols() const { return m_gridCols; }            ///< Number of process grid columns.
    int myGridRow() const { return m_myGridRow; }          ///< This process's grid row.
    int myGridCol() const { return m_myGridCol; }          ///< This process's grid column.

    Index localRows() const { return m_localRows; }        ///< Number of rows this process owns.
    Index localCols() const { return m_localCols; }        ///< Number of columns this process owns.
    Index ld() const { return m_ld; }                      ///< Leading dimension of the local array.
    Index colCapacity() const { return m_colCapacity; }    ///< Number of columns of the local array.
    Index localSize() const { return m_ld * m_colCapacity; }  ///< Doubles to allocate per local array.

    /// Global row of local row @p localRow.
    Index globalRow(Index localRow) const { return localRow * m_gridRows + m_myGridRow; }
    /// Global column of local column @p localCol.
    Index globalCol(Index localCol) const { return localCol * m_gridCols + m_myGridCol; }

    /// Grid row that owns global row @p globalRow.
    int rowOwner(Index globalRow) const { return static_cast<int>(globalRow % m_gridRows); }
    /// Grid column that owns global column @p globalCol.
    int colOwner(Index globalCol) const { return static_cast<int>(globalCol % m_gridCols); }

    /// Local row of global row @p globalRow (meaningful if rowOwner(globalRow) == myGridRow()).
    Index localRow(Index globalRow) const { return globalRow / m_gridRows; }
    /// Local column of global column @p globalCol (meaningful if colOwner(globalCol) == myGridCol()).
    Index localCol(Index globalCol) const { return globalCol / m_gridCols; }
};

}  // namespace EigenExa
