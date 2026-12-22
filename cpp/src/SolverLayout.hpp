/**
 * @file SolverLayout.hpp
 * @brief The public LocalLayout with the index helpers the solver's stages
 *        need (internal; phase 9, P9c).
 *
 * The counts of own rows and columns below a global index and the
 * enumeration of the own diagonal elements serve the reduction, the
 * back-transformation and the vector redistribution; a program filling its
 * part of A needs none of them, so they are not part of the installed
 * LocalLayout.
 */
#pragma once

#include "EigenExa/LocalLayout.hpp"
#include "EigenExa/Types.hpp"

namespace EigenExa
{

/// LocalLayout plus the solver-only index helpers.
class SolverLayout : public LocalLayout
{
private:
    Index m_diagonalPeriod = 1;
    Index m_firstDiagonal = -1;

public:
    /// The layout of LocalLayout(n, gridRows, gridCols, myGridRow, myGridCol, backTransformBlockSize).
    SolverLayout(Index n, int gridRows, int gridCols, int myGridRow, int myGridCol, Index backTransformBlockSize);

    /**
     * @brief Number of this process's rows among the global rows
     *        0 .. @p globalRows - 1 (0 for @p globalRows <= 0); the reference's
     *        eigen_loop_end(globalRows, 'X').
     */
    Index localRowCount(Index globalRows) const;

    /**
     * @brief Number of this process's columns among the global columns
     *        0 .. @p globalCols - 1 (0 for @p globalCols <= 0); the reference's
     *        eigen_loop_end(globalCols, 'Y').
     */
    Index localColCount(Index globalCols) const;

    /**
     * @brief Period of this process's diagonal elements: lcm(gridRows,
     *        gridCols). Process (r, c) owns the diagonal element (g, g) if
     *        g mod gridRows = r and g mod gridCols = c; such g repeat with
     *        this period (the reference's eigen_diag_loop_info, diag_0,
     *        n_common: the local steps are period / gridCols for columns and
     *        period / gridRows for rows).
     */
    Index diagonalPeriod() const { return m_diagonalPeriod; }

    /**
     * @brief Smallest g in [0, lcm(@p gridRows, @p gridCols)) with
     *        g mod gridRows = @p row and g mod gridCols = @p col; -1 if there
     *        is none (when row and col differ modulo gcd(gridRows, gridCols)).
     *        All g with both properties are this one plus multiples of the lcm.
     */
    static Index firstDiagonal(int gridRows, int gridCols, int row, int col);

    /**
     * @brief Smallest global index g >= @p from whose diagonal element
     *        (g, g) this process owns (the next ones follow every
     *        diagonalPeriod()); -1 if it owns none (when myGridRow and
     *        myGridCol differ modulo gcd(gridRows, gridCols)). Not bounded
     *        by n.
     */
    Index firstOwnDiagonal(Index from) const;
};

}  // namespace EigenExa
