/**
 * @file SolverLayout.cpp
 * @brief The solver-only index helpers of the local layout (see SolverLayout.hpp).
 */
#include "SolverLayout.hpp"

#include "Math.hpp"

#include <numeric>

namespace EigenExa
{

SolverLayout::SolverLayout(Index n, int gridRows, int gridCols, int myGridRow, int myGridCol,
                           Index backTransformBlockSize) :
    LocalLayout(n, gridRows, gridCols, myGridRow, myGridCol, backTransformBlockSize),
    m_diagonalPeriod(std::lcm(Index{gridRows}, Index{gridCols})),
    m_firstDiagonal(firstDiagonal(gridRows, gridCols, myGridRow, myGridCol))
{
}

Index SolverLayout::firstDiagonal(int gridRows, int gridCols, int row, int col)
{
    const Index period = std::lcm(Index{gridRows}, Index{gridCols});
    for (Index g = row; g < period; g += gridRows)
    {
        if (g % gridCols == col)
        {
            return g;
        }
    }
    return -1;
}

Index SolverLayout::localRowCount(Index globalRows) const
{
    return Math::cyclicCount(globalRows, gridRows(), myGridRow());
}

Index SolverLayout::localColCount(Index globalCols) const
{
    return Math::cyclicCount(globalCols, gridCols(), myGridCol());
}

Index SolverLayout::firstOwnDiagonal(Index from) const
{
    if (m_firstDiagonal < 0)
    {
        return -1;
    }
    return from <= m_firstDiagonal ? m_firstDiagonal
                                   : m_firstDiagonal + Math::roundUp(from - m_firstDiagonal, m_diagonalPeriod);
}

}  // namespace EigenExa
