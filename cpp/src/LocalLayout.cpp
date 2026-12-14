/**
 * @file LocalLayout.cpp
 * @brief Local storage and index mapping (see EigenExa/LocalLayout.hpp).
 */
#include "EigenExa/LocalLayout.hpp"

#include "CachePadding.hpp"
#include "Math.hpp"
#include "QLayout.hpp"

#include <algorithm>
#include <numeric>

namespace EigenExa
{

Index LocalLayout::workspaceExtent(Index n, Index nProcs, Index blockSize)
{
    const Index local = Math::ceilDiv(n, nProcs);
    const Index roundedUpPlusOne = Math::roundUp(local, blockSize) + 1;
    const Index blocksPerProcess = Math::ceilDiv(Math::ceilDiv(n, blockSize), nProcs) * blockSize;
    return std::max(roundedUpPlusOne, blocksPerProcess);
}

Index LocalLayout::firstDiagonal(int gridRows, int gridCols, int row, int col)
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

LocalLayout::LocalLayout(Index n, int gridRows, int gridCols, int myGridRow, int myGridCol,
                         Index backTransformBlockSize) :
    m_n(n),
    m_gridRows(gridRows),
    m_gridCols(gridCols),
    m_myGridRow(myGridRow),
    m_myGridCol(myGridCol),
    m_localRows(Math::cyclicCount(n, gridRows, myGridRow)),
    m_localCols(Math::cyclicCount(n, gridCols, myGridCol))
{
    // Leading dimension: the maximum number of local rows, padded against
    // cache thrashing (CSTAB_get_optdim(n1, 6, 16*4, 16*4*2) in the reference).
    m_ld = CachePadding::leadingDimension(Math::ceilDiv(n, gridRows), 6, 64, 128);

    // Total size of the local array: also the internal workspace, which is
    // laid out with blocks of size max(backTransformBlockSize, 64).
    const Index blockSize = std::max(backTransformBlockSize, kMinimumBlockSize);
    const Index rowsNeeded = std::max(workspaceExtent(n, gridRows, blockSize), m_ld);
    const Index colsNeeded = workspaceExtent(n, gridCols, blockSize);
    // The D&C keeps Q in the same memory; with its padded leading dimension
    // (QLayout, optimisation.md C9b) Q can need a little more than that.
    const Index doublesNeeded = std::max(rowsNeeded * colsNeeded, QLayout::size(n, gridRows, gridCols));
    m_colCapacity = Math::ceilDiv(doublesNeeded, m_ld);

    // Own diagonal elements.
    m_diagonalPeriod = std::lcm(Index{gridRows}, Index{gridCols});
    m_firstDiagonal = firstDiagonal(gridRows, gridCols, myGridRow, myGridCol);
}

Index LocalLayout::localRowCount(Index globalRows) const
{
    return Math::cyclicCount(globalRows, m_gridRows, m_myGridRow);
}

Index LocalLayout::localColCount(Index globalCols) const
{
    return Math::cyclicCount(globalCols, m_gridCols, m_myGridCol);
}

Index LocalLayout::firstOwnDiagonal(Index from) const
{
    if (m_firstDiagonal < 0)
    {
        return -1;
    }
    return from <= m_firstDiagonal ? m_firstDiagonal
                                   : m_firstDiagonal + Math::roundUp(from - m_firstDiagonal, m_diagonalPeriod);
}

}  // namespace EigenExa
