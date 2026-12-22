/**
 * @file LocalLayout.cpp
 * @brief Local storage and index mapping (see EigenExa/LocalLayout.hpp).
 */
#include "EigenExa/LocalLayout.hpp"

#include "CachePadding.hpp"
#include "Math.hpp"
#include "QLayout.hpp"

#include <algorithm>

namespace EigenExa
{

Index LocalLayout::workspaceExtent(Index n, Index nProcs, Index blockSize)
{
    const Index local = Math::ceilDiv(n, nProcs);
    const Index roundedUpPlusOne = Math::roundUp(local, blockSize) + 1;
    const Index blocksPerProcess = Math::ceilDiv(Math::ceilDiv(n, blockSize), nProcs) * blockSize;
    return std::max(roundedUpPlusOne, blocksPerProcess);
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
}

}  // namespace EigenExa
