/**
 * @file LocalLayout.cpp
 * @brief Local storage and index mapping (see EigenExa/LocalLayout.hpp).
 */
#include "EigenExa/LocalLayout.hpp"

#include "CachePadding.hpp"

#include <algorithm>

namespace EigenExa {

namespace {

/// ceil(a / b) for a >= 0, b > 0.
Index ceilDiv(Index a, Index b)
{
    return (a + b - 1) / b;
}

/// Number of indices in [0, n) with index mod nProcs == iProc.
Index cyclicCount(Index n, Index nProcs, Index iProc)
{
    return iProc < n ? (n - iProc + nProcs - 1) / nProcs : 0;
}

/// Block size the reference uses at least for the workspace estimate (eigen_NB).
constexpr Index kMinimumBlockSize = 64;

/**
 * Rows (or columns) per process that the internal workspace needs along one
 * grid dimension with nProcs processes: the larger of
 *  - the local size rounded up to a multiple of the block size, plus 1, and
 *  - the number of blocks per process times the block size
 * (eigen_get_matdims0: nmz, nmw; the maximum is the "fix on version 2.2b").
 */
Index workspaceExtent(Index n, Index nProcs, Index blockSize)
{
    const Index local = ceilDiv(n, nProcs);
    const Index roundedUpPlusOne = ceilDiv(local, blockSize) * blockSize + 1;
    const Index blocksPerProcess = ceilDiv(ceilDiv(n, blockSize), nProcs) * blockSize;
    return std::max(roundedUpPlusOne, blocksPerProcess);
}

}  // namespace

LocalLayout::LocalLayout(Index n, int gridRows, int gridCols, int myGridRow, int myGridCol,
                         Index backTransformBlockSize)
    : m_n(n),
      m_gridRows(gridRows),
      m_gridCols(gridCols),
      m_myGridRow(myGridRow),
      m_myGridCol(myGridCol),
      m_localRows(cyclicCount(n, gridRows, myGridRow)),
      m_localCols(cyclicCount(n, gridCols, myGridCol))
{
    // Leading dimension: the maximum number of local rows, padded against
    // cache thrashing (CSTAB_get_optdim(n1, 6, 16*4, 16*4*2) in the reference).
    m_ld = cachePaddedLeadingDimension(ceilDiv(n, gridRows), 6, 64, 128);

    // Total size of the local array: also the internal workspace, which is
    // laid out with blocks of size max(backTransformBlockSize, 64).
    const Index blockSize = std::max(backTransformBlockSize, kMinimumBlockSize);
    const Index rowsNeeded = std::max(workspaceExtent(n, gridRows, blockSize), m_ld);
    const Index colsNeeded = workspaceExtent(n, gridCols, blockSize);
    m_colCapacity = ceilDiv(rowsNeeded * colsNeeded, m_ld);
}

}  // namespace EigenExa
