/**
 * @file QLayout.cpp
 * @brief Where the D&C keeps Q in Z's memory (see QLayout.hpp).
 */
#include "QLayout.hpp"

#include "CachePadding.hpp"
#include "Math.hpp"

namespace EigenExa
{

Index QLayout::leadingDimension(Index n, int gridRows)
{
    const Index rows = Math::roundUp(Math::ceilDiv(n, gridRows), blockSize(n));
    return CachePadding::leadingDimension(rows, 6, 64, 128);
}

Index QLayout::columnCount(Index n, int gridCols)
{
    return Math::roundUp(Math::ceilDiv(n, gridCols), blockSize(n));
}

}  // namespace EigenExa
