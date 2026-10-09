/**
 * @file TestMatrix.cpp
 * @brief Deterministic symmetric test matrices (see TestMatrix.hpp).
 */
#include "TestMatrix.hpp"

#include <algorithm>

namespace EigenExa::Testing
{

std::uint64_t TestMatrix::splitMix64(std::uint64_t x)
{
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

double TestMatrix::element(std::uint64_t seed, Index i, Index j)
{
    const auto lo = static_cast<std::uint64_t>(std::min(i, j));
    const auto hi = static_cast<std::uint64_t>(std::max(i, j));
    const std::uint64_t h = splitMix64(splitMix64(splitMix64(seed) ^ lo) ^ hi);

    // The 53 high bits as an integer in [0, 2^53), shifted to [-2^52, 2^52)
    // and scaled by 2^-52: exact, giving a value in [-1, 1).
    const Index mantissa = static_cast<Index>(h >> 11) - (Index{1} << 52);
    return static_cast<double>(mantissa) * 0x1p-52;
}

Index TestMatrix::cyclicLocalCount(Index n, Index nProcs, Index iProc)
{
    return iProc < n ? (n - iProc + nProcs - 1) / nProcs : 0;
}

void TestMatrix::fillLocal(Index n, std::uint64_t seed,
                           Index gridRows, Index gridCols,
                           Index myGridRow, Index myGridCol,
                           double* local, Index ld)
{
    const Index localRows = cyclicLocalCount(n, gridRows, myGridRow);
    const Index localCols = cyclicLocalCount(n, gridCols, myGridCol);

    for (Index lj = 0; lj < localCols; ++lj)
    {
        const Index j = lj * gridCols + myGridCol;
        double* column = local + lj * ld;
        for (Index li = 0; li < localRows; ++li)
        {
            const Index i = li * gridRows + myGridRow;
            column[li] = element(seed, i, j);
        }
    }
}

}  // namespace EigenExa::Testing
