/**
 * @file TestMatrix.cpp
 * @brief Deterministic symmetric test matrices (see TestMatrix.hpp).
 */
#include "TestMatrix.hpp"

#include <algorithm>

namespace EigenExa::Testing {

std::uint64_t splitMix64(std::uint64_t x)
{
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

double testMatrixElement(std::uint64_t seed, std::int64_t i, std::int64_t j)
{
    const auto lo = static_cast<std::uint64_t>(std::min(i, j));
    const auto hi = static_cast<std::uint64_t>(std::max(i, j));
    const std::uint64_t h = splitMix64(splitMix64(splitMix64(seed) ^ lo) ^ hi);

    // The 53 high bits as an integer in [0, 2^53), shifted to [-2^52, 2^52)
    // and scaled by 2^-52: exact, giving a value in [-1, 1).
    const std::int64_t mantissa = static_cast<std::int64_t>(h >> 11) - (std::int64_t{1} << 52);
    return static_cast<double>(mantissa) * 0x1p-52;
}

std::int64_t cyclicLocalCount(std::int64_t n, std::int64_t nProcs, std::int64_t iProc)
{
    return iProc < n ? (n - iProc + nProcs - 1) / nProcs : 0;
}

void fillLocalTestMatrix(std::int64_t n, std::uint64_t seed,
                         std::int64_t gridRows, std::int64_t gridCols,
                         std::int64_t myGridRow, std::int64_t myGridCol,
                         double* local, std::int64_t ld)
{
    const std::int64_t localRows = cyclicLocalCount(n, gridRows, myGridRow);
    const std::int64_t localCols = cyclicLocalCount(n, gridCols, myGridCol);

    for (std::int64_t lj = 0; lj < localCols; ++lj) {
        const std::int64_t j = lj * gridCols + myGridCol;
        double* column = local + lj * ld;
        for (std::int64_t li = 0; li < localRows; ++li) {
            const std::int64_t i = li * gridRows + myGridRow;
            column[li] = testMatrixElement(seed, i, j);
        }
    }
}

}  // namespace EigenExa::Testing
