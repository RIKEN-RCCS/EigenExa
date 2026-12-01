/**
 * @file TestMatrix.cpp
 * @brief Deterministic symmetric test matrices (see TestMatrix.hpp).
 */
#include "TestMatrix.hpp"

#include "Math.hpp"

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

double TestMatrix::value(std::uint64_t seed, std::uint64_t a, std::uint64_t b)
{
    const std::uint64_t h = splitMix64(splitMix64(splitMix64(seed) ^ a) ^ b);

    // The 53 high bits as an integer in [0, 2^53), shifted to [-2^52, 2^52)
    // and scaled by 2^-52: exact, giving a value in [-1, 1).
    const Index mantissa = static_cast<Index>(h >> 11) - (Index{1} << 52);
    return static_cast<double>(mantissa) * 0x1p-52;
}

double TestMatrix::element(std::uint64_t seed, Index i, Index j)
{
    return value(seed, static_cast<std::uint64_t>(std::min(i, j)), static_cast<std::uint64_t>(std::max(i, j)));
}

void TestMatrix::fillLocal(Index n, std::uint64_t seed,
                           Index gridRows, Index gridCols,
                           Index myGridRow, Index myGridCol,
                           double *local, Index ld, double magnitude)
{
    const Index localRows = Math::cyclicCount(n, gridRows, myGridRow);
    const Index localCols = Math::cyclicCount(n, gridCols, myGridCol);

    for (Index lj = 0; lj < localCols; ++lj)
    {
        const Index j = lj * gridCols + myGridCol;
        double *column = local + lj * ld;
        for (Index li = 0; li < localRows; ++li)
        {
            const Index i = li * gridRows + myGridRow;
            column[li] = element(seed, i, j) * magnitude;
        }
    }
}

std::vector<double> TestMatrix::local(Index n, std::uint64_t seed, const LocalLayout &layout, Index ld,
                                      double magnitude, double padding)
{
    std::vector<double> a(static_cast<std::size_t>(ld * layout.colCapacity()), padding);
    fillLocal(n, seed, layout.gridRows(), layout.gridCols(), layout.myGridRow(), layout.myGridCol(), a.data(), ld,
              magnitude);
    return a;
}

std::vector<double> TestMatrix::full(Index n, std::uint64_t seed)
{
    std::vector<double> a(static_cast<std::size_t>(n * n));
    for (Index j = 0; j < n; ++j)
    {
        for (Index i = 0; i < n; ++i)
        {
            a[static_cast<std::size_t>(i + j * n)] = element(seed, i, j);
        }
    }
    return a;
}

}  // namespace EigenExa::Testing
