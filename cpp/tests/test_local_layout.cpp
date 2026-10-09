/**
 * @file test_local_layout.cpp
 * @brief Tests of LocalLayout and of the cache padding (no MPI, no reference).
 *
 * For several matrix sizes and grid shapes:
 *  - the local row/column counts of all grid positions add up to n, and
 *    globalRow/localRow, globalCol/localCol, rowOwner/colOwner are consistent:
 *    every global index is owned by exactly one grid position;
 *  - the local array holds the local part: ld() >= localRows(),
 *    colCapacity() >= localCols();
 * the cache padding never goes below its minimum and returns odd multiples of
 * the L1 line (32 doubles) or slightly more; and a large problem beyond the
 * reference's 32-bit limit gets a valid layout without overflow.
 * (Exact agreement with the reference: test_reference_layout.cpp.)
 * Returns 0 if all checks pass.
 */
#include "CachePadding.hpp"
#include "EigenExa/LocalLayout.hpp"

#include <cstdio>
#include <initializer_list>
#include <string>
#include <vector>

using namespace EigenExa;

namespace
{

int failures = 0;

void check(bool condition, const std::string& what)
{
    if (!condition)
    {
        std::printf("FAILED: %s\n", what.c_str());
        ++failures;
    }
}

void checkMapping(Index n, int gridRows, int gridCols)
{
    const std::string where = "n = " + std::to_string(n) + ", grid " + std::to_string(gridRows) +
                              " x " + std::to_string(gridCols);
    std::vector<int> rowOwners(static_cast<std::size_t>(n), 0);
    std::vector<int> colOwners(static_cast<std::size_t>(n), 0);
    Index totalRows = 0;
    Index totalCols = 0;

    for (int r = 0; r < gridRows; ++r)
    {
        for (int c = 0; c < gridCols; ++c)
        {
            const LocalLayout layout(n, gridRows, gridCols, r, c, 128);
            check(layout.ld() >= layout.localRows() && layout.colCapacity() >= layout.localCols(),
                  where + ": local array smaller than the local part");
            if (c == 0)
            {
                totalRows += layout.localRows();
                for (Index li = 0; li < layout.localRows(); ++li)
                {
                    const Index i = layout.globalRow(li);
                    check(i < n && layout.rowOwner(i) == r && layout.localRow(i) == li,
                          where + ": row mapping at local row " + std::to_string(li));
                    if (i < n)
                    {
                        ++rowOwners[static_cast<std::size_t>(i)];
                    }
                }
            }
            if (r == 0)
            {
                totalCols += layout.localCols();
                for (Index lj = 0; lj < layout.localCols(); ++lj)
                {
                    const Index j = layout.globalCol(lj);
                    check(j < n && layout.colOwner(j) == c && layout.localCol(j) == lj,
                          where + ": column mapping at local column " + std::to_string(lj));
                    if (j < n)
                    {
                        ++colOwners[static_cast<std::size_t>(j)];
                    }
                }
            }
        }
    }
    check(totalRows == n && totalCols == n, where + ": local counts do not add up to n");
    for (Index i = 0; i < n; ++i)
    {
        if (rowOwners[static_cast<std::size_t>(i)] != 1 || colOwners[static_cast<std::size_t>(i)] != 1)
        {
            check(false, where + ": index " + std::to_string(i) + " not owned exactly once");
            break;
        }
    }
}

void checkPadding()
{
    for (Index minimum = 1; minimum <= 20000; minimum += 7)
    {
        const Index ld = CachePadding::leadingDimension(minimum, 6, 64, 128);
        check(ld >= minimum, "padding below the minimum for " + std::to_string(minimum));
        // The search starts at an odd multiple of 32 and only grows past
        // forbidden windows, so the result is never far above the minimum.
        check(ld < minimum + 32 * 3 + 64, "padding unexpectedly large for " + std::to_string(minimum) +
                                              ": " + std::to_string(ld));
    }
}

void checkLarge()
{
    // n = 100000 on one process: 10^10 elements, far beyond 2^31.
    const LocalLayout layout(100000, 1, 1, 0, 0, 128);
    check(layout.localRows() == 100000 && layout.localCols() == 100000, "large: local counts");
    check(layout.localSize() >= Index{100000} * 100000, "large: local size " + std::to_string(layout.localSize()));
    check(layout.globalRow(99999) == 99999, "large: mapping");
}

}  // namespace

int main()
{
    for (const Index n : {1, 2, 3, 7, 64, 65, 100, 257, 1000})
    {
        for (const auto& grid : {std::pair{1, 1}, std::pair{1, 2}, std::pair{2, 2}, std::pair{2, 3},
                                 std::pair{3, 4}, std::pair{4, 4}})
        {
            checkMapping(n, grid.first, grid.second);
        }
    }
    checkPadding();
    checkLarge();
    if (failures == 0)
    {
        std::printf("LocalLayout: all checks passed\n");
    }
    return failures == 0 ? 0 : 1;
}
