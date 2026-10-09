/**
 * @file CachePadding.cpp
 * @brief Leading dimensions that avoid cache thrashing (see CachePadding.hpp).
 */
#include "CachePadding.hpp"

#include <cstdlib>

namespace EigenExa {

namespace {

// Cache parameters of the reference (src/CSTAB.h), in bytes.
constexpr Index kL1Size = 64 * 1024;
constexpr Index kL1Ways = 4;
constexpr Index kL1LineSize = 256;
constexpr Index kL2Size = 8 * 1024 * 1024;
constexpr Index kL2Ways = 16;

// The same in doubles.
constexpr Index kL1SetStride = kL1Size / kL1Ways / 8;   // L1_LSIZE  = 2048
constexpr Index kL1Line = kL1LineSize / 8;              // L1_WINDOW = 32
constexpr Index kL2SetStride = kL2Size / kL2Ways / 8;   // L2_LSIZE  = 65536

/**
 * If some multiple k * ld (k = 1 .. maxMultiple) lies within +-window/2 of a
 * multiple of setStride, returns how much ld must grow to leave the window
 * (for the first such k); otherwise 0.
 */
Index growthToLeaveWindow(Index ld, Index maxMultiple, Index setStride, Index window)
{
    for (Index k = 1; k <= maxMultiple; ++k) {
        // Distance of k * ld to the nearest multiple of setStride, in [-setStride/2, setStride/2).
        const Index distance = (k * ld + setStride / 2) % setStride - setStride / 2;
        if (std::abs(distance) <= window / 2) {
            return (window / 2 - distance - 1) / k + 1;
        }
    }
    return 0;
}

}  // namespace

Index cachePaddedLeadingDimension(Index minimumSize, Index unroll, Index windowL1, Index windowL2)
{
    // Columns touched at the same time per cache way (as in the reference:
    // floor((1.2 unroll - 1) / ways) + 1).
    const auto columnsPerWay = [unroll](Index ways) {
        return static_cast<Index>((static_cast<double>(unroll) * 1.2 - 1.0) / static_cast<double>(ways)) + 1;
    };
    const Index maxMultipleL1 = columnsPerWay(kL1Ways);
    const Index maxMultipleL2 = columnsPerWay(kL2Ways);

    Index ld = minimumSize;
    while (true) {
        // Round up to an odd multiple of the L1 line.
        ld = (ld - 1) / kL1Line + 1;
        ld = (ld / 2) * 2 + 1;
        ld *= kL1Line;

        Index growth = growthToLeaveWindow(ld, maxMultipleL1, kL1SetStride, windowL1);
        if (growth == 0) {
            growth = growthToLeaveWindow(ld, maxMultipleL2, kL2SetStride, windowL2);
        }
        if (growth == 0) {
            return ld;
        }
        ld += growth;
    }
}

}  // namespace EigenExa
