/**
 * @file CachePadding.hpp
 * @brief Leading dimensions that avoid cache thrashing (library-internal).
 *
 * Replaces CSTAB_get_optdim (src/CSTAB.F, C++ version in src/CSTAB/CSTAB.hpp)
 * with the cache parameters of src/CSTAB.h.
 *
 * Background. In a column-major array with leading dimension ld, the elements
 * (i, j) and (i, j + k) are k * ld doubles apart. A w-way set-associative
 * cache of S bytes maps two addresses to the same set when they differ by a
 * multiple of S / w bytes, the "set stride". If k * ld is close to a multiple
 * of the set stride for small k, the columns that an unrolled loop touches at
 * the same time compete for the same few cache lines, and the cache thrashes.
 *
 * The search: round the minimum size up to an odd multiple of the L1 line
 * (in doubles); then, for k = 1, 2, ... up to the number of columns touched
 * at once per cache way, check whether k * ld lies within a window of
 * +-delta/2 doubles around a multiple of the L1 set stride (then of the L2 set
 * stride); if so, increase ld just past the window and repeat.
 *
 * The cache parameters are those of the reference (L1: 64 KiB, 4-way, 256-byte
 * lines; L2: 8 MiB, 16-way, 256-byte lines), which look tuned for Fujitsu
 * processors rather than x86. They are kept identical for now, so that the
 * layout equals the reference's; they are a candidate for tuning later.
 */
#pragma once

#include "EigenExa/Types.hpp"

namespace EigenExa {

/// Leading dimensions that avoid cache thrashing (stateless: static members only).
class CachePadding {
private:
    // Cache parameters of the reference (src/CSTAB.h), in bytes.
    static constexpr Index kL1Size = 64 * 1024;
    static constexpr Index kL1Ways = 4;
    static constexpr Index kL1LineSize = 256;
    static constexpr Index kL2Size = 8 * 1024 * 1024;
    static constexpr Index kL2Ways = 16;

    // The same in doubles.
    static constexpr Index kL1SetStride = kL1Size / kL1Ways / 8;  ///< L1_LSIZE  = 2048
    static constexpr Index kL1Line = kL1LineSize / 8;             ///< L1_WINDOW = 32
    static constexpr Index kL2SetStride = kL2Size / kL2Ways / 8;  ///< L2_LSIZE  = 65536

    /**
     * If some multiple k * ld (k = 1 .. maxMultiple) lies within +-window/2 of
     * a multiple of setStride, returns how much ld must grow to leave the
     * window (for the first such k); otherwise 0.
     */
    static Index growthToLeaveWindow(Index ld, Index maxMultiple, Index setStride, Index window);

public:
    CachePadding() = delete;

    /**
     * @brief Smallest leading dimension >= @p minimumSize that avoids cache
     *        thrashing for loops touching about @p unroll columns at once.
     * @param minimumSize Minimum leading dimension (number of rows), >= 1.
     * @param unroll      Number of columns accessed at the same time.
     * @param windowL1    Width (in doubles) of the forbidden window around a
     *                    multiple of the L1 set stride.
     * @param windowL2    Same for the L2 set stride.
     * @return The padded leading dimension.
     */
    static Index leadingDimension(Index minimumSize, Index unroll, Index windowL1, Index windowL2);
};

}  // namespace EigenExa
