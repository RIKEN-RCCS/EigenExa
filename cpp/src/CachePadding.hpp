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
Index cachePaddedLeadingDimension(Index minimumSize, Index unroll, Index windowL1, Index windowL2);

}  // namespace EigenExa
