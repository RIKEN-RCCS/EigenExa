/**
 * @file LargeArray.hpp
 * @brief An array of doubles larger than the memory it uses: its pages are
 *        mapped on first touch (step 6.3's test of large leading dimensions).
 *
 * Anonymous private mmap without reserving swap (MAP_NORESERVE), so that
 * Linux's default overcommit heuristic also maps arrays larger than the
 * machine's memory; pages that are never written stay unmapped and do not
 * count as resident memory. Entries read before written are 0.
 */
#pragma once

#include "EigenExa/Types.hpp"

#include <cstddef>

namespace EigenExa::Testing
{

/// An array of doubles whose pages are mapped on first touch.
class LargeArray
{
private:
    /// The array; null if it could not be mapped.
    double *m_data = nullptr;

    /// The mapped bytes.
    std::size_t m_bytes = 0;

public:
    /// Maps @p count doubles (data() is null if that fails).
    explicit LargeArray(Index count);

    /// Unmaps the array.
    ~LargeArray();

    LargeArray(const LargeArray &) = delete;
    LargeArray &operator=(const LargeArray &) = delete;
    LargeArray(LargeArray &&) = delete;
    LargeArray &operator=(LargeArray &&) = delete;

    /// The array, or null if it could not be mapped.
    double *data() const { return m_data; }
};

}  // namespace EigenExa::Testing
