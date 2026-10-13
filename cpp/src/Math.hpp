/**
 * @file Math.hpp
 * @brief Small integer arithmetic used throughout the library
 *        (library-internal).
 *
 * One definition of each helper, used everywhere (doc/TASK.md, coding style).
 */
#pragma once

#include "EigenExa/Types.hpp"

namespace EigenExa
{

/// Integer helpers (stateless: static members only).
class Math
{
public:
    Math() = delete;

    /// ceil(@p a / @p b) for a >= 0, b > 0.
    static constexpr Index ceilDiv(Index a, Index b) { return (a + b - 1) / b; }

    /// Smallest multiple of @p b that is >= @p a, for a >= 0, b > 0.
    static constexpr Index roundUp(Index a, Index b) { return ceilDiv(a, b) * b; }

    /**
     * @brief Number of indices in [0, @p n) congruent to @p first modulo
     *        @p period: first, first + period, ... < n. For n, first >= 0 and
     *        period > 0; 0 if first >= n.
     *
     * With period = the number of processes along a grid dimension and
     * first = a process's position, the number of indices that process owns
     * in the element-cyclic distribution (the reference's eigen_loop_end).
     */
    static constexpr Index cyclicCount(Index n, Index period, Index first)
    {
        return first < n ? ceilDiv(n - first, period) : 0;
    }
};

}  // namespace EigenExa
