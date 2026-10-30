/**
 * @file ResidentMemory.hpp
 * @brief The peak resident memory of the process (benchmarks and step 6.3's
 *        test of large leading dimensions).
 */
#pragma once

namespace EigenExa::Testing
{

/// Resident memory of this process (static members only).
class ResidentMemory
{
public:
    ResidentMemory() = delete;

    /// Peak resident memory of this process so far, in MiB (getrusage's ru_maxrss).
    static double peakMiB();
};

}  // namespace EigenExa::Testing
