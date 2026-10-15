/**
 * @file ReferenceSums.cpp
 * @brief Where the reference sums by hand (see ReferenceSums.hpp).
 */
#include "ReferenceSums.hpp"

#include <algorithm>

namespace EigenExa::Testing
{

bool ReferenceSums::byHand(Index length, Index processes)
{
#if defined(__INTEL_LLVM_COMPILER)
    return processes >= 3 && length < std::max<Index>(processes, 32);
#else
    (void)length;
    (void)processes;
    return false;
#endif
}

bool ReferenceSums::byHandInReduction(Index rows, Index cols)
{
    return byHand(0, std::max(rows, cols));
}

}  // namespace EigenExa::Testing
