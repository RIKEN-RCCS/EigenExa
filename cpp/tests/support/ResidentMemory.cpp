/**
 * @file ResidentMemory.cpp
 * @brief The peak resident memory of the process (see ResidentMemory.hpp).
 */
#include "ResidentMemory.hpp"

#include <sys/resource.h>

namespace EigenExa::Testing
{

double ResidentMemory::peakMiB()
{
    rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
#if defined(__APPLE__)
    return static_cast<double>(usage.ru_maxrss) / (1024.0 * 1024.0);  // bytes
#else
    return static_cast<double>(usage.ru_maxrss) / 1024.0;  // kilobytes
#endif
}

}  // namespace EigenExa::Testing
