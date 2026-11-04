/**
 * @file LargeArray.cpp
 * @brief An array of doubles whose pages are mapped on first touch (see
 *        LargeArray.hpp).
 */
#include "LargeArray.hpp"

#include <sys/mman.h>

namespace EigenExa::Testing
{

LargeArray::LargeArray(Index count)
{
    const std::size_t bytes = static_cast<std::size_t>(count) * sizeof(double);
    void *mapped = mmap(nullptr, bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
    if (mapped != MAP_FAILED)
    {
        m_data = static_cast<double *>(mapped);
        m_bytes = bytes;
    }
}

LargeArray::~LargeArray()
{
    if (m_data != nullptr)
    {
        munmap(m_data, m_bytes);
    }
}

}  // namespace EigenExa::Testing
