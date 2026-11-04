/**
 * @file RawFile.cpp
 * @brief Files of raw doubles (see RawFile.hpp).
 */
#include "RawFile.hpp"

#include <cstdio>

namespace EigenExa::Testing
{

bool RawFile::writeDoubles(const std::string &path, const double *data, std::size_t count)
{
    std::FILE *file = std::fopen(path.c_str(), "wb");
    if (file == nullptr)
    {
        return false;
    }
    const bool written = std::fwrite(data, sizeof(double), count, file) == count;
    return std::fclose(file) == 0 && written;
}

}  // namespace EigenExa::Testing
