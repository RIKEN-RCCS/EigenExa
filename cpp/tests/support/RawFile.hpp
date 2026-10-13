/**
 * @file RawFile.hpp
 * @brief Files of raw doubles, as the Python scripts in tests/python read them.
 */
#pragma once

#include <cstddef>
#include <string>

namespace EigenExa::Testing
{

/// Files of raw doubles, as the Python scripts in tests/python read them (static members only).
class RawFile
{
public:
    RawFile() = delete;

    /**
     * @brief Writes @p count doubles in native byte order (little-endian on
     *        all supported platforms) to the file @p path, replacing it.
     * @return Whether the file was written completely.
     */
    static bool writeDoubles(const std::string& path, const double* data, std::size_t count);
};

}  // namespace EigenExa::Testing
