/**
 * @file CommandLine.hpp
 * @brief Helpers for the command lines of the test and benchmark programs.
 */
#pragma once

#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// Command-line helpers (static members only).
class CommandLine
{
public:
    CommandLine() = delete;

    /// The non-empty items of a comma-separated list ("1,5,33" -> {"1", "5", "33"}).
    static std::vector<std::string> splitList(const std::string& text);
};

}  // namespace EigenExa::Testing
