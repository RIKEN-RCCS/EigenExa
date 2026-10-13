/**
 * @file CommandLine.cpp
 * @brief Helpers for the command lines of the test and benchmark programs (see CommandLine.hpp).
 */
#include "CommandLine.hpp"

#include <sstream>

namespace EigenExa::Testing
{

std::vector<std::string> CommandLine::splitList(const std::string& text)
{
    std::vector<std::string> items;
    std::stringstream stream(text);
    std::string item;
    while (std::getline(stream, item, ','))
    {
        if (!item.empty())
        {
            items.push_back(item);
        }
    }
    return items;
}

}  // namespace EigenExa::Testing
