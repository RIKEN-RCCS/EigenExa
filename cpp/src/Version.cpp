/**
 * @file Version.cpp
 * @brief Version and build information of EigenExa::PentaSolver.
 */
#include "EigenExa/Version.hpp"

#include "EigenExa/Config.hpp"

namespace EigenExa {

std::string buildInfo()
{
    return std::string("EigenExa::PentaSolver ") + EIGENEXA_VERSION_STRING +
           (EIGENEXA_ILP64 ? " (ILP64)" : " (LP64)");
}

}  // namespace EigenExa
