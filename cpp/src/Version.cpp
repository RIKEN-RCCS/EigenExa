/**
 * @file Version.cpp
 * @brief Version and build information (see EigenExa/Version.hpp).
 */
#include "EigenExa/Version.hpp"

#include "EigenExa/Config.hpp"

namespace EigenExa {

std::string Version::string()
{
    return EIGENEXA_VERSION_STRING;
}

bool Version::ilp64()
{
    return EIGENEXA_ILP64 != 0;
}

std::string Version::buildInfo()
{
    return "EigenExa::PentaSolver " + string() + (ilp64() ? " (ILP64)" : " (LP64)");
}

}  // namespace EigenExa
