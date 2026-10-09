/**
 * @file Version.hpp
 * @brief Version and build information of EigenExa::PentaSolver.
 */
#pragma once

#include <string>

namespace EigenExa
{

/// Version and build information (stateless: static members only).
class Version
{
public:
    Version() = delete;

    /// Library version, e.g. "0.1.0".
    static std::string string();

    /// True if BLAS/LAPACK/ScaLAPACK are linked with 64-bit integers (ILP64).
    static bool ilp64();

    /**
     * @brief Human-readable description of this build, e.g.
     *        "EigenExa::PentaSolver 0.1.0 (LP64)".
     *
     * Intended for log output, so that every log tells which build produced it.
     */
    static std::string buildInfo();
};

}  // namespace EigenExa
