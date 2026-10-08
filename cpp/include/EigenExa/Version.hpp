/**
 * @file Version.hpp
 * @brief Version and build information of EigenExa::PentaSolver.
 */
#pragma once

#include <string>

namespace EigenExa {

/**
 * @brief Human-readable description of this build.
 *
 * Contains the library version and the integer width of the linked
 * BLAS/LAPACK/ScaLAPACK, e.g. `"EigenExa::PentaSolver 0.1.0 (LP64)"`.
 * Intended for log output, so that every log tells which build produced it.
 *
 * @return Description of the build.
 */
std::string buildInfo();

}  // namespace EigenExa
