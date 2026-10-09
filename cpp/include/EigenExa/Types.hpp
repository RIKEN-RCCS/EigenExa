/**
 * @file Types.hpp
 * @brief Basic types of EigenExa::PentaSolver.
 */
#pragma once

#include <cstdint>

namespace EigenExa {

/**
 * @brief Integer type of every size, index and offset (doc/C++PORT.md, D5).
 *
 * 64-bit everywhere, including global matrix indices, independently of the
 * integer width of the linked BLAS / LAPACK / ScaLAPACK (see LapackInt in the
 * library-internal header Lapack.hpp).
 */
using Index = std::int64_t;

}  // namespace EigenExa
