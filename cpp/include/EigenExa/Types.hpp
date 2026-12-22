/**
 * @file Types.hpp
 * @brief Basic types of EigenExa::PentaSolver.
 */
#pragma once

#include <cstdint>

namespace EigenExa
{

/**
 * @brief Integer type of every size, index and offset.
 *
 * 64-bit everywhere, including global matrix indices, independently of the
 * integer width of the linked BLAS / LAPACK / ScaLAPACK (EIGENEXA_ILP64 in
 * Config.hpp; the solver converts, and checks, where it calls them).
 */
using Index = std::int64_t;

/**
 * @brief Order in which the processes of a communicator fill the 2D process
 *        grid (PentaSolver::Options::gridOrder).
 *
 * With p processes on a gridRows x gridCols grid, the process of rank r sits at
 *  - ColumnMajor (EigenExa's 'C', the default): row r mod gridRows,
 *    column r div gridRows;
 *  - RowMajor ('R'): row r div gridCols, column r mod gridCols.
 */
enum class GridOrder
{
    ColumnMajor,
    RowMajor,
};

}  // namespace EigenExa
