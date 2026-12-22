/**
 * @file VectorRedistribution.hpp
 * @brief Copies of vectors from the row distribution to the column
 *        distribution of the process grid (library-internal; roadmap
 *        phase 4, step 4.1; doc/C++PORT.md, D21).
 *
 * The reduction keeps a vector of global length n in two forms:
 *  - row distribution ("x"): process (r, c) holds the elements g with
 *    g mod rows = r, at local index g div rows (like a column of A);
 *  - column distribution ("y"): process (r, c) holds the elements g with
 *    g mod cols = c, at local index g div cols (like a row of A).
 * Both are replicated: every process of a grid row holds the same x, every
 * process of a grid column the same y.
 *
 * Process (r, c) needs the elements g with g mod cols = c. Those with
 * g mod rows = r' come from grid row r' (any process of it in grid column c
 * has them); they exist if r' and c agree modulo gcd(rows, cols) and repeat
 * with the period lcm(rows, cols) (SolverLayout::firstDiagonal). So within a
 * grid column, every process contributes the elements it shares with that
 * column, and all receive all of them: one MPI_Allgatherv over colComm with
 * the exact counts (D21). If a single process contributes (rows divides
 * cols, in particular on square grids and 1 x p grids), an MPI_Bcast from it
 * does the same.
 *
 * Replaces the reference's datacast_dbl2 (src/comm.F, src/comm/comm.hpp:
 * datacast2), which needs the precomputed p0_, q0_ and the communicators
 * w_COMM_WORLD and z_COMM_WORLD, and eigen_vector_zeropad_x / _y
 * (src/eigen_libs0.F). Only copies, so the result is bit for bit the
 * reference's.
 */
#pragma once

#include "EigenExa/Types.hpp"

#include <cstddef>
#include <vector>

namespace EigenExa
{

class ProcessGrid;
struct GridPlace;

/// Row-to-column redistribution of pairs of vectors, for lengths up to a maximum; owns its buffers.
class VectorRedistribution
{
private:
    const ProcessGrid &m_grid;

    /// lcm(rows, cols): the period of the elements shared by two processes.
    Index m_period = 1;

    /// Per grid row r: the first element in [0, m_period) that r shares with my grid column, or -1.
    std::vector<Index> m_firstShared;

    /// The only grid row that shares elements with my grid column, or -1 if several do.
    int m_singleSource = -1;

    std::vector<Index> m_counts;         ///< Per grid row: doubles it contributes (both vectors).
    std::vector<Index> m_displacements;  ///< Per grid row: where its contribution starts in m_receive.
    std::vector<double> m_send;          ///< My contribution (Allgatherv only).
    std::vector<double> m_receive;       ///< All contributions of my grid column.

    /// Number of elements g < length with g = m_firstShared[row] mod m_period.
    Index sharedCount(std::size_t row, Index length) const;

    /**
     * Copies my elements shared with my grid column, g < length, from x0 and
     * x1 to @p packed: first those of x0 in ascending g, then those of x1.
     */
    void pack(Index length, const double *x0, const double *x1, double *packed) const;

public:
    /**
     * @brief Prepares redistributions of vectors of up to @p maxLength
     *        elements on @p grid (which must outlive this object).
     */
    VectorRedistribution(const ProcessGrid &grid, Index maxLength);

    /// The bytes it allocates for vectors of up to @p maxLength (a bound: m_send counted always).
    static std::size_t workspaceBytes(const GridPlace &grid, Index maxLength);

    VectorRedistribution(const VectorRedistribution &) = delete;
    VectorRedistribution &operator=(const VectorRedistribution &) = delete;

    /**
     * @brief y0, y1 := x0, x1 for the global elements 0 .. @p length - 1,
     *        from the row to the column distribution. Collective over the
     *        grid column (colComm); call from one thread.
     *
     * Afterwards y0 and y1 hold my localColCount(length) elements, and
     * zeros up to the common local length ceil(length / cols) (padColumns()).
     * x0 and x1 are read at the local rows of the elements g < length only.
     *
     * The reference's datacast_dbl2(y0, y1, x0, x1, ..., length, ...)
     * followed by eigen_vector_zeropad_y on y0 and y1.
     *
     * @param length  Global length, 0 <= length <= maxLength.
     * @param x0, x1  Row-distributed input vectors (local length at least
     *                localRowCount(length)).
     * @param y0, y1  Column-distributed output vectors (local length at
     *                least ceil(length / cols)).
     */
    void rowsToColumns(Index length, const double *x0, const double *x1, double *y0, double *y1);

    /**
     * @brief Zeroes the padding of a row-distributed vector of global length
     *        @p length: the local entries from localRowCount(length) up to the
     *        common local length ceil(length / rows) (on the processes that
     *        own fewer elements). The reference's eigen_vector_zeropad_x.
     */
    void padRows(double *x, Index length) const;

    /**
     * @brief Zeroes the padding of a column-distributed vector of global
     *        length @p length: the local entries from localColCount(length)
     *        up to ceil(length / cols). The reference's eigen_vector_zeropad_y.
     */
    void padColumns(double *y, Index length) const;
};

}  // namespace EigenExa
