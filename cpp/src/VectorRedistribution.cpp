/**
 * @file VectorRedistribution.cpp
 * @brief Row-to-column redistribution of vectors (see VectorRedistribution.hpp).
 */
#include "VectorRedistribution.hpp"

#include "EigenExa/LocalLayout.hpp"
#include "MPI.hpp"
#include "ProcessGrid.hpp"

#include <algorithm>
#include <numeric>

namespace EigenExa
{

namespace
{

/// ceil(a / b) for a >= 0, b > 0.
Index ceilDiv(Index a, Index b) { return (a + b - 1) / b; }

/// Number of indices in [0, n) with index mod nProcs == iProc.
Index cyclicCount(Index n, Index nProcs, Index iProc)
{
    return iProc < n ? (n - iProc + nProcs - 1) / nProcs : 0;
}

}  // namespace

VectorRedistribution::VectorRedistribution(const ProcessGrid& grid, Index maxLength)
    : m_grid(grid),
      m_period(std::lcm(Index{grid.rows()}, Index{grid.cols()})),
      m_firstShared(static_cast<std::size_t>(grid.rows())),
      m_counts(static_cast<std::size_t>(grid.rows())),
      m_displacements(static_cast<std::size_t>(grid.rows()))
{
    int sources = 0;
    for (std::size_t row = 0; row < m_firstShared.size(); ++row)
    {
        m_firstShared[row] =
            LocalLayout::firstDiagonal(grid.rows(), grid.cols(), static_cast<int>(row), grid.myCol());
        if (m_firstShared[row] >= 0)
        {
            ++sources;
            m_singleSource = static_cast<int>(row);
        }
    }
    if (sources > 1)
    {
        m_singleSource = -1;
        m_send.resize(static_cast<std::size_t>(2 * ceilDiv(maxLength, m_period)));
    }
    m_receive.resize(static_cast<std::size_t>(2 * ceilDiv(maxLength, grid.cols())));
}

Index VectorRedistribution::sharedCount(std::size_t row, Index length) const
{
    const Index first = m_firstShared[row];
    return first >= 0 && first < length ? (length - 1 - first) / m_period + 1 : 0;
}

void VectorRedistribution::pack(Index length, const double* x0, const double* x1, double* packed) const
{
    const Index rows = m_grid.rows();
    const auto myRow = static_cast<std::size_t>(m_grid.myRow());
    const Index first = m_firstShared[myRow];
    const Index count = sharedCount(myRow, length);
    for (Index k = 0; k < count; ++k)
    {
        const Index localRow = (first + k * m_period) / rows;
        packed[k] = x0[localRow];
        packed[count + k] = x1[localRow];
    }
}

void VectorRedistribution::rowsToColumns(Index length, const double* x0, const double* x1, double* y0,
                                         double* y1)
{
    const std::size_t rows = m_firstShared.size();
    const Index cols = m_grid.cols();

    Index displacement = 0;
    for (std::size_t row = 0; row < rows; ++row)
    {
        m_counts[row] = 2 * sharedCount(row, length);
        m_displacements[row] = displacement;
        displacement += m_counts[row];
    }

    if (m_singleSource >= 0)
    {
        if (m_grid.myRow() == m_singleSource)
        {
            pack(length, x0, x1, m_receive.data());
        }
        if (rows > 1)
        {
            MPI::bcast(m_receive.data(), m_counts[static_cast<std::size_t>(m_singleSource)], m_singleSource,
                       m_grid.colComm());
        }
    }
    else
    {
        pack(length, x0, x1, m_send.data());
        MPI::allgatherv(m_send.data(), m_receive.data(), m_counts.data(), m_displacements.data(),
                        m_grid.colComm());
    }

    for (std::size_t row = 0; row < rows; ++row)
    {
        const Index count = m_counts[row] / 2;
        const double* received = m_receive.data() + m_displacements[row];
        for (Index k = 0; k < count; ++k)
        {
            const Index localCol = (m_firstShared[row] + k * m_period) / cols;
            y0[localCol] = received[k];
            y1[localCol] = received[count + k];
        }
    }

    padColumns(y0, length);
    padColumns(y1, length);
}

void VectorRedistribution::padRows(double* x, Index length) const
{
    const Index rows = m_grid.rows();
    std::fill(x + cyclicCount(length, rows, m_grid.myRow()), x + ceilDiv(length, rows), 0.0);
}

void VectorRedistribution::padColumns(double* y, Index length) const
{
    const Index cols = m_grid.cols();
    std::fill(y + cyclicCount(length, cols, m_grid.myCol()), y + ceilDiv(length, cols), 0.0);
}

}  // namespace EigenExa
