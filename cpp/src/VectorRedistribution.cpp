/**
 * @file VectorRedistribution.cpp
 * @brief Row-to-column redistribution of vectors (see VectorRedistribution.hpp).
 */
#include "VectorRedistribution.hpp"

#include "EigenExa/LocalLayout.hpp"
#include "MPI.hpp"
#include "Math.hpp"
#include "ProcessGrid.hpp"

#include <algorithm>
#include <numeric>

namespace EigenExa
{

VectorRedistribution::VectorRedistribution(const ProcessGrid &grid, Index maxLength) :
    m_grid(grid),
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
        m_send.resize(static_cast<std::size_t>(2 * Math::ceilDiv(maxLength, m_period)));
    }
    m_receive.resize(static_cast<std::size_t>(2 * Math::ceilDiv(maxLength, grid.cols())));
}

std::size_t VectorRedistribution::workspaceBytes(const GridPlace &grid, Index maxLength)
{
    const Index period = std::lcm(Index{grid.rows}, Index{grid.cols});
    const Index doubles = 2 * Math::ceilDiv(maxLength, period) + 2 * Math::ceilDiv(maxLength, grid.cols);
    return sizeof(double) * static_cast<std::size_t>(doubles) + 3 * sizeof(Index) * static_cast<std::size_t>(grid.rows);
}

Index VectorRedistribution::sharedCount(std::size_t row, Index length) const
{
    const Index first = m_firstShared[row];
    return first >= 0 ? Math::cyclicCount(length, m_period, first) : 0;
}

void VectorRedistribution::pack(Index length, const double *x0, const double *x1, double *packed) const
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

void VectorRedistribution::rowsToColumns(Index length, const double *x0, const double *x1, double *y0,
                                         double *y1)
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
        const Index received = m_displacements[row];  // in m_receive; the segment may be empty at its end
        for (Index k = 0; k < count; ++k)
        {
            const Index localCol = (m_firstShared[row] + k * m_period) / cols;
            y0[localCol] = m_receive[static_cast<std::size_t>(received + k)];
            y1[localCol] = m_receive[static_cast<std::size_t>(received + count + k)];
        }
    }

    padColumns(y0, length);
    padColumns(y1, length);
}

void VectorRedistribution::padRows(double *x, Index length) const
{
    const Index rows = m_grid.rows();
    std::fill(x + Math::cyclicCount(length, rows, m_grid.myRow()), x + Math::ceilDiv(length, rows), 0.0);
}

void VectorRedistribution::padColumns(double *y, Index length) const
{
    const Index cols = m_grid.cols();
    std::fill(y + Math::cyclicCount(length, cols, m_grid.myCol()), y + Math::ceilDiv(length, cols), 0.0);
}

}  // namespace EigenExa
