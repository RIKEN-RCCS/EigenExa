/**
 * @file PentadiagonalReduction.cpp
 * @brief Reduction to pentadiagonal form (see PentadiagonalReduction.hpp).
 */
#include "PentadiagonalReduction.hpp"

#include "CachePadding.hpp"
#include "MPI.hpp"
#include "Math.hpp"
#include "ProcessGrid.hpp"

#include <algorithm>

namespace EigenExa
{

PentadiagonalReduction::PentadiagonalReduction(const ProcessGrid& grid, Index n, Index blockSize)
    : m_grid(grid),
      m_layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), blockSize),
      m_n(n),
      m_blockSize(std::min(blockSize, n)),
      m_ldPanel(m_layout.ld()),
      m_ldv(CachePadding::leadingDimension(Math::ceilDiv(n, grid.rows()) + 2, 6, 64, 96)),
      m_panel(static_cast<std::size_t>(m_ldPanel * m_blockSize)),
      m_ux(static_cast<std::size_t>(m_ldv * m_blockSize)),
      m_uy(static_cast<std::size_t>(m_ldv * m_blockSize)),
      m_vx(static_cast<std::size_t>(m_ldv * m_blockSize)),
      m_vy(static_cast<std::size_t>(m_ldv * m_blockSize)),
      m_diagonal(static_cast<std::size_t>(m_ldv))
{
    // nop.
}

Index PentadiagonalReduction::panelCount() const
{
    return m_n > firstBase() ? Math::ceilDiv(m_n - firstBase(), m_blockSize) : 0;
}

void PentadiagonalReduction::initialise(double* a, Index lda, double* d, double* e, Index lde) const
{
    std::fill(d, d + m_n, 0.0);
    std::fill(e, e + m_n, 0.0);
    std::fill(e + lde, e + lde + m_n, 0.0);

    for (Index g = m_layout.firstOwnDiagonal(0); g >= 0 && g < m_n; g += m_layout.diagonalPeriod())
    {
        d[g] = a[m_layout.localRow(g) + m_layout.localCol(g) * lda];
    }

    // The strictly lower triangle: in local column j (global g), the local
    // rows of the global rows g + 1, ..., and the padding rows.
    for (Index j = 0; j < m_layout.localCols(); ++j)
    {
        double* column = a + j * lda;
        std::fill(column + m_layout.localRowCount(m_layout.globalCol(j) + 1), column + lda, 0.0);
    }
}

void PentadiagonalReduction::loadPanel(double* a, Index lda, Index base, Index width)
{
    const Index rows = m_layout.localRowCount(base + width);
    for (Index j = m_layout.localColCount(base); j < m_layout.localColCount(base + width); ++j)
    {
        const double* column = a + j * lda;
        std::copy(column, column + rows, m_panel.data() + (m_layout.globalCol(j) - base) * m_ldPanel);
    }

    // The diagonal of the columns left of the panel's last one.
    for (Index g = m_layout.firstOwnDiagonal(0); g >= 0 && g < base + width - 1; g += m_layout.diagonalPeriod())
    {
        double& element = a[m_layout.localRow(g) + m_layout.localCol(g) * lda];
        m_diagonal[static_cast<std::size_t>(m_layout.localCol(g))] = element;
        element = 0.0;
    }

    const Index rowsX = Math::ceilDiv(base + width, m_grid.rows());
    const Index rowsY = Math::ceilDiv(base + width, m_grid.cols());
    for (Index k = 0; k < width; ++k)
    {
        std::fill_n(m_ux.data() + k * m_ldv, rowsX, 0.0);
        std::fill_n(m_vx.data() + k * m_ldv, rowsX, 0.0);
        std::fill_n(m_uy.data() + k * m_ldv, rowsY, 0.0);
        std::fill_n(m_vy.data() + k * m_ldv, rowsY, 0.0);
    }
}

void PentadiagonalReduction::storePanel(double* a, Index lda, Index base, Index width) const
{
    for (Index j = m_layout.localColCount(base); j < m_layout.localColCount(base + width); ++j)
    {
        const Index g = m_layout.globalCol(j);
        const double* column = m_panel.data() + (g - base) * m_ldPanel;
        std::copy(column, column + m_layout.localRowCount(g + 1), a + j * lda);
    }

    for (Index g = m_layout.firstOwnDiagonal(0); g >= 0 && g < base; g += m_layout.diagonalPeriod())
    {
        const Index localCol = m_layout.localCol(g);
        a[m_layout.localRow(g) + localCol * lda] = m_diagonal[static_cast<std::size_t>(localCol)];
    }
}

void PentadiagonalReduction::finalise(double* a, Index lda, double* d, double* e, Index lde) const
{
    // The subdiagonal elements of the columns left of the first panel, on
    // their owners (the other processes take 0).
    double* e1 = e;
    double* e2 = e + lde;
    const auto takeElement = [&](Index row, Index col) {
        if (m_layout.rowOwner(row) != m_layout.myGridRow() || m_layout.colOwner(col) != m_layout.myGridCol())
        {
            return 0.0;
        }
        double& element = a[m_layout.localRow(row) + m_layout.localCol(col) * lda];
        const double value = element;
        element = 0.0;
        return value;
    };
    if (m_n >= 2)
    {
        for (Index c = 1 + m_n % 2; c >= 1; --c)
        {
            e1[c] = takeElement(c - 1, c);
            if (c >= 2)
            {
                e2[c] = takeElement(c - 2, c);
            }
        }
    }

    for (Index g = m_layout.firstOwnDiagonal(0); g >= 0 && g < m_n; g += m_layout.diagonalPeriod())
    {
        std::swap(d[g], a[m_layout.localRow(g) + m_layout.localCol(g) * lda]);
    }

    MPI::allreduceInPlace(d, m_n, MPI_SUM, m_grid.comm());
    if (m_n % 2 == 1)
    {
        if (m_n >= 3)
        {
            double values[3] = {e1[1], e1[2], e2[2]};
            MPI::allreduceInPlace(values, 3, MPI_SUM, m_grid.comm());
            e1[1] = values[0];
            e1[2] = values[1];
            e2[2] = values[2];
        }
    }
    else
    {
        // The owner of A(0, 1) broadcasts along its grid column, then every
        // process of that grid row along its grid row.
        const int ownerRow = m_layout.rowOwner(0);
        const int ownerCol = m_layout.colOwner(1);
        if (m_grid.myCol() == ownerCol)
        {
            MPI::bcast(e1 + 1, 1, ownerRow, m_grid.colComm());
        }
        MPI::bcast(e1 + 1, 1, ownerCol, m_grid.rowComm());
    }

    e1[0] = 0.0;
    e2[0] = 0.0;
    if (m_n >= 2)
    {
        e2[1] = 0.0;
    }
}

}  // namespace EigenExa
