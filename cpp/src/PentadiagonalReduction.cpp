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
#include <cmath>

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
      m_diagonal(static_cast<std::size_t>(m_ldv)),
      m_redistribution(grid, n)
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

void PentadiagonalReduction::computeReflectors(Index base, Index column, double* e, Index lde)
{
    const Index L = column - 1;  // the pair's reflectors have the rows 0 .. L - 1
    const Index slot = column - 1 - base;
    double* w0 = m_panel.data() + slot * m_ldPanel;
    double* w1 = w0 + m_ldPanel;
    double* ux0 = m_ux.data() + slot * m_ldv;
    double* ux1 = ux0 + m_ldv;
    double* uy0 = m_uy.data() + slot * m_ldv;
    double* uy1 = uy0 + m_ldv;

    // Local row of global row g, or -1 if another grid row owns it (eigen_owner_index).
    const auto ownRow = [this](Index g)
    {
        return m_layout.rowOwner(g) == m_layout.myGridRow() ? m_layout.localRow(g) : Index{-1};
    };

    // 1. Both panel columns to every process of the grid row (bcastw).
    const Index rowsToSend = Math::ceilDiv(L + 1, m_grid.rows());
    MPI::bcast(w0, rowsToSend, m_layout.colOwner(column - 1), m_grid.rowComm());
    MPI::bcast(w1, rowsToSend, m_layout.colOwner(column), m_grid.rowComm());

    const Index rows = m_layout.localRowCount(L);
    std::copy(w0, w0 + rows, ux0);
    std::copy(w1, w1 + rows, ux1);

    // 2. Twice: Gram matrix, modified Cholesky factorisation, orthogonalisation.
    // values: t11, t12, t22, u0(L - 2), u0(L - 1), u1(L - 2), u1(L - 1), A(L, column)
    // (the reference's u_t(1 .. 8); the last three only in the first pass).
    double values[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double r12 = 0.0;
    double s11 = 0.0;
    double s12 = 0.0;
    double s22 = 0.0;
    bool mask0 = false;  // the reference's mask(1): s22 != 0
    bool mask1 = false;  // the reference's mask(2): t11 != 0
    for (int pass = 0; pass < 2; ++pass)
    {
        const Index count = pass == 0 ? 8 : 5;
        if (m_grid.myCol() == 0)
        {
            // Each process scales by its local maxima (the reference's global
            // maximum is disabled, #if 0).
            double u0 = 0.0;
            double u1 = 0.0;
            for (Index j = 0; j < rows; ++j)
            {
                u1 = std::max(u1, std::abs(ux1[j]));
                u0 = std::max(u0, std::abs(ux0[j]));
            }
            if (u0 == 0.0)
            {
                u0 = 1.0;
            }
            if (u1 == 0.0)
            {
                u1 = 1.0;
            }

            double t11 = 0.0;
            double t12 = 0.0;
            double t22 = 0.0;
            for (Index j = 0; j < rows; ++j)
            {
                const double t = ux1[j] / u1;
                const double s = ux0[j] / u0;
                t11 = t11 + t * t;
                t12 = t12 + s * t;
                t22 = t22 + s * s;
            }
            values[0] = t11 * (u1 * u1);
            values[1] = t12 * (u1 * u0);
            values[2] = t22 * (u0 * u0);

            const Index rowM2 = ownRow(L - 2);
            const Index rowM1 = ownRow(L - 1);
            values[3] = rowM2 >= 0 ? ux0[rowM2] : 0.0;
            values[4] = rowM1 >= 0 ? ux0[rowM1] : 0.0;
            if (pass == 0)
            {
                const Index rowL = ownRow(L);
                values[5] = rowM2 >= 0 ? ux1[rowM2] : 0.0;
                values[6] = rowM1 >= 0 ? ux1[rowM1] : 0.0;
                values[7] = rowL >= 0 ? w1[rowL] : 0.0;
            }
            MPI::allreduceInPlace(values, count, MPI_SUM, m_grid.colComm());
        }
        MPI::bcast(values, count, 0, m_grid.rowComm());

        const double t11 = values[0];
        const double t12 = values[1];
        const double t22 = values[2];
        if (t11 == 0.0)
        {
            mask1 = false;
            s11 = 0.0;
            s12 = 0.0;
            s22 = t22;
        }
        else
        {
            mask1 = true;
            s11 = t11;
            s12 = t12 / t11;
            // Two statements, so that no FMA is formed (D18, rule 4): for a
            // rank-deficient pair, s22 must cancel to exactly 0 as in the
            // reference, which then drops the second reflector (mask0).
            const double product = s12 * t12;
            s22 = t22 - product;
        }
        mask0 = s22 != 0.0;

        // Multiply by R^-1 from the right.
        if (mask1)
        {
            if (mask0)
            {
                for (Index j = 0; j < rows; ++j)
                {
                    ux0[j] = ux0[j] - s12 * ux1[j];
                }
                values[3] = values[3] - s12 * values[5];
                values[4] = values[4] - s12 * values[6];
            }
        }
        else
        {
            std::fill(ux1, ux1 + rows, 0.0);
            values[5] = 0.0;
            values[6] = 0.0;
        }
        if (!mask0)
        {
            std::fill(ux0, ux0 + rows, 0.0);
            values[3] = 0.0;
            values[4] = 0.0;
        }

        // R := R_new R_old: [1 s12; 0 1] [1 r12; 0 1] = [1 r12 + s12; 0 1].
        r12 = r12 + s12;
    }

    // D23: the final s22 is the squared norm of the orthogonalised u0 (no
    // cancellation left), negative only when u0 is rounding residue of a
    // rank-deficient pair. The reference takes sqrt(s22) = NaN there; here
    // the second reflector is dropped, as for s22 = 0. (NaN < 0 is false:
    // a NaN from the input propagates as in the reference.)
    if (s22 < 0.0)
    {
        std::fill(ux0, ux0 + rows, 0.0);
        values[3] = 0.0;
        values[4] = 0.0;
        mask0 = false;
    }

    // 3. The Householder reflectors.
    const double r0 = std::sqrt(s22);
    const double r1 = std::sqrt(s11);
    double beta0 = 1.0;
    double beta1 = 1.0;
    double sigma0 = 0.0;
    double sigma1 = 0.0;
    if (mask1)
    {
        sigma1 = -std::copysign(r1, values[6]);
        const Index rowM1 = ownRow(L - 1);
        if (rowM1 >= 0)
        {
            ux1[rowM1] = ux1[rowM1] - sigma1;
        }
        values[6] = values[6] - sigma1;
        beta1 = -values[6] * sigma1;
        if (mask0)
        {
            const double s = sigma1 * values[4] / beta1;
            const Index rowsAbove = m_layout.localRowCount(L - 1);
            for (Index j = 0; j < rowsAbove; ++j)
            {
                ux0[j] = ux0[j] + s * ux1[j];
            }
            values[3] = values[3] + s * values[5];
        }
    }
    if (mask0)
    {
        sigma0 = -std::copysign(r0, values[3]);
        const Index rowM2 = ownRow(L - 2);
        if (rowM2 >= 0)
        {
            ux0[rowM2] = ux0[rowM2] - sigma0;
        }
        values[3] = values[3] - sigma0;
        beta0 = -values[3] * sigma0;
    }
    if (mask1)
    {
        const Index rowM1 = ownRow(L - 1);
        if (rowM1 >= 0)
        {
            ux0[rowM1] = 0.0;
        }
        const Index rowL = ownRow(L);
        if (rowL >= 0)
        {
            ux1[rowL] = 0.0;
            w1[rowL] = 0.0;
        }
    }

    // 4. The entries of T, and the scalars: [sigma0 0; 0 sigma1] [1 0; r12 1].
    e[column - 1] = sigma1 * r12;
    e[column] = values[7];
    e[lde + column - 1] = sigma0;
    e[lde + column] = sigma1;
    m_c[0] = 1.0 / beta0;
    m_c[1] = 0.0;
    m_c[2] = 0.0;
    m_c[3] = 1.0 / beta1;

    // 5. u into the panel and to the column distribution.
    std::copy(ux1, ux1 + rows, w1);
    std::copy(ux0, ux0 + rows, w0);
    m_redistribution.rowsToColumns(L + 1, ux0, ux1, uy0, uy1);
    m_redistribution.padRows(ux0, L + 1);
    m_redistribution.padRows(ux1, L + 1);
}

}  // namespace EigenExa
