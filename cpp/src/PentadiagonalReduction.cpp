/**
 * @file PentadiagonalReduction.cpp
 * @brief Reduction to pentadiagonal form (see PentadiagonalReduction.hpp).
 */
#include "PentadiagonalReduction.hpp"

#include "CachePadding.hpp"
#include "Lapack.hpp"
#include "MPI.hpp"
#include "Math.hpp"
#include "ProcessGrid.hpp"

#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace EigenExa
{

PentadiagonalReduction::PentadiagonalReduction(const ProcessGrid &grid, Index n, Index blockSize, bool timed) :
    m_grid(grid),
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
    m_redistribution(grid, n),
    m_threadProducts(static_cast<std::size_t>(kProductsPerThread * m_ldv * omp_get_max_threads())),
    m_packed(static_cast<std::size_t>(2 * m_ldv)),
    m_updateProducts(static_cast<std::size_t>(4 * (m_blockSize + 2))),
    m_timed(timed)
{
    // nop.
}

Index PentadiagonalReduction::panelCount() const
{
    return m_n > firstBase() ? Math::ceilDiv(m_n - firstBase(), m_blockSize) : 0;
}

void PentadiagonalReduction::initialise(double *a, Index lda, double *d, double *e, Index lde) const
{
    std::fill(d, d + m_n, 0.0);
    std::fill(e, e + m_n, 0.0);
    std::fill(e + lde, e + lde + m_n, 0.0);

    for (Index g = m_layout.firstOwnDiagonal(0); g >= 0 && g < m_n; g += m_layout.diagonalPeriod())
    {
        d[g] = a[m_layout.localRow(g) + m_layout.localCol(g) * lda];
    }

    // The strictly lower triangle: in local column j (global g), the local
    // rows of the global rows g + 1, ... (not the padding rows below the
    // local rows, which the reference zeroes too and nothing reads; D31).
    for (Index j = 0; j < m_layout.localCols(); ++j)
    {
        double *column = &a[j * lda];
        std::fill(column + m_layout.localRowCount(m_layout.globalCol(j) + 1), column + m_layout.localRows(), 0.0);
    }
}

void PentadiagonalReduction::loadPanel(double *a, Index lda, Index base, Index width)
{
    const Index rows = m_layout.localRowCount(base + width);
    for (Index j = m_layout.localColCount(base); j < m_layout.localColCount(base + width); ++j)
    {
        const double *column = &a[j * lda];
        std::copy(column, column + rows,
                  &m_panel[static_cast<std::size_t>((m_layout.globalCol(j) - base) * m_ldPanel)]);
    }

    // The diagonal of the columns left of the panel's last one.
    for (Index g = m_layout.firstOwnDiagonal(0); g >= 0 && g < base + width - 1; g += m_layout.diagonalPeriod())
    {
        double &element = a[m_layout.localRow(g) + m_layout.localCol(g) * lda];
        m_diagonal[static_cast<std::size_t>(m_layout.localCol(g))] = element;
        element = 0.0;
    }

    const Index rowsX = Math::ceilDiv(base + width, m_grid.rows());
    const Index rowsY = Math::ceilDiv(base + width, m_grid.cols());
    for (Index k = 0; k < width; ++k)
    {
        std::fill_n(&m_ux[static_cast<std::size_t>(k * m_ldv)], rowsX, 0.0);
        std::fill_n(&m_vx[static_cast<std::size_t>(k * m_ldv)], rowsX, 0.0);
        std::fill_n(&m_uy[static_cast<std::size_t>(k * m_ldv)], rowsY, 0.0);
        std::fill_n(&m_vy[static_cast<std::size_t>(k * m_ldv)], rowsY, 0.0);
    }
}

void PentadiagonalReduction::storePanel(double *a, Index lda, Index base, Index width) const
{
    for (Index j = m_layout.localColCount(base); j < m_layout.localColCount(base + width); ++j)
    {
        const Index g = m_layout.globalCol(j);
        const double *column = &m_panel[static_cast<std::size_t>((g - base) * m_ldPanel)];
        std::copy(column, column + m_layout.localRowCount(g + 1), &a[j * lda]);
    }

    for (Index g = m_layout.firstOwnDiagonal(0); g >= 0 && g < base; g += m_layout.diagonalPeriod())
    {
        const Index localCol = m_layout.localCol(g);
        a[m_layout.localRow(g) + localCol * lda] = m_diagonal[static_cast<std::size_t>(localCol)];
    }
}

void PentadiagonalReduction::finalise(double *a, Index lda, double *d, double *e, Index lde)
{
    // The subdiagonal elements of the columns left of the first panel, on
    // their owners (the other processes take 0).
    double *e1 = e;
    double *e2 = &e[lde];
    const auto takeElement = [&](Index row, Index col) {
        if (m_layout.rowOwner(row) != m_layout.myGridRow() || m_layout.colOwner(col) != m_layout.myGridCol())
        {
            return 0.0;
        }
        double &element = a[m_layout.localRow(row) + m_layout.localCol(col) * lda];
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

    m_timer.lap(m_timings.panel);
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
            MPI::bcast(&e1[1], 1, ownerRow, m_grid.colComm());
        }
        MPI::bcast(&e1[1], 1, ownerCol, m_grid.rowComm());
    }
    m_timer.lap(m_timings.communication);

    e1[0] = 0.0;
    e2[0] = 0.0;
    if (m_n >= 2)
    {
        e2[1] = 0.0;
    }
}

void PentadiagonalReduction::computeReflectors(Index base, Index column, double *e, Index lde)
{
    const Index L = column - 1;  // the pair's reflectors have the rows 0 .. L - 1
    const Index slot = column - 1 - base;
    double *w0 = &m_panel[static_cast<std::size_t>(slot * m_ldPanel)];
    double *w1 = &w0[m_ldPanel];
    double *ux0 = &m_ux[static_cast<std::size_t>(slot * m_ldv)];
    double *ux1 = &ux0[m_ldv];
    double *uy0 = &m_uy[static_cast<std::size_t>(slot * m_ldv)];
    double *uy1 = &uy0[m_ldv];

    // Local row of global row g, or -1 if another grid row owns it (eigen_owner_index).
    const auto ownRow = [this](Index g)
    {
        return m_layout.rowOwner(g) == m_layout.myGridRow() ? m_layout.localRow(g) : Index{-1};
    };

    // 1. Both panel columns to every process of the grid row (bcastw).
    const Index rowsToSend = Math::ceilDiv(L + 1, m_grid.rows());
    m_timer.lap(m_timings.panel);
    MPI::bcast(w0, rowsToSend, m_layout.colOwner(column - 1), m_grid.rowComm());
    MPI::bcast(w1, rowsToSend, m_layout.colOwner(column), m_grid.rowComm());
    m_timer.lap(m_timings.communication);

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
    double entryLm1 = 0.0;  // u0(L - 1) when u1 = 0: T(L - 1, column - 1) as it is
    bool firstPassCancelled = false;  // the first pass's s22 <= 0 (the reference decides differently there)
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
            m_timer.lap(m_timings.panel);
            MPI::allreduceInPlace(values, count, MPI_SUM, m_grid.colComm());
            m_timer.lap(m_timings.communication);
        }
        m_timer.lap(m_timings.panel);
        MPI::bcast(values, count, 0, m_grid.rowComm());
        m_timer.lap(m_timings.communication);

        const double t11 = values[0];
        const double t12 = values[1];
        const double t22 = values[2];
        // C12: u1 counts as zero also when its squared norm is at most m_negligible = (eps max |a_ij|)^2: such a
        // vector is rounding residue (dropping it changes A by no more than rounding does), and reflecting it
        // anyway led, step by step, to vectors so small that the scalars overflowed (the all-ones matrix).
        // NaN compares false: it propagates.
        if (t11 <= m_negligible)
        {
            mask1 = false;
            s11 = 0.0;
            s12 = 0.0;
            s22 = t22;
            if (pass == 0)
            {
                // C12: u1 = 0, no first reflector, so u0(L - 1) is T's entry (L - 1, column - 1) as it is and
                // leaves u0, whose reflector then has the rows 0 .. L - 2 like every other.
                entryLm1 = values[4];
                const Index rowM1 = ownRow(L - 1);
                if (rowM1 >= 0)
                {
                    ux0[rowM1] = 0.0;
                }
                values[4] = 0.0;
            }
        }
        else
        {
            mask1 = true;
            s11 = t11;
            s12 = t12 / t11;
            // Two statements, so that no FMA is formed (D18, rule 4): s22 as
            // the reference's, bit for bit.
            const double product = s12 * t12;
            s22 = t22 - product;
        }
        // C12: only the last pass decides whether u0 is dependent on u1, from the Gram matrix of the vectors
        // after the first pass. The first pass's s22 cancels (it is the remainder of t22 after the projection),
        // and dropping u0 there lost remainders far above rounding (A0.1c). After the second pass u0 is dropped
        // only if its norm fell below kDependence times its norm before ("twice is enough": then the vector
        // after the first pass was rounding residue in the span of u1). NaN compares false: it propagates.
        mask0 = pass == 0 || !(s22 <= kDependence * t22 || s22 <= m_negligible);
        firstPassCancelled = firstPassCancelled || (pass == 0 && s22 <= 0.0);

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

    if (!mask1 || !mask0 || firstPassCancelled)
    {
        ++m_dependentPairs;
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
    // u0(L - 1) is in T now (by the first reflector, or as it is), and so is A(L, column) (values[7]): the
    // reflectors have the rows 0 .. L - 2 and 0 .. L - 1 (C12: also when u1 = 0).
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
    e[column - 1] = mask1 ? sigma1 * r12 : entryLm1;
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
    m_timer.lap(m_timings.panel);
    m_redistribution.rowsToColumns(L + 1, ux0, ux1, uy0, uy1);  // with its packing: communication
    m_timer.lap(m_timings.communication);
    m_redistribution.padRows(ux0, L + 1);
    m_redistribution.padRows(ux1, L + 1);
}

void PentadiagonalReduction::multiplyMatrix(double *a, Index lda, Index base, Index width, Index column)
{
    const Index L = column - 1;  // v := A(0 .. L - 1, 0 .. L - 1) u
    const Index slot = column - 1 - base;
    const Index columnCount = m_layout.localColCount(L);
    const Index rowLength = Math::ceilDiv(L, m_grid.rows());            // common local length of v (x)
    const Index columnLength = Math::ceilDiv(column + 1, m_grid.cols());  // the reference's y_pos
    const bool firstPair = column == base + width - 1;

    const int maxThreads = omp_get_max_threads();
    const auto productsSize = static_cast<std::size_t>(kProductsPerThread * m_ldv * maxThreads);
    if (m_threadProducts.size() < productsSize)
    {
        m_threadProducts.resize(productsSize);
    }

    double *vx0 = &m_vx[static_cast<std::size_t>(slot * m_ldv)];
    double *vx1 = &vx0[m_ldv];
    double *packed = m_packed.data();
    const Index stride = kProductsPerThread * m_ldv;  // between the threads' vectors

#pragma omp parallel num_threads(maxThreads)
    {
        const int thread = omp_get_thread_num();
        const int threads = omp_get_num_threads();
        double *products = threadProducts(thread);
        std::fill_n(products, rowLength, 0.0);
        std::fill_n(&products[m_ldv], rowLength, 0.0);
        std::fill_n(&products[2 * m_ldv], columnLength, 0.0);
        std::fill_n(&products[3 * m_ldv], columnLength, 0.0);

        // 1. The rows below the diagonal that the shares of kShare columns read
        //    (the local rows only: the reference zeroes up to lda, but the
        //    shares never read the padding rows; D31).
        if (firstPair)
        {
#pragma omp for schedule(static)
            for (Index j = 0; j < columnCount; ++j)
            {
                const Index g = m_layout.globalCol(j);
                const Index first = m_layout.localRowCount(g + 1);
                const Index last = std::min(m_layout.localRowCount(g + (kShare - 1) * m_grid.cols() + 1),
                                            m_layout.localRows());
                if (first < last)
                {
                    std::fill(a + j * lda + first, a + j * lda + last, 0.0);
                }
            }
        }

        // 2. This thread's parts of U u and U^T u.
        accumulateProducts(a, lda, slot, columnCount, thread, threads);
#pragma omp barrier

        // 3. Summed over the threads: U u into v, U^T u packed for the reduction.
#pragma omp for schedule(static) nowait
        for (Index r = 0; r < rowLength; ++r)
        {
            vx0[r] = sumOverThreads(&m_threadProducts[static_cast<std::size_t>(r)], stride, threads);
            vx1[r] = sumOverThreads(&m_threadProducts[static_cast<std::size_t>(m_ldv + r)], stride, threads);
        }
#pragma omp for schedule(static)
        for (Index c = 0; c < columnLength; ++c)
        {
            packed[c] = sumOverThreads(&m_threadProducts[static_cast<std::size_t>(2 * m_ldv + c)], stride, threads);
            packed[columnLength + c] =
                sumOverThreads(&m_threadProducts[static_cast<std::size_t>(3 * m_ldv + c)], stride, threads);
        }
    }

    // 4. U^T u over the grid column; added, with D u, at my diagonal elements.
    m_timer.lap(m_timings.multiply);
    MPI::allreduceInPlace(packed, 2 * columnLength, MPI_SUM, m_grid.colComm());
    m_timer.lap(m_timings.communication);
    const double *uy0 = &m_uy[static_cast<std::size_t>(slot * m_ldv)];
    const double *uy1 = &uy0[m_ldv];
    for (Index g = m_layout.firstOwnDiagonal(0); g >= 0 && g < L; g += m_layout.diagonalPeriod())
    {
        const Index row = m_layout.localRow(g);
        const Index col = m_layout.localCol(g);
        const double d = m_diagonal[static_cast<std::size_t>(col)];
        vx0[row] = vx0[row] + packed[col] + d * uy0[col];
        vx1[row] = vx1[row] + packed[columnLength + col] + d * uy1[col];
    }

    // 5. v over the grid row, both vectors in one message.
    std::copy(vx0, vx0 + rowLength, packed);
    std::copy(vx1, vx1 + rowLength, &packed[rowLength]);
    m_timer.lap(m_timings.multiply);
    MPI::allreduceInPlace(packed, 2 * rowLength, MPI_SUM, m_grid.rowComm());
    m_timer.lap(m_timings.communication);
    std::copy(packed, packed + rowLength, vx0);
    std::copy(packed + rowLength, packed + 2 * rowLength, vx1);
    m_timer.lap(m_timings.multiply);
}

void PentadiagonalReduction::accumulateProducts(const double *a, Index lda, Index slot, Index columnCount, int thread,
                                                int threads)
{
    if (columnCount == 0)
    {
        return;
    }
    const double *ux0 = &m_ux[static_cast<std::size_t>(slot * m_ldv)];
    const double *ux1 = &ux0[m_ldv];
    const double *uy0 = &m_uy[static_cast<std::size_t>(slot * m_ldv)];
    const double *uy1 = &uy0[m_ldv];
    double *rows0 = threadProducts(thread);  // U u_0, U u_1 by local row
    double *rows1 = &rows0[m_ldv];
    double *cols0 = &rows1[m_ldv];  // U^T u_0, U^T u_1 by local column
    double *cols1 = &cols0[m_ldv];

    // Rows above the diagonal of the last column.
    const Index rowCount = m_layout.localRowCount(m_layout.globalCol(columnCount - 1));
    for (Index blockStart = 0; blockStart < rowCount; blockStart += kRowBlock)
    {
        const Index blockEnd = std::min(rowCount, blockStart + kRowBlock);

        // The columns right of the block's first row; the first ones one by one,
        // so that the rest is a multiple of kShare.
        const Index firstColumn = m_layout.localColCount(m_layout.globalRow(blockStart));
        if (firstColumn >= columnCount)
        {
            continue;
        }
        const Index firstShare = firstColumn + (columnCount - firstColumn) % kShare;

        for (Index c = firstColumn + thread; c < firstShare; c += threads)
        {
            const Index end = std::min(blockEnd, m_layout.localRowCount(m_layout.globalCol(c)));
            for (Index chunk = blockStart; chunk < end; chunk += kRowChunk)
            {
                const Index count = std::min(end, chunk + kRowChunk) - chunk;
                accumulateColumn(&a[c * lda + chunk], &ux0[chunk], &ux1[chunk], uy0[c], uy1[c], count, &rows0[chunk],
                                 &rows1[chunk], cols0[c], cols1[c]);
            }
        }

        for (Index c = firstShare + kShare * thread; c < columnCount; c += kShare * threads)
        {
            double y0[kGroupsPerShare][kUnroll], y1[kGroupsPerShare][kUnroll];
            double w0[kGroupsPerShare][kUnroll], w1[kGroupsPerShare][kUnroll];
            for (Index g = 0; g < kGroupsPerShare; ++g)
            {
                for (Index k = 0; k < kUnroll; ++k)
                {
                    const Index col = c + g * kUnroll + k;
                    y0[g][k] = uy0[col];
                    y1[g][k] = uy1[col];
                    w0[g][k] = cols0[col];
                    w1[g][k] = cols1[col];
                }
            }
            const Index end = std::min(blockEnd, m_layout.localRowCount(m_layout.globalCol(c + kShare - 1)));
            for (Index chunk = blockStart; chunk < end; chunk += kRowChunk)
            {
                const Index count = std::min(end, chunk + kRowChunk) - chunk;
                for (Index g = 0; g < kGroupsPerShare; ++g)
                {
                    accumulateGroup(&a[(c + g * kUnroll) * lda + chunk], lda, &ux0[chunk], &ux1[chunk], y0[g], y1[g],
                                    count, &rows0[chunk], &rows1[chunk], w0[g], w1[g]);
                }
            }
            for (Index g = 0; g < kGroupsPerShare; ++g)
            {
                for (Index k = 0; k < kUnroll; ++k)
                {
                    cols0[c + g * kUnroll + k] = w0[g][k];
                    cols1[c + g * kUnroll + k] = w1[g][k];
                }
            }
        }
    }
}

void PentadiagonalReduction::accumulateColumn(const double *__restrict a, const double *__restrict u0,
                                              const double *__restrict u1, double y0, double y1, Index count,
                                              double *__restrict rows0, double *__restrict rows1, double &w0,
                                              double &w1)
{
    double dot[2] = {w0, w1};  // an array, as in accumulateGroup
    for (Index r = 0; r < count; ++r)
    {
        dot[0] = dot[0] + a[r] * u0[r];
        dot[1] = dot[1] + a[r] * u1[r];
    }
    w0 = dot[0];
    w1 = dot[1];

    for (Index r = 0; r < count; ++r)
    {
        // 0.0 + ...: the reference's v0 = 0; v0 = v0 + ...
        const double v0 = 0.0 + a[r] * y0;
        const double v1 = 0.0 + a[r] * y1;
        rows0[r] = rows0[r] + v0;
        rows1[r] = rows1[r] + v1;
    }
}

void PentadiagonalReduction::accumulateGroup(const double *__restrict a, Index lda, const double *__restrict u0,
                                             const double *__restrict u1, const double (&y0)[kUnroll],
                                             const double (&y1)[kUnroll], Index count, double *__restrict rows0,
                                             double *__restrict rows1, double (&w0)[kUnroll], double (&w1)[kUnroll])
{
    static_assert(kUnroll == 4, "accumulateGroup is written out for groups of 4 columns");
    const double *a0 = a;
    const double *a1 = &a0[lda];
    const double *a2 = &a1[lda];
    const double *a3 = &a2[lda];

    // The accumulators of the dot products as arrays (u_0 and u_1 each in one):
    // so GCC vectorizes the in-order sums over two columns at a time, as
    // gfortran does with the reference (with scalars it sums one at a time,
    // about 10 % slower).
    double dot0[kUnroll] = {w0[0], w0[1], w0[2], w0[3]};
    double dot1[kUnroll] = {w1[0], w1[1], w1[2], w1[3]};

    // The dot products of the first two columns (the reference's split loop).
    for (Index r = 0; r < count; ++r)
    {
        const double x0 = u0[r];
        const double x1 = u1[r];
        dot0[0] = dot0[0] + a0[r] * x0;
        dot1[0] = dot1[0] + a0[r] * x1;
        dot0[1] = dot0[1] + a1[r] * x0;
        dot1[1] = dot1[1] + a1[r] * x1;
    }

    // The dot products of the other two, and the row updates of all four,
    // in the reference's order of statements.
    for (Index r = 0; r < count; ++r)
    {
        const double x0 = u0[r];
        const double x1 = u1[r];
        // 0.0 + ...: the reference's v0 = 0; v0 = v0 + ...
        double v0 = 0.0 + a0[r] * y0[0] + a1[r] * y0[1];
        double v1 = 0.0 + a0[r] * y1[0] + a1[r] * y1[1];
        dot0[2] = dot0[2] + a2[r] * x0;
        dot1[2] = dot1[2] + a2[r] * x1;
        dot0[3] = dot0[3] + a3[r] * x0;
        dot1[3] = dot1[3] + a3[r] * x1;
        v0 = v0 + a2[r] * y0[2] + a3[r] * y0[3];
        v1 = v1 + a2[r] * y1[2] + a3[r] * y1[3];
        rows0[r] = rows0[r] + v0;
        rows1[r] = rows1[r] + v1;
    }

    for (Index k = 0; k < kUnroll; ++k)
    {
        w0[k] = dot0[k];
        w1[k] = dot1[k];
    }
}

void PentadiagonalReduction::computeUpdateVectors(Index base, Index width, Index column)
{
    const Index L = column - 1;  // rows 0 .. L - 1
    const Index slot = column - 1 - base;
    const Index previous = width - slot - 2;  // columns of the panel's previous pairs, slots slot + 2 ..
    const Index rows = m_layout.localRowCount(L);
    const double *uF = &m_ux[static_cast<std::size_t>(slot * m_ldv)];  // the pair's first column
    const double *uS = &uF[m_ldv];                  // and its second
    double *vF = &m_vx[static_cast<std::size_t>(slot * m_ldv)];
    double *vS = &vF[m_ldv];
    double *products = m_updateProducts.data();  // 4 per column, as the reference's u_t(1:4, *)

    // 1. v's padding.
    m_redistribution.padRows(vS, L);
    m_redistribution.padRows(vF, L);

    // 2. The products, summed over blocks of rows (each block's sum added in order).
    std::fill_n(products, 4 * (previous + 2), 0.0);
    for (Index blockStart = 0; blockStart < rows; blockStart += kProductBlock)
    {
        const Index blockEnd = std::min(rows, blockStart + kProductBlock);
        double fF = 0.0;  // u_F^T v_F
        double fS = 0.0;  // u_F^T v_S
        double sF = 0.0;  // u_S^T v_F
        double sS = 0.0;  // u_S^T v_S
        double uu = 0.0;  // u_S^T u_F
        for (Index r = blockStart; r < blockEnd; ++r)
        {
            fF = fF + uF[r] * vF[r];
            fS = fS + uF[r] * vS[r];
            sF = sF + uS[r] * vF[r];
            sS = sS + uS[r] * vS[r];
            uu = uu + uS[r] * uF[r];
        }
        products[0] = products[0] + fF;
        products[1] = products[1] + fS;
        products[2] = products[2] + sF;
        products[3] = products[3] + sS;
        products[4] = products[4] + uu;
    }
    if (previous > 0)
    {
#pragma omp parallel
        {
            for (Index blockStart = 0; blockStart < rows; blockStart += kProductBlock)
            {
                const Index blockEnd = std::min(rows, blockStart + kProductBlock);
#pragma omp for schedule(static)
                for (Index p = 0; p < previous; ++p)
                {
                    const double *ul = &m_ux[static_cast<std::size_t>((slot + 2 + p) * m_ldv)];
                    const double *vl = &m_vx[static_cast<std::size_t>((slot + 2 + p) * m_ldv)];
                    double vlS = 0.0;  // v_l^T u_S
                    double ulS = 0.0;  // u_l^T u_S
                    double vlF = 0.0;  // v_l^T u_F
                    double ulF = 0.0;  // u_l^T u_F
                    for (Index r = blockStart; r < blockEnd; ++r)
                    {
                        vlS = vlS + vl[r] * uS[r];
                        ulS = ulS + ul[r] * uS[r];
                        vlF = vlF + vl[r] * uF[r];
                        ulF = ulF + ul[r] * uF[r];
                    }
                    double *sums = &products[4 * (p + 2)];
                    sums[0] = sums[0] + vlS;
                    sums[1] = sums[1] + ulS;
                    sums[2] = sums[2] + vlF;
                    sums[3] = sums[3] + ulF;
                }
            }
        }
    }
    m_timer.lap(m_timings.panel);
    MPI::allreduceInPlace(products, previous > 0 ? 4 * (previous + 2) : 5, MPI_SUM, m_grid.colComm());
    m_timer.lap(m_timings.communication);

    double gFF = products[0];
    double gFS = (products[1] + products[2]) / 2;
    double gSS = products[3];
    const double gUU = products[4];

    // 3. The updates of the previous pairs: in G, and in v.
    if (previous > 0)
    {
        double cFF = 0.0;
        double cSF = 0.0;
        double cFS = 0.0;
        double cSS = 0.0;
        for (Index p = 0; p < previous; ++p)
        {
            const double *sums = &products[4 * (p + 2)];
            const double vlS = sums[0];
            const double ulS = sums[1];
            const double vlF = sums[2];
            const double ulF = sums[3];
            cFF = cFF + ulF * vlF;
            cSF = cSF + ulF * vlS;
            cFS = cFS + ulS * vlF;
            cSS = cSS + ulS * vlS;
        }
        gFF = gFF - 2 * cFF;
        gFS = gFS - (cFS + cSF);
        gSS = gSS - 2 * cSS;

        // v := v - (U V^T + V U^T) u, the previous pairs two columns at a
        // time (their count is even: the panel width is, D22), as the
        // reference: per pair one sum of four terms added to v.
#pragma omp parallel for schedule(static)
        for (Index r = 0; r < rows; ++r)
        {
            double s = vS[r];
            double f = vF[r];
            for (Index p = 0; p < previous; p += 2)
            {
                const double *sums0 = &products[4 * (p + 2)];
                const double *sums1 = &sums0[4];
                const double ul0 = m_ux[static_cast<std::size_t>((slot + 2 + p) * m_ldv + r)];
                const double vl0 = m_vx[static_cast<std::size_t>((slot + 2 + p) * m_ldv + r)];
                const double ul1 = m_ux[static_cast<std::size_t>((slot + 3 + p) * m_ldv + r)];
                const double vl1 = m_vx[static_cast<std::size_t>((slot + 3 + p) * m_ldv + r)];
                const double ws = -ul0 * sums0[0] - vl0 * sums0[1] - ul1 * sums1[0] - vl1 * sums1[1];
                const double wf = -ul0 * sums0[2] - vl0 * sums0[3] - ul1 * sums1[2] - vl1 * sums1[3];
                s = s + ws;
                f = f + wf;
            }
            vS[r] = s;
            vF[r] = f;
        }
    }

    // 4. S := C G C^T with C = [c_F, -c_S c_F u_S^T u_F; 0, c_S], then
    //    diag(S) / 2 + upper(S); v := v C^T - U S.
    const double c11 = m_c[0];
    const double c12 = -m_c[3] * m_c[0] * gUU;
    const double c22 = m_c[3];
    const double t11 = gFF * c11 + gFS * c12;
    const double t21 = gFS * c11 + gSS * c12;
    const double t12 = gFS * c22;
    const double t22 = gSS * c22;
    const double s11 = (c11 * t11 + c12 * t21) / 2;
    const double s12 = (c22 * t21 + (c11 * t12 + c12 * t22)) / 2;
    const double s22 = (c22 * t22) / 2;
#pragma omp parallel for schedule(static)
    for (Index r = 0; r < rows; ++r)
    {
        const double f = vF[r] * c11 + vS[r] * c12;
        const double s = vS[r] * c22;
        vF[r] = f - uF[r] * s11 - uS[r] * s12;
        vS[r] = s - uS[r] * s22;
    }

    // 5. v to the column distribution; padding.
    double *vyF = &m_vy[static_cast<std::size_t>(slot * m_ldv)];
    m_redistribution.rowsToColumns(L, vF, vS, vyF, &vyF[m_ldv]);
    m_redistribution.padRows(vS, L);
    m_redistribution.padRows(vF, L);
}

void PentadiagonalReduction::updatePanel(Index base, Index column)
{
    const Index L = column - 1;
    const Index slot = column - 1 - base;
    const Index rows = m_layout.localRowCount(L);
    const Index firstColumn = m_layout.localColCount(base);
    const Index endColumn = m_layout.localColCount(L);  // global columns base .. L - 1
    const double *__restrict uxF = &m_ux[static_cast<std::size_t>(slot * m_ldv)];
    const double *__restrict uxS = &uxF[m_ldv];
    const double *__restrict vxF = &m_vx[static_cast<std::size_t>(slot * m_ldv)];
    const double *__restrict vxS = &vxF[m_ldv];
    const double *uyF = &m_uy[static_cast<std::size_t>(slot * m_ldv)];
    const double *uyS = &uyF[m_ldv];
    const double *vyF = &m_vy[static_cast<std::size_t>(slot * m_ldv)];
    const double *vyS = &vyF[m_ldv];

#pragma omp parallel for schedule(static)
    for (Index c = firstColumn; c < endColumn; ++c)
    {
        double *__restrict w = &m_panel[static_cast<std::size_t>((m_layout.globalCol(c) - base) * m_ldPanel)];
        const double ySv = vyS[c];
        const double ySu = uyS[c];
        const double yFv = vyF[c];
        const double yFu = uyF[c];
        for (Index r = 0; r < rows; ++r)
        {
            w[r] = w[r] - uxS[r] * ySv - vxS[r] * ySu - uxF[r] * yFv - vxF[r] * yFu;
        }
    }
}

void PentadiagonalReduction::updateTrailingMatrix(double *a, Index lda, Index base, Index width)
{
    // The blocks (first local row, rows, first local column, columns) in
    // the reference's order; the reference's loop bounds translated to
    // 0-based local indices (its loop_end(g) = localCount(g), loop_start(g)
    // = localCount(g - 1)).
    std::vector<std::array<Index, 4>> blocks;
    const Index columnEnd = m_layout.localColCount(base);
    for (Index c0 = 0; c0 < columnEnd; c0 += kTrailingColumnBlock)
    {
        const Index c1 = std::min(c0 + kTrailingColumnBlock, columnEnd);
        const Index rowEnd = m_layout.localRowCount(m_layout.globalCol(c1 - 1) + 1);
        for (Index r0 = 0; r0 < rowEnd; r0 += kTrailingRowBlock)
        {
            const Index r1 = std::min(r0 + kTrailingRowBlock, rowEnd);
            const Index first = std::max(c0, m_layout.localColCount(m_layout.globalRow(r0)));
            if (first < c1)
            {
                blocks.push_back({r0, r1 - r0, first, c1 - first});
            }
        }
    }

    const MPI_Comm comm = m_grid.comm();
    const Lapack::Int blasK = Lapack::toInt(width, "PentadiagonalReduction: panel width", comm);
    const Lapack::Int blasLda = Lapack::toInt(lda, "PentadiagonalReduction: lda", comm);
    const Lapack::Int blasLdv = Lapack::toInt(m_ldv, "PentadiagonalReduction: ldv", comm);
    const double one = 1.0;
    const double minusOne = -1.0;
    const double *ux = m_ux.data();
    const double *uy = m_uy.data();
    const double *vx = m_vx.data();
    const double *vy = m_vy.data();
    const Index count = static_cast<Index>(blocks.size());

#pragma omp parallel for schedule(static, 1)
    for (Index b = 0; b < count; ++b)
    {
        const auto [r0, rows, c0, cols] = blocks[static_cast<std::size_t>(b)];
        const Lapack::Int blasRows = static_cast<Lapack::Int>(rows);
        const Lapack::Int blasCols = static_cast<Lapack::Int>(cols);
        double *block = &a[r0 + c0 * lda];
        dgemm_("N", "T", &blasRows, &blasCols, &blasK, &minusOne, &ux[r0], &blasLdv, &vy[c0], &blasLdv, &one, block,
               &blasLda, 1, 1);
        dgemm_("N", "T", &blasRows, &blasCols, &blasK, &minusOne, &vx[r0], &blasLdv, &uy[c0], &blasLdv, &one, block,
               &blasLda, 1, 1);
    }
}

void PentadiagonalReduction::reduce(double *a, Index lda, double *d, double *e, Index lde)
{
    // The parts' times (m_timings; see m_timer): each lap is the time since the previous one.
    m_timings = PentaSolver::ReductionTimings{};
    m_timer = Timer(m_timed);

    // C12: max |a_ij| over the upper triangle (what the reduction reads), for the threshold below which a
    // vector counts as zero.
    double largest = 0.0;
    for (Index j = 0; j < m_layout.localCols(); ++j)
    {
        const double *column = &a[j * lda];
        const Index rows = m_layout.localRowCount(m_layout.globalCol(j) + 1);
        for (Index i = 0; i < rows; ++i)
        {
            largest = std::max(largest, std::abs(column[i]));
        }
    }
    m_timer.lap(m_timings.panel);
    MPI::allreduceInPlace(&largest, 1, MPI_MAX, m_grid.comm());
    m_timer.lap(m_timings.communication);
    const double scale = std::numeric_limits<double>::epsilon() * largest;
    m_negligible = scale * scale;
    m_dependentPairs = 0;

    initialise(a, lda, d, e, lde);
    for (Index panel = panelCount() - 1; panel >= 0; --panel)
    {
        const Index base = panelBase(panel);
        const Index width = panelWidth(panel);
        loadPanel(a, lda, base, width);
        // The pairs from the right; column is the second column of a pair.
        for (Index column = base + width - 1; column > base; column -= kHalfBandwidth)
        {
            computeReflectors(base, column, e, lde);
            m_timer.lap(m_timings.panel);
            multiplyMatrix(a, lda, base, width, column);
            computeUpdateVectors(base, width, column);
            updatePanel(base, column);
        }
        storePanel(a, lda, base, width);
        m_timer.lap(m_timings.panel);
        updateTrailingMatrix(a, lda, base, width);
        m_timer.lap(m_timings.trailing);
    }
    finalise(a, lda, d, e, lde);
    m_timer.lap(m_timings.panel);
    m_timer = Timer(false);
}

double PentadiagonalReduction::sumOverThreads(const double *first, Index stride, int threads)
{
    double sum = threads % 2 == 1 ? first[0] : first[0] + first[stride];
    for (int t = 2 - threads % 2; t < threads; t += 2)
    {
        sum = sum + first[t * stride] + first[(t + 1) * stride];
    }
    return sum;
}

}  // namespace EigenExa
