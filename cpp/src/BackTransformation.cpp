/**
 * @file BackTransformation.cpp
 * @brief Back-transformation Z := Q Z (see BackTransformation.hpp).
 */
#include "BackTransformation.hpp"

#include "CachePadding.hpp"
#include "EigenExa/Log.hpp"
#include "Lapack.hpp"
#include "MPI.hpp"
#include "ProcessGrid.hpp"

#include <algorithm>
#include <string>

namespace EigenExa
{

BackTransformation::BackTransformation(const ProcessGrid& grid, Index n, Index blockSize, Index halfBandwidth)
    : m_grid(grid),
      m_layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), blockSize),
      m_n(n),
      m_blockSize(std::clamp<Index>(blockSize, 1, kMaxBlockSize)),
      m_halfBandwidth(halfBandwidth),
      m_reflector(static_cast<std::size_t>(std::max<Index>(m_layout.localRows(), 1))),
      m_products(static_cast<std::size_t>(std::max<Index>(m_layout.localCols(), 1)))
{
    // nop.
}

Index BackTransformation::singleReflectorCount() const
{
    // As the reference: for n < halfBandwidth the remainder is negative
    // (truncating %, like Fortran's MOD), and the count is still n.
    return std::min(((m_n - m_halfBandwidth) % m_blockSize) + m_halfBandwidth, m_n);
}

void BackTransformation::normalise(const double* a, Index lda, double* beta, Index count) const
{
    // The product a(i - halfBandwidth, i) beta_i on its owner, 0 elsewhere;
    // the sum over all processes adds zeros to it, which is exact.
#pragma omp parallel for
    for (Index i = 0; i < count; ++i)
    {
        const Index row = i - m_halfBandwidth;
        if (row >= 0 && m_layout.colOwner(i) == m_layout.myGridCol() &&
            m_layout.rowOwner(row) == m_layout.myGridRow())
        {
            beta[i] = a[m_layout.localRow(row) + m_layout.localCol(i) * lda] * beta[i];
        }
        else
        {
            beta[i] = 0.0;
        }
    }
    MPI::allreduceInPlace(beta, count, MPI_SUM, m_grid.comm());
    for (Index i = m_halfBandwidth; i < count; ++i)
    {
        beta[i] = beta[i] == 0.0 ? 1.0 : 1.0 / beta[i];
    }
}

void BackTransformation::applySingleReflector(Index column, double scale, const double* a, Index lda, double* z,
                                              Index ldz)
{
    const MPI_Comm comm = m_grid.comm();
    const Index rows = m_layout.localRowCount(column - m_halfBandwidth + 1);  // local part of the reflector
    const Index cols = m_layout.localCols();
    const Index remainder = cols % kGroupWidth;  // columns handled one by one, before the groups
    double* reflector = m_reflector.data();
    double* products = m_products.data();

    // The reflector from the owner of its column to the processes of the grid row.
    const int owner = m_layout.colOwner(column);
    if (owner == m_layout.myGridCol())
    {
        const double* source = a + m_layout.localCol(column) * lda;
        std::copy(source, source + rows, reflector);
    }
    MPI::bcast(reflector, rows, owner, m_grid.rowComm());

    const Lapack::Int blasRows = Lapack::toInt(rows, "BackTransformation: local rows", comm);
    const Lapack::Int blasLdz = Lapack::toInt(ldz, "BackTransformation: ldz", comm);
    const Lapack::Int one = 1;
    const Lapack::Int groupWidth = kGroupWidth;
    const double unit = 1.0;
    const double zero = 0.0;

    // products := Z^T v over the local rows, summed over the grid column.
    if (rows > 0)
    {
#pragma omp parallel
        {
#pragma omp for schedule(static)
            for (Index c = 0; c < remainder; ++c)
            {
                products[c] = ddot_(&blasRows, z + c * ldz, &one, reflector, &one);
            }
#pragma omp for schedule(static)
            for (Index c = remainder; c < cols; c += kGroupWidth)
            {
                dgemv_("T", &blasRows, &groupWidth, &unit, z + c * ldz, &blasLdz, reflector, &one, &zero,
                       products + c, &one, 1);
            }
        }
    }
    else
    {
        std::fill(products, products + cols, 0.0);
    }
    MPI::allreduceInPlace(products, cols, MPI_SUM, m_grid.colComm());
    // The reference's dscal: one rounded product per element, as here.
    for (Index c = 0; c < cols; ++c)
    {
        products[c] *= scale;
    }

    // Z := Z + v products^T.
    if (rows > 0)
    {
#pragma omp parallel
        {
#pragma omp for schedule(static)
            for (Index c = 0; c < remainder; ++c)
            {
                daxpy_(&blasRows, products + c, reflector, &one, z + c * ldz, &one);
            }
#pragma omp for schedule(static)
            for (Index c = remainder; c < cols; c += kGroupWidth)
            {
                dger_(&blasRows, &groupWidth, &unit, reflector, &one, products + c, &one, z + c * ldz, &blasLdz);
            }
        }
    }
}

Index BackTransformation::blockLeadingDimension(Index lda)
{
    // The reference: CSTAB_get_optdim(nma, 9, 16 * 4, 16 * 6, nm).
    return CachePadding::leadingDimension(lda, 9, 64, 96);
}

void BackTransformation::gatherBlock(Index first, const double* a, Index lda, double* v, Index ldv)
{
    // Every process packs its columns of the block (at most `slots`, the
    // block's columns being dealt cyclically over the grid row), all packs
    // are gathered with one MPI_Allgather, and every process unpacks them.
    // The reference uses MPI_Allgather this way when the grid row's size
    // divides the block size; otherwise one broadcast per column (or an
    // MPI_Allgatherv per group of grid columns). Equal shares (`slots`
    // columns, the last one possibly unused) make one MPI_Allgather work for
    // every block size. Only data is moved, so V is the same either way.
    const Index cols = m_layout.gridCols();
    const Index rows = m_layout.localRowCount(first + m_blockSize - m_halfBandwidth);
    const Index slots = (m_blockSize + cols - 1) / cols;
    const Index share = slots * rows;
    m_packed.resize(static_cast<std::size_t>(std::max<Index>(share, 1)));
    m_gathered.resize(static_cast<std::size_t>(std::max<Index>(cols * share, 1)));

    // Block column j belongs to grid column (first + j) mod cols; within its
    // owner it is number j / cols (the owner's block columns are j0, j0 +
    // cols, ... with j0 < cols).
    for (Index j = 0; j < m_blockSize; ++j)
    {
        if (m_layout.colOwner(first + j) == m_layout.myGridCol())
        {
            const double* source = a + m_layout.localCol(first + j) * lda;
            std::copy(source, source + rows, m_packed.data() + (j / cols) * rows);
        }
    }
    MPI::allgather(m_packed.data(), share, m_gathered.data(), m_grid.rowComm());

    for (Index j = 0; j < m_blockSize; ++j)
    {
        const double* source = m_gathered.data() + (m_layout.colOwner(first + j) * slots + j / cols) * rows;
        double* column = v + j * ldv;
        std::copy(source, source + rows, column);
        // Rows from global row first + j on are not part of the reflector.
        const Index kept = std::min(m_layout.localRowCount(first + j), rows);
        std::fill(column + kept, column + rows, 0.0);
    }
}

void BackTransformation::apply(const double* a, Index lda, double* beta, double* z, Index ldz)
{
    const Index count = singleReflectorCount();
    if (count < m_n)
    {
        Log::fail("BackTransformation: blocks of reflectors are not ported yet (n = " + std::to_string(m_n) +
                      ", block size " + std::to_string(m_blockSize) + ")",
                  m_grid.comm(), 1);
    }

    normalise(a, lda, beta, count);
    for (Index i = m_halfBandwidth; i < count; ++i)
    {
        if (beta[i] != 0.0)
        {
            applySingleReflector(i, beta[i], a, lda, z, ldz);
        }
    }
}

}  // namespace EigenExa
