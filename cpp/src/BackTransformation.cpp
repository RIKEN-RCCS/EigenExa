/**
 * @file BackTransformation.cpp
 * @brief Back-transformation Z := Q Z (see BackTransformation.hpp).
 */
#include "BackTransformation.hpp"

#include "CachePadding.hpp"
#include "Lapack.hpp"
#include "MPI.hpp"
#include "Math.hpp"
#include "ProcessGrid.hpp"

#include <omp.h>

#include <algorithm>
#include <utility>

namespace EigenExa
{

BackTransformation::BackTransformation(const ProcessGrid &grid, Index n, Index blockSize, Index halfBandwidth,
                                       bool timed) :
    m_grid(grid),
    m_layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), blockSize),
    m_n(n),
    m_blockSize(std::clamp<Index>(blockSize, 1, kMaxBlockSize)),
    m_halfBandwidth(halfBandwidth),
    m_reflector(static_cast<std::size_t>(std::max<Index>(m_layout.localRows(), 1))),
    m_products(static_cast<std::size_t>(std::max<Index>(m_layout.localCols(), 1))),
    m_timed(timed)
{
    // nop.
}

std::size_t BackTransformation::workspaceBytes(const GridPlace &grid, Index n, Index blockSize, Index halfBandwidth)
{
    const LocalLayout layout(n, grid.rows, grid.cols, grid.myRow, grid.myCol, blockSize);
    const Index block = std::clamp<Index>(blockSize, 1, kMaxBlockSize);
    const Index rows = std::max<Index>(layout.localRows(), 1);
    const Index cols = std::max<Index>(layout.localCols(), 1);
    const Index share = Math::ceilDiv(block, Index{grid.cols}) * rows;
    const Index ldv = blockLeadingDimension(layout.ld());
    // The buffers of the blocks only where there are blocks (apply(): singleReflectorCount() < n).
    const bool blocks = std::min(((n - halfBandwidth) % block) + halfBandwidth, n) < n;
    const Index doubles = rows + cols  // m_reflector, m_products
                          + (blocks ? share + grid.cols * share           // m_packed, m_gathered
                                          + ldv * block + block * block   // m_block, m_s
                                          + triangleSize(block) + layout.localCols() * block  // m_blockProducts
                                    : 0);
    return sizeof(double) * static_cast<std::size_t>(doubles);
}

Index BackTransformation::singleReflectorCount() const
{
    // As the reference: for n < halfBandwidth the remainder is negative
    // (truncating %, like Fortran's MOD), and the count is still n.
    return std::min(((m_n - m_halfBandwidth) % m_blockSize) + m_halfBandwidth, m_n);
}

void BackTransformation::normalise(const double *a, Index lda, double *beta, Index count) const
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

void BackTransformation::applySingleReflector(Index column, double scale, const double *a, Index lda, double *z,
                                              Index ldz)
{
    const MPI_Comm comm = m_grid.comm();
    const Index rows = m_layout.localRowCount(column - m_halfBandwidth + 1);  // local part of the reflector
    const Index cols = m_layout.localCols();
    const Index remainder = cols % kGroupWidth;  // columns handled one by one, before the groups
    double *reflector = m_reflector.data();
    double *products = m_products.data();

    // The reflector from the owner of its column to the processes of the grid row.
    const int owner = m_layout.colOwner(column);
    if (owner == m_layout.myGridCol())
    {
        const double *source = &a[m_layout.localCol(column) * lda];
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
                products[c] = ddot_(&blasRows, &z[c * ldz], &one, reflector, &one);
            }
#pragma omp for schedule(static)
            for (Index c = remainder; c < cols; c += kGroupWidth)
            {
                dgemv_("T", &blasRows, &groupWidth, &unit, &z[c * ldz], &blasLdz, reflector, &one, &zero,
                       &products[c], &one, 1);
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
                daxpy_(&blasRows, &products[c], reflector, &one, &z[c * ldz], &one);
            }
#pragma omp for schedule(static)
            for (Index c = remainder; c < cols; c += kGroupWidth)
            {
                dger_(&blasRows, &groupWidth, &unit, reflector, &one, &products[c], &one, &z[c * ldz], &blasLdz);
            }
        }
    }
}

Index BackTransformation::blockLeadingDimension() const
{
    return blockLeadingDimension(m_layout.ld());
}

Index BackTransformation::blockLeadingDimension(Index ld)
{
    // The reference: CSTAB_get_optdim(nma, 9, 16 * 4, 16 * 6, nm), nma = lda.
    return CachePadding::leadingDimension(ld, 9, 64, 96);
}

void BackTransformation::gatherBlock(Index first, const double *a, Index lda, double *v, Index ldv)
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
    const Index slots = Math::ceilDiv(m_blockSize, cols);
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
            const double *source = &a[m_layout.localCol(first + j) * lda];
            std::copy(source, source + rows, &m_packed[static_cast<std::size_t>((j / cols) * rows)]);
        }
    }
    MPI::allgather(m_packed.data(), share, m_gathered.data(), m_grid.rowComm());

    for (Index j = 0; j < m_blockSize; ++j)
    {
        const double *source =
            &m_gathered[static_cast<std::size_t>((m_layout.colOwner(first + j) * slots + j / cols) * rows)];
        double *column = &v[j * ldv];
        std::copy(source, source + rows, column);
        // Rows from global row first + j on are not part of the reflector.
        const Index kept = std::min(m_layout.localRowCount(first + j), rows);
        std::fill(column + kept, column + rows, 0.0);
    }
}

void BackTransformation::applyBlock(Index first, double *z, Index ldz, Index ldv)
{
    const MPI_Comm comm = m_grid.comm();
    const Index m = m_blockSize;
    const Index rows = m_layout.localRowCount(first + m - m_halfBandwidth);  // the block's local rows
    const Index cols = m_layout.localCols();
    double *v = m_block.data();
    double *s = m_s.data();                    // S, m x m
    double *message = m_blockProducts.data();  // S's lower triangle, then W
    const Index triangle = triangleSize(m);
    double *w = &message[triangle];  // W, m x cols

    // A process without rows of the block contributes zeros (the reference
    // zeroes its buffers in its datacast); otherwise the products below
    // write all of the message.
    if (rows == 0)
    {
        std::fill(message, w + cols * m, 0.0);
    }

    const Lapack::Int blasRows = Lapack::toInt(rows, "BackTransformation: local rows", comm);
    const Lapack::Int blasM = Lapack::toInt(m, "BackTransformation: block size", comm);
    const Lapack::Int blasLdv = Lapack::toInt(ldv, "BackTransformation: ldv", comm);
    const Lapack::Int blasLdz = Lapack::toInt(ldz, "BackTransformation: ldz", comm);
    const Lapack::Int blasLds = blasM;
    const double one = 1.0;
    const double minusOne = -1.0;
    const double zero = 0.0;

    // S := -V^T V in the lower triangle, by tiles of kSTile x kSTile (the
    // diagonal tiles entirely), and W := V^T Z by tiles of kWTileColumns
    // columns of Z; every tile is one dgemm on one thread.
    if (rows > 0)
    {
        std::vector<std::pair<Index, Index>> sTiles;  // (first row, first column), lower triangle
        const Index sTileRows = Math::ceilDiv(m, kSTile);
        sTiles.reserve(static_cast<std::size_t>(sTileRows * (sTileRows + 1) / 2));
        for (Index i0 = 0; i0 < m; i0 += kSTile)
        {
            for (Index j0 = 0; j0 <= i0; j0 += kSTile)
            {
                sTiles.emplace_back(i0, j0);
            }
        }
        const Index sTileCount = static_cast<Index>(sTiles.size());
#pragma omp parallel
        {
#pragma omp for schedule(static)
            for (Index t = 0; t < sTileCount; ++t)
            {
                const auto [i0, j0] = sTiles[static_cast<std::size_t>(t)];
                // The reference makes the last tile row and column one
                // larger when kSTile does not divide m, reading one column
                // beyond V (undefined behaviour; doc/C++PORT.md, step 3.3).
                // Here the tiles end at m.
                const Lapack::Int tileRows = static_cast<Lapack::Int>(std::min(kSTile, m - i0));
                const Lapack::Int tileCols = static_cast<Lapack::Int>(std::min(kSTile, m - j0));
                dgemm_("T", "N", &tileRows, &tileCols, &blasRows, &minusOne, &v[i0 * ldv], &blasLdv, &v[j0 * ldv],
                       &blasLdv, &zero, &s[i0 + j0 * m], &blasLds, 1, 1);
            }
#pragma omp for schedule(static)
            for (Index c0 = 0; c0 < cols; c0 += kWTileColumns)
            {
                const Lapack::Int tileCols = static_cast<Lapack::Int>(std::min(kWTileColumns, cols - c0));
                dgemm_("T", "N", &blasM, &tileCols, &blasRows, &one, v, &blasLdv, &z[c0 * ldz], &blasLdz, &zero,
                       &w[c0 * m], &blasM, 1, 1);
            }
        }
    }

    // Sums over the grid column, S's lower triangle and W in one message.
    if (rows > 0)
    {
        double *packed = message;
        for (Index j = 0; j < m; ++j)
        {
            const double *column = &s[j + j * m];  // rows j .. m - 1 of column j
            packed = std::copy(column, column + (m - j), packed);
        }
    }
    m_timer.lap(m_timings.products);
    MPI::allreduceInPlace(message, triangle + cols * m, MPI_SUM, m_grid.colComm());
    m_timer.lap(m_timings.allreduce);
    const double *summed = message;
    for (Index j = 0; j < m; ++j)
    {
        std::copy(summed, summed + (m - j), &s[j + j * m]);
        summed += m - j;
    }

    for (Index k = 0; k < m; ++k)
    {
        double &diagonal = s[k + k * m];
        diagonal = diagonal == 0.0 ? 1.0 : diagonal * 0.5;
    }

    if (rows > 0)
    {
        const Index rowTiles = Math::ceilDiv(rows, kUpdateTileRows);
        const Index updateTileCount = rowTiles * Math::ceilDiv(cols, kUpdateTileColumns);
#pragma omp parallel
        {
            // V := V S^-1: the rows of V split over the threads as in the
            // reference (shares rounded up to multiples of kSolveRowMultiple).
            const Index threads = omp_get_num_threads();
            const Index share = Math::roundUp(Math::ceilDiv(rows, threads), kSolveRowMultiple);
            const Index start = share * omp_get_thread_num();
            const Index count = std::min(share, rows - start);
            if (count > 0)
            {
                const Lapack::Int blasCount = static_cast<Lapack::Int>(count);
                dtrsm_("R", "L", "N", "N", &blasCount, &blasM, &one, s, &blasLds, &v[start], &blasLdv, 1, 1, 1, 1);
            }
#pragma omp barrier

            // Z := Z + V W by tiles of kUpdateTileRows x kUpdateTileColumns.
#pragma omp for schedule(static)
            for (Index t = 0; t < updateTileCount; ++t)
            {
                const Index r0 = (t % rowTiles) * kUpdateTileRows;
                const Index c0 = (t / rowTiles) * kUpdateTileColumns;
                const Lapack::Int tileRows = static_cast<Lapack::Int>(std::min(kUpdateTileRows, rows - r0));
                const Lapack::Int tileCols = static_cast<Lapack::Int>(std::min(kUpdateTileColumns, cols - c0));
                dgemm_("N", "N", &tileRows, &tileCols, &blasM, &one, &v[r0], &blasLdv, &w[c0 * m], &blasM, &one,
                       &z[r0 + c0 * ldz], &blasLdz, 1, 1);
            }
        }
    }
    m_timer.lap(m_timings.update);
}

void BackTransformation::apply(const double *a, Index lda, double *beta, double *z, Index ldz)
{
    // The parts' times (m_timings): each lap is the time since the previous one.
    m_timings = PentaSolver::BackTransformationTimings{};
    m_timer = Timer(m_timed);

    // Parts 1 and 2: the first `count` reflectors one by one.
    const Index count = singleReflectorCount();
    normalise(a, lda, beta, count);
    for (Index i = m_halfBandwidth; i < count; ++i)
    {
        if (beta[i] != 0.0)
        {
            applySingleReflector(i, beta[i], a, lda, z, ldz);
        }
    }
    m_timer.lap(m_timings.single);

    // Part 3: the rest in blocks of blockSize reflectors, in ascending order.
    // One V and one S / W buffer: the reference's three buffers each allowed
    // gathering ahead, but its threads wait during every gather anyway.
    if (count < m_n)
    {
        const Index ldv = blockLeadingDimension();
        m_block.assign(static_cast<std::size_t>(ldv * m_blockSize), 0.0);
        m_s.assign(static_cast<std::size_t>(m_blockSize * m_blockSize), 0.0);
        m_blockProducts.assign(static_cast<std::size_t>(triangleSize(m_blockSize) + m_layout.localCols() * m_blockSize),
                               0.0);
        for (Index first = count; first < m_n; first += m_blockSize)
        {
            gatherBlock(first, a, lda, m_block.data(), ldv);
            m_timer.lap(m_timings.gather);
            applyBlock(first, z, ldz, ldv);
        }
    }
    m_timer = Timer(false);
}

}  // namespace EigenExa
