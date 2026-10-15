/**
 * @file DivideAndConquer.cpp
 * @brief Divide-and-conquer for the pentadiagonal T (see DivideAndConquer.hpp).
 */
#include "DivideAndConquer.hpp"

#include "MPI.hpp"
#include "Math.hpp"
#include "ProcessGrid.hpp"

#include <algorithm>
#include <cmath>

namespace EigenExa
{

DivideAndConquer::DivideAndConquer(const ProcessGrid& grid, Index n, Index ldz)
    : m_grid(grid),
      m_n(n),
      m_ldz(ldz),
      m_blockSize(std::min(kLeafSize, n)),
      m_rowDistribution(m_blockSize, grid.rows()),
      m_colDistribution(m_blockSize, grid.cols()),
      m_localRows(m_rowDistribution.localCount(n, grid.myRow())),
      m_localCols(m_colDistribution.localCount(n, grid.myCol())),
      m_ldq(Math::roundUp(Math::ceilDiv(n, grid.rows()), m_blockSize)),
      m_qColumns(Math::roundUp(Math::ceilDiv(n, grid.cols()), m_blockSize))
{
    const MPI_Comm comm = grid.comm();
    const Lapack::Int size = Lapack::toInt(n, "DivideAndConquer: n", comm);
    const Lapack::Int block = Lapack::toInt(m_blockSize, "DivideAndConquer: block size", comm);
    const Lapack::Int ldq = Lapack::toInt(m_ldq, "DivideAndConquer: ldq", comm);
    const Lapack::Int zero = 0;
    const Lapack::Int context = grid.blacsContext();
    Lapack::Int info = 0;
    descinit_(m_descQ, &size, &size, &block, &block, &zero, &zero, &context, &ldq, &info);

    const Index workSize = std::max({1 + 6 * n + 2 * m_localRows * (m_localCols + std::max(m_localCols, m_blockSize)),
                                     qSize(), ldz * Math::ceilDiv(n, grid.cols())});
    m_work.resize(static_cast<std::size_t>(workSize));
    m_iwork.resize(static_cast<std::size_t>(2 + 7 * n + 8 * grid.cols()));

    // The subproblem tree: halve until the last (largest) part has at most
    // one leaf, then the prefix sums.
    m_subproblemEnds.assign(1, Math::ceilDiv(n, m_blockSize));
    while (m_subproblemEnds.back() > 1)
    {
        std::vector<Index> halves(2 * m_subproblemEnds.size());
        for (std::size_t j = 0; j < m_subproblemEnds.size(); ++j)
        {
            halves[2 * j] = m_subproblemEnds[j] / 2;
            halves[2 * j + 1] = (m_subproblemEnds[j] + 1) / 2;
        }
        m_subproblemEnds = std::move(halves);
    }
    for (std::size_t j = 1; j < m_subproblemEnds.size(); ++j)
    {
        m_subproblemEnds[j] += m_subproblemEnds[j - 1];
    }
}

double DivideAndConquer::scaleT(double* d, double* e, Index lde) const
{
    const Lapack::Int n = static_cast<Lapack::Int>(m_n);
    double norm = dlanst_("M", &n, d, e, 1);
    if (std::isnan(norm))
    {
        norm = 0.0;
    }
    if (norm != 0.0)
    {
        const double one = 1.0;
        const Lapack::Int zero = 0, columns = 1;
        Lapack::Int info = 0;
        dlascl_("G", &zero, &zero, &norm, &one, &n, &columns, d, &n, &info, 1);
        for (Index k = 1; k <= kHalfBandwidth; ++k)
        {
            const Lapack::Int length = static_cast<Lapack::Int>(m_n - k);
            if (length > 0)
            {
                dlascl_("G", &zero, &zero, &norm, &one, &length, &columns, e + (k - 1) * lde, &length, &info, 1);
            }
        }
    }
    return norm;
}

void DivideAndConquer::splitCoupling(const double* e, Index lde, Index boundary, double (&u)[4],
                                     double (&vt)[4]) const
{
    constexpr Lapack::Int hbw = kHalfBandwidth;
    // C(hbw + k - j, k) = E(im1 - j + k, j), 1-based j, k, im1 = boundary.
    double c[4] = {0.0, 0.0, 0.0, 0.0};
    for (Index j = 1; j <= hbw; ++j)
    {
        for (Index k = 1; k <= std::min(j, m_n - boundary); ++k)
        {
            c[(hbw + k - j - 1) + (k - 1) * hbw] = e[(boundary - j + k - 1) + (j - 1) * lde];
        }
    }
    double s[2];
    double work[7 * hbw];
    const Lapack::Int lwork = 7 * hbw;
    Lapack::Int info = 0;
    dgesvd_("A", "A", &hbw, &hbw, c, &hbw, s, u, &hbw, vt, &hbw, work, &lwork, &info, 1, 1);
    for (Index j = 0; j < hbw; ++j)
    {
        s[j] = std::sqrt(s[j]);
    }
    for (Index j = 0; j < hbw; ++j)
    {
        for (Index k = 0; k < hbw; ++k)
        {
            u[k + j * hbw] = u[k + j * hbw] * s[j];
            vt[k + j * hbw] = vt[k + j * hbw] * s[k];
        }
    }
}

void DivideAndConquer::tear(double* d, double* e, Index lde) const
{
    constexpr Lapack::Int hbw = kHalfBandwidth;
    const double one = 1.0, zero = 0.0;
    for (Index boundary = m_blockSize; boundary < m_n; boundary += m_blockSize)
    {
        double u[4], vt[4], uut[4], vvt[4];
        splitCoupling(e, lde, boundary, u, vt);
        dgemm_("N", "T", &hbw, &hbw, &hbw, &one, u, &hbw, u, &hbw, &zero, uut, &hbw, 1, 1);
        dgemm_("T", "N", &hbw, &hbw, &hbw, &one, vt, &hbw, vt, &hbw, &zero, vvt, &hbw, 1, 1);
        // In the reference's 1-based terms, im1 = boundary: D(im1 - hbw + j)
        // and D(im1 + j) for j = 1 .. hbw, then E(im1 - k - j + 1, j) and
        // E(im1 + hbw - k - j + 1, j) for j = 1 .. hbw - 1, k = hbw - j .. 1.
        for (Index j = 1; j <= hbw; ++j)
        {
            d[boundary - hbw + j - 1] = d[boundary - hbw + j - 1] - uut[(j - 1) + (j - 1) * hbw];
            if (boundary + j <= m_n)
            {
                d[boundary + j - 1] = d[boundary + j - 1] - vvt[(j - 1) + (j - 1) * hbw];
            }
        }
        for (Index j = 1; j <= hbw - 1; ++j)
        {
            for (Index k = hbw - j; k >= 1; --k)
            {
                const Index entry = (hbw - k) + (hbw - k - j) * hbw;  // (hbw - k + 1, 1 - k + hbw - j), 1-based
                double& above = e[(boundary - k - j) + (j - 1) * lde];
                above = above - uut[entry];
                if (boundary + hbw - k + 1 <= m_n)
                {
                    double& below = e[(boundary + hbw - k - j) + (j - 1) * lde];
                    below = below - vvt[entry];
                }
            }
        }
    }
}

void DivideAndConquer::solveLeaves(double* d, const double* e, Index lde, double* q)
{
    const MPI_Comm comm = m_grid.comm();
    for (Index first = 0; first < m_n; first += m_blockSize)
    {
        const Index size = std::min(m_blockSize, m_n - first);
        if (m_rowDistribution.owner(first) != m_grid.myRow() || m_colDistribution.owner(first) != m_grid.myCol())
        {
            std::fill(d + first, d + first + size, 0.0);
            continue;
        }

        // The dense band block of T in Q's diagonal block (lapack_eigen2).
        double* block = q + m_rowDistribution.localIndex(first) + m_colDistribution.localIndex(first) * m_ldq;
        for (Index j = 0; j < size; ++j)
        {
            std::fill(block + j * m_ldq, block + j * m_ldq + size, 0.0);
        }
        for (Index i = 0; i < size; ++i)
        {
            block[i + i * m_ldq] = d[first + i];
        }
        for (Index k = 1; k <= kHalfBandwidth; ++k)
        {
            for (Index i = 0; i + k < size; ++i)
            {
                const double value = e[(first + i) + (k - 1) * lde];
                block[i + (i + k) * m_ldq] = value;
                block[(i + k) + i * m_ldq] = value;
            }
        }

        const Lapack::Int n = Lapack::toInt(size, "DivideAndConquer: leaf size", comm);
        const Lapack::Int ldq = Lapack::toInt(m_ldq, "DivideAndConquer: ldq", comm);
        Lapack::Int lwork = -1, liwork = -1, info = 0, iworkQuery = 0;
        double workQuery = 0.0;
        dsyevd_("V", "U", &n, block, &ldq, d + first, &workQuery, &lwork, &iworkQuery, &liwork, &info, 1, 1);
        lwork = static_cast<Lapack::Int>(workQuery);
        liwork = iworkQuery;
        m_leafWork.resize(std::max(m_leafWork.size(), static_cast<std::size_t>(lwork)));
        m_leafIwork.resize(std::max(m_leafIwork.size(), static_cast<std::size_t>(liwork)));
        dsyevd_("V", "U", &n, block, &ldq, d + first, m_leafWork.data(), &lwork, m_leafIwork.data(), &liwork, &info,
                1, 1);
    }
    MPI::allreduceIdentical(d, m_n, MPI_SUM, comm);
}

}  // namespace EigenExa
