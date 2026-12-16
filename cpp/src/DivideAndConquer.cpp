/**
 * @file DivideAndConquer.cpp
 * @brief Divide-and-conquer for the pentadiagonal T (see DivideAndConquer.hpp).
 */
#include "DivideAndConquer.hpp"

#include "EigenExa/Log.hpp"
#include "MPI.hpp"
#include "Math.hpp"
#include "ProcessGrid.hpp"
#include "TreeReduction.hpp"

#include <omp.h>

#include <algorithm>
#include <cstdio>
#include <cmath>

namespace EigenExa
{

DivideAndConquer::DivideAndConquer(const ProcessGrid &grid, Index n, Index ldz, bool timed) :
    m_grid(grid),
    m_n(n),
    m_ldz(ldz),
    m_blockSize(blockSizeFor(n)),
    m_rowDistribution(m_blockSize, grid.rows()),
    m_colDistribution(m_blockSize, grid.cols()),
    m_localRows(m_rowDistribution.localCount(n, grid.myRow())),
    m_localCols(m_colDistribution.localCount(n, grid.myCol())),
    m_ldq(qLeadingDimension(grid, n)),
    m_qColumns(qColumnCount(grid, n)),
    m_timed(timed)
{
    // Every size passed to BLAS, LAPACK or ScaLAPACK below is at most n or
    // m_ldq, checked here, so the plain casts to Lapack::Int do not narrow
    // (step 6.0).
    checkIntegerLimits(grid, n);
    const Lapack::Int size = static_cast<Lapack::Int>(n);
    const Lapack::Int block = static_cast<Lapack::Int>(m_blockSize);
    const Lapack::Int ldq = static_cast<Lapack::Int>(m_ldq);
    const Lapack::Int zero = 0;
    const Lapack::Int context = grid.blacsContext();
    Lapack::Int info = 0;
    descinit_(m_descQ, &size, &size, &block, &block, &zero, &zero, &context, &ldq, &info);

    // Without the reference's third term ldz ceil(n / cols) (see m_work).
    const Index workSize = workDoubles(n, m_blockSize, m_localRows, m_localCols, qSize());
    m_workSize = workSize;
    m_work.reset(new double[static_cast<std::size_t>(workSize)]);  // uninitialised (see m_work)
    m_iwork.resize(static_cast<std::size_t>(2 + 7 * n + 8 * grid.cols()));

    const auto entries = static_cast<std::size_t>(n);
    const auto tableSize = static_cast<std::size_t>(Deflation::kTypes * grid.cols());
    m_deflation.placed.resize(entries);
    m_deflation.grouped.resize(entries);
    m_deflation.order.resize(entries);
    m_deflation.owners.resize(entries);
    m_deflation.types.resize(entries);
    m_deflation.counts.resize(tableSize);
    m_deflation.positions.resize(tableSize);
    m_sortPermutation.resize(entries);
    m_exchangeColumn.resize(static_cast<std::size_t>(m_localRows));
    m_secularWork.resize(3 * entries);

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

double DivideAndConquer::scaleT(double *d, double *e, Index lde) const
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
                dlascl_("G", &zero, &zero, &norm, &one, &length, &columns, &e[(k - 1) * lde], &length, &info, 1);
            }
        }
    }
    return norm;
}

Lapack::Int DivideAndConquer::splitCoupling(const double *e, Index lde, Index boundary, double (&u)[4],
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
    return info;
}

void DivideAndConquer::tear(double *d, double *e, Index lde) const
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
                double &above = e[(boundary - k - j) + (j - 1) * lde];
                above = above - uut[entry];
                if (boundary + hbw - k + 1 <= m_n)
                {
                    double &below = e[(boundary + hbw - k - j) + (j - 1) * lde];
                    below = below - vvt[entry];
                }
            }
        }
    }
}

void DivideAndConquer::solveLeaves(double *d, const double *e, Index lde, double *q)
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
        double *block = &q[m_rowDistribution.localIndex(first) + m_colDistribution.localIndex(first) * m_ldq];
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
        dsyevd_("V", "U", &n, block, &ldq, &d[first], &workQuery, &lwork, &iworkQuery, &liwork, &info, 1, 1);
        lwork = static_cast<Lapack::Int>(workQuery);
        liwork = iworkQuery;
        m_leafWork.resize(std::max(m_leafWork.size(), static_cast<std::size_t>(lwork)));
        m_leafIwork.resize(std::max(m_leafIwork.size(), static_cast<std::size_t>(liwork)));
        dsyevd_("V", "U", &n, block, &ldq, &d[first], m_leafWork.data(), &lwork, m_leafIwork.data(), &liwork, &info,
                1, 1);
    }
    MPI::allreduceIdentical(d, m_n, MPI_SUM, comm);
}

Lapack::Int DivideAndConquer::mergeVectors(const double *e, Index lde, Index boundary, double (&v)[8]) const
{
    double u[4], vt[4];
    const Lapack::Int info = splitCoupling(e, lde, boundary, u, vt);
    for (Index k = 0; k < kHalfBandwidth; ++k)
    {
        for (Index j = 0; j < kHalfBandwidth; ++j)
        {
            v[j + k * 2 * kHalfBandwidth] = u[j + k * kHalfBandwidth];
            v[kHalfBandwidth + j + k * 2 * kHalfBandwidth] = vt[k + j * kHalfBandwidth];
        }
    }
    return info;
}

void DivideAndConquer::formZ(Index stage, Index first, Index size, Index firstHalf, const double *q, const double *v,
                             double *z) const
{
    std::fill(z, z + size, 0.0);
    const Index boundary = first + firstHalf;

    // The terms of rows first, .., in order, for the columns [begin, end):
    // z_j (=, then +=) coefficient Q(row, j) where this process owns row.
    const auto addRows = [&](Index firstRow, Index rows, const double *coefficients, Index begin, Index end)
    {
        for (Index k = 0; k < rows; ++k)
        {
            const Index row = firstRow + k;
            if (m_rowDistribution.owner(row) != m_grid.myRow())
            {
                continue;
            }
            const double *qRow = &q[m_rowDistribution.localIndex(row)];
            const Index localEnd = m_colDistribution.localCount(end, m_grid.myCol());
            for (Index c = m_colDistribution.localCount(begin, m_grid.myCol()); c < localEnd; ++c)
            {
                double &entry = z[m_colDistribution.globalIndex(c, m_grid.myCol()) - first];
                const double term = coefficients[k] * qRow[c * m_ldq];
                entry = k == 0 ? term : entry + term;
            }
        }
    };

    if (stage == 1)
    {
        addRows(boundary - kHalfBandwidth, kHalfBandwidth, v, first, boundary);
        addRows(boundary, kHalfBandwidth, &v[kHalfBandwidth], boundary, first + size);
    }
    else
    {
        addRows(boundary - kHalfBandwidth, 2 * kHalfBandwidth, v, first, first + size);
    }
    TreeReduction::sum(z, size, m_grid.comm());
}

double DivideAndConquer::normaliseZ(Index size, double *z) const
{
    const Lapack::Int n = static_cast<Lapack::Int>(size);
    const Lapack::Int one = 1;
    double norm = dnrm2_(&n, z, &one);
    MPI::bcast(&norm, 1, 0, m_grid.comm());
    if (norm == 0.0)
    {
        return 0.0;
    }
    const double scale = 1.0 / norm;
    dscal_(&n, &scale, z, &one);
    return norm * norm;
}

void DivideAndConquer::deflate(Index first, Index size, Index firstHalf, double *d, double *q, double &rho,
                               double *z, double *dlamda, double *w, double *q2, Index ldq2)
{
    Deflation &out = m_deflation;
    out.k = 0;
    if (size == 0)
    {
        return;
    }
    const Index n = size;
    const Index n1 = firstHalf;
    const int myCol = m_grid.myCol();
    // The subproblem's distribution: its first block belongs to the
    // owners of global row and column first (the reference's DROW, DCOL).
    const BlockCyclic rows(m_blockSize, m_grid.rows(), m_rowDistribution.owner(first));
    const BlockCyclic cols(m_blockSize, m_grid.cols(), m_colDistribution.owner(first));
    const Index np = rows.localCount(n, m_grid.myRow());
    double *qSub = &q[m_rowDistribution.localCount(first, m_grid.myRow()) +
                      m_colDistribution.localCount(first, myCol) * m_ldq];

    const Lapack::Int n32 = Lapack::toInt(n, "DivideAndConquer: subproblem size", m_grid.comm());
    const Lapack::Int one = 1;
    if (rho < 0.0)
    {
        const Lapack::Int n2 = static_cast<Lapack::Int>(n - n1);
        const double minusOne = -1.0;
        dscal_(&n2, &minusOne, &z[n1], &one);
    }
    // z is the concatenation of two unit vectors: normalise it, rho with it.
    const double scale = 1.0 / std::sqrt(2.0);
    dscal_(&n32, &scale, z, &one);
    rho = std::abs(2.0 * rho);

    const Index zMax = idamax_(&n32, z, &one) - 1;
    const Index dMax = idamax_(&n32, d, &one) - 1;
    const double eps = dlamch_("E", 1);  // pdlamch: the same on every process
    const double tol = 8.0 * eps * std::max(std::abs(d[dMax]), std::abs(z[zMax]));
    if (rho * std::abs(z[zMax]) <= tol)
    {
        return;  // k = 0: the update is skipped
    }

    Lapack::Int info = 0;
    dlapst_("I", &n32, d, m_sortPermutation.data(), &info, 1);
    for (Index i = 0; i < n; ++i)
    {
        out.types[static_cast<std::size_t>(i)] = i < n1 ? Deflation::kUpper : Deflation::kLower;
        out.owners[static_cast<std::size_t>(i)] = cols.owner(i);
    }

    Index *order = out.order.data();
    int *types = out.types.data();
    const auto isSmall = [&](Index j) { return rho * std::abs(z[j]) <= tol; };
    Index k = 0;
    Index k2 = n;  // the deflated fill order[k2 ..] from the end
    const auto sorted = [&](Index j) { return static_cast<Index>(m_sortPermutation[static_cast<std::size_t>(j)]) - 1; };

    // The first column that is not deflated for a small z entry (there is
    // one: rho |z|_max > tol).
    Index j = 0;
    Index previous = 0;  // the reference's PJ
    for (; j < n; ++j)
    {
        const Index next = sorted(j);
        if (!isSmall(next))
        {
            previous = next;
            break;
        }
        --k2;
        types[next] = Deflation::kDeflated;
        order[k2] = next;
    }
    for (++j; j < n; ++j)
    {
        const Index next = sorted(j);  // the reference's NJ
        if (isSmall(next))
        {
            --k2;
            types[next] = Deflation::kDeflated;
            order[k2] = next;
            continue;
        }
        double s = z[previous];
        double c = z[next];
        const double tau = dlapy2_(&c, &s);
        double t = d[next] - d[previous];
        c = c / tau;
        s = -s / tau;
        if (std::abs(t * c * s) > tol)
        {
            dlamda[k] = d[previous];
            w[k] = z[previous];
            order[k] = previous;
            ++k;
            previous = next;
            continue;
        }

        // Close eigenvalues: rotate so that z[previous] vanishes, deflate previous.
        z[next] = tau;
        z[previous] = 0.0;
        if (types[next] != types[previous])
        {
            types[next] = Deflation::kDense;
        }
        types[previous] = Deflation::kDeflated;
        rotateColumns(cols, previous, next, c, s, qSub, np);
        t = d[previous] * (c * c) + d[next] * (s * s);
        d[next] = d[previous] * (s * s) + d[next] * (c * c);
        d[previous] = t;
        // Insert previous into the deflated ones, ascending.
        --k2;
        Index i = 1;
        while (k2 + i < n && d[previous] < d[order[k2 + i]])
        {
            order[k2 + i - 1] = order[k2 + i];
            ++i;
        }
        order[k2 + i - 1] = previous;
        previous = next;
    }
    dlamda[k] = d[previous];
    w[k] = z[previous];
    order[k] = previous;
    ++k;
    out.k = k;

    groupColumns(cols, n, qSub, np, q2, ldq2);

    // z := d; the deflated eigenvalues go to their places in d.
    std::copy(d, d + n, z);
    for (Index i = k; i < n; ++i)
    {
        d[out.placed[static_cast<std::size_t>(i)]] = z[order[i]];
    }
    updateRanges();
}

void DivideAndConquer::rotateColumns(const BlockCyclic &cols, Index p, Index j, double c, double s, double *qSub,
                                     Index np)
{
    const Lapack::Int rows = static_cast<Lapack::Int>(np);
    const Lapack::Int one = 1;
    const int myCol = m_grid.myCol();
    const int pCol = cols.owner(p);
    const int jCol = cols.owner(j);
    double *pColumn = &qSub[cols.localIndex(p) * m_ldq];
    double *jColumn = &qSub[cols.localIndex(j) * m_ldq];
    if (pCol == jCol)
    {
        if (myCol == jCol)
        {
            drot_(&rows, pColumn, &one, jColumn, &one, &c, &s);
        }
        return;
    }
    if (myCol != pCol && myCol != jCol)
    {
        return;
    }
    // The two grid columns of this grid row swap their parts of the
    // columns; each rotates both and keeps its own (as the reference).
    const bool ownsP = myCol == pCol;
    double *own = ownsP ? pColumn : jColumn;
    double *other = m_exchangeColumn.data();
    {
        MPI::Requests requests;
        MPI::irecv(other, np, ownsP ? jCol : pCol, kExchangeTag, m_grid.rowComm(), requests);
        MPI::isend(own, np, ownsP ? jCol : pCol, kExchangeTag, m_grid.rowComm(), requests);
        requests.waitAll();
    }
    if (ownsP)
    {
        drot_(&rows, own, &one, other, &one, &c, &s);
    }
    else
    {
        drot_(&rows, other, &one, own, &one, &c, &s);
    }
}

void DivideAndConquer::groupColumns(const BlockCyclic &cols, Index n, const double *qSub, Index np, double *q2,
                                    Index ldq2)
{
    Deflation &out = m_deflation;
    const int gridCols = cols.processes();
    const auto at = [gridCols](int col, int type) { return static_cast<std::size_t>(col + type * gridCols); };

    // The columns of each type on each grid column; the first local column
    // of each type there (types in the order upper, dense, lower, deflated);
    // the first position of each type in the grouped order over all.
    std::fill(out.counts.begin(), out.counts.end(), 0);
    for (Index j = 0; j < n; ++j)
    {
        ++out.counts[at(out.owners[static_cast<std::size_t>(j)], out.types[static_cast<std::size_t>(j)])];
    }
    for (int col = 0; col < gridCols; ++col)
    {
        out.positions[at(col, 0)] = 0;
        for (int type = 1; type < Deflation::kTypes; ++type)
        {
            out.positions[at(col, type)] = out.positions[at(col, type - 1)] + out.counts[at(col, type - 1)];
        }
    }
    Index starts[Deflation::kTypes];
    typeStarts(starts);

    // In the order of out.order, each column goes to the next free local
    // column of its type on its grid column.
    for (Index j = 0; j < n; ++j)
    {
        const Index source = out.order[static_cast<std::size_t>(j)];
        const int col = out.owners[static_cast<std::size_t>(source)];
        const int type = out.types[static_cast<std::size_t>(source)];
        const Index target = cols.globalIndex(out.positions[at(col, type)], col);
        out.placed[static_cast<std::size_t>(j)] = target;
        out.grouped[static_cast<std::size_t>(starts[type])] = target;
        ++out.positions[at(col, type)];
        ++starts[type];
    }

    // The own columns into q2.
    const int myCol = m_grid.myCol();
#pragma omp parallel for
    for (Index j = 0; j < n; ++j)
    {
        const Index source = out.order[static_cast<std::size_t>(j)];
        if (out.owners[static_cast<std::size_t>(source)] == myCol)
        {
            const double *from = &qSub[cols.localIndex(source) * m_ldq];
            std::copy(from, from + np, &q2[cols.localIndex(out.placed[static_cast<std::size_t>(j)]) * ldq2]);
        }
    }
}

void DivideAndConquer::typeStarts(Index (&starts)[Deflation::kTypes]) const
{
    const Deflation &out = m_deflation;
    const auto gridCols = static_cast<std::size_t>(m_grid.cols());
    starts[0] = 0;
    for (int type = 1; type < Deflation::kTypes; ++type)
    {
        Index count = 0;
        for (std::size_t col = 0; col < gridCols; ++col)
        {
            count += out.counts[col + static_cast<std::size_t>(type - 1) * gridCols];
        }
        starts[type] = starts[type - 1] + count;
    }
}

void DivideAndConquer::updateRanges()
{
    Deflation &out = m_deflation;
    Index starts[Deflation::kTypes];
    typeStarts(starts);
    const auto grouped = [&out](Index i) { return out.grouped[static_cast<std::size_t>(i)]; };

    // The first half's update: the upper and dense columns; the second's:
    // the dense and lower columns (as the reference, the first entry of
    // each range starts its minimum and maximum even if the range is empty).
    Index begin1 = grouped(0), end1 = begin1;
    for (Index i = 1; i < starts[Deflation::kLower]; ++i)
    {
        begin1 = std::min(begin1, grouped(i));
        end1 = std::max(end1, grouped(i));
    }
    Index begin2 = grouped(starts[Deflation::kDense]), end2 = begin2;
    for (Index i = starts[Deflation::kDense]; i < starts[Deflation::kDeflated]; ++i)
    {
        begin2 = std::min(begin2, grouped(i));
        end2 = std::max(end2, grouped(i));
    }
    out.ib1 = begin1;
    out.ib2 = begin2;
    out.nn1 = end1 - begin1 + 1;
    out.nn2 = end2 - begin2 + 1;
    out.nn = std::max(end1, end2) - std::min(begin1, begin2) + 1;
}

Index DivideAndConquer::solveSecular(Index first, Index size, double *d, double rho, double *dlamda, const double *w,
                                     double *z, double *u, Index ldu)
{
    const Deflation &in = m_deflation;
    const Index k = in.k;
    if (k == 0 || size == 0)
    {
        return 0;
    }
    const int gridRows = m_grid.rows();
    const int gridCols = m_grid.cols();
    const int myRow = m_grid.myRow();
    const int myCol = m_grid.myCol();
    const BlockCyclic rows(m_blockSize, gridRows, m_rowDistribution.owner(first));
    const BlockCyclic cols(m_blockSize, gridCols, m_colDistribution.owner(first));
    const int firstRow = rows.source();
    const int firstCol = cols.source();
    const auto kept = [&in, gridCols](int col)
    {
        Index count = 0;
        for (int type = 0; type < Deflation::kDeflated; ++type)
        {
            count += in.counts[static_cast<std::size_t>(col + type * gridCols)];
        }
        return count;
    };

    // This process's roots (the reference's MYKL, KLR, MYKLR, PDC, PDR):
    // its grid column's kept columns dealt to the grid rows, from the
    // subproblem's first grid column and row.
    const Index columnRoots = kept(myCol);
    const Index share = columnRoots / gridRows;
    const Index remainder = columnRoots % gridRows;
    const Index myRoots = myRow == firstRow ? share + remainder : share;
    Index columnFirst = 0;
    for (int col = firstCol; col != myCol; col = (col + 1) % gridCols)
    {
        columnFirst += kept(col);
    }
    Index myFirst = columnFirst;
    for (int row = firstRow; row != myRow; row = (row + 1) % gridRows)
    {
        myFirst += row == firstRow ? share + remainder : share;
    }

    for (Index i = 0; i < k; ++i)
    {
        dlamda[i] = (dlamda[i] + dlamda[i]) - dlamda[i];  // dlamc3(dlamda, dlamda) - dlamda
    }

    double *myValues = m_secularWork.data();
    double *columnValues = &myValues[m_n];
    double *allValues = &columnValues[m_n];
    Index info = 0;
    if (myRoots > 0)
    {
        info = loewnerFactors(k, myFirst, myRoots, rho, dlamda, w, myValues, z);
    }
    else
    {
        std::fill(z, z + k, 1.0);
    }
    TreeReduction::product(z, k, m_grid.comm());
    for (Index i = 0; i < k; ++i)
    {
        z[i] = std::copysign(std::sqrt(-z[i]), w[i]);
    }

    // The new eigenvalues: along the grid column, then the grid row.
    std::fill(columnValues, columnValues + columnRoots, 0.0);
    const Index myOffset = myRow == firstRow ? 0 : remainder + ((myRow - firstRow + gridRows) % gridRows) * share;
    std::copy(myValues, myValues + myRoots, &columnValues[myOffset]);
    if (columnRoots > 0)
    {
        TreeReduction::sum(columnValues, columnRoots, m_grid.colComm());
    }
    std::fill(allValues, allValues + k, 0.0);
    std::copy(columnValues, columnValues + columnRoots, &allValues[columnFirst]);
    TreeReduction::sum(allValues, k, m_grid.rowComm());

    std::vector<Index> myColumns, myRows;
    myColumns.reserve(static_cast<std::size_t>(columnRoots));
    for (Index i = 0; i < k; ++i)
    {
        const Index placed = in.placed[static_cast<std::size_t>(i)];
        d[placed] = allValues[i];
        if (cols.owner(placed) == myCol)
        {
            myColumns.push_back(i);
        }
        if (rows.owner(placed) == myRow)
        {
            myRows.push_back(i);
        }
    }
    rankOneVectors(k, rows, cols, myColumns, myRows, rho, dlamda, w, z, u, ldu);
    return info;
}

Index DivideAndConquer::loewnerFactors(Index k, Index firstRoot, Index roots, double rho, const double *dlamda,
                                       const double *w, double *eigenvalues, double *z) const
{
    const Lapack::Int k32 = static_cast<Lapack::Int>(k);
    const auto length = static_cast<std::size_t>(k);
    std::vector<double> factors(static_cast<std::size_t>(omp_get_max_threads()) * length);
    int team = 1;
    Index failed = 0;
#pragma omp parallel reduction(max : failed)
    {
        const auto thread = static_cast<std::size_t>(omp_get_thread_num());
#pragma omp single
        team = omp_get_num_threads();
        double *mine = &factors[static_cast<std::size_t>(thread * length)];
        std::fill(mine, mine + length, 1.0);
        std::vector<double> delta(length);
#pragma omp for schedule(static, 1)
        for (Index r = 0; r < roots; ++r)
        {
            const Index root = firstRoot + r;
            const Lapack::Int index = static_cast<Lapack::Int>(root + 1);
            double value = 0.0;
            Lapack::Int iinfo = 0;
            dlaed4_(&k32, &index, dlamda, w, delta.data(), &rho, &value, &iinfo);
            eigenvalues[r] = value;
            if (iinfo != 0)
            {
                failed = std::max(failed, root + 1);
            }
            for (Index j = 0; j < k; ++j)
            {
                const double difference = j == root ? 1.0 : dlamda[j] - dlamda[root];
                mine[j] = mine[j] * (delta[static_cast<std::size_t>(j)] / difference);
            }
        }
    }
    // The threads' factors multiplied in thread order (D27).
    std::copy(factors.data(), factors.data() + length, z);
    for (int thread = 1; thread < team; ++thread)
    {
        const double *theirs = &factors[static_cast<std::size_t>(thread) * length];
        for (Index j = 0; j < k; ++j)
        {
            z[j] = z[j] * theirs[j];
        }
    }
    return failed;
}

void DivideAndConquer::rankOneVectors(Index k, const BlockCyclic &rowDistribution, const BlockCyclic &colDistribution,
                                      const std::vector<Index> &columns, const std::vector<Index> &rows, double rho,
                                      const double *dlamda, const double *w, const double *z, double *u,
                                      Index ldu) const
{
    const Deflation &in = m_deflation;
    const Lapack::Int k32 = static_cast<Lapack::Int>(k);
    const Lapack::Int one = 1;
    const auto count = static_cast<Index>(columns.size());
#pragma omp parallel
    {
        std::vector<double> delta(static_cast<std::size_t>(k));
#pragma omp for
        for (Index c = 0; c < count; ++c)
        {
            const Index root = columns[static_cast<std::size_t>(c)];
            double *column = &u[colDistribution.localIndex(in.placed[static_cast<std::size_t>(root)]) * ldu];
            const Lapack::Int index = static_cast<Lapack::Int>(root + 1);
            double value = 0.0;
            Lapack::Int iinfo = 0;
            dlaed4_(&k32, &index, dlamda, w, delta.data(), &rho, &value, &iinfo);
            const auto entry = [&](Index row) -> double&
            {
                return column[rowDistribution.localIndex(in.placed[static_cast<std::size_t>(row)])];
            };
            if (k <= 2)
            {
                for (const Index row : rows)
                {
                    entry(row) = delta[static_cast<std::size_t>(row)];
                }
                continue;
            }
            for (Index j = 0; j < k; ++j)
            {
                delta[static_cast<std::size_t>(j)] = z[j] / delta[static_cast<std::size_t>(j)];
            }
            const double norm = dnrm2_(&k32, delta.data(), &one);
            for (const Index row : rows)
            {
                entry(row) = delta[static_cast<std::size_t>(row)] / norm;
            }
        }
    }
}

Index DivideAndConquer::rankOneUpdate(Index stage, Index first, Index size, Index firstHalf, double *d, double *q,
                                      double rho, double *z)
{
    const BlockCyclic rows(m_blockSize, m_grid.rows(), m_rowDistribution.owner(first));
    const BlockCyclic cols(m_blockSize, m_grid.cols(), m_colDistribution.owner(first));
    const int myCol = m_grid.myCol();
    const Index np = rows.localCount(size, m_grid.myRow());
    const Index nq = cols.localCount(size, myCol);
    const Index ldq2 = std::max<Index>(np, 1);
    double *dlamda = &m_work[static_cast<std::size_t>(m_n)];
    double *w = &dlamda[m_n];
    double *q2 = &w[m_n];
    double *u = &q2[ldq2 * nq];

    deflate(first, size, firstHalf, d, q, rho, z, dlamda, w, q2, ldq2);
    m_timer.lap(m_timings.deflation);
    const Deflation &def = m_deflation;
    if (def.k == 0)
    {
        return 0;
    }

    const MPI_Comm comm = m_grid.comm();
    const Lapack::Int n = Lapack::toInt(size, "DivideAndConquer: subproblem size", comm);
    const Lapack::Int nb = static_cast<Lapack::Int>(m_blockSize);
    const Lapack::Int rsrc = rows.source(), csrc = cols.source();
    const Lapack::Int context = m_grid.blacsContext();
    const Lapack::Int ld = static_cast<Lapack::Int>(ldq2);
    Lapack::Int descQ2[Lapack::kDescriptorLength], descU[Lapack::kDescriptorLength];
    Lapack::Int info = 0;
    descinit_(descQ2, &n, &n, &nb, &nb, &rsrc, &csrc, &context, &ld, &info);
    descinit_(descU, &n, &n, &nb, &nb, &rsrc, &csrc, &context, &ld, &info);

    const double zero = 0.0, one = 1.0;
    const Lapack::Int ione = 1;
    pdlaset_("A", &n, &n, &zero, &one, u, &ione, &ione, descU, 1);
    const Index result = solveSecular(first, size, d, rho, dlamda, w, z, u, ldq2);
    m_timer.lap(m_timings.secular);

    // Q := Q2 U on the columns of the update (1-based ScaLAPACK indices).
    const Lapack::Int nn = static_cast<Lapack::Int>(def.nn);
    const Lapack::Int nn1 = static_cast<Lapack::Int>(def.nn1);
    const Lapack::Int nn2 = static_cast<Lapack::Int>(def.nn2);
    const Lapack::Int iq1 = static_cast<Lapack::Int>(def.ib1 + 1);
    const Lapack::Int iq2 = static_cast<Lapack::Int>(def.ib2 + 1);
    const Lapack::Int iqq = std::min(iq1, iq2);
    const Lapack::Int qFirst = static_cast<Lapack::Int>(first + 1);  // the reference's IQ - 1 + ID, JQ - 1 + ID
    const Lapack::Int jnq = qFirst + iqq - 1;
    if (stage == 1)
    {
        const Lapack::Int n1 = static_cast<Lapack::Int>(firstHalf);
        if (nn1 > 0)
        {
            pdgemm_("N", "N", &n1, &nn, &nn1, &one, q2, &ione, &iq1, descQ2, u, &iq1, &iqq, descU, &zero, q, &qFirst,
                    &jnq, m_descQ, 1, 1);
            countFlops(n1, nn, nn1);
        }
        if (nn2 > 0)
        {
            const Lapack::Int n2 = n - n1;
            const Lapack::Int secondRow = n1 + 1;
            const Lapack::Int inq = qFirst + n1;
            pdgemm_("N", "N", &n2, &nn, &nn2, &one, q2, &secondRow, &iq2, descQ2, u, &iq2, &iqq, descU, &zero, q,
                    &inq, &jnq, m_descQ, 1, 1);
            countFlops(n2, nn, nn2);
        }
    }
    else if (nn > 0)
    {
        pdgemm_("N", "N", &n, &nn, &nn, &one, q2, &ione, &iqq, descQ2, u, &iqq, &iqq, descU, &zero, q, &qFirst, &jnq,
                m_descQ, 1, 1);
        countFlops(n, nn, nn);
    }

    // The deflated columns back from Q2.
    double *qSub = &q[m_rowDistribution.localCount(first, m_grid.myRow()) +
                      m_colDistribution.localCount(first, myCol) * m_ldq];
#pragma omp parallel for
    for (Index j = def.k; j < size; ++j)
    {
        const Index column = def.placed[static_cast<std::size_t>(j)];
        if (cols.owner(column) == myCol)
        {
            const double *from = &q2[cols.localIndex(column) * ldq2];
            std::copy(from, from + np, &qSub[cols.localIndex(column) * m_ldq]);
        }
    }
    m_timer.lap(m_timings.pdgemm);
    return result;
}

Index DivideAndConquer::mergeSubproblems(double *d, const double *e, Index lde, double *q)
{
    std::vector<Index> ends = m_subproblemEnds;  // the reference's IWORK(1 .. SUBPBS)
    auto parts = static_cast<Index>(ends.size());
    double *z = m_work.get();
    Index info = 0;
    while (parts > 1)
    {
        // The level's deflation statistics (N4).
        DeflationStatistics::Level &level = m_statistics.levels.emplace_back();
        for (Index i = 0; i <= parts - 2; i += 2)
        {
            const auto at = [&ends](Index j) { return ends[static_cast<std::size_t>(j)]; };
            // The pair's leaves and those of its first part; its first column.
            const Index leaves = i == 0 ? at(1) : at(i + 1) - at(i - 1);
            const Index firstLeaves = i == 0 ? at(0) : leaves / 2;
            if (firstLeaves != 0)
            {
                const Index first = i == 0 ? 0 : at(i - 1) * m_blockSize;
                const Index size = std::min(leaves * m_blockSize, m_n - first);
                const Index firstHalf = firstLeaves * m_blockSize;
                double v[8];
                Index last = mergeVectors(e, lde, first + firstHalf, v);
                ++level.merges;
                level.size += size;
                const auto m = static_cast<double>(size);
                level.workUndeflated += 3.0 * m * m * m;
                for (Index stage = 1; stage <= kHalfBandwidth; ++stage)
                {
                    formZ(stage, first, size, firstHalf, q, &v[(stage - 1) * 2 * kHalfBandwidth], z);
                    const double rho = normaliseZ(size, z);
                    if (rho == 0.0)
                    {
                        continue;  // nothing to update: all deflated, nothing kept
                    }
                    last = rankOneUpdate(stage, first, size, firstHalf, &d[first], q, rho, z);
                    level.kept[static_cast<std::size_t>(stage - 1)] += m_deflation.k;
                    const auto k = static_cast<double>(m_deflation.k);
                    level.work += static_cast<double>(stage) * m * k * k;  // 5.2.1: m k^2, then 2 m k^2
                }
                if (last != 0)
                {
                    info = last * (m_n + 1) + first + 1;
                }
            }
            ends[static_cast<std::size_t>(i / 2)] = at(i + 1);
        }
        parts /= 2;
    }
    return info;
}

void DivideAndConquer::sortEigenpairs(double *d, double *q)
{
    const Index n = m_n;
    const Index np = m_localRows;
    const Index nq = m_localCols;
    const int myCol = m_grid.myCol();
    const int gridCols = m_grid.cols();
    const BlockCyclic &cols = m_colDistribution;
    const MPI_Comm rowComm = m_grid.rowComm();

    // The sorting permutation and its inverse: column j goes to newPlace[j].
    const Lapack::Int n32 = Lapack::toInt(n, "DivideAndConquer: n", m_grid.comm());
    Lapack::Int info = 0;
    dlapst_("I", &n32, d, m_sortPermutation.data(), &info, 1);
    std::vector<Index> newPlace(static_cast<std::size_t>(n));
    double *sorted = m_work.get();
    for (Index l = 0; l < n; ++l)
    {
        const Index source = static_cast<Index>(m_sortPermutation[static_cast<std::size_t>(l)]) - 1;
        sorted[l] = d[source];
        newPlace[static_cast<std::size_t>(source)] = l;
    }
    std::copy(sorted, sorted + n, d);

    // The new local array of Q (np x nq, leading dimension np), and the
    // packed columns of one block (np x blockSize).
    double *target = m_work.get();
    double *packed = &target[np * nq];
    std::vector<int> destination(static_cast<std::size_t>(m_blockSize));
    std::vector<Index> mine;  // the reference's INDXG: the new places of this grid column, in source order
    std::vector<Index> counts(static_cast<std::size_t>(gridCols)), starts(static_cast<std::size_t>(gridCols));
    std::vector<Index> slot(static_cast<std::size_t>(m_blockSize));
    const auto copyColumn = [np](const double *from, double *to) { std::copy(from, from + np, to); };
    for (Index first = 0; first < n; first += m_blockSize)
    {
        const Index length = std::min(m_blockSize, n - first);
        const int owner = cols.owner(first);
        mine.clear();
        for (Index l = 0; l < length; ++l)
        {
            const Index place = newPlace[static_cast<std::size_t>(first + l)];
            destination[static_cast<std::size_t>(l)] = cols.owner(place);
            if (destination[static_cast<std::size_t>(l)] == myCol)
            {
                mine.push_back(place);
            }
        }
        const auto received = static_cast<Index>(mine.size());
        if (myCol == owner)
        {
            // Pack the block's columns by destination (in source order).
            std::fill(counts.begin(), counts.end(), 0);
            for (Index l = 0; l < length; ++l)
            {
                ++counts[static_cast<std::size_t>(destination[static_cast<std::size_t>(l)])];
            }
            const auto prefix = [&]()
            {
                starts[0] = 0;
                for (int col = 1; col < gridCols; ++col)
                {
                    starts[static_cast<std::size_t>(col)] =
                        starts[static_cast<std::size_t>(col - 1)] + counts[static_cast<std::size_t>(col - 1)];
                }
            };
            prefix();
            for (Index l = 0; l < length; ++l)
            {
                const auto col = static_cast<std::size_t>(destination[static_cast<std::size_t>(l)]);
                slot[static_cast<std::size_t>(l)] = starts[col]++;
            }
#pragma omp parallel for
            for (Index l = 0; l < length; ++l)
            {
                copyColumn(&q[cols.localIndex(first + l) * m_ldq], &packed[slot[static_cast<std::size_t>(l)] * np]);
            }
            prefix();
            const Index own = starts[static_cast<std::size_t>(myCol)];
#pragma omp parallel for
            for (Index l = 0; l < received; ++l)
            {
                copyColumn(&packed[(own + l) * np], &target[cols.localIndex(mine[static_cast<std::size_t>(l)]) * np]);
            }
            MPI::Requests requests;
            for (int step = 1; step < gridCols; ++step)
            {
                const int col = (myCol + step) % gridCols;
                const Index count = counts[static_cast<std::size_t>(col)];
                if (count != 0)
                {
                    MPI::isend(&packed[starts[static_cast<std::size_t>(col)] * np], np * count, col, kExchangeTag,
                               rowComm, requests);
                }
            }
            requests.waitAll();
        }
        else if (received != 0)
        {
            MPI::recv(packed, np * received, owner, kExchangeTag, rowComm);
#pragma omp parallel for
            for (Index l = 0; l < received; ++l)
            {
                copyColumn(&packed[l * np], &target[cols.localIndex(mine[static_cast<std::size_t>(l)]) * np]);
            }
        }
    }

    // Q := the new local array (dlacpy).
    for (Index c = 0; c < nq; ++c)
    {
        copyColumn(&target[c * np], &q[c * m_ldq]);
    }
}

Index DivideAndConquer::solveBlockCyclic(double *d, double *e, Index lde, double *q)
{
    if (m_n == 0)
    {
        return 0;
    }
    if (m_n == 1)
    {
        if (m_grid.myRow() == m_rowDistribution.owner(0) && m_grid.myCol() == m_colDistribution.owner(0))
        {
            q[0] = 1.0;
        }
        return 0;
    }
    const double norm = scaleT(d, e, lde);
    tear(d, e, lde);
    solveLeaves(d, e, lde, q);
    m_timer.lap(m_timings.leaves);
    // The merges lap deflation, secular and pdgemm (rankOneUpdate); the
    // next z (formZ) and a merge without update go with the next deflation.
    const Index info = mergeSubproblems(d, e, lde, q);
    m_timer.lap(m_timings.deflation);
    sortEigenpairs(d, q);
    if (norm != 0.0)
    {
        const double one = 1.0;
        const Lapack::Int zero = 0, columns = 1;
        const Lapack::Int n = static_cast<Lapack::Int>(m_n);
        Lapack::Int scaleInfo = 0;
        dlascl_("G", &zero, &zero, &one, &norm, &n, &columns, d, &n, &scaleInfo, 1);
    }
    return info;
}

void DivideAndConquer::redistribute(double *z)
{
    const Index n = m_n;
    const int gridRows = m_grid.rows();
    const int gridCols = m_grid.cols();
    const int myRow = m_grid.myRow();
    const int myCol = m_grid.myCol();

    if (m_blockSize == 1 || m_grid.size() == 1)
    {
        // Q's layout is the element-cyclic one; only the leading dimension
        // may differ. The local part only (D31; the reference copies
        // min(ldq, ldz) rows of ceil(n / cols) columns and zeroes rows
        // ldq .. ldz - 1).
        if (m_ldq != m_ldz)
        {
            std::copy(z, z + m_ldq * m_localCols, m_work.get());
            for (Index c = 0; c < m_localCols; ++c)
            {
                std::copy_n(&m_work[static_cast<std::size_t>(c * m_ldq)], m_localRows, &z[c * m_ldz]);
            }
        }
        return;
    }

    // Lists of local indices, in increasing order, by the grid row (column)
    // that owns them in the element-cyclic layout: mine by destination, and
    // each source's destined for me (as my local indices in Z).
    const auto split = [n](const BlockCyclic &distribution, int process, int processes, int target, bool mine)
    {
        std::vector<std::vector<Index>> lists(static_cast<std::size_t>(mine ? processes : 1));
        const Index count = distribution.localCount(n, process);
        for (Index local = 0; local < count; ++local)
        {
            const Index global = distribution.globalIndex(local, process);
            const int owner = static_cast<int>(global % processes);
            if (mine)
            {
                lists[static_cast<std::size_t>(owner)].push_back(local);
            }
            else if (owner == target)
            {
                lists[0].push_back(global / processes);
            }
        }
        return lists;
    };
    const std::vector<std::vector<Index>> rowsTo = split(m_rowDistribution, myRow, gridRows, 0, true);
    const std::vector<std::vector<Index>> colsTo = split(m_colDistribution, myCol, gridCols, 0, true);
    std::vector<std::vector<Index>> rowsFrom(static_cast<std::size_t>(gridRows));
    std::vector<std::vector<Index>> colsFrom(static_cast<std::size_t>(gridCols));
    for (int row = 0; row < gridRows; ++row)
    {
        rowsFrom[static_cast<std::size_t>(row)] = split(m_rowDistribution, row, gridRows, myRow, false)[0];
    }
    for (int col = 0; col < gridCols; ++col)
    {
        colsFrom[static_cast<std::size_t>(col)] = split(m_colDistribution, col, gridCols, myCol, false)[0];
    }

    // Counts and displacements by rank.
    const auto processes = static_cast<std::size_t>(m_grid.size());
    std::vector<Index> sendCounts(processes), sendDisplacements(processes);
    std::vector<Index> recvCounts(processes), recvDisplacements(processes);
    for (int row = 0; row < gridRows; ++row)
    {
        for (int col = 0; col < gridCols; ++col)
        {
            const auto rank = static_cast<std::size_t>(m_grid.rankOf(row, col));
            const auto r = static_cast<std::size_t>(row), c = static_cast<std::size_t>(col);
            sendCounts[rank] = static_cast<Index>(rowsTo[r].size() * colsTo[c].size());
            recvCounts[rank] = static_cast<Index>(rowsFrom[r].size() * colsFrom[c].size());
        }
    }
    Index sendTotal = 0, recvTotal = 0;
    for (std::size_t rank = 0; rank < processes; ++rank)
    {
        sendDisplacements[rank] = sendTotal;
        recvDisplacements[rank] = recvTotal;
        sendTotal += sendCounts[rank];
        recvTotal += recvCounts[rank];
    }
    double *sendBuffer = m_work.get();
    std::vector<double> spare;
    double *recvBuffer = &sendBuffer[sendTotal];
    if (sendTotal + recvTotal > m_workSize)
    {
        spare.resize(static_cast<std::size_t>(recvTotal));
        recvBuffer = spare.data();
    }

    // Pack (by destination: its columns, then its rows, in local order).
    for (int row = 0; row < gridRows; ++row)
    {
        for (int col = 0; col < gridCols; ++col)
        {
            const std::vector<Index> &rows = rowsTo[static_cast<std::size_t>(row)];
            const std::vector<Index> &cols = colsTo[static_cast<std::size_t>(col)];
            double *out = &sendBuffer[sendDisplacements[static_cast<std::size_t>(m_grid.rankOf(row, col))]];
            const auto height = static_cast<Index>(rows.size());
            const auto width = static_cast<Index>(cols.size());
#pragma omp parallel for
            for (Index c = 0; c < width; ++c)
            {
                const double *column = &z[cols[static_cast<std::size_t>(c)] * m_ldq];
                double *to = &out[c * height];
                for (Index r = 0; r < height; ++r)
                {
                    to[r] = column[rows[static_cast<std::size_t>(r)]];
                }
            }
        }
    }

    MPI::alltoallv(sendBuffer, sendCounts.data(), sendDisplacements.data(), recvBuffer, recvCounts.data(),
                   recvDisplacements.data(), m_grid.comm());

    // Unpack (by source, in its order).
    for (int row = 0; row < gridRows; ++row)
    {
        for (int col = 0; col < gridCols; ++col)
        {
            const std::vector<Index> &rows = rowsFrom[static_cast<std::size_t>(row)];
            const std::vector<Index> &cols = colsFrom[static_cast<std::size_t>(col)];
            const double *in = &recvBuffer[recvDisplacements[static_cast<std::size_t>(m_grid.rankOf(row, col))]];
            const auto height = static_cast<Index>(rows.size());
            const auto width = static_cast<Index>(cols.size());
#pragma omp parallel for
            for (Index c = 0; c < width; ++c)
            {
                double *column = &z[cols[static_cast<std::size_t>(c)] * m_ldz];
                const double *from = &in[c * height];
                for (Index r = 0; r < height; ++r)
                {
                    column[rows[static_cast<std::size_t>(r)]] = from[r];
                }
            }
        }
    }
}

Index DivideAndConquer::workDoubles(Index n, Index blockSize, Index localRows, Index localCols, Index qDoubles)
{
    return std::max(1 + 6 * n + 2 * localRows * (localCols + std::max(localCols, blockSize)), qDoubles);
}

std::size_t DivideAndConquer::workspaceBytes(const GridPlace &grid, Index n, int threads)
{
    const Index nb = blockSizeFor(n);
    const Index localRows = BlockCyclic(nb, grid.rows).localCount(n, grid.myRow);
    const Index localCols = BlockCyclic(nb, grid.cols).localCount(n, grid.myCol);
    const Index doubles = workDoubles(n, nb, localRows, localCols, QLayout::size(n, grid.rows, grid.cols))  // m_work
                          + localRows                   // m_exchangeColumn
                          + 3 * n                       // m_secularWork
                          + 1 + 6 * nb + 2 * nb * nb    // m_leafWork (dsyevd on a leaf)
                          + 2 * Index{threads} * n      // loewnerFactors: the threads' factors and deltas
                          + 3 * n;                      // TreeReduction::sum's buffers
    const Index indices = 2 + 7 * n + 8 * grid.cols    // m_iwork
                          + 3 * n                       // m_deflation: placed, grouped, order
                          + 2 * Deflation::kTypes * grid.cols  // m_deflation: counts, positions
                          + 2 * n                       // sort(): newPlace, mine
                          + 2 * (localRows + localCols);  // redistribute(): the lists of rows and columns
    const Index ints = 2 * n        // m_deflation: owners, types
                       + n          // m_sortPermutation
                       + 3 + 5 * nb;  // m_leafIwork
    return sizeof(double) * static_cast<std::size_t>(doubles) + sizeof(Index) * static_cast<std::size_t>(indices) +
           sizeof(Lapack::Int) * static_cast<std::size_t>(ints);
}

Index DivideAndConquer::qLeadingDimension(const ProcessGrid &grid, Index n)
{
    return QLayout::leadingDimension(n, grid.rows());
}

Index DivideAndConquer::qColumnCount(const ProcessGrid &grid, Index n)
{
    return QLayout::columnCount(n, grid.cols());
}

void DivideAndConquer::checkIntegerLimits(const ProcessGrid &grid, Index n)
{
    const MPI_Comm comm = grid.comm();
    const Index ldq = qLeadingDimension(grid, n);
    Lapack::toInt(n, "DivideAndConquer: n", comm);
    Lapack::toInt(ldq, "DivideAndConquer: ldq", comm);
    // PBLAS addresses Q's local array, and Q2's and U's (smaller), as
    // a + (i + j * lld) in Lapack::Int.
    Lapack::toInt(ldq * qColumnCount(grid, n), "DivideAndConquer: Q's local array (addressed by PBLAS)", comm);
    // TreeReduction tags its messages with the receiver's rank in the grid
    // (as the reference); MPI guarantees tags up to 32767 only (S13a3).
    int *tagUpperBound = nullptr;
    int found = 0;
    MPI_Comm_get_attr(comm, MPI_TAG_UB, &tagUpperBound, &found);
    if (found != 0 && grid.size() - 1 > *tagUpperBound)
    {
        Log::fail("DivideAndConquer: " + std::to_string(grid.size()) +
                      " processes need message tags up to " + std::to_string(grid.size() - 1) +
                      ", above this MPI's MPI_TAG_UB = " + std::to_string(*tagUpperBound),
                  comm, 1);
    }
}

std::string DivideAndConquer::DeflationStatistics::describe() const
{
    static_assert(kHalfBandwidth == 2, "describe() writes two rank-one updates per merge");
    std::string line = "kept eigenvalues per level of merges (merges x mean size: 1st / 2nd rank-one update, "
                       "work against no deflation):";
    Index size = 0;
    std::array<Index, kHalfBandwidth> kept{};
    double work = 0.0;
    double workUndeflated = 0.0;
    for (std::size_t l = 0; l < levels.size(); ++l)
    {
        const Level &level = levels[l];
        char text[160];
        const double meanSize = level.merges > 0 ? static_cast<double>(level.size) / level.merges : 0.0;
        const double sizes = std::max<double>(static_cast<double>(level.size), 1.0);
        std::snprintf(text, sizeof(text), " %zu: %lld x %.0f: %.1f %% / %.1f %%, %.1f %%;", l + 1,
                      static_cast<long long>(level.merges), meanSize, 100.0 * static_cast<double>(level.kept[0]) / sizes,
                      100.0 * static_cast<double>(level.kept[1]) / sizes,
                      100.0 * level.work / std::max(level.workUndeflated, 1.0));
        line += text;
        size += level.size;
        kept[0] += level.kept[0];
        kept[1] += level.kept[1];
        work += level.work;
        workUndeflated += level.workUndeflated;
    }
    char text[128];
    const double sizes = std::max<double>(static_cast<double>(size), 1.0);
    std::snprintf(text, sizeof(text), " all levels: %.1f %% / %.1f %%, %.1f %%",
                  100.0 * static_cast<double>(kept[0]) / sizes, 100.0 * static_cast<double>(kept[1]) / sizes,
                  100.0 * work / std::max(workUndeflated, 1.0));
    return line + text;
}

Index DivideAndConquer::solve(double *d, double *e, Index lde, double *z)
{
    // The parts' times (m_timings): each lap is the time since the previous one.
    m_timings = PentaSolver::DivideAndConquerTimings{};
    m_timer = Timer(m_timed);
    m_statistics = DeflationStatistics{};

    std::fill(z, z + qSize(), 0.0);
    const Index info = solveBlockCyclic(d, e, lde, z);
    m_timer.lap(m_timings.sort);
    redistribute(z);
    MPI::bcast(d, m_n, 0, m_grid.comm());
    m_timer.lap(m_timings.redistribute);
    m_timer = Timer(false);
    return info;
}

}  // namespace EigenExa
