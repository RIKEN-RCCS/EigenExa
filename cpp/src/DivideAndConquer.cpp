/**
 * @file DivideAndConquer.cpp
 * @brief Divide-and-conquer for the pentadiagonal T (see DivideAndConquer.hpp).
 */
#include "DivideAndConquer.hpp"

#include "Math.hpp"
#include "ProcessGrid.hpp"

#include <algorithm>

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
}

}  // namespace EigenExa
