/**
 * @file DivideAndConquer.hpp
 * @brief Eigenvalues and eigenvectors of the pentadiagonal T by divide and
 *        conquer, T = Z_T diag(w) Z_T^T (library-internal; roadmap phase 5).
 *
 * Replaces eigen_dcx (src/dcx.F) and the routines it calls (my_pdsxedc,
 * my_pdlaed0 .. my_pdlaed3, my_pdlaedz, my_pdlasrt, lapack_eigen2,
 * dc_redist1, dc_redist2); doc/C++PORT.md, phase 5, describes the
 * algorithm. During the stage the eigenvectors live in Q, a 2D
 * block-cyclic matrix (block size min(64, n)) on the solver's process grid,
 * stored in the memory of Z; at the end they are redistributed to the
 * element-cyclic Z (D25, D28).
 *
 * Built step by step: so far (step 5.1) the layout of Q, its ScaLAPACK
 * descriptor and the workspace, with the reference's sizes.
 *
 * OpenMP: as PentadiagonalReduction (D24): every member is called from one
 * thread, outside parallel regions; the members that compute in parallel
 * open their own regions.
 *
 * Fortran / reference names: eigen_NB = kLeafSize, HBW = kHalfBandwidth,
 * nb = m_blockSize, np, nq = m_localRows, m_localCols, lddz = m_ldq,
 * lddw = m_qColumns, descz = m_descQ, work, iwork = m_work, m_iwork.
 */
#pragma once

#include "BlockCyclic.hpp"
#include "EigenExa/Types.hpp"
#include "Lapack.hpp"

#include <vector>

namespace EigenExa
{

class ProcessGrid;

/// Divide-and-conquer for one matrix size; owns its workspace.
class DivideAndConquer
{
protected:
    /// Half-bandwidth of T (the reference's HBW).
    static constexpr Index kHalfBandwidth = 2;

    /// Block size of Q and size of the leaves (the reference's eigen_NB).
    static constexpr Index kLeafSize = 64;

    const ProcessGrid& m_grid;
    Index m_n = 0;

    /// Leading dimension of Z (element-cyclic, the caller's).
    Index m_ldz = 1;

    /// Block size of Q: min(kLeafSize, n) (the reference's nb).
    Index m_blockSize = 1;

    /// The distribution of Q's rows over the grid rows and of its columns over the grid columns.
    BlockCyclic m_rowDistribution;
    BlockCyclic m_colDistribution;

    /// Q's local rows and columns on this process (the reference's np, nq).
    Index m_localRows = 0;
    Index m_localCols = 0;

    /**
     * Leading dimension of Q: ceil(n / rows) rounded up to a multiple of
     * the block size, the same on every process (the reference's lddz).
     */
    Index m_ldq = 1;

    /// Columns of Q's storage: ceil(n / cols) rounded up to a multiple of the block size (the reference's lddw).
    Index m_qColumns = 1;

    /// ScaLAPACK descriptor of Q (on the grid's BLACS context).
    Lapack::Int m_descQ[Lapack::kDescriptorLength] = {};

    /**
     * Workspace, with the reference's sizes (eigen_dcx):
     * max(1 + 6 n + 2 np (nq + max(nq, nb)), lddz lddw, ldz ceil(n / cols))
     * doubles and 2 + 7 n + 8 cols integers.
     */
    std::vector<double> m_work;
    std::vector<Index> m_iwork;

public:
    /**
     * @brief Prepares the divide-and-conquer for n x n matrices on @p grid.
     * @param grid  Process grid; must outlive this object.
     * @param n     Matrix size, n >= 1.
     * @param ldz   Leading dimension of the element-cyclic Z (LocalLayout::ld()).
     */
    DivideAndConquer(const ProcessGrid& grid, Index n, Index ldz);

    DivideAndConquer(const DivideAndConquer&) = delete;
    DivideAndConquer& operator=(const DivideAndConquer&) = delete;

    /// Doubles of Z's memory that Q occupies during the stage: m_ldq m_qColumns (at most ld() colCapacity()).
    Index qSize() const { return m_ldq * m_qColumns; }
};

}  // namespace EigenExa
