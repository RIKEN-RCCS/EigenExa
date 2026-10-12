/**
 * @file BackTransformation.hpp
 * @brief Back-transformation Z := Q Z of the eigenvectors of the
 *        pentadiagonal T to those of A (library-internal; roadmap phase 3).
 *
 * Replaces eigen_common_trbakwy (the reference's C++ in
 * src/trbakwy4/trbakwy4.hpp; the Fortran src/trbakwy4.F only forwards to it).
 *
 * The reduction leaves Q as a product of Householder reflectors in the
 * columns of A: the reflector of global column i (0-based, i >=
 * halfBandwidth) is v_i = a(0 .. i - halfBandwidth, i), distributed like A,
 * and its scalar is derived from beta (the second half of the reduction's e).
 * Applying the reflector of column i to Z means
 * @f[
 *   w := \beta_i Z^T v_i, \qquad Z := Z + v_i w^T .
 * @f]
 * The stage has three parts (doc/C++PORT.md, roadmap phase 3):
 *  1. normalisation: beta_i := 1 / (a(i - halfBandwidth, i) beta_i), or 1
 *     where that product is 0, for the first singleReflectorCount() columns;
 *  2. single reflectors: the first singleReflectorCount() reflectors one by
 *     one (this file, step 3.1);
 *  3. blocks of blockSize reflectors: gathering a block (step 3.2),
 *     applying it (step 3.3).
 *
 * Bit for bit equal to the reference (D18: no contraction in builds with the
 * reference): the BLAS calls have the reference's shapes (ddot on the first
 * localCols mod 8 columns, dgemv / dger on groups of 8 columns, daxpy on the
 * remainder), and every column of Z is computed by one BLAS call, so the
 * result does not depend on the number of threads.
 *
 * Fortran / reference names: n, nvec = n (mode 'A', D1), iblk =
 * halfBandwidth, m = blockSize, nx = singleReflectorCount(), v1 = the
 * reflector, ss1 = the products w, x_COMM_WORLD = colComm, y_COMM_WORLD =
 * rowComm, TRD_COMM_WORLD = comm.
 */
#pragma once

#include "EigenExa/LocalLayout.hpp"
#include "EigenExa/Types.hpp"

#include <vector>

namespace EigenExa
{

class ProcessGrid;

namespace Testing
{
class BackTransformationAccess;  // Test access to the parts (defined in tests/test_back_transformation.cpp).
}

/// Back-transformation of the eigenvectors for one matrix size; owns its workspace.
class BackTransformation
{
private:
    friend class Testing::BackTransformationAccess;

    /// Largest block size (the reference's nsm).
    static constexpr Index kMaxBlockSize = 256;

    /// Columns of Z per dgemv / dger call (the reference's groups of 8).
    static constexpr Index kGroupWidth = 8;

    const ProcessGrid& m_grid;
    LocalLayout m_layout;
    Index m_n = 0;
    Index m_blockSize = 1;
    Index m_halfBandwidth = 0;

    /// One reflector, local rows (the reference's v1).
    std::vector<double> m_reflector;

    /// w = Z^T v for the local columns of Z (the reference's ss1).
    std::vector<double> m_products;

    /// This process's columns of a block of reflectors, packed for the gather.
    std::vector<double> m_packed;

    /// The packed columns of all processes of the grid row (the reference's trbk_buf).
    std::vector<double> m_gathered;

    /**
     * Number of leading columns whose reflectors are applied one by one
     * (the reference's nx): ((n - halfBandwidth) mod blockSize) +
     * halfBandwidth, at most n; the rest comes in whole blocks.
     */
    Index singleReflectorCount() const;

    /**
     * @brief Part 1: beta_i := 1 / (a(i - halfBandwidth, i) beta_i) for
     *        halfBandwidth <= i < count (1 where the product is 0); beta_i := 0
     *        for i < halfBandwidth. Collective over the grid.
     */
    void normalise(const double* a, Index lda, double* beta, Index count) const;

    /**
     * @brief Part 2 for global column @p column: Z := Z + v (scale Z^T v)^T
     *        with the reflector v of that column. Collective over the grid.
     */
    void applySingleReflector(Index column, double scale, const double* a, Index lda, double* z, Index ldz);

    /**
     * Leading dimension of a block of reflectors V for reflectors stored with
     * leading dimension @p lda (the reference's nm: padded against cache
     * thrashing, CachePadding).
     */
    static Index blockLeadingDimension(Index lda);

    /**
     * @brief Part 3, first step: gathers the block of reflectors of global
     *        columns first .. first + blockSize - 1 into every process of
     *        the grid row (the reference's trbakwy_datacast). Collective over
     *        the grid row.
     *
     * Column j of @p v gets the local rows of a(:, first + j) whose global
     * row is below first + blockSize - halfBandwidth (as many as the longest
     * reflector of the block has); of these, the rows with global row
     * >= first + j are set to 0. Rows of @p v below that are not touched.
     *
     * @param first Global column of the block's first reflector.
     * @param a     The reflectors (local part of A).
     * @param lda   Leading dimension of @p a.
     * @param v     Output: the block, blockSize columns.
     * @param ldv   Leading dimension of @p v, at least the local rows.
     */
    void gatherBlock(Index first, const double* a, Index lda, double* v, Index ldv);

public:
    /**
     * @brief Prepares the back-transformation for n x n matrices on @p grid.
     * @param grid          Process grid; must outlive this object.
     * @param n             Matrix size, n >= 1.
     * @param blockSize     Reflectors per block (m_backward); clamped to
     *                      [1, 256] as in the reference.
     * @param halfBandwidth Half-bandwidth of T (2 for the pentadiagonal T).
     */
    BackTransformation(const ProcessGrid& grid, Index n, Index blockSize, Index halfBandwidth);

    /**
     * @brief Z := Q Z. Collective over the grid.
     *
     * Step 3.1: only matrices whose reflectors are all single
     * (n < blockSize + 2 for halfBandwidth 2); larger ones fail (Log::fail)
     * until the blocks are ported.
     *
     * @param a    The reflectors, as the reduction left them in A (local part).
     * @param lda  Leading dimension of @p a.
     * @param beta The second half of the reduction's e (n elements, on every
     *             process); normalised in place (part 1), as in the reference.
     * @param z    In: local part of the eigenvectors of T. Out: those of A.
     * @param ldz  Leading dimension of @p z.
     */
    void apply(const double* a, Index lda, double* beta, double* z, Index ldz);
};

}  // namespace EigenExa
