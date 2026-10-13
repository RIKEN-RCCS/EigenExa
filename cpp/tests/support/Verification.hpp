/**
 * @file Verification.hpp
 * @brief Accuracy measures of a computed eigendecomposition (doc/C++PORT.md, D8).
 *
 * For a symmetric n x n matrix A with computed eigenvalues w and eigenvectors
 * Z (columns), distributed element-cyclically over a ProcessGrid:
 * @f[
 *   \mathrm{residual} = \frac{\| A Z - Z \,\mathrm{diag}(w) \|_F}{\| A \|_F},
 *   \qquad
 *   \mathrm{orthogonality} = \frac{\| Z^T Z - I \|_F}{n}.
 * @f]
 * Both are computed with ScaLAPACK (PDGEMM, PDLANGE) on descriptors with
 * block size 1, which describe exactly EigenExa's element-cyclic layout.
 * Collective over the grid's communicator; the results are returned on all
 * processes.
 */
#pragma once

#include "Lapack.hpp"
#include "ProcessGrid.hpp"

#include "EigenExa/Types.hpp"

#include <vector>

namespace EigenExa::Testing
{

/// Accuracy measures of an eigendecomposition (stateless: static members only).
class Verification
{
private:
    /// ScaLAPACK descriptor of an n x n matrix in the element-cyclic layout (block size 1).
    class CyclicDescriptor
    {
    private:
        Lapack::Int m_desc[Lapack::kDescriptorLength];

    public:
        /// Describes an n x n matrix on @p grid with local leading dimension @p ld.
        CyclicDescriptor(const ProcessGrid& grid, Index n, Index ld);

        /// The descriptor array, as passed to ScaLAPACK.
        const Lapack::Int* data() const { return m_desc; }
    };

    /// Frobenius norm of a distributed n x n matrix.
    static double frobeniusNorm(Index n, const double* a, const CyclicDescriptor& desc);

public:
    Verification() = delete;

    /**
     * @brief Relative residual @f$\|AZ - Z\,\mathrm{diag}(w)\|_F / \|A\|_F@f$.
     * @param grid Process grid of the distribution.
     * @param n    Matrix size.
     * @param a    Local part of A, leading dimension @p lda.
     * @param lda  Leading dimension of @p a, at least max(1, local rows).
     * @param w    All n eigenvalues (on every process), in the order of Z's columns.
     * @param z    Local part of Z, leading dimension @p ldz.
     * @param ldz  Leading dimension of @p z, at least max(1, local rows).
     * @return The relative residual (0 for n = 0 or A = 0).
     */
    static double relativeResidual(const ProcessGrid& grid, Index n, const double* a, Index lda,
                                   const double* w, const double* z, Index ldz);

    /**
     * @brief Orthogonality error @f$\|Z^T Z - I\|_F / n@f$.
     * @param grid Process grid of the distribution.
     * @param n    Matrix size.
     * @param z    Local part of Z, leading dimension @p ldz.
     * @param ldz  Leading dimension of @p z, at least max(1, local rows).
     * @return The orthogonality error (0 for n = 0).
     */
    static double orthogonalityError(const ProcessGrid& grid, Index n, const double* z, Index ldz);

    /**
     * @brief Serial reference: all eigenvalues (ascending) and, if @p z is
     *        not null, the eigenvectors of a full symmetric matrix, with
     *        LAPACK DSYEVD (lower triangle).
     * @param n Matrix size.
     * @param a The matrix, column-major, leading dimension n (a copy is used).
     * @param w Output: the n eigenvalues.
     * @param z Output if not null: the eigenvectors, column-major, n x n.
     * @return DSYEVD's info: 0 on success.
     */
    static Lapack::Int serialEigensystem(Index n, std::vector<double> a, std::vector<double>& w,
                                         std::vector<double>* z);
};

}  // namespace EigenExa::Testing
