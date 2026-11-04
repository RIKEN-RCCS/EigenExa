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
 * block size 1, which describe exactly EigenExa's element-cyclic layout:
 * O(n^3), and slow (step 6.4: more than 2.5 hours for n = 33000 on 2
 * processes, against 25 minutes for the solve). For large n, sampled
 * estimates of both cost O(k n^2): with k random vectors x, standard normal
 * entries, E ||M x||^2 = ||M||_F^2 for any matrix M, so
 * @f[
 *   \frac{\big(\tfrac1k \sum_x \| (A Z - Z \,\mathrm{diag}(w))\, x \|^2\big)^{1/2}}{\| A \|_F}
 *   \quad\text{and}\quad
 *   \frac{\big(\tfrac1k \sum_x \| Z^T Z x - x \|^2\big)^{1/2}}{n}
 * @f]
 * estimate the residual and the orthogonality error (the squares without
 * bias, relative standard deviation at most (2 / k)^{1/2}); any error in Z
 * shows with probability 1. The products are local loops and one
 * MPI_Allreduce each, no ScaLAPACK.
 * Collective over the grid's communicator; the results are returned on all
 * processes.
 */
#pragma once

#include "Lapack.hpp"
#include "ProcessGrid.hpp"

#include "EigenExa/Types.hpp"

#include <cstdint>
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
        CyclicDescriptor(const ProcessGrid &grid, Index n, Index ld);

        /// The descriptor array, as passed to ScaLAPACK.
        const Lapack::Int *data() const { return m_desc; }
    };

    /// Frobenius norm of a distributed n x n matrix.
    static double frobeniusNorm(Index n, const double *a, const CyclicDescriptor &desc);

    /**
     * @p samples vectors of n standard normal numbers (one after the other),
     * the same on every process: entry j of vector s depends only on
     * @p seed, s and j (Box-Muller from TestMatrix::splitMix64).
     */
    static std::vector<double> randomVectors(Index n, Index samples, std::uint64_t seed);

    /**
     * @brief Y := M X (or M^T X if @p transposed) for the element-cyclic
     *        n x n matrix M (local part @p m, leading dimension @p ld) and
     *        @p samples vectors X of length n, the same on every process;
     *        Y likewise, on every process. Collective.
     */
    static std::vector<double> multiply(const ProcessGrid &grid, Index n, const double *m, Index ld, bool transposed,
                                        const std::vector<double> &x, Index samples);

    /// (sum of squares of @p v / @p samples)^{1/2}: the estimate of ||M||_F from M X.
    static double sampledNorm(const std::vector<double> &v, Index samples);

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
    static double relativeResidual(const ProcessGrid &grid, Index n, const double *a, Index lda,
                                   const double *w, const double *z, Index ldz);

    /**
     * @brief Orthogonality error @f$\|Z^T Z - I\|_F / n@f$.
     * @param grid Process grid of the distribution.
     * @param n    Matrix size.
     * @param z    Local part of Z, leading dimension @p ldz.
     * @param ldz  Leading dimension of @p z, at least max(1, local rows).
     * @return The orthogonality error (0 for n = 0).
     */
    static double orthogonalityError(const ProcessGrid &grid, Index n, const double *z, Index ldz);

    /**
     * @brief Estimate of relativeResidual() from @p samples random vectors
     *        (see the file comment), O(samples n^2).
     * @param seed Seed of the random vectors.
     * Other parameters as relativeResidual().
     */
    static double sampledResidual(const ProcessGrid &grid, Index n, const double *a, Index lda, const double *w,
                                  const double *z, Index ldz, Index samples, std::uint64_t seed = 1);

    /**
     * @brief Estimate of orthogonalityError() from @p samples random vectors
     *        (see the file comment), O(samples n^2).
     * @param seed Seed of the random vectors.
     * Other parameters as orthogonalityError().
     */
    static double sampledOrthogonalityError(const ProcessGrid &grid, Index n, const double *z, Index ldz,
                                            Index samples, std::uint64_t seed = 2);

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
    static Lapack::Int serialEigensystem(Index n, std::vector<double> a, std::vector<double> &w,
                                         std::vector<double> *z);
};

}  // namespace EigenExa::Testing
