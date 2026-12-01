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
 *
 * Both are averages over all n vectors: one bad eigenvector, or one pair of
 * vectors that are not orthogonal, changes them by only about 1/sqrt(n) to
 * 1/n of its own size. Errors in clusters of eigenvalues are of this kind.
 * So there are also the worst cases (optimisation.md, 5.1, P1):
 * @f[
 *   \mathrm{worst\ residual} = \max_j \frac{\| A z_j - w_j z_j \|_2}{\| A \|_F},
 *   \qquad
 *   \mathrm{worst\ pair} = \max_{i,j} \big| (Z^T Z - I)_{ij} \big|,
 * @f]
 * computed from the same products, O(n^3). The worst pair includes the
 * diagonal, i.e. the normalisation of each vector. For large n, sampled
 * versions take the maximum over k columns of Z chosen at random (all of
 * them for k >= n): A z_j and Z^T z_j for those columns, O(k n^2). They see
 * a single bad vector only if it is among the k (or, for the worst pair, if
 * its partner is), so they are lower bounds of the true worst cases.
 *
 * Two plain checks complete the set: whether the eigenvalues are in
 * ascending order, and their largest error against known eigenvalues,
 * max_i |w_i - lambda_i| / max_i |lambda_i| (D8).
 *
 * NaN in A, Z or w gives NaN in every measure that sees it (never a small
 * number).
 *
 * The distributed measures are collective over the grid's communicator; the
 * results are returned on all processes.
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

    /**
     * @brief This process's part of R := A Z - Z diag(w), leading dimension
     *        @p ldr (set here: max(1, local rows)). Collective (PDGEMM).
     */
    static std::vector<double> residualMatrix(const ProcessGrid &grid, Index n, const double *a, Index lda,
                                              const double *w, const double *z, Index ldz, Index &ldr);

    /**
     * @brief This process's part of G := Z^T Z - I, leading dimension @p ldg
     *        (set here: max(1, local rows)). Collective (PDGEMM).
     */
    static std::vector<double> gramMatrix(const ProcessGrid &grid, Index n, const double *z, Index ldz, Index &ldg);

    /// ||A||_F from the local parts: sums of squares, one MPI_Allreduce. Collective.
    static double frobeniusNormOfLocal(const ProcessGrid &grid, Index n, const double *a, Index lda);

    /**
     * @brief The largest of the values @p local of all processes; NaN if any
     *        of them is NaN (MPI_MAX alone leaves the NaN case to the MPI
     *        library). Collective.
     */
    static double maximumOverProcesses(double local, MPI_Comm comm);

    /// The larger of @p worst and @p value, NaN once either is NaN.
    static double maxWithNaN(double worst, double value);

    /**
     * @brief min(count, n) distinct column indices in [0, n), ascending, the
     *        same on every process: all of them if count >= n, otherwise a
     *        random choice determined by @p seed (Fisher-Yates with
     *        TestMatrix::splitMix64).
     */
    static std::vector<Index> chooseColumns(Index n, Index count, std::uint64_t seed);

    /**
     * @brief The columns @p columns of the element-cyclic Z, one after the
     *        other (n doubles each), on every process. Collective.
     */
    static std::vector<double> gatherColumns(const ProcessGrid &grid, Index n, const double *z, Index ldz,
                                             const std::vector<Index> &columns);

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
    /**
     * @brief Worst residual @f$\max_j \|A z_j - w_j z_j\|_2 / \|A\|_F@f$.
     * Parameters as relativeResidual(). O(n^3), PDGEMM.
     * @return The worst residual (0 for n = 0; not divided for A = 0).
     */
    static double worstResidual(const ProcessGrid &grid, Index n, const double *a, Index lda, const double *w,
                                const double *z, Index ldz);

    /**
     * @brief Worst pair @f$\max_{i,j} |(Z^T Z - I)_{ij}|@f$, the diagonal included.
     * Parameters as orthogonalityError(). O(n^3), PDGEMM.
     * @return The worst pair (0 for n = 0).
     */
    static double worstPair(const ProcessGrid &grid, Index n, const double *z, Index ldz);

    /**
     * @brief worstResidual() over @p count columns of Z chosen at random
     *        (chooseColumns; all of them for count >= n), O(count n^2).
     * @param seed Seed of the choice.
     * Other parameters as relativeResidual().
     */
    static double sampledWorstResidual(const ProcessGrid &grid, Index n, const double *a, Index lda,
                                       const double *w, const double *z, Index ldz, Index count,
                                       std::uint64_t seed = 3);

    /**
     * @brief worstPair() over the rows and columns of Z^T Z - I that belong to
     *        @p count columns of Z chosen at random (all pairs (i, j) with j
     *        among them), O(count n^2).
     * @param seed Seed of the choice.
     * Other parameters as orthogonalityError().
     */
    static double sampledWorstPair(const ProcessGrid &grid, Index n, const double *z, Index ldz, Index count,
                                   std::uint64_t seed = 4);

    /**
     * @brief Whether w_0 <= w_1 <= ... <= w_{n-1}; false if any of them is NaN.
     * @param w The n eigenvalues (on this process; no communication).
     */
    static bool ascending(const double *w, Index n);

    /**
     * @brief Largest error against known eigenvalues,
     *        @f$\max_i |w_i - \lambda_i| / \max_i |\lambda_i|@f$ (D8): both in
     *        the same order, not sorted here. Not divided if all
     *        lambda_i are 0; NaN if any w_i or lambda_i is NaN.
     * @param w      The n computed eigenvalues.
     * @param lambda The n known eigenvalues.
     */
    static double eigenvalueError(const double *w, const double *lambda, Index n);

    static Lapack::Int serialEigensystem(Index n, std::vector<double> a, std::vector<double> &w,
                                         std::vector<double> *z);
};

}  // namespace EigenExa::Testing
