/**
 * @file Verification.hpp
 * @brief Accuracy measures of a computed eigendecomposition (doc/C++PORT.md, D8).
 *
 * For a symmetric n x n matrix A with computed eigenvalues w and eigenvectors
 * Z (columns), distributed element-cyclically over a TestGrid:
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

#include "TestGrid.hpp"

#include <cstdint>

namespace EigenExa::Testing {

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
double relativeResidual(const TestGrid& grid, std::int64_t n, const double* a, std::int64_t lda,
                        const double* w, const double* z, std::int64_t ldz);

/**
 * @brief Orthogonality error @f$\|Z^T Z - I\|_F / n@f$.
 * @param grid Process grid of the distribution.
 * @param n    Matrix size.
 * @param z    Local part of Z, leading dimension @p ldz.
 * @param ldz  Leading dimension of @p z, at least max(1, local rows).
 * @return The orthogonality error (0 for n = 0).
 */
double orthogonalityError(const TestGrid& grid, std::int64_t n, const double* z, std::int64_t ldz);

}  // namespace EigenExa::Testing
