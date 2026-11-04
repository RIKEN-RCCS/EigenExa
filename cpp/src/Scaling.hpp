/**
 * @file Scaling.hpp
 * @brief Scaling of the matrix into a safe range before the solve, and of the
 *        eigenvalues back afterwards (library-internal; roadmap phase 2).
 *
 * Replaces eigen_scaling (src/eigen_scaling.F) and the unscaling at the end
 * of eigen_sx (src/eigen_sx.F, DSCAL of w by 1 / SIGMA).
 *
 * If the largest absolute element of A, max |a_ij|, lies outside the range
 * [lower, upper] that the solver handles, A is multiplied by the power of two
 * @f$ 2^k @f$ that brings max |a_ij| into [1, 2), and the eigenvalues of the
 * scaled matrix are multiplied by @f$ 2^{-k} @f$ afterwards. Multiplying by a
 * power of two changes no significant bit (as long as the result is a normal
 * number), so neither step rounds. A zero matrix is not scaled. The bounds
 * (doc/C++PORT.md, D15):
 * @f[
 *   \mathrm{lower} = 2^{-200} \approx 6.2 \cdot 10^{-61}, \qquad
 *   \mathrm{upper} = \min\left(\sqrt{p / s},\ s^{-1/4}\right) \approx 8.2 \cdot 10^{76}
 * @f]
 * (s = 2^-1022, the safe minimum, and p = 2^-52, the precision, of LAPACK's
 * DLAMCH). The upper bound is the reference's; its lower bound,
 * sqrt(s / p) ~ 1.5e-146, was replaced: the reduction fails (NaN) already for
 * max |a_ij| below about s^(1/4) ~ 1.2e-77. The reference also scaled by
 * bound / max |a_ij|, which rounds every element. For every matrix with max
 * |a_ij| in [lower, upper] nothing changes, so the results are bit for bit
 * those of the reference.
 *
 * As in the reference, only the upper triangle including the diagonal
 * (global row <= global column) is examined and scaled: it is the part the
 * reduction reads. The lower triangle is left as it is.
 */
#pragma once

#include "EigenExa/Types.hpp"

namespace EigenExa
{

class ProcessGrid;

/// Scaling into a safe range (stateless: static members only).
class Scaling
{
protected:
    /// Smallest max |a_ij| that is not scaled: 2^-200 (instead of the reference's RMIN, D15).
    static constexpr double kLowerBound = 0x1p-200;

    /**
     * Largest max |a_ij| that is not scaled: min(sqrt(precision / safe
     * minimum), safe minimum^(-1/4)) (the reference's RMAX).
     */
    static double upperBound();

    /**
     * @brief Number of local rows with global row <= @p globalCol: the local
     *        part of column @p globalCol in the upper triangle.
     */
    static Index upperRows(const ProcessGrid &grid, Index globalCol);

public:
    Scaling() = delete;

    /**
     * @brief Scales A into the safe range: A := 2^k A. Collective over the grid.
     *
     * Fails (Log::fail) if the upper triangle contains a NaN or an infinite
     * element.
     *
     * @param grid Process grid of the distribution (element-cyclic).
     * @param n    Matrix size, n >= 1.
     * @param a    Local part of A; its upper triangle is scaled in place.
     * @param lda  Leading dimension of @p a.
     * @return The exponent k of the factor 2^k applied (0 if A was not scaled).
     */
    static int scaleMatrix(const ProcessGrid &grid, Index n, double *a, Index lda);

    /**
     * @brief Turns the eigenvalues of the scaled matrix into those of A:
     *        w := 2^-k w (exact unless the result underflows). Nothing is
     *        done for k = 0.
     * @param exponent The exponent k returned by scaleMatrix().
     * @param n        Number of eigenvalues.
     * @param w        The eigenvalues (on every process).
     */
    static void unscaleEigenvalues(int exponent, Index n, double *w);
};

}  // namespace EigenExa
