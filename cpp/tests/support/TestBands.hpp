/**
 * @file TestBands.hpp
 * @brief Pentadiagonal test matrices T with reference eigenvalues
 *        (optimisation.md, 5.1, P4; moved here from test_band_eigensolver in
 *        step S2, for the tests of the eigensolvers for T and of their
 *        kernels).
 *
 * The matrices, for a size n:
 *  - reduced: A of a known spectrum (KnownSpectrumMatrix, every family of
 *    Spectrum::families(), and MinMatrix), and the random test matrix
 *    (TestMatrix, seed 1), reduced to T by PentadiagonalReduction as in
 *    PentaSolver::solve. Reference eigenvalues: those of A (prescribed, or
 *    LAPACK's DSYEVD of A for the random one), i.e. T's up to the rounding
 *    errors of the reduction;
 *  - direct: T generated band by band (random entries from TestMatrix,
 *    seed 2): random; tridiagonal (second subdiagonal 0); split (the
 *    couplings of the D&C's leaves of 64 rows 0); deflating (diagonal 1,
 *    couplings 1e-15); clustered (diagonal -1, 0 or 1, couplings 1e-10);
 *    glued (blocks of 21 rows with diagonal |10 - position| and couplings 1,
 *    glued by 1e-8: the glued Wilkinson-type matrix of the prototype, 6.3);
 *    identity; zero diagonal with couplings 1. Reference eigenvalues: DSYEVD
 *    of the dense T.
 * The reduced matrices need the process grid (the reduction is collective);
 * every process gets the same T.
 */
#pragma once

#include "PentadiagonalKernels.hpp"
#include "ProcessGrid.hpp"

#include "EigenExa/Types.hpp"

#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// Pentadiagonal test matrices with reference eigenvalues (static members only).
class TestBands
{
public:
    /// One T: d[i] = T(i, i), e[i] = T(i, i+1), f[i] = T(i, i+2), n each, zero-padded.
    struct Band
    {
        std::string name;
        Index n = 0;
        std::vector<double> d, e, f;
        std::vector<double> lambda;  ///< The reference eigenvalues, ascending

        /// The kernels' view of T.
        PentadiagonalBand view() const { return {n, d.data(), e.data(), f.data()}; }

        /**
         * The subdiagonals in the layout of DivideAndConquer::solve: 2 lde
         * doubles, e[i] = T(i, i+1) and e[lde + i] = T(i, i+2), zero-padded.
         */
        std::vector<double> subdiagonals(Index lde) const;
    };

    TestBands() = delete;

    /// Block size of the reduction (PentaSolver's default).
    static constexpr Index kReductionBlockSize = 48;

    /// Block size of the back-transformation (PentaSolver's default; enters LocalLayout).
    static constexpr Index kBackTransformBlockSize = 128;

    /// The names of the direct kinds.
    static std::vector<std::string> directKinds();

    /// The direct T of kind @p kind (directKinds()) and size n, with DSYEVD's eigenvalues.
    static Band direct(const std::string &kind, Index n);

    /**
     * @brief T of the symmetric A whose local part @p a (layout of @p grid,
     *        leading dimension @p ld) is overwritten: PentadiagonalReduction,
     *        then the subdiagonals as PentaSolver::solve passes them on.
     *        Collective. The reference eigenvalues are left empty.
     */
    static Band reduce(const ProcessGrid &grid, Index n, std::vector<double> &a, Index ld, const std::string &name);

    /// Every matrix of size n: the reduced ones, then the direct ones. Collective.
    static std::vector<Band> all(const ProcessGrid &grid, Index n);

    /// The dense n x n T, column-major.
    static std::vector<double> dense(const Band &band);

    /// T's eigenvalues by DSYEVD of the dense T, ascending.
    static std::vector<double> eigenvalues(const Band &band);
};

}  // namespace EigenExa::Testing
