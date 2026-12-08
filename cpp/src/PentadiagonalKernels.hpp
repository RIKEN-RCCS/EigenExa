/**
 * @file PentadiagonalKernels.hpp
 * @brief The kernels of route P on the pentadiagonal T: Gaussian elimination
 *        of T - x I (the eigenvalue count and the factors), solves with the
 *        factors, and T z (library-internal; optimisation.md, 6.4, L4,
 *        step S2).
 *
 * Every kernel is a template over the number type Real, double,
 * DoubleDouble (L3) or QuadDouble (L14): the same code computes in double
 * precision (bisection, starting vectors), in double-double (the Rayleigh
 * quotient iteration) and in quad-double (the 212-bit path, step S8).
 * These are the plain kernels of L4, one shift at a time, written for
 * clarity. A batched version (several shifts at once) must give the same
 * bits; so far there is one, countBatch (step S12b), tested against count.
 *
 * The elimination (Martin and Wilkinson's arrangement, as in their band
 * routines; Murata's bisection uses it close to an eigenvalue, see
 * optimisation.md, 6.1.7, [I1]). The rows of T - x I are brought in one by
 * one. Row r is eliminated against the pivotal rows r-2 and r-1, and before
 * each elimination it is exchanged with the pivotal row if its entry in the
 * pivot column is larger in magnitude. So every multiplier is at most 1 in
 * magnitude (partial pivoting), and only rows 0 .. r are involved when row r
 * is done, which gives the leading principal minors:
 *     det_r = (-1)^(exchanges so far) * (product of the pivots of rows 0 .. r),
 *     det_r / det_{r-1} = (-1)^(exchanges of row r)
 *                         * (pivots of rows r-2, r-1, r after row r)
 *                         / (pivots of rows r-2, r-1 before row r).
 * By Sturm's theorem, the number of eigenvalues of T below x is the number
 * of sign changes in det_0 = 1, det_1, ..., det_n, i.e. the number of r with
 * det_r / det_{r-1} < 0; only signs are needed, never the minors themselves.
 * Exchanges widen the upper band: a pivotal row holds the columns r .. r+4.
 * A pivot that is exactly zero (x an eigenvalue of a leading principal
 * submatrix) is replaced by pivmin > 0, the convention of LAPACK's
 * bisection; then the factors are never singular, and inverse iteration
 * with x at an exact eigenvalue still works (as LAPACK's dstein).
 *
 * Accuracy: Gaussian elimination with partial pivoting of a band matrix is
 * backward stable, with a growth of the entries bounded by a constant that
 * depends on the bandwidth only; so the computed count is the exact count of
 * a matrix within a few eps ||T|| of T - x I (the count is right at every x
 * farther than that from all eigenvalues), and a solve has a backward error
 * of a few units of the precision. The tests measure both
 * (tests/test_pentadiagonal_kernels.cpp).
 *
 * Cost per row: count about 30 flops and 2 divisions, factorise the same
 * plus storing 7 numbers, solve about 14 flops and 1 division, apply 9
 * flops. Workspace of a factorisation: 7 Real and 2 bytes per row
 * (PentadiagonalFactors).
 */
#pragma once

#include "DoubleDouble.hpp"
#include "QuadDouble.hpp"

#include "EigenExa/Types.hpp"

#include <cmath>
#include <cstdint>
#include <vector>

namespace EigenExa
{

/**
 * @brief The symmetric pentadiagonal T as three arrays (a view; the arrays
 *        are not owned): d[i] = T(i, i), e[i] = T(i, i+1), f[i] = T(i, i+2).
 *
 * The arrays have n elements each and are zero-padded: e[n-1] = 0 and
 * f[n-2] = f[n-1] = 0 (the kernels read them as the entries of row r beyond
 * the matrix, which must be zero). This is the layout of the subdiagonals
 * that PentaSolver hands to its eigensolver (e and e + lde).
 */
struct PentadiagonalBand
{
    Index n = 0;
    const double *d = nullptr;
    const double *e = nullptr;
    const double *f = nullptr;
};

/// The factors of T - x I from PentadiagonalKernels::factorise, for solves.
template <class Real>
struct PentadiagonalFactors
{
    Index n = 0;
    std::vector<Real> upper;               ///< 5 per row: pivotal row r, columns r .. r+4
    std::vector<Real> multiplier;          ///< 2 per row: of row r against the pivotal rows r-2, r-1
    std::vector<std::uint8_t> exchanged;   ///< 2 per row: whether row r was exchanged with them first
};

/// The kernels on the pentadiagonal T (stateless: static members only).
class PentadiagonalKernels
{
private:
    /// (T z)_r: row r of T times z, in the order d, then the entries left, then right of the diagonal.
    template <class Real>
    static Real rowTimes(const PentadiagonalBand &band, const Real *z, Index r)
    {
        const Index n = band.n;
        Real value = Real(band.d[r]) * z[r];
        if (r >= 1)
        {
            value = value + Real(band.e[r - 1]) * z[r - 1];
        }
        if (r >= 2)
        {
            value = value + Real(band.f[r - 2]) * z[r - 2];
        }
        if (r + 1 < n)
        {
            value = value + Real(band.e[r]) * z[r + 1];
        }
        if (r + 2 < n)
        {
            value = value + Real(band.f[r]) * z[r + 2];
        }
        return value;
    }

public:
    PentadiagonalKernels() = delete;

    /// |x| for the number types.
    static double magnitude(double x) { return std::abs(x); }
    static DoubleDouble magnitude(const DoubleDouble &x) { return DoubleDouble::abs(x); }
    static QuadDouble magnitude(const QuadDouble &x) { return QuadDouble::abs(x); }

    /**
     * @brief Gaussian elimination of T - x I (see the file comment).
     * @param band    T.
     * @param x       The shift.
     * @param pivmin  Replaces a pivot that is exactly zero; > 0. It perturbs
     *                T - x I by up to pivmin. For a count, any tiny value
     *                will do. For factors that are used in solves, take about
     *                the unit roundoff of Real times ||T|| (u ||T||, u = 2^-53
     *                or 2^-106): larger, and the solve's backward error is
     *                pivmin / ||T|| (eps ||T|| in a double-double solve gave
     *                a backward error of eps, step S2); for T = 0 it must not
     *                underflow.
     * @param factors If not null: the factors, for solve() (resized here).
     * @return The number of eigenvalues of T below x (exactly: of the
     *         matrix the elimination effectively factorised).
     */
    template <class Real>
    static Index eliminate(const PentadiagonalBand &band, const Real &x, const Real &pivmin,
                           PentadiagonalFactors<Real> *factors)
    {
        const Index n = band.n;
        const Real zero(0.0);
        if (factors != nullptr)
        {
            factors->n = n;
            factors->upper.assign(static_cast<std::size_t>(5 * n), zero);
            factors->multiplier.assign(static_cast<std::size_t>(2 * n), zero);
            factors->exchanged.assign(static_cast<std::size_t>(2 * n), 0);
        }
        // The pivotal rows r-2, r-1 and r, at index (row mod 3); zero before row 0.
        Real pivotal[3][5];
        for (auto &pivotalRow : pivotal)
        {
            for (Real &value : pivotalRow)
            {
                value = zero;
            }
        }
        Index below = 0;
        for (Index r = 0; r < n; ++r)
        {
            // Row r of T - x I, columns r-2 .. r+4 (the last two are fill-in).
            Real row[7] = {Real(r >= 2 ? band.f[r - 2] : 0.0), Real(r >= 1 ? band.e[r - 1] : 0.0),
                           Real(band.d[r]) - x, Real(band.e[r]), Real(band.f[r]), zero, zero};
            Real *rowMinus2 = pivotal[(r + 1) % 3];
            Real *rowMinus1 = pivotal[(r + 2) % 3];
            // Whether det_r / det_{r-1} < 0; first the signs of the old pivots.
            bool negativeRatio = (rowMinus1[0] < zero) != (rowMinus2[0] < zero);

            // Eliminate the entry in column r-2 (row[0]) against pivotal row
            // r-2, then the one in column r-1 (row[1]) against pivotal row r-1.
            for (int k = 0; k < 2; ++k)
            {
                if (r < 2 - k)
                {
                    continue;
                }
                Real *pivot = k == 0 ? rowMinus2 : rowMinus1;
                const bool exchange = magnitude(row[k]) > magnitude(pivot[0]);
                for (int c = 0; c < 5; ++c)
                {
                    const Real larger = exchange ? row[k + c] : pivot[c];
                    row[k + c] = exchange ? pivot[c] : row[k + c];
                    pivot[c] = larger;
                }
                negativeRatio = negativeRatio != exchange;
                Real m = zero;
                if (!(pivot[0] == zero))  // else row[k] is zero too: nothing to eliminate
                {
                    m = row[k] / pivot[0];
                    for (int c = 1; c < 5; ++c)
                    {
                        row[k + c] = row[k + c] - m * pivot[c];
                    }
                }
                if (factors != nullptr)
                {
                    factors->exchanged[static_cast<std::size_t>(2 * r + k)] = exchange ? 1 : 0;
                    factors->multiplier[static_cast<std::size_t>(2 * r + k)] = m;
                }
            }
            if (row[2] == zero)
            {
                row[2] = pivmin;
            }
            negativeRatio = (negativeRatio != ((rowMinus1[0] < zero) != (rowMinus2[0] < zero))) != (row[2] < zero);
            below += negativeRatio ? 1 : 0;

            if (factors != nullptr && r >= 2)  // pivotal row r-2 is final now
            {
                for (int c = 0; c < 5; ++c)
                {
                    factors->upper[static_cast<std::size_t>(5 * (r - 2) + c)] = rowMinus2[c];
                }
            }
            Real *current = pivotal[r % 3];
            for (int c = 0; c < 5; ++c)
            {
                current[c] = row[2 + c];
            }
        }
        if (factors != nullptr)  // the last two pivotal rows
        {
            for (Index r = n >= 2 ? n - 2 : 0; r < n; ++r)
            {
                for (int c = 0; c < 5; ++c)
                {
                    factors->upper[static_cast<std::size_t>(5 * r + c)] = pivotal[r % 3][c];
                }
            }
        }
        return below;
    }

    /// The number of eigenvalues of T below @p x (eliminate without factors).
    template <class Real>
    static Index count(const PentadiagonalBand &band, const Real &x, const Real &pivmin)
    {
        return eliminate<Real>(band, x, pivmin, nullptr);
    }

    /**
     * @brief The counts at W shifts at once (L4, step S12b):
     *        below[s] = count(band, x[s], pivmin) for s = 0 .. W-1, the same
     *        operations on the same numbers for every shift, so the same
     *        counts.
     *
     * The shifts are interleaved: the rows are brought in one by one as in
     * eliminate(), and each step of a row (setting it up, the two
     * eliminations, the sign of the ratio) is a loop over the W shifts. The
     * W eliminations are independent chains of divisions and products, which
     * the processor overlaps (and a compiler may vectorise the loops over
     * the shifts). The branches of eliminate() that depend on the numbers
     * are selects here, so every shift takes the same path:
     *  - the exchange with the pivotal row takes the larger entry either
     *    way;
     *  - where the pivot is zero, eliminate() skips the elimination; here
     *    the multiplier is not divided and the eliminated entries are not
     *    taken (the row keeps its entries, as there);
     *  - a pivot that is exactly zero is replaced by pivmin.
     * Every entry is formed by the same expression as in eliminate(), so a
     * contraction to FMA (D18) is the same in both.
     */
    template <class Real, int W>
    static void countBatch(const PentadiagonalBand &band, const Real *x, const Real &pivmin, Index *below)
    {
        const Index n = band.n;
        const Real zero(0.0);
        // The pivotal rows r-2, r-1 and r, at index (row mod 3); entry c for shift s at [c][s]; zero before row 0.
        Real pivotal[3][5][W];
        for (auto &pivotalRow : pivotal)
        {
            for (auto &entry : pivotalRow)
            {
                for (Real &value : entry)
                {
                    value = zero;
                }
            }
        }
        Index counts[W] = {};
        for (Index r = 0; r < n; ++r)
        {
            Real (*rowMinus2)[W] = pivotal[(r + 1) % 3];
            Real (*rowMinus1)[W] = pivotal[(r + 2) % 3];
            // Row r of T - x_s I, columns r-2 .. r+4 (the last two are fill-in), and whether det_r / det_{r-1} < 0,
            // first the old pivots' signs. As an int, 1 or 0, changed by ^= static_cast<int>(...): GCC 13 does not
            // vectorise the loops with a bool, nor with ^= (exchange ? 1 : 0) (benchmark_count shows it).
            const Real left2(r >= 2 ? band.f[r - 2] : 0.0);
            const Real left1(r >= 1 ? band.e[r - 1] : 0.0);
            const Real diagonal(band.d[r]);
            const Real right1(band.e[r]);
            const Real right2(band.f[r]);
            Real row[7][W];
            int negativeRatio[W];
            for (int s = 0; s < W; ++s)
            {
                row[0][s] = left2;
                row[1][s] = left1;
                row[2][s] = diagonal - x[s];
                row[3][s] = right1;
                row[4][s] = right2;
                row[5][s] = zero;
                row[6][s] = zero;
                negativeRatio[s] = (rowMinus1[0][s] < zero) != (rowMinus2[0][s] < zero);
            }

            // Eliminate the entry in column r-2 (row[0]) against pivotal row r-2, then the one in column r-1
            // (row[1]) against pivotal row r-1.
            for (int k = 0; k < 2; ++k)
            {
                if (r < 2 - k)
                {
                    continue;
                }
                Real (*pivot)[W] = k == 0 ? rowMinus2 : rowMinus1;
                for (int s = 0; s < W; ++s)
                {
                    // After the exchange: the pivotal row, and row r (entries from column r-2+k on).
                    const bool exchange = magnitude(row[k][s]) > magnitude(pivot[0][s]);
                    Real larger[5];
                    Real smaller[5];
                    for (int c = 0; c < 5; ++c)
                    {
                        const Real entry = row[k + c][s];
                        const Real pivotEntry = pivot[c][s];
                        larger[c] = exchange ? entry : pivotEntry;
                        smaller[c] = exchange ? pivotEntry : entry;
                    }
                    negativeRatio[s] ^= static_cast<int>(exchange);
                    const bool nonzero = !(larger[0] == zero);
                    const Real m = nonzero ? smaller[0] / larger[0] : zero;
                    row[k][s] = smaller[0];
                    for (int c = 1; c < 5; ++c)
                    {
                        const Real eliminated = smaller[c] - m * larger[c];
                        row[k + c][s] = nonzero ? eliminated : smaller[c];
                    }
                    for (int c = 0; c < 5; ++c)
                    {
                        pivot[c][s] = larger[c];
                    }
                }
            }

            Real (*current)[W] = pivotal[r % 3];
            for (int s = 0; s < W; ++s)
            {
                row[2][s] = row[2][s] == zero ? pivmin : row[2][s];
                const int oldSigns = (rowMinus1[0][s] < zero) != (rowMinus2[0][s] < zero);
                const int newSign = row[2][s] < zero;
                counts[s] += (negativeRatio[s] ^ oldSigns) ^ newSign;
                for (int c = 0; c < 5; ++c)
                {
                    current[c][s] = row[2 + c][s];
                }
            }
        }
        for (int s = 0; s < W; ++s)
        {
            below[s] = counts[s];
        }
    }

    /// The factors of T - x I into @p factors; returns the count as eliminate().
    template <class Real>
    static Index factorise(const PentadiagonalBand &band, const Real &x, const Real &pivmin,
                           PentadiagonalFactors<Real> &factors)
    {
        return eliminate<Real>(band, x, pivmin, &factors);
    }

    /**
     * @brief Solves (T - x I) y = b in place in @p b (n elements) with the
     *        factors of factorise(): the elimination's row operations on b,
     *        then back substitution with the pivotal rows.
     */
    template <class Real>
    static void solve(const PentadiagonalFactors<Real> &factors, Real *b)
    {
        const Index n = factors.n;
        for (Index r = 0; r < n; ++r)
        {
            for (int k = 0; k < 2; ++k)
            {
                const Index j = r - 2 + k;
                if (j < 0)
                {
                    continue;
                }
                if (factors.exchanged[static_cast<std::size_t>(2 * r + k)] != 0)
                {
                    const Real held = b[r];
                    b[r] = b[j];
                    b[j] = held;
                }
                b[r] = b[r] - factors.multiplier[static_cast<std::size_t>(2 * r + k)] * b[j];
            }
        }
        for (Index r = n - 1; r >= 0; --r)
        {
            const Real *upper = &factors.upper[static_cast<std::size_t>(5 * r)];
            Real value = b[r];
            for (Index c = 1; c < 5 && r + c < n; ++c)
            {
                value = value - upper[c] * b[r + c];
            }
            b[r] = value / upper[0];
        }
    }

    /// y := T z (n elements each; y and z must not overlap).
    template <class Real>
    static void apply(const PentadiagonalBand &band, const Real *z, Real *y)
    {
        const Index n = band.n;
        for (Index r = 0; r < n; ++r)
        {
            y[r] = rowTimes(band, z, r);
        }
    }

    /**
     * @brief The two sums of the Rayleigh quotient of @p z: zTz = z^T T z and
     *        zz = z^T z, in one pass, without storing T z (the quotient is
     *        zTz / zz).
     */
    template <class Real>
    static void rayleigh(const PentadiagonalBand &band, const Real *z, Real &zTz, Real &zz)
    {
        const Index n = band.n;
        zTz = Real(0.0);
        zz = Real(0.0);
        for (Index r = 0; r < n; ++r)
        {
            const Real value = rowTimes(band, z, r);
            zTz = zTz + z[r] * value;
            zz = zz + z[r] * z[r];
        }
    }
};

}  // namespace EigenExa
