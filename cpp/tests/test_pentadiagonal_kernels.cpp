/**
 * @file test_pentadiagonal_kernels.cpp
 * @brief Tests of the kernels of route P (src/PentadiagonalKernels.hpp;
 *        optimisation.md, 6.4, steps S2 and S7), in double, in double-double
 *        and in quad-double.
 *
 * On every matrix of TestBands::all (23 kinds of T, reduced and direct) for
 * n = 1, 2, 3, 7, 64, 200, on one process (the reduction needs MPI), with
 * ||T|| the largest row sum of |T|:
 *  1. count: below the smallest eigenvalue 0, above the largest n, and at
 *     the midpoint of every gap wider than 1e3 n eps ||T|| between two
 *     eigenvalues (LAPACK's DSYEVD of the dense T) exactly the number of
 *     eigenvalues below; in double, double-double and quad-double;
 *  1b. countBatch (S12b) gives count()'s counts: in double at T's
 *     eigenvalues and the doubles next to them, at the diagonal entries and
 *     at the shifts of 1, for W = 1, 2, 4, 8; in double-double (W = 4) and
 *     quad-double (W = 2) at the shifts of 1;
 *  2. factorise and solve, at up to 8 of these midpoints and at -2 ||T||
 *     (well conditioned), right-hand side b from a hash:
 *     - backward error ||b - (T - x I) y||_inf / (||T - x I||_inf ||y||_inf
 *       + ||b||_inf), the residual formed in the solve's own precision:
 *       at most 16 eps in double, 16 u_dd = 16 2^-106 in double-double,
 *       16 u_qd = 16 2^-209 (QD's eps) in quad-double;
 *     - agreement with LAPACK's band solver (DGBTRF, DGBTRS) in double:
 *       ||y - y_LAPACK||_inf / ||y_LAPACK||_inf at most 32 n eps kappa, with
 *       kappa = max_i |lambda_i - x| / min_i |lambda_i - x| (the condition
 *       number of T - x I); for all three solves of the kernels;
 *  3. inverse iteration: two solves with x = lambda_k (LAPACK's eigenvalue,
 *     k = first, middle, last) and one factorisation, normalised:
 *     ||T y - lambda_k y||_2 at most 64 eps ||T|| in double, double-double
 *     and quad-double (x is accurate only to double precision; one step from
 *     a random start is not enough at small n, where the start can be
 *     almost orthogonal to the eigenvector); skipped for T = 0. The identity
 *     with x = 1 (every pivot exactly zero, replaced by pivmin) gives a
 *     finite y.
 * The solves use pivmin = 2 u ||T||, u the unit roundoff of their precision
 * (for quad-double u_qd = 2^-209):
 * a pivot that is exactly zero is replaced by it, a perturbation that enters
 * the backward error.
 *  4. apply and rayleigh against the dense product: |T z - (T z)_dense|
 *     entry by entry at most 8 eps ||T|| ||z||_inf; z^T T z within
 *     8 n eps ||T|| ||z||_2^2 and z^T z exactly the sum of squares formed in
 *     the same order; in double-double and quad-double the same quantities
 *     agree with the double ones within these bounds.
 * Rank 0 prints the worst value of every measure. Returns 0 if all checks
 * pass.
 */
#include "Checks.hpp"
#include "DoubleDouble.hpp"
#include "Lapack.hpp"
#include "PentadiagonalKernels.hpp"
#include "ProcessGrid.hpp"
#include "QuadDouble.hpp"
#include "TestBands.hpp"
#include "TestMatrix.hpp"

#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <type_traits>
#include <vector>

extern "C"
{
    /// DGBTRF: LU factorisation with partial pivoting of a general band matrix.
    void dgbtrf_(const EigenExa::Lapack::Int *m, const EigenExa::Lapack::Int *n, const EigenExa::Lapack::Int *kl,
                 const EigenExa::Lapack::Int *ku, double *ab, const EigenExa::Lapack::Int *ldab,
                 EigenExa::Lapack::Int *ipiv, EigenExa::Lapack::Int *info);

    /// DGBTRS: solves with the factors of DGBTRF.
    void dgbtrs_(const char *trans, const EigenExa::Lapack::Int *n, const EigenExa::Lapack::Int *kl,
                 const EigenExa::Lapack::Int *ku, const EigenExa::Lapack::Int *nrhs, const double *ab,
                 const EigenExa::Lapack::Int *ldab, const EigenExa::Lapack::Int *ipiv, double *b,
                 const EigenExa::Lapack::Int *ldb, EigenExa::Lapack::Int *info, std::size_t transLength);
}

namespace EigenExa::Testing
{

/// The tests of PentadiagonalKernels (static members only).
class PentadiagonalKernelsTest
{
private:
    using Kernels = PentadiagonalKernels;
    using Band = TestBands::Band;

    static constexpr double kEps = std::numeric_limits<double>::epsilon();
    static constexpr double kUnitDD = 0x1p-106;
    static constexpr double kUnitQD = 0x1p-209;

    /// The worst values over all matrices, for the summary.
    struct Worst
    {
        double backwardDouble = 0.0, backwardDD = 0.0, backwardQD = 0.0;  // in eps, u_dd and u_qd
        double lapackDouble = 0.0, lapackDD = 0.0, lapackQD = 0.0;        // in units of n eps kappa
        double inverseDouble = 0.0, inverseDD = 0.0, inverseQD = 0.0;     // in units of eps ||T||
        double apply = 0.0, rayleigh = 0.0;             // in their bounds' units
        int counts = 0, solves = 0;
        int batchedCounts = 0;
    };

    static Worst m_worst;

    static std::string format(const char *pattern, double value)
    {
        char text[96];
        std::snprintf(text, sizeof(text), pattern, value);
        return text;
    }

    /// The largest row sum of |T|.
    static double norm(const Band &band)
    {
        const Index n = band.n;
        double result = 0.0;
        for (Index i = 0; i < n; ++i)
        {
            double sum = std::abs(band.d[static_cast<std::size_t>(i)]);
            sum += std::abs(band.e[static_cast<std::size_t>(i)]) + std::abs(band.f[static_cast<std::size_t>(i)]);
            if (i >= 1)
            {
                sum += std::abs(band.e[static_cast<std::size_t>(i - 1)]);
            }
            if (i >= 2)
            {
                sum += std::abs(band.f[static_cast<std::size_t>(i - 2)]);
            }
            result = std::max(result, sum);
        }
        return result;
    }

    /// A vector of n values in [-1, 1) from the hash of TestMatrix (portable).
    static std::vector<double> hashVector(Index n, std::uint64_t seed)
    {
        std::vector<double> v(static_cast<std::size_t>(n));
        for (Index i = 0; i < n; ++i)
        {
            v[static_cast<std::size_t>(i)] = TestMatrix::element(seed, i, n + i);
        }
        return v;
    }

    /// The shifts at the midpoints of the gaps wider than 1e3 n eps ||T||, with the number of eigenvalues below.
    static std::vector<std::pair<double, Index>> clearShifts(const Band &band, double tNorm)
    {
        std::vector<std::pair<double, Index>> shifts;
        const std::vector<double> &lambda = band.lambda;
        const double gap = 1e3 * static_cast<double>(band.n) * kEps * tNorm;
        for (Index i = 0; i + 1 < band.n; ++i)
        {
            const double lower = lambda[static_cast<std::size_t>(i)];
            const double upper = lambda[static_cast<std::size_t>(i + 1)];
            if (upper - lower > gap)
            {
                shifts.emplace_back(lower + 0.5 * (upper - lower), i + 1);
            }
        }
        return shifts;
    }

    /// The eigenvalues of the dense T, for the matrices whose reference eigenvalues are those of A.
    static Band withOwnEigenvalues(Band band)
    {
        band.lambda = TestBands::eigenvalues(band);
        return band;
    }

    // ---- 1. Counts ------------------------------------------------------------------

    static void checkCounts(const Band &band, double tNorm)
    {
        const Index n = band.n;
        const double pivmin = kEps * kEps * std::max(tNorm, std::numeric_limits<double>::min());
        std::vector<std::pair<double, Index>> shifts = clearShifts(band, tNorm);
        if (n > 0)
        {
            shifts.emplace_back(band.lambda.front() - 1.0 - tNorm, 0);
            shifts.emplace_back(band.lambda.back() + 1.0 + tNorm, n);
        }
        int wrong = 0;
        for (const auto &[x, expected] : shifts)
        {
            wrong += Kernels::count<double>(band.view(), x, pivmin) != expected;
            wrong += Kernels::count<DoubleDouble>(band.view(), DoubleDouble(x), DoubleDouble(pivmin)) != expected;
            wrong += Kernels::count<QuadDouble>(band.view(), QuadDouble(x), QuadDouble(pivmin)) != expected;
        }
        m_worst.counts += static_cast<int>(3 * shifts.size());
        Checks::check(wrong == 0, band.name + ", n = " + std::to_string(n) + ": " + std::to_string(wrong) +
                                      " wrong counts of " + std::to_string(3 * shifts.size()));
    }

    /**
     * The counts of countBatch<Real, W> over @p shifts in groups of W (the
     * last group filled up with its first shift) against count() at every
     * shift: the number of shifts where they differ.
     */
    template <class Real, int W>
    static int batchDifferences(const Band &band, const std::vector<Real> &shifts, const Real &pivmin)
    {
        const std::size_t size = shifts.size();
        int differ = 0;
        for (std::size_t start = 0; start < size; start += W)
        {
            std::array<Real, W> x;
            std::array<Index, W> below{};
            for (std::size_t j = 0; j < x.size(); ++j)
            {
                x[j] = shifts[start + j < size ? start + j : start];
            }
            Kernels::countBatch<Real, W>(band.view(), x.data(), pivmin, below.data());
            for (std::size_t j = 0; j < x.size() && start + j < size; ++j)
            {
                differ += below[j] != Kernels::count<Real>(band.view(), x[j], pivmin) ? 1 : 0;
            }
        }
        m_worst.batchedCounts += static_cast<int>(size);
        return differ;
    }

    /**
     * countBatch against count (S12b): in double at T's eigenvalues and the
     * doubles next to them (where a count depends most on the arithmetic),
     * at the diagonal entries (a first pivot exactly zero) and at the clear
     * shifts, for W = 1, 2, 4, 8; in double-double (W = 4) and quad-double
     * (W = 2) at the clear shifts.
     */
    static void checkBatchedCounts(const Band &band, double tNorm)
    {
        const double pivmin = kEps * kEps * std::max(tNorm, std::numeric_limits<double>::min());
        std::vector<double> shifts;
        for (const double lambda : band.lambda)
        {
            shifts.push_back(lambda);
            shifts.push_back(std::nextafter(lambda, -HUGE_VAL));
            shifts.push_back(std::nextafter(lambda, HUGE_VAL));
        }
        shifts.insert(shifts.end(), band.d.begin(), band.d.end());
        std::vector<DoubleDouble> shiftsDD;
        std::vector<QuadDouble> shiftsQD;
        for (const auto &[x, expected] : clearShifts(band, tNorm))
        {
            shifts.push_back(x);
            shiftsDD.emplace_back(x);
            shiftsQD.emplace_back(x);
        }
        int differ = batchDifferences<double, 1>(band, shifts, pivmin);
        differ += batchDifferences<double, 2>(band, shifts, pivmin);
        differ += batchDifferences<double, 4>(band, shifts, pivmin);
        differ += batchDifferences<double, 8>(band, shifts, pivmin);
        differ += batchDifferences<DoubleDouble, 4>(band, shiftsDD, DoubleDouble(pivmin));
        differ += batchDifferences<QuadDouble, 2>(band, shiftsQD, QuadDouble(pivmin));
        Checks::check(differ == 0, band.name + ", n = " + std::to_string(band.n) + ": " + std::to_string(differ) +
                                       " batched counts differ from count()");
    }

    // ---- 2. Solves ------------------------------------------------------------------

    /// y := (T - x I)^-1 b by LAPACK's DGBTRF and DGBTRS.
    static std::vector<double> lapackSolve(const Band &band, double x, std::vector<double> b)
    {
        const Index n = band.n;
        constexpr Lapack::Int kl = 2, ku = 2, ldab = 2 * kl + ku + 1;
        const Lapack::Int nn = static_cast<Lapack::Int>(n), one = 1;
        std::vector<double> ab(static_cast<std::size_t>(ldab * n), 0.0);
        // AB(kl + ku + i - j, j) = A(i, j), 0-based, for |i - j| <= 2.
        const auto at = [&ab](Index i, Index j) -> double & {
            return ab[static_cast<std::size_t>((kl + ku + i - j) + j * ldab)];
        };
        for (Index j = 0; j < n; ++j)
        {
            at(j, j) = band.d[static_cast<std::size_t>(j)] - x;
            if (j + 1 < n)
            {
                at(j, j + 1) = at(j + 1, j) = band.e[static_cast<std::size_t>(j)];
            }
            if (j + 2 < n)
            {
                at(j, j + 2) = at(j + 2, j) = band.f[static_cast<std::size_t>(j)];
            }
        }
        std::vector<Lapack::Int> pivots(static_cast<std::size_t>(n));
        Lapack::Int info = 0;
        dgbtrf_(&nn, &nn, &kl, &ku, ab.data(), &ldab, pivots.data(), &info);
        Checks::check(info == 0, band.name + ": DGBTRF info " + std::to_string(info));
        dgbtrs_("N", &nn, &kl, &ku, &one, ab.data(), &ldab, pivots.data(), b.data(), &nn, &info, 1);
        return b;
    }

    /// The backward error of y as a solution of (T - x I) y = b, formed in Real.
    template <class Real>
    static double backwardError(const Band &band, double x, const std::vector<double> &b, const std::vector<Real> &y,
                                double tNorm)
    {
        const Index n = band.n;
        std::vector<Real> ty(static_cast<std::size_t>(n));
        Kernels::apply<Real>(band.view(), y.data(), ty.data());
        double residual = 0.0, yNorm = 0.0, bNorm = 0.0;
        for (Index i = 0; i < n; ++i)
        {
            const Real r = Real(b[static_cast<std::size_t>(i)]) - (ty[static_cast<std::size_t>(i)] -
                                                                    Real(x) * y[static_cast<std::size_t>(i)]);
            residual = std::max(residual, std::abs(toDouble(r)));
            yNorm = std::max(yNorm, std::abs(toDouble(y[static_cast<std::size_t>(i)])));
            bNorm = std::max(bNorm, std::abs(b[static_cast<std::size_t>(i)]));
        }
        return residual / ((tNorm + std::abs(x)) * yNorm + bNorm);
    }

    static double toDouble(double x) { return x; }
    static double toDouble(const DoubleDouble &x) { return x.toDouble(); }
    static double toDouble(const QuadDouble &x) { return x.toDouble(); }

    /// The unit roundoff of Real: eps / 2 for double, 2^-106 for double-double, 2^-209 (QD's eps) for quad-double.
    template <class Real>
    static double unitRoundoff()
    {
        if constexpr (std::is_same_v<Real, double>)
        {
            return 0.5 * kEps;
        }
        else if constexpr (std::is_same_v<Real, DoubleDouble>)
        {
            return kUnitDD;
        }
        else
        {
            return kUnitQD;
        }
    }

    /**
     * pivmin for the solves in Real: twice the unit roundoff times ||T||. A
     * pivot that is exactly zero is replaced by pivmin, a perturbation of
     * T - x I that enters the backward error; so it must be of the order of
     * the precision of the solve (eps ||T|| in a double-double solve showed
     * a backward error of eps = 2^53 u_dd).
     */
    template <class Real>
    static double solvePivmin(double tNorm)
    {
        return 2.0 * unitRoundoff<Real>() * tNorm;
    }

    /// y := (T - x I)^-steps b with one factorisation, normalised after each solve but the last.
    template <class Real>
    static std::vector<Real> kernelSolve(const Band &band, double x, const std::vector<double> &b, double tNorm,
                                         int steps = 1)
    {
        PentadiagonalFactors<Real> factors;
        Kernels::factorise<Real>(band.view(), Real(x), Real(solvePivmin<Real>(tNorm)), factors);
        std::vector<Real> y(b.begin(), b.end());
        for (int step = 0; step < steps; ++step)
        {
            if (step > 0)
            {
                Real sum(0.0);
                for (const Real &value : y)
                {
                    sum = sum + value * value;
                }
                const Real scale = Real(1.0) / Real(std::sqrt(toDouble(sum)));
                for (Real &value : y)
                {
                    value = value * scale;
                }
            }
            Kernels::solve<Real>(factors, y.data());
        }
        return y;
    }

    static void checkSolves(const Band &band, double tNorm)
    {
        const Index n = band.n;
        if (n == 0)
        {
            return;
        }
        std::vector<std::pair<double, Index>> shifts = clearShifts(band, tNorm);
        if (shifts.size() > 8)  // 8 of them, spread over the spectrum
        {
            std::vector<std::pair<double, Index>> spread;
            for (std::size_t k = 0; k < 8; ++k)
            {
                spread.push_back(shifts[k * (shifts.size() - 1) / 7]);
            }
            shifts = spread;
        }
        shifts.emplace_back(-2.0 * std::max(tNorm, 1.0), 0);
        const std::vector<double> b = hashVector(n, 17);
        const std::string where0 = band.name + ", n = " + std::to_string(n);
        for (const auto &shift : shifts)
        {
            const double x = shift.first;
            const std::string where = where0 + format(", x = %.6g", x);
            const std::vector<double> yDouble = kernelSolve<double>(band, x, b, tNorm);
            const std::vector<DoubleDouble> yDD = kernelSolve<DoubleDouble>(band, x, b, tNorm);
            const std::vector<QuadDouble> yQD = kernelSolve<QuadDouble>(band, x, b, tNorm);

            const double backwardDouble = backwardError<double>(band, x, b, yDouble, tNorm) / kEps;
            const double backwardDD = backwardError<DoubleDouble>(band, x, b, yDD, tNorm) / kUnitDD;
            const double backwardQD = backwardError<QuadDouble>(band, x, b, yQD, tNorm) / kUnitQD;
            Checks::check(backwardDouble <= 16.0, where + format(": backward error %.2f eps", backwardDouble));
            Checks::check(backwardDD <= 16.0, where + format(": backward error %.2f u_dd (double-double)", backwardDD));
            Checks::check(backwardQD <= 16.0, where + format(": backward error %.2f u_qd (quad-double)", backwardQD));
            m_worst.backwardDouble = std::max(m_worst.backwardDouble, backwardDouble);
            m_worst.backwardDD = std::max(m_worst.backwardDD, backwardDD);
            m_worst.backwardQD = std::max(m_worst.backwardQD, backwardQD);

            // Agreement with LAPACK, in units of n eps kappa.
            double nearest = HUGE_VAL, farthest = 0.0;
            for (const double lambda : band.lambda)
            {
                nearest = std::min(nearest, std::abs(lambda - x));
                farthest = std::max(farthest, std::abs(lambda - x));
            }
            const double kappa = nearest > 0.0 ? farthest / nearest : HUGE_VAL;
            const std::vector<double> yLapack = lapackSolve(band, x, b);
            double differenceDouble = 0.0, differenceDD = 0.0, differenceQD = 0.0, scale = 0.0;
            for (Index i = 0; i < n; ++i)
            {
                const double reference = yLapack[static_cast<std::size_t>(i)];
                differenceDouble = std::max(differenceDouble, std::abs(yDouble[static_cast<std::size_t>(i)] - reference));
                differenceDD = std::max(differenceDD, std::abs(yDD[static_cast<std::size_t>(i)].toDouble() - reference));
                differenceQD = std::max(differenceQD, std::abs(yQD[static_cast<std::size_t>(i)].toDouble() - reference));
                scale = std::max(scale, std::abs(reference));
            }
            const double unit = static_cast<double>(n) * kEps * kappa * scale;
            const double lapackDouble = differenceDouble / unit, lapackDD = differenceDD / unit;
            const double lapackQD = differenceQD / unit;
            Checks::check(lapackDouble <= 32.0, where + format(": against LAPACK %.2f n eps kappa", lapackDouble));
            Checks::check(lapackDD <= 32.0, where + format(": against LAPACK %.2f n eps kappa (double-double)", lapackDD));
            Checks::check(lapackQD <= 32.0, where + format(": against LAPACK %.2f n eps kappa (quad-double)", lapackQD));
            m_worst.lapackDouble = std::max(m_worst.lapackDouble, lapackDouble);
            m_worst.lapackDD = std::max(m_worst.lapackDD, lapackDD);
            m_worst.lapackQD = std::max(m_worst.lapackQD, lapackQD);
            ++m_worst.solves;
        }
    }

    // ---- 3. Inverse iteration ---------------------------------------------------------

    /// ||T y - lambda y|| / ||y|| after two steps of inverse iteration with the shift lambda.
    template <class Real>
    static double inverseIterationResidual(const Band &band, double lambda, double tNorm)
    {
        const Index n = band.n;
        std::vector<Real> y = kernelSolve<Real>(band, lambda, hashVector(n, 23), tNorm, 2);
        Real sum(0.0);
        for (const Real &value : y)
        {
            sum = sum + value * value;
        }
        const double length = std::sqrt(toDouble(sum));
        std::vector<Real> ty(static_cast<std::size_t>(n));
        Kernels::apply<Real>(band.view(), y.data(), ty.data());
        double residual = 0.0;
        for (Index i = 0; i < n; ++i)
        {
            const double r = toDouble(ty[static_cast<std::size_t>(i)] - Real(lambda) * y[static_cast<std::size_t>(i)]);
            residual += r * r;
        }
        return std::sqrt(residual) / length;
    }

    static void checkInverseIteration(const Band &band, double tNorm)
    {
        const Index n = band.n;
        if (n == 0 || tNorm == 0.0)  // T = 0: every vector is an eigenvector (the stage's own case, L11)
        {
            return;
        }
        const double scale = kEps * tNorm;
        for (const Index k : {Index{0}, n / 2, n - 1})
        {
            const double lambda = band.lambda[static_cast<std::size_t>(k)];
            const std::string where = band.name + ", n = " + std::to_string(n) + ", k = " + std::to_string(k);
            const double residualDouble = inverseIterationResidual<double>(band, lambda, tNorm) / scale;
            const double residualDD = inverseIterationResidual<DoubleDouble>(band, lambda, tNorm) / scale;
            const double residualQD = inverseIterationResidual<QuadDouble>(band, lambda, tNorm) / scale;
            Checks::check(std::isfinite(residualDouble) && residualDouble <= 64.0,
                          where + format(": inverse iteration residual %.2f eps ||T||", residualDouble));
            Checks::check(std::isfinite(residualDD) && residualDD <= 64.0,
                          where + format(": inverse iteration residual %.2f eps ||T|| (double-double)", residualDD));
            Checks::check(std::isfinite(residualQD) && residualQD <= 64.0,
                          where + format(": inverse iteration residual %.2f eps ||T|| (quad-double)", residualQD));
            m_worst.inverseDouble = std::max(m_worst.inverseDouble, residualDouble);
            m_worst.inverseDD = std::max(m_worst.inverseDD, residualDD);
            m_worst.inverseQD = std::max(m_worst.inverseQD, residualQD);
        }
    }

    // ---- 4. apply and rayleigh ------------------------------------------------------------

    static void checkProducts(const Band &band, double tNorm)
    {
        const Index n = band.n;
        if (n == 0)
        {
            return;
        }
        const std::string where = band.name + ", n = " + std::to_string(n);
        const std::vector<double> z = hashVector(n, 29);
        const std::vector<double> dense = TestBands::dense(band);
        std::vector<double> tz(static_cast<std::size_t>(n));
        Kernels::apply<double>(band.view(), z.data(), tz.data());
        std::vector<DoubleDouble> zDD(z.begin(), z.end()), tzDD(static_cast<std::size_t>(n));
        Kernels::apply<DoubleDouble>(band.view(), zDD.data(), tzDD.data());
        std::vector<QuadDouble> zQD(z.begin(), z.end()), tzQD(static_cast<std::size_t>(n));
        Kernels::apply<QuadDouble>(band.view(), zQD.data(), tzQD.data());

        double zMax = 0.0, zz = 0.0, zTzDense = 0.0, applyWorst = 0.0;
        for (Index i = 0; i < n; ++i)
        {
            zMax = std::max(zMax, std::abs(z[static_cast<std::size_t>(i)]));
        }
        const double applyUnit = 8.0 * kEps * std::max(tNorm, std::numeric_limits<double>::min()) * zMax;
        for (Index i = 0; i < n; ++i)
        {
            double product = 0.0;
            for (Index j = 0; j < n; ++j)
            {
                product += dense[static_cast<std::size_t>(i + j * n)] * z[static_cast<std::size_t>(j)];
            }
            applyWorst = std::max(applyWorst, std::abs(tz[static_cast<std::size_t>(i)] - product) / applyUnit);
            applyWorst = std::max(applyWorst,
                                  std::abs(tzDD[static_cast<std::size_t>(i)].toDouble() - product) / applyUnit);
            applyWorst = std::max(applyWorst,
                                  std::abs(tzQD[static_cast<std::size_t>(i)].toDouble() - product) / applyUnit);
            zz += z[static_cast<std::size_t>(i)] * z[static_cast<std::size_t>(i)];
            zTzDense += z[static_cast<std::size_t>(i)] * product;
        }
        Checks::check(applyWorst <= 1.0, where + format(": apply against the dense product %.2f of the bound", applyWorst));

        double zTz = 0.0, zzKernel = 0.0;
        Kernels::rayleigh<double>(band.view(), z.data(), zTz, zzKernel);
        DoubleDouble zTzDD, zzDD;
        Kernels::rayleigh<DoubleDouble>(band.view(), zDD.data(), zTzDD, zzDD);
        QuadDouble zTzQD, zzQD;
        Kernels::rayleigh<QuadDouble>(band.view(), zQD.data(), zTzQD, zzQD);
        const double rayleighUnit = 8.0 * static_cast<double>(n) * kEps *
                                    std::max(tNorm, std::numeric_limits<double>::min()) * zz;
        const double rayleighWorst = std::max({std::abs(zTz - zTzDense), std::abs(zTzDD.toDouble() - zTzDense),
                                               std::abs(zTzQD.toDouble() - zTzDense)}) /
                                     rayleighUnit;
        Checks::check(rayleighWorst <= 1.0, where + format(": z^T T z %.2f of the bound", rayleighWorst));
        // The same sum in the same order, but the compiler may fuse either into FMA or not (D18, C1):
        // equal up to one rounding per term.
        Checks::check(std::abs(zzKernel - zz) <= static_cast<double>(n) * kEps * zz,
                      where + format(": z^T z differs from the sum of squares by %.2e (relative)",
                                     std::abs(zzKernel - zz) / std::max(zz, std::numeric_limits<double>::min())));
        Checks::check(std::abs(zzDD.toDouble() - zz) <= static_cast<double>(n) * kEps * zz,
                      where + ": z^T z in double-double");
        Checks::check(std::abs(zzQD.toDouble() - zz) <= static_cast<double>(n) * kEps * zz,
                      where + ": z^T z in quad-double");
        m_worst.apply = std::max(m_worst.apply, applyWorst);
        m_worst.rayleigh = std::max(m_worst.rayleigh, rayleighWorst);
    }

    /// The identity with x = 1: every pivot exactly zero, replaced by pivmin; y must be finite.
    static void checkSingular()
    {
        const Band band = TestBands::direct("identity", 7);
        const double tNorm = 1.0;
        bool finite = true;
        for (const double value : kernelSolve<double>(band, 1.0, hashVector(7, 31), tNorm))
        {
            finite = finite && std::isfinite(value);
        }
        Checks::check(finite, "identity, x = 1: not finite");
        finite = true;
        for (const DoubleDouble &value : kernelSolve<DoubleDouble>(band, 1.0, hashVector(7, 31), tNorm))
        {
            finite = finite && std::isfinite(value.hi) && std::isfinite(value.lo);
        }
        Checks::check(finite, "identity, x = 1: not finite (double-double)");
        finite = true;
        for (const QuadDouble &value : kernelSolve<QuadDouble>(band, 1.0, hashVector(7, 31), tNorm))
        {
            for (const double component : value.x)
            {
                finite = finite && std::isfinite(component);
            }
        }
        Checks::check(finite, "identity, x = 1: not finite (quad-double)");
        Checks::check(Kernels::count<double>(band.view(), 1.0, solvePivmin<double>(tNorm)) == 0,
                      "identity, x = 1: count not 0");
    }

public:
    PentadiagonalKernelsTest() = delete;

    static int run(int argc, char **argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
        int rank = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        {
            const ProcessGrid grid(MPI_COMM_SELF, GridOrder::ColumnMajor);
            for (const Index n : {1, 2, 3, 7, 64, 200})
            {
                for (const Band &reduced : TestBands::all(grid, n))
                {
                    // T's own eigenvalues: those of A differ by the reduction's rounding errors.
                    const Band band = withOwnEigenvalues(reduced);
                    const double tNorm = norm(band);
                    checkCounts(band, tNorm);
                    checkBatchedCounts(band, tNorm);
                    checkSolves(band, tNorm);
                    checkInverseIteration(band, tNorm);
                    checkProducts(band, tNorm);
                }
            }
            checkSingular();
        }
        if (rank == 0)
        {
            std::printf("%d batched counts against count() (S12b)\n", m_worst.batchedCounts);
            std::printf("%d counts, %d solves (each in double, double-double and quad-double); worst values:\n",
                        m_worst.counts, m_worst.solves);
            std::printf("  backward error of the solves   %6.2f eps   %6.2f u_dd   %6.2f u_qd   (bounds 16)\n",
                        m_worst.backwardDouble, m_worst.backwardDD, m_worst.backwardQD);
            std::printf("  against LAPACK's band solver   %6.3f, %6.3f, %6.3f n eps kappa   (bound 32)\n",
                        m_worst.lapackDouble, m_worst.lapackDD, m_worst.lapackQD);
            std::printf("  inverse iteration residual     %6.2f, %6.2f, %6.2f eps ||T||   (bound 64)\n",
                        m_worst.inverseDouble, m_worst.inverseDD, m_worst.inverseQD);
            std::printf("  apply, z^T T z                 %6.3f, %6.3f of their bounds\n", m_worst.apply,
                        m_worst.rayleigh);
        }
        const int result = Checks::summarise("pentadiagonal kernels");
        MPI_Finalize();
        return result;
    }
};

PentadiagonalKernelsTest::Worst PentadiagonalKernelsTest::m_worst;

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::PentadiagonalKernelsTest::run(argc, argv);
}
