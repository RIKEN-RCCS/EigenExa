/**
 * @file KnownSpectrum.cpp
 * @brief Symmetric test matrices with known eigenvalues (see KnownSpectrum.hpp).
 */
#include "KnownSpectrum.hpp"

#include "Lapack.hpp"
#include "Math.hpp"
#include "TestMatrix.hpp"

#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <utility>

namespace EigenExa::Testing
{

namespace
{

constexpr double kPi = 3.14159265358979323846;

/// Value i of count values equally spaced in [a, b] (the midpoint for count = 1).
double equallySpaced(Index i, Index count, double a, double b)
{
    if (count <= 1)
    {
        return 0.5 * (a + b);
    }
    return a + (b - a) * static_cast<double>(i) / static_cast<double>(count - 1);
}

/// A value in [-1, 1) from a hash of (seed, a, b), as TestMatrix::element but not symmetric in a, b.
double hashValue(std::uint64_t seed, std::uint64_t a, std::uint64_t b)
{
    const std::uint64_t h = TestMatrix::splitMix64(TestMatrix::splitMix64(TestMatrix::splitMix64(seed) ^ a) ^ b);
    const Index mantissa = static_cast<Index>(h >> 11) - (Index{1} << 52);
    return static_cast<double>(mantissa) * 0x1p-52;
}

}  // namespace

// ---- Spectrum ----------------------------------------------------------------

std::vector<Spectrum> Spectrum::families()
{
    return {uniform(),         geometric(1e8),    geometric(1e16), cluster(1e-6), cluster(1e-10),
            cluster(1e-14),    pairs(1e-12),      doubled(),       degenerate(),  identity(),
            lowRank(1),        lowRank(5),        allScales()};
}

std::string Spectrum::name() const
{
    char text[64];
    switch (m_kind)
    {
    case Kind::Uniform:
        return "uniform";
    case Kind::Geometric:
        std::snprintf(text, sizeof(text), "geometric %.0e", m_parameter);
        return text;
    case Kind::Cluster:
        std::snprintf(text, sizeof(text), "cluster %.0e", m_parameter);
        return text;
    case Kind::Pairs:
        std::snprintf(text, sizeof(text), "pairs %.0e", m_parameter);
        return text;
    case Kind::Double:
        return "double";
    case Kind::Degenerate:
        return "degenerate";
    case Kind::Identity:
        return "identity";
    case Kind::LowRank:
        std::snprintf(text, sizeof(text), "rank %.0f", m_parameter);
        return text;
    case Kind::AllScales:
        return "all scales";
    }
    return "?";
}

std::vector<double> Spectrum::values(Index n) const
{
    std::vector<double> lambda(static_cast<std::size_t>(std::max<Index>(n, 0)));
    const auto at = [&lambda](Index i) -> double & { return lambda[static_cast<std::size_t>(i)]; };
    switch (m_kind)
    {
    case Kind::Uniform:
        for (Index i = 0; i < n; ++i)
        {
            at(i) = equallySpaced(i, n, -1.0, 1.0);
        }
        break;
    case Kind::Geometric:
        for (Index i = 0; i < n; ++i)
        {
            const double exponent = n > 1 ? -static_cast<double>(i) / static_cast<double>(n - 1) : 0.0;
            at(i) = (i % 2 == 0 ? 1.0 : -1.0) * std::pow(m_parameter, exponent);
        }
        break;
    case Kind::Cluster:
    {
        const Index m = std::min(n, std::max<Index>(n / 10, 2));
        for (Index i = 0; i < m; ++i)
        {
            at(i) = 1.0 + m_parameter * equallySpaced(i, m, -1.0, 1.0);
        }
        for (Index i = m; i < n; ++i)
        {
            at(i) = equallySpaced(i - m, n - m, -1.0, 0.5);
        }
        break;
    }
    case Kind::Pairs:
    case Kind::Double:
    {
        const Index half = n / 2;
        const double gap = m_kind == Kind::Pairs ? m_parameter : 0.0;
        for (Index i = 0; i < half; ++i)
        {
            at(2 * i) = equallySpaced(i, half, -1.0, 1.0);
            at(2 * i + 1) = at(2 * i) + gap;
        }
        if (n % 2 == 1)
        {
            at(n - 1) = 2.0;  // the odd one out, away from the pairs
        }
        break;
    }
    case Kind::Degenerate:
        for (Index i = 0; i < n; ++i)
        {
            at(i) = static_cast<double>(i % 3) - 1.0;
        }
        break;
    case Kind::Identity:
        std::fill(lambda.begin(), lambda.end(), 1.0);
        break;
    case Kind::LowRank:
    {
        const Index rank = std::min(n, static_cast<Index>(m_parameter));
        for (Index i = 0; i < n; ++i)
        {
            at(i) = i < rank ? equallySpaced(i, rank, 1.0, 2.0) : 0.0;
        }
        break;
    }
    case Kind::AllScales:
    {
        double sum = 0.0;
        for (Index i = 0; i < n; ++i)
        {
            at(i) = sum;
            const double u = 9.0 * (hashValue(11, 0, static_cast<std::uint64_t>(i)) + 1.0);  // in [0, 18)
            sum += std::pow(10.0, -u);
        }
        const double last = n > 1 ? at(n - 1) : 1.0;
        for (double &value : lambda)
        {
            value /= last;
        }
        break;
    }
    }
    std::sort(lambda.begin(), lambda.end());
    return lambda;
}

// ---- KnownSpectrumMatrix -------------------------------------------------------

KnownSpectrumMatrix::KnownSpectrumMatrix(std::vector<double> lambda, std::uint64_t seed)
    : m_n(static_cast<Index>(lambda.size())), m_lambda(std::move(lambda))
{
    const Index n = m_n;
    const Index k = kReflectors;
    m_u.assign(static_cast<std::size_t>(n * k), 0.0);
    m_w.assign(static_cast<std::size_t>(n * k), 0.0);
    if (n == 0)
    {
        return;
    }
    const auto u = [this, n](Index i, Index r) -> double & { return m_u[static_cast<std::size_t>(i + r * n)]; };

    // The reflectors' vectors, unit length (a zero vector is impossible in
    // practice: n hashed values all 0).
    for (Index r = 0; r < k; ++r)
    {
        double norm = 0.0;
        for (Index i = 0; i < n; ++i)
        {
            u(i, r) = hashValue(seed, static_cast<std::uint64_t>(r), static_cast<std::uint64_t>(i));
            norm += u(i, r) * u(i, r);
        }
        norm = std::sqrt(norm);
        for (Index i = 0; i < n; ++i)
        {
            u(i, r) /= norm;
        }
    }

    // Compact WY form H_1 H_2 ... H_k = I - U T U^T, T upper triangular
    // (LAPACK's dlarft, forward, with tau = 2): T_jj = 2,
    // T(0:j, j) = -2 T(0:j, 0:j) U(:, 0:j)^T u_j.
    double t[kReflectors][kReflectors] = {};
    for (Index j = 0; j < k; ++j)
    {
        double dots[kReflectors] = {};
        for (Index r = 0; r < j; ++r)
        {
            for (Index i = 0; i < n; ++i)
            {
                dots[r] += u(i, r) * u(i, j);
            }
        }
        for (Index r = 0; r < j; ++r)
        {
            double sum = 0.0;
            for (Index s = r; s < j; ++s)
            {
                sum += t[r][s] * dots[s];
            }
            t[r][j] = -2.0 * sum;
        }
        t[j][j] = 2.0;
    }

    // P = U T, then W = S P (row by row of S: n^2 sines).
    std::vector<double> p(static_cast<std::size_t>(n * k), 0.0);
    for (Index c = 0; c < k; ++c)
    {
        for (Index r = 0; r <= c; ++r)
        {
            for (Index i = 0; i < n; ++i)
            {
                p[static_cast<std::size_t>(i + c * n)] += u(i, r) * t[r][c];
            }
        }
    }
    for (Index i = 0; i < n; ++i)
    {
        double sums[kReflectors] = {};
        for (Index m = 0; m < n; ++m)
        {
            const double s = sine(n, i, m);
            for (Index c = 0; c < k; ++c)
            {
                sums[c] += s * p[static_cast<std::size_t>(m + c * n)];
            }
        }
        for (Index c = 0; c < k; ++c)
        {
            m_w[static_cast<std::size_t>(i + c * n)] = sums[c];
        }
    }
}

double KnownSpectrumMatrix::sine(Index n, Index i, Index k)
{
    // sin(pi m / N) with N = n + 1 and m = (i+1)(k+1) mod 2N, reduced exactly
    // to an angle in [0, pi/2]: sin(pi + x) = -sin(x), sin(pi - x) = sin(x).
    const Index big = n + 1;
    Index m = ((i + 1) * (k + 1)) % (2 * big);
    double sign = 1.0;
    if (m >= big)
    {
        m -= big;
        sign = -1.0;
    }
    if (2 * m > big)
    {
        m = big - m;
    }
    return sign * std::sqrt(2.0 / static_cast<double>(big)) *
           std::sin(kPi * static_cast<double>(m) / static_cast<double>(big));
}

double KnownSpectrumMatrix::q(Index i, Index k) const
{
    // Q = S (I - P U^T) = S - W U^T.
    double value = sine(m_n, i, k);
    for (Index r = 0; r < kReflectors; ++r)
    {
        value -= m_w[static_cast<std::size_t>(i + r * m_n)] * m_u[static_cast<std::size_t>(k + r * m_n)];
    }
    return value;
}

std::vector<double> KnownSpectrumMatrix::qFull() const
{
    std::vector<double> result(static_cast<std::size_t>(m_n * m_n));
    for (Index k = 0; k < m_n; ++k)
    {
        for (Index i = 0; i < m_n; ++i)
        {
            result[static_cast<std::size_t>(i + k * m_n)] = q(i, k);
        }
    }
    return result;
}

void KnownSpectrumMatrix::rowsOfQ(const std::vector<Index> &rows, Index k0, Index count, const double *scale,
                                  double *out, Index ldOut) const
{
    const Index size = static_cast<Index>(rows.size());
    for (Index c = 0; c < count; ++c)
    {
        const Index k = k0 + c;
        const double factor = scale != nullptr ? scale[k] : 1.0;
        for (Index idx = 0; idx < size; ++idx)
        {
            out[idx + c * ldOut] = q(rows[static_cast<std::size_t>(idx)], k) * factor;
        }
    }
}

void KnownSpectrumMatrix::fillLocal(Index gridRows, Index gridCols, Index myGridRow, Index myGridCol,
                                    double *local, Index ld) const
{
    const Index n = m_n;
    const Index localRows = Math::cyclicCount(n, gridRows, myGridRow);
    const Index localCols = Math::cyclicCount(n, gridCols, myGridCol);
    if (localRows == 0 || localCols == 0)
    {
        return;
    }
    std::vector<Index> rows(static_cast<std::size_t>(localRows)), cols(static_cast<std::size_t>(localCols));
    for (Index li = 0; li < localRows; ++li)
    {
        rows[static_cast<std::size_t>(li)] = li * gridRows + myGridRow;
    }
    for (Index lj = 0; lj < localCols; ++lj)
    {
        cols[static_cast<std::size_t>(lj)] = lj * gridCols + myGridCol;
    }

    // A(rows, cols) = sum over blocks K of (Q(rows, K) diag(lambda_K)) Q(cols, K)^T.
    std::vector<double> left(static_cast<std::size_t>(localRows * kBlock));
    std::vector<double> right(static_cast<std::size_t>(localCols * kBlock));
    const Lapack::Int m = Lapack::toInt(localRows, "KnownSpectrumMatrix: local rows", MPI_COMM_SELF);
    const Lapack::Int nn = Lapack::toInt(localCols, "KnownSpectrumMatrix: local columns", MPI_COMM_SELF);
    const Lapack::Int lda = Lapack::toInt(ld, "KnownSpectrumMatrix: ld", MPI_COMM_SELF);
    const double one = 1.0;
    for (Index k0 = 0; k0 < n; k0 += kBlock)
    {
        const Index count = std::min(kBlock, n - k0);
        rowsOfQ(rows, k0, count, m_lambda.data(), left.data(), localRows);
        rowsOfQ(cols, k0, count, nullptr, right.data(), localCols);
        const Lapack::Int kk = static_cast<Lapack::Int>(count);
        const double beta = k0 == 0 ? 0.0 : 1.0;
        dgemm_("N", "T", &m, &nn, &kk, &one, left.data(), &m, right.data(), &nn, &beta, local, &lda, 1, 1);
    }
}

std::vector<double> KnownSpectrumMatrix::local(const LocalLayout &layout, Index ld, double padding) const
{
    std::vector<double> a(static_cast<std::size_t>(ld * layout.colCapacity()), padding);
    fillLocal(layout.gridRows(), layout.gridCols(), layout.myGridRow(), layout.myGridCol(), a.data(), ld);
    return a;
}

std::vector<double> KnownSpectrumMatrix::full() const
{
    std::vector<double> a(static_cast<std::size_t>(m_n * m_n));
    fillLocal(1, 1, 0, 0, a.data(), std::max<Index>(m_n, 1));
    return a;
}

// ---- MinMatrix -----------------------------------------------------------------

double MinMatrix::element(Index i, Index j)
{
    return static_cast<double>(std::min(i, j) + 1);
}

std::vector<double> MinMatrix::eigenvalues(Index n)
{
    std::vector<double> lambda(static_cast<std::size_t>(std::max<Index>(n, 0)));
    for (Index k = 1; k <= n; ++k)
    {
        const double s = std::sin(static_cast<double>(2 * k - 1) * kPi / static_cast<double>(4 * n + 2));
        lambda[static_cast<std::size_t>(k - 1)] = 1.0 / (4.0 * s * s);
    }
    std::sort(lambda.begin(), lambda.end());
    return lambda;
}

void MinMatrix::fillLocal(Index n, Index gridRows, Index gridCols, Index myGridRow, Index myGridCol,
                          double *local, Index ld)
{
    const Index localRows = Math::cyclicCount(n, gridRows, myGridRow);
    const Index localCols = Math::cyclicCount(n, gridCols, myGridCol);
    for (Index lj = 0; lj < localCols; ++lj)
    {
        const Index j = lj * gridCols + myGridCol;
        for (Index li = 0; li < localRows; ++li)
        {
            local[li + lj * ld] = element(li * gridRows + myGridRow, j);
        }
    }
}

std::vector<double> MinMatrix::full(Index n)
{
    std::vector<double> a(static_cast<std::size_t>(n * n));
    fillLocal(n, 1, 1, 0, 0, a.data(), std::max<Index>(n, 1));
    return a;
}

}  // namespace EigenExa::Testing
