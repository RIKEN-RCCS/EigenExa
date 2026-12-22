/**
 * @file TestBands.cpp
 * @brief Pentadiagonal test matrices T with reference eigenvalues (see TestBands.hpp).
 */
#include "TestBands.hpp"

#include "Checks.hpp"
#include "KnownSpectrum.hpp"
#include "Math.hpp"
#include "PentadiagonalReduction.hpp"
#include "TestMatrix.hpp"
#include "Verification.hpp"

#include "EigenExa/LocalLayout.hpp"

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <utility>

namespace EigenExa::Testing
{

std::vector<double> TestBands::Band::subdiagonals(Index lde) const
{
    std::vector<double> result(static_cast<std::size_t>(2 * lde), 0.0);
    for (Index i = 0; i < n; ++i)
    {
        result[static_cast<std::size_t>(i)] = e[static_cast<std::size_t>(i)];
        result[static_cast<std::size_t>(lde + i)] = f[static_cast<std::size_t>(i)];
    }
    return result;
}

std::vector<std::string> TestBands::directKinds()
{
    return {"random", "tridiagonal", "split",         "deflating", "clustered",
            "glued",  "identity",    "zero diagonal", "sawtooth",  "dimerised"};
}

std::vector<double> TestBands::dimerisedDiagonal(Index peaks, bool fallingEnd)
{
    constexpr int kPeak = 30, kHalf = 22, kRaise = 10;
    std::vector<double> d;
    for (int t = 0; t < kPeak; ++t)
    {
        d.push_back(t);  // rising end
    }
    for (Index valley = 0; valley + 1 < peaks; ++valley)
    {
        d.push_back(kPeak);
        for (int t = 1; t <= kHalf; ++t)
        {
            d.push_back(kPeak - t + (t == kHalf && valley % 2 == 0 ? kRaise : 0));
        }
        for (int t = kHalf - 1; t >= 1; --t)
        {
            d.push_back(kPeak - t);
        }
    }
    d.push_back(kPeak);
    if (fallingEnd)
    {
        for (int t = 1; t <= kPeak; ++t)
        {
            d.push_back(kPeak - t);
        }
    }
    return d;
}

TestBands::Band TestBands::withUnitCouplings(const std::string &name, const std::vector<double> &d)
{
    Band band;
    band.name = name;
    band.n = static_cast<Index>(d.size());
    band.d = d;
    band.e.assign(d.size(), 1.0);
    if (!d.empty())
    {
        band.e.back() = 0.0;
    }
    band.f.assign(d.size(), 0.0);
    band.lambda = eigenvalues(band);
    return band;
}

TestBands::Band TestBands::sawtooth(Index m, Index k)
{
    std::vector<double> d(static_cast<std::size_t>(2 * m * k + 1));
    for (std::size_t i = 0; i < d.size(); ++i)
    {
        d[i] = static_cast<double>(m - std::abs(static_cast<Index>(i) % (2 * m) - m));
    }
    return withUnitCouplings("sawtooth " + std::to_string(m) + " x " + std::to_string(k), d);
}

TestBands::Band TestBands::dimerised(Index peaks)
{
    return withUnitCouplings("dimerised " + std::to_string(peaks) + " peaks", dimerisedDiagonal(peaks, true));
}

TestBands::Band TestBands::direct(const std::string &kind, Index n)
{
    if (kind == "sawtooth" || kind == "dimerised")
    {
        std::vector<double> d;
        if (kind == "sawtooth")
        {
            constexpr Index kHalf = 30;
            for (Index i = 0; i < n; ++i)
            {
                d.push_back(static_cast<double>(kHalf - std::abs(i % (2 * kHalf) - kHalf)));
            }
        }
        else
        {
            d = dimerisedDiagonal(n / 45 + 2, false);
            d.resize(static_cast<std::size_t>(n));
        }
        return withUnitCouplings(kind, d);
    }
    constexpr std::uint64_t kSeed = 2;
    constexpr Index kLeaf = 64;   // the D&C's leaf size
    constexpr Index kGlued = 21;  // block of the glued kind
    Band band;
    band.name = kind;
    band.n = n;
    band.d.assign(static_cast<std::size_t>(n), 0.0);
    band.e.assign(static_cast<std::size_t>(n), 0.0);
    band.f.assign(static_cast<std::size_t>(n), 0.0);
    for (Index i = 0; i < n; ++i)
    {
        double d = TestMatrix::element(kSeed, i, i);
        double first = i + 1 < n ? TestMatrix::element(kSeed, i, i + 1) : 0.0;
        double second = i + 2 < n ? TestMatrix::element(kSeed, i, i + 2) : 0.0;
        if (kind == "tridiagonal")
        {
            second = 0.0;
        }
        else if (kind == "split")
        {
            if ((i + 1) % kLeaf == 0)
            {
                first = second = 0.0;
            }
            if ((i + 2) % kLeaf == 0)
            {
                second = 0.0;
            }
        }
        else if (kind == "deflating")
        {
            d = 1.0;
            first *= 1e-15;
            second *= 1e-15;
        }
        else if (kind == "clustered")
        {
            d = std::floor(1.5 * d + 0.5);  // -1, 0 or 1
            first *= 1e-10;
            second *= 1e-10;
        }
        else if (kind == "glued")
        {
            const Index position = i % kGlued;
            d = static_cast<double>(std::abs(kGlued / 2 - position));
            first = position == kGlued - 1 ? 1e-8 : 1.0;
            second = position >= kGlued - 2 ? 1e-8 : 1.0;
        }
        else if (kind == "identity")
        {
            d = 1.0;
            first = second = 0.0;
        }
        else if (kind == "zero diagonal")
        {
            d = 0.0;
            first = second = 1.0;
        }
        band.d[static_cast<std::size_t>(i)] = d;
        if (i + 1 < n)
        {
            band.e[static_cast<std::size_t>(i)] = first;
        }
        if (i + 2 < n)
        {
            band.f[static_cast<std::size_t>(i)] = second;
        }
    }
    band.lambda = eigenvalues(band);
    return band;
}

TestBands::Band TestBands::reduce(const ProcessGrid &grid, Index n, std::vector<double> &a, Index ld,
                                  const std::string &name)
{
    Band band;
    band.name = name;
    band.n = n;
    const Index lde = Math::roundUp(n, 4);
    band.d.assign(static_cast<std::size_t>(n), 0.0);
    std::vector<double> e(static_cast<std::size_t>(2 * lde), 0.0);
    {
        PentadiagonalReduction reduction(grid, n, kReductionBlockSize, false);
        reduction.reduce(a.data(), ld, band.d.data(), e.data(), lde);
    }
    // As PentaSolver::solve: T(i, i+1) = e(i+1), T(i, i+2) = e(lde + i + 2).
    band.e.assign(static_cast<std::size_t>(n), 0.0);
    band.f.assign(static_cast<std::size_t>(n), 0.0);
    for (Index i = 0; i + 1 < n; ++i)
    {
        band.e[static_cast<std::size_t>(i)] = e[static_cast<std::size_t>(i + 1)];
    }
    for (Index i = 0; i + 2 < n; ++i)
    {
        band.f[static_cast<std::size_t>(i)] = e[static_cast<std::size_t>(lde + i + 2)];
    }
    return band;
}

std::vector<TestBands::Band> TestBands::all(const ProcessGrid &grid, Index n)
{
    std::vector<Band> result;
    const LocalLayout layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), kBackTransformBlockSize);
    const Index ld = layout.ld();

    for (const Spectrum &family : Spectrum::families())
    {
        const KnownSpectrumMatrix matrix(family.values(n), 3);
        std::vector<double> a = matrix.local(layout, ld);
        Band band = reduce(grid, n, a, ld, "reduced " + family.name());
        band.lambda = matrix.eigenvalues();
        result.push_back(std::move(band));
    }
    {
        std::vector<double> a(static_cast<std::size_t>(ld * layout.colCapacity()), 0.0);
        MinMatrix::fillLocal(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), a.data(), ld);
        Band band = reduce(grid, n, a, ld, "reduced min(i, j) + 1");
        band.lambda = MinMatrix::eigenvalues(n);
        result.push_back(std::move(band));
    }
    {
        std::vector<double> a = TestMatrix::local(n, 1, layout, ld);
        Band band = reduce(grid, n, a, ld, "reduced random");
        Checks::check(Verification::serialEigensystem(n, TestMatrix::full(n, 1), band.lambda, nullptr) == 0,
                      "DSYEVD of the test matrix failed");
        result.push_back(std::move(band));
    }
    for (const std::string &kind : directKinds())
    {
        result.push_back(direct(kind, n));
    }
    return result;
}

std::vector<double> TestBands::dense(const Band &band)
{
    const Index n = band.n;
    std::vector<double> t(static_cast<std::size_t>(n * n), 0.0);
    const auto at = [&t, n](Index i, Index j) -> double & { return t[static_cast<std::size_t>(i + j * n)]; };
    for (Index i = 0; i < n; ++i)
    {
        at(i, i) = band.d[static_cast<std::size_t>(i)];
        if (i + 1 < n)
        {
            at(i, i + 1) = at(i + 1, i) = band.e[static_cast<std::size_t>(i)];
        }
        if (i + 2 < n)
        {
            at(i, i + 2) = at(i + 2, i) = band.f[static_cast<std::size_t>(i)];
        }
    }
    return t;
}

std::vector<double> TestBands::eigenvalues(const Band &band)
{
    std::vector<double> w;
    Checks::check(Verification::serialEigensystem(band.n, dense(band), w, nullptr) == 0,
                  band.name + ": DSYEVD failed");
    return w;
}

}  // namespace EigenExa::Testing
