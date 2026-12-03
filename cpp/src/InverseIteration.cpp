/**
 * @file InverseIteration.cpp
 * @brief Bisection and inverse iteration for the pentadiagonal T: route P
 *        (see InverseIteration.hpp).
 */
#include "InverseIteration.hpp"

#include "EigenExa/Log.hpp"
#include "MPI.hpp"
#include "ProcessGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>

namespace EigenExa
{

InverseIteration::InverseIteration(const ProcessGrid &grid, Index n) :
    m_grid(grid),
    m_n(n)
{
    // nop.
}

InverseIteration::Interval InverseIteration::startInterval(const PentadiagonalBand &band)
{
    const Index n = band.n;
    Interval interval;
    if (n == 0)
    {
        return interval;
    }
    double low = std::numeric_limits<double>::infinity();
    double high = -low;
    for (Index i = 0; i < n; ++i)
    {
        // The off-diagonal entries of row i: e[i - 1], f[i - 2] and e[i], f[i]
        // (zero beyond the matrix: the band is zero-padded).
        double radius = std::abs(band.e[i]) + std::abs(band.f[i]);
        if (i >= 1)
        {
            radius += std::abs(band.e[i - 1]);
        }
        if (i >= 2)
        {
            radius += std::abs(band.f[i - 2]);
        }
        low = std::min(low, band.d[i] - radius);
        high = std::max(high, band.d[i] + radius);
    }
    interval.norm = std::max(std::abs(low), std::abs(high));
    const double margin = 2.0 * static_cast<double>(n) * kEps * interval.norm + bisectionPivmin(interval.norm);
    interval.low = low - margin;
    interval.high = high + margin;
    return interval;
}

bool InverseIteration::isCut(const PentadiagonalBand &band, Index i, double tau)
{
    return std::abs(band.e[i]) <= tau && std::abs(band.f[i]) <= tau && (i == 0 || std::abs(band.f[i - 1]) <= tau);
}

void InverseIteration::split(const PentadiagonalBand &band)
{
    const Index n = band.n;
    m_norm = startInterval(band).norm;
    const double tau = kEps * m_norm;
    m_d.assign(band.d, band.d + n);
    m_e.assign(band.e, band.e + n);
    m_f.assign(band.f, band.f + n);
    m_blocks.clear();
    Index first = 0;
    for (Index i = 0; i < n; ++i)
    {
        if (i + 1 < n && !isCut(band, i, tau))
        {
            continue;
        }
        if (i + 1 < n)
        {
            // The couplings across the cut; afterwards the block ending at row i is zero-padded.
            m_e[static_cast<std::size_t>(i)] = 0.0;
            m_f[static_cast<std::size_t>(i)] = 0.0;
            if (i >= 1)
            {
                m_f[static_cast<std::size_t>(i - 1)] = 0.0;
            }
        }
        Block block;
        block.first = first;
        block.end = i + 1;
        m_blocks.push_back(block);
        first = i + 1;
    }
    for (Block &block : m_blocks)
    {
        block.start = startInterval(blockBand(block));
    }
}

PentadiagonalBand InverseIteration::blockBand(const Block &block) const
{
    const auto first = static_cast<std::size_t>(block.first);
    return {block.size(), m_d.data() + first, m_e.data() + first, m_f.data() + first};
}

Index InverseIteration::blockOf(Index position) const
{
    const auto after = std::upper_bound(m_blocks.begin(), m_blocks.end(), position,
                                        [](Index p, const Block &block) { return p < block.first; });
    return static_cast<Index>(after - m_blocks.begin()) - 1;
}

double InverseIteration::bisectionPivmin(double norm)
{
    return kEps * kEps * std::max(norm, std::numeric_limits<double>::min() / (kEps * kEps));
}

double InverseIteration::bracketWidth(double norm)
{
    return 2.0 * kEps * norm;
}

Index InverseIteration::bracket(const PentadiagonalBand &band, const Interval &start, Index i, double &lower,
                                double &upper)
{
    const double pivmin = bisectionPivmin(start.norm);
    const double width = bracketWidth(start.norm);
    Index counts = 0;
    // Invariant: count(low) <= i < count(high).
    double low = start.low;
    double high = start.high;
    while (high - low > width)
    {
        const double middle = low + 0.5 * (high - low);
        if (!(low < middle && middle < high))
        {
            break;  // no double between low and high (B = 0)
        }
        ++counts;
        if (PentadiagonalKernels::count<double>(band, middle, pivmin) <= i)
        {
            low = middle;
        }
        else
        {
            high = middle;
        }
    }
    lower = low;
    upper = high;
    return counts;
}

Index InverseIteration::bisectRange(Index first, Index last, double *lower, double *upper) const
{
    Index counts = 0;
#pragma omp parallel for schedule(static) reduction(+ : counts)
    for (Index p = first; p < last; ++p)
    {
        const Block &block = m_blocks[static_cast<std::size_t>(blockOf(p))];
        counts += bracket(blockBand(block), block.start, p - block.first, lower[p - first], upper[p - first]);
    }
    return counts;
}

void InverseIteration::bisect(const PentadiagonalBand &band)
{
    const Index n = band.n;
    const MPI_Comm comm = m_grid.comm();
    split(band);

    // The same numbers on every process: all fail together, or none.
    if (!(m_norm <= 0.25 * std::numeric_limits<double>::max()))
    {
        Log::fail("InverseIteration: the bound of T's eigenvalues by Gershgorin's discs is not finite or too large "
                  "for the bisection (" + std::to_string(m_norm) + ")",
                  comm, 2);
    }
    for (const Block &block : m_blocks)
    {
        const PentadiagonalBand view = blockBand(block);
        const double pivmin = bisectionPivmin(block.start.norm);
        const Index belowLow = PentadiagonalKernels::count<double>(view, block.start.low, pivmin);
        const Index belowHigh = PentadiagonalKernels::count<double>(view, block.start.high, pivmin);
        if (belowLow != 0 || belowHigh != block.size())
        {
            Log::fail("InverseIteration: the counts at the ends of Gershgorin's interval of rows " +
                          std::to_string(block.first) + " .. " + std::to_string(block.end - 1) + " are " +
                          std::to_string(belowLow) + " and " + std::to_string(belowHigh) + " instead of 0 and " +
                          std::to_string(block.size()) + " (non-finite entries in T, or broken arithmetic)",
                      comm, 2);
        }
    }

    // Contiguous ranges of positions: process k does n k / p .. n (k + 1) / p - 1.
    const int processes = m_grid.size();
    std::vector<Index> counts(static_cast<std::size_t>(processes));
    std::vector<Index> displacements(static_cast<std::size_t>(processes));
    for (int k = 0; k < processes; ++k)
    {
        const Index first = n * k / processes;
        const Index last = n * (k + 1) / processes;
        displacements[static_cast<std::size_t>(k)] = first;
        counts[static_cast<std::size_t>(k)] = last - first;
    }
    const Index first = displacements[static_cast<std::size_t>(m_grid.rank())];
    const Index mine = counts[static_cast<std::size_t>(m_grid.rank())];
    std::vector<double> lower(static_cast<std::size_t>(mine));
    std::vector<double> upper(static_cast<std::size_t>(mine));
    m_bisectionCounts = bisectRange(first, first + mine, lower.data(), upper.data());

    m_lower.assign(static_cast<std::size_t>(n), 0.0);
    m_upper.assign(static_cast<std::size_t>(n), 0.0);
    MPI::allgatherv(lower.data(), m_lower.data(), counts.data(), displacements.data(), comm);
    MPI::allgatherv(upper.data(), m_upper.data(), counts.data(), displacements.data(), comm);
}

std::vector<InverseIteration::Run> InverseIteration::findGroups(const double *lower, const double *upper, Index n,
                                                                double norm)
{
    std::vector<Run> runs;
    const double gap = kGroupGap * kEps * norm;
    Index first = 0;
    for (Index i = 1; i <= n; ++i)
    {
        if (i == n || !(lower[i] - upper[i - 1] <= gap))
        {
            runs.push_back({first, i});
            first = i;
        }
    }
    return runs;
}

void InverseIteration::group()
{
    m_runs.clear();
    for (const Block &block : m_blocks)
    {
        const auto first = static_cast<std::size_t>(block.first);
        for (Run run : findGroups(m_lower.data() + first, m_upper.data() + first, block.size(), block.start.norm))
        {
            run.first += block.first;
            run.end += block.first;
            m_runs.push_back(run);
        }
    }
}

double InverseIteration::startValue(Index position, Index row)
{
    const auto splitMix64 = [](std::uint64_t x) {
        x += 0x9E3779B97F4A7C15ULL;
        x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
        x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
        return x ^ (x >> 31);
    };
    const std::uint64_t h = splitMix64(splitMix64(splitMix64(kStartSeed) ^ static_cast<std::uint64_t>(position)) ^
                                       static_cast<std::uint64_t>(row));
    // The 53 high bits as an integer in [0, 2^53), shifted to [-2^52, 2^52) and scaled by 2^-52: exact.
    const Index mantissa = static_cast<Index>(h >> 11) - (Index{1} << 52);
    return static_cast<double>(mantissa) * 0x1p-52;
}

InverseIteration::VectorStatistics InverseIteration::separatedVector(Index p, double *z, double &w) const
{
    const Block &block = m_blocks[static_cast<std::size_t>(blockOf(p))];
    const PentadiagonalBand band = blockBand(block);
    const Index n = block.size();
    const double norm = block.start.norm;
    const double low = m_lower[static_cast<std::size_t>(p)];
    const double high = m_upper[static_cast<std::size_t>(p)];
    const double middle = low + 0.5 * (high - low);

    // 1. Two steps of inverse iteration in double precision at the midpoint.
    const double pivmin = kEps * std::max(norm, std::numeric_limits<double>::min() / kEps);
    {
        PentadiagonalFactors<double> factors;
        PentadiagonalKernels::factorise<double>(band, middle, pivmin, factors);
        for (Index r = 0; r < n; ++r)
        {
            z[r] = startValue(p, block.first + r);
        }
        for (int step = 0; step < 2; ++step)
        {
            PentadiagonalKernels::solve<double>(factors, z);
            double squares = 0.0;
            for (Index r = 0; r < n; ++r)
            {
                squares += z[r] * z[r];
            }
            const double scale = 1.0 / std::sqrt(squares);
            for (Index r = 0; r < n; ++r)
            {
                z[r] *= scale;
            }
        }
    }

    // 2. Rayleigh quotient iteration in double-double.
    const DoubleDouble pivminDD(0x1p-105 * std::max(norm, std::numeric_limits<double>::min() / 0x1p-105));
    const double slack = (high - low) + 2.0 * kEps * norm;
    const DoubleDouble lowest = DoubleDouble(low) - DoubleDouble(slack);
    const DoubleDouble highest = DoubleDouble(high) + DoubleDouble(slack);
    const double target = kRayleighResidual * norm;
    std::vector<DoubleDouble> x(z, z + n);
    std::vector<DoubleDouble> y(static_cast<std::size_t>(n));
    PentadiagonalFactors<DoubleDouble> factors;
    DoubleDouble mu(middle);
    DoubleDouble rho;
    VectorStatistics statistics;
    for (int step = 0;; ++step)
    {
        PentadiagonalKernels::apply<DoubleDouble>(band, x.data(), y.data());
        DoubleDouble xy(0.0), xx(0.0);
        for (Index r = 0; r < n; ++r)
        {
            xy += x[static_cast<std::size_t>(r)] * y[static_cast<std::size_t>(r)];
            xx += x[static_cast<std::size_t>(r)] * x[static_cast<std::size_t>(r)];
        }
        rho = xy / xx;
        DoubleDouble squares(0.0);
        for (Index r = 0; r < n; ++r)
        {
            const DoubleDouble value = y[static_cast<std::size_t>(r)] - rho * x[static_cast<std::size_t>(r)];
            squares += value * value;
        }
        const double residual = DoubleDouble::sqrt(squares / xx).toDouble();
        statistics.residual = norm > 0.0 ? residual / norm : residual;
        if (residual <= target)
        {
            statistics.converged = true;
            break;
        }
        if (step == kMaxRayleighSteps)
        {
            break;
        }
        if (lowest < rho && rho < highest)
        {
            mu = rho;
        }
        PentadiagonalKernels::factorise<DoubleDouble>(band, mu, pivminDD, factors);
        PentadiagonalKernels::solve<DoubleDouble>(factors, x.data());
        DoubleDouble length(0.0);
        for (const DoubleDouble &value : x)
        {
            length += value * value;
        }
        length = DoubleDouble::sqrt(length);
        for (DoubleDouble &value : x)
        {
            value /= length;
        }
        ++statistics.steps;
    }
    w = rho.toDouble();
    for (Index r = 0; r < n; ++r)
    {
        z[r] = x[static_cast<std::size_t>(r)].toDouble();
    }
    return statistics;
}

InverseIteration::SeparatedStatistics InverseIteration::separated(double *z, Index ldz)
{
    m_w.assign(static_cast<std::size_t>(m_n), 0.0);
    std::vector<Index> singles;
    for (Index p = 0; p < m_n; ++p)
    {
        m_w[static_cast<std::size_t>(p)] =
            m_lower[static_cast<std::size_t>(p)] +
            0.5 * (m_upper[static_cast<std::size_t>(p)] - m_lower[static_cast<std::size_t>(p)]);
    }
    for (const Run &run : m_runs)
    {
        if (run.size() == 1)
        {
            singles.push_back(run.first);
        }
    }
    SeparatedStatistics total;
    const auto count = static_cast<Index>(singles.size());
#pragma omp parallel for schedule(dynamic)
    for (Index k = 0; k < count; ++k)
    {
        const Index p = singles[static_cast<std::size_t>(k)];
        const Block &block = m_blocks[static_cast<std::size_t>(blockOf(p))];
        double *column = z + p * ldz;
        std::fill(column, column + m_n, 0.0);
        double w = 0.0;
        const VectorStatistics statistics = separatedVector(p, column + block.first, w);
        m_w[static_cast<std::size_t>(p)] = w;
#pragma omp critical(InverseIterationSeparated)
        {
            ++total.vectors;
            total.steps += statistics.steps;
            total.mostSteps = std::max(total.mostSteps, statistics.steps);
            total.unconverged += statistics.converged ? 0 : 1;
            total.worstResidual = std::max(total.worstResidual, statistics.residual);
        }
    }
    return total;
}

std::vector<Index> InverseIteration::ascendingOrder(const std::vector<double> &w)
{
    std::vector<Index> order(w.size());
    for (std::size_t k = 0; k < order.size(); ++k)
    {
        order[k] = static_cast<Index>(k);
    }
    std::stable_sort(order.begin(), order.end(), [&w](Index a, Index b) {
        return w[static_cast<std::size_t>(a)] < w[static_cast<std::size_t>(b)];
    });
    return order;
}

}  // namespace EigenExa
