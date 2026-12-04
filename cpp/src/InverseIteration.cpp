/**
 * @file InverseIteration.cpp
 * @brief Bisection and inverse iteration for the pentadiagonal T: route P
 *        (see InverseIteration.hpp).
 */
#include "InverseIteration.hpp"

#include "EigenExa/Log.hpp"
#include "Lapack.hpp"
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
    const double margin = 2.0 * static_cast<double>(n) * kEps * interval.norm + countPivmin(kEps, interval.norm);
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

double InverseIteration::countPivmin(double eps, double norm)
{
    return std::max(eps * eps * norm, std::numeric_limits<double>::min());
}

double InverseIteration::solvePivmin(double eps, double norm)
{
    return std::max(eps * norm, std::numeric_limits<double>::min());
}

double InverseIteration::bracketWidth(double norm)
{
    return 2.0 * kEps * norm;
}

Index InverseIteration::bracket(const PentadiagonalBand &band, const Interval &start, Index i, double &lower,
                                double &upper)
{
    const double pivmin = countPivmin(kEps, start.norm);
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
        const double pivmin = countPivmin(kEps, block.start.norm);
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
    const double pivmin = solvePivmin(kEps, norm);
    {
        PentadiagonalFactors<double> factors;
        PentadiagonalKernels::factorise<double>(band, middle, pivmin, factors);
        for (Index r = 0; r < n; ++r)
        {
            z[r] = startValue(p, block.first + r);
        }
        for (int step = 0; step < kDoubleSteps; ++step)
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
    const DoubleDouble pivminDD(solvePivmin(kEpsDD, norm));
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

void InverseIteration::GroupStatistics::add(const GroupStatistics &other)
{
    vectors += other.vectors;
    countsDD += other.countsDD;
    countsQD += other.countsQD;
    widenings += other.widenings;
    factorisationsDD += other.factorisationsDD;
    solvesDD += other.solvesDD;
    products += other.products;
    factorisationsQD += other.factorisationsQD;
    quadDoubleVectors += other.quadDoubleVectors;
    mostSteps = std::max(mostSteps, other.mostSteps);
    unconverged += other.unconverged;
    notIsolated += other.notIsolated;
    nets += other.nets;
    netVectors += other.netVectors;
    largestNet = std::max(largestNet, other.largestNet);
    absorbed += other.absorbed;
    netSteps = std::max(netSteps, other.netSteps);
    blockGroups += other.blockGroups;
    blockVectors += other.blockVectors;
    largestBlock = std::max(largestBlock, other.largestBlock);
    blockSteps = std::max(blockSteps, other.blockSteps);
}

double InverseIteration::shiftDistance(double width, double norm, double eps)
{
    return std::max(kShiftWidths * width, kShiftFloor * eps * norm);
}

double InverseIteration::blockRho(const Run &run) const
{
    const Block &block = m_blocks[static_cast<std::size_t>(blockOf(run.first))];
    const double norm = block.start.norm;
    const double low = m_lower[static_cast<std::size_t>(run.first)];
    const double high = m_upper[static_cast<std::size_t>(run.end - 1)];
    double gap = kNoNeighbour * norm;
    if (run.first > block.first)
    {
        gap = std::min(gap, low - m_upper[static_cast<std::size_t>(run.first - 1)]);
    }
    if (run.end < block.end)
    {
        gap = std::min(gap, m_lower[static_cast<std::size_t>(run.end)] - high);
    }
    const double delta = shiftDistance(high - low, norm, kEps);
    if (!(gap > delta))
    {
        return std::numeric_limits<double>::infinity();
    }
    return (delta + (high - low)) / (gap - delta);
}

bool InverseIteration::takesBlockPath(const Run &run) const
{
    const Block &block = m_blocks[static_cast<std::size_t>(blockOf(run.first))];
    const Index c = run.size();
    return blockRho(run) <= kBlockRho && c <= kBlockPathCap &&
           static_cast<double>(block.size()) * static_cast<double>(c) * sizeof(double) <= kBlockBudget;
}

void InverseIteration::blockVectors(const Run &run, double *z, Index ldz, GroupStatistics &statistics)
{
    const Block &block = m_blocks[static_cast<std::size_t>(blockOf(run.first))];
    const PentadiagonalBand band = blockBand(block);
    const Index n = block.size();
    const Index c = run.size();
    const double norm = block.start.norm;
    const double low = m_lower[static_cast<std::size_t>(run.first)];
    const double high = m_upper[static_cast<std::size_t>(run.end - 1)];
    const double rho = blockRho(run);
    const int needed = static_cast<int>(std::ceil(std::log(kBlockDamping) / std::log(rho)));
    const int steps = std::min(kBlockMaxSteps, std::max(kMinSteps, needed)) + 1;
    const MPI_Comm comm = m_grid.comm();
    const Lapack::Int m = Lapack::toInt(n, "InverseIteration: block rows", comm);
    const Lapack::Int columns = Lapack::toInt(c, "InverseIteration: group size", comm);

    // One shift below the group, one factorisation in double-double.
    const DoubleDouble mu = DoubleDouble(low) - DoubleDouble(shiftDistance(high - low, norm, kEps));
    PentadiagonalFactors<DoubleDouble> factors;
    const DoubleDouble pivmin(solvePivmin(kEpsDD, norm));
    PentadiagonalKernels::factorise<DoubleDouble>(band, mu, pivmin, factors);

    // V: n x c, column j from the start vector of position run.first + j (L10).
    std::vector<double> v(static_cast<std::size_t>(n * c));
    for (Index j = 0; j < c; ++j)
    {
        for (Index r = 0; r < n; ++r)
        {
            v[static_cast<std::size_t>(r + j * n)] = startValue(run.first + j, block.first + r);
        }
    }
    std::vector<DoubleDouble> x(static_cast<std::size_t>(n));
    std::vector<double> tau(static_cast<std::size_t>(c));
    Lapack::Int lwork = -1, info = 0;
    double query = 0.0;
    dgeqrf_(&m, &columns, v.data(), &m, tau.data(), &query, &lwork, &info);
    double queryQ = 0.0;
    dorgqr_(&m, &columns, &columns, v.data(), &m, tau.data(), &queryQ, &lwork, &info);
    lwork = static_cast<Lapack::Int>(std::max({query, queryQ, 1.0}));
    std::vector<double> work(static_cast<std::size_t>(lwork));
    for (int step = 0; step < steps; ++step)
    {
        for (Index j = 0; j < c; ++j)
        {
            double *column = v.data() + j * n;
            for (Index r = 0; r < n; ++r)
            {
                x[static_cast<std::size_t>(r)] = DoubleDouble(column[r]);
            }
            PentadiagonalKernels::solve<DoubleDouble>(factors, x.data());
            DoubleDouble squares(0.0);
            for (const DoubleDouble &value : x)
            {
                squares += value * value;
            }
            const DoubleDouble length = DoubleDouble::sqrt(squares);
            for (Index r = 0; r < n; ++r)
            {
                column[r] = (x[static_cast<std::size_t>(r)] / length).toDouble();
            }
        }
        dgeqrf_(&m, &columns, v.data(), &m, tau.data(), work.data(), &lwork, &info);
        dorgqr_(&m, &columns, &columns, v.data(), &m, tau.data(), work.data(), &lwork, &info);
    }

    // Rayleigh-Ritz: H = V^T (T - mu I) V, column by column of (T - mu I) V in double-double.
    std::vector<double> h(static_cast<std::size_t>(c * c));
    std::vector<DoubleDouble> y(static_cast<std::size_t>(n));
    std::vector<double> r(static_cast<std::size_t>(n));
    const char transpose = 'T';
    const Lapack::Int one = 1;
    const double alpha = 1.0, beta = 0.0;
    for (Index j = 0; j < c; ++j)
    {
        const double *column = v.data() + j * n;
        for (Index k = 0; k < n; ++k)
        {
            x[static_cast<std::size_t>(k)] = DoubleDouble(column[k]);
        }
        PentadiagonalKernels::apply<DoubleDouble>(band, x.data(), y.data());
        for (Index k = 0; k < n; ++k)
        {
            r[static_cast<std::size_t>(k)] =
                (y[static_cast<std::size_t>(k)] - mu * x[static_cast<std::size_t>(k)]).toDouble();
        }
        dgemv_(&transpose, &m, &columns, &alpha, v.data(), &m, r.data(), &one, &beta, h.data() + j * c, &one, 1);
    }
    for (Index j = 0; j < c; ++j)
    {
        for (Index i = 0; i < j; ++i)
        {
            const double mean = 0.5 * (h[static_cast<std::size_t>(i + j * c)] + h[static_cast<std::size_t>(j + i * c)]);
            h[static_cast<std::size_t>(i + j * c)] = mean;
            h[static_cast<std::size_t>(j + i * c)] = mean;
        }
    }
    std::vector<double> theta(static_cast<std::size_t>(c));
    Lapack::Int lworkE = -1, liworkE = -1, iworkQuery = 0;
    double workQuery = 0.0;
    dsyevd_("V", "U", &columns, h.data(), &columns, theta.data(), &workQuery, &lworkE, &iworkQuery, &liworkE, &info,
            1, 1);
    lworkE = static_cast<Lapack::Int>(workQuery);
    liworkE = iworkQuery;
    std::vector<double> workE(static_cast<std::size_t>(std::max<Lapack::Int>(lworkE, 1)));
    std::vector<Lapack::Int> iworkE(static_cast<std::size_t>(std::max<Lapack::Int>(liworkE, 1)));
    dsyevd_("V", "U", &columns, h.data(), &columns, theta.data(), workE.data(), &lworkE, iworkE.data(), &liworkE,
            &info, 1, 1);

    // Z(block rows, run's columns) := V Y; the eigenvalues mu + theta.
    for (Index j = run.first; j < run.end; ++j)
    {
        std::fill(z + j * ldz, z + j * ldz + m_n, 0.0);
    }
    const Lapack::Int ldzInt = Lapack::toInt(ldz, "InverseIteration: ldz", comm);
    dgemm_("N", "N", &m, &columns, &columns, &alpha, v.data(), &m, h.data(), &columns, &beta,
           z + run.first * ldz + block.first, &ldzInt, 1, 1);

    // Gram-Schmidt twice in double-double (Q28): column j against the final columns before it.
    for (Index j = 0; j < c; ++j)
    {
        double *column = z + (run.first + j) * ldz + block.first;
        for (Index k = 0; k < n; ++k)
        {
            x[static_cast<std::size_t>(k)] = DoubleDouble(column[k]);
        }
        for (int pass = 0; pass < 2; ++pass)
        {
            for (Index i = 0; i < j; ++i)
            {
                const double *earlier = z + (run.first + i) * ldz + block.first;
                DoubleDouble dot(0.0);
                for (Index k = 0; k < n; ++k)
                {
                    dot += x[static_cast<std::size_t>(k)] * earlier[k];
                }
                for (Index k = 0; k < n; ++k)
                {
                    x[static_cast<std::size_t>(k)] -= dot * earlier[k];
                }
            }
        }
        DoubleDouble squares(0.0);
        for (const DoubleDouble &value : x)
        {
            squares += value * value;
        }
        const DoubleDouble length = DoubleDouble::sqrt(squares);
        for (Index k = 0; k < n; ++k)
        {
            column[k] = (x[static_cast<std::size_t>(k)] / length).toDouble();
        }
    }
    for (Index j = 0; j < c; ++j)
    {
        const DoubleDouble eigenvalue = mu + DoubleDouble(theta[static_cast<std::size_t>(j)]);
        m_w[static_cast<std::size_t>(run.first + j)] = eigenvalue.toDouble();
    }
    ++statistics.blockGroups;
    statistics.blockVectors += c;
    statistics.largestBlock = std::max(statistics.largestBlock, c);
    statistics.blockSteps = std::max(statistics.blockSteps, steps);
}

InverseIteration::Isolation InverseIteration::isolate(Index p, GroupStatistics &statistics) const
{
    const Block &block = m_blocks[static_cast<std::size_t>(blockOf(p))];
    const PentadiagonalBand band = blockBand(block);
    const Index i = p - block.first;
    const double norm = block.start.norm;
    const DoubleDouble pivminDD(countPivmin(kEpsDD, norm));
    const QuadDouble pivminQD(countPivmin(kEpsQD, norm));
    const QuadDouble limit(kIsolationLimit * norm);
    const QuadDouble floor(kIsolationFloor * norm);

    // The count at x in the current precision; in double-double at x rounded to a double-double, which then is x.
    bool quad = false;
    const auto count = [&](QuadDouble &x) {
        if (quad)
        {
            ++statistics.countsQD;
            return PentadiagonalKernels::count<QuadDouble>(band, x, pivminQD);
        }
        const DoubleDouble rounded = x.toDoubleDouble();
        x = QuadDouble(rounded);
        ++statistics.countsDD;
        return PentadiagonalKernels::count<DoubleDouble>(band, rounded, pivminDD);
    };
    // Counts at both ends; widen by w, 2 w, 4 w, ... until count(lo) <= i < count(hi) in this precision.
    QuadDouble lo(m_lower[static_cast<std::size_t>(p)]), hi(m_upper[static_cast<std::size_t>(p)]);
    Index countLo = 0, countHi = 0;
    const auto establish = [&]() {
        QuadDouble step = hi - lo;
        countLo = count(lo);
        countHi = count(hi);
        while (countLo > i || countHi <= i)
        {
            ++statistics.widenings;
            if (countLo > i)
            {
                lo = lo - step;
                countLo = count(lo);
            }
            if (countHi <= i)
            {
                hi = hi + step;
                countHi = count(hi);
            }
            step = step + step;
        }
    };
    establish();

    Isolation isolation;
    while (true)
    {
        QuadDouble width = hi - lo;
        if (!quad && width <= limit)
        {
            quad = true;
            establish();
            width = hi - lo;
        }
        if (countLo == i && countHi == i + 1)
        {
            // Alone; and in [lo - w, hi + w)?
            QuadDouble below = lo - width;
            QuadDouble above = hi + width;
            if (count(below) == i && count(above) == i + 1)
            {
                isolation.isolated = true;
                isolation.distance = std::min((lo - below).toDouble(), (above - hi).toDouble());
                break;
            }
        }
        if (width <= floor)
        {
            break;  // not isolated: the safety net (S8b)
        }
        QuadDouble middle = lo + (hi - lo) * 0.5;
        const Index c = count(middle);
        if (!(lo < middle && middle < hi))
        {
            break;  // cannot happen above the floor; as a guard against an endless loop
        }
        if (c <= i)
        {
            lo = middle;
            countLo = c;
        }
        else
        {
            hi = middle;
            countHi = c;
        }
    }
    isolation.lo = lo;
    isolation.hi = hi;
    return isolation;
}

void InverseIteration::groupVector(Index p, const Isolation &isolation, double *z, double &w,
                                   GroupStatistics &statistics) const
{
    const Block &block = m_blocks[static_cast<std::size_t>(blockOf(p))];
    const PentadiagonalBand band = blockBand(block);
    const Index n = block.size();
    const Index i = p - block.first;
    const double norm = block.start.norm;
    const double distance = isolation.distance;
    const double target = std::max(kStopAngle * distance, kResidual212 * norm);
    QuadDouble lo = isolation.lo, hi = isolation.hi;

    std::vector<QuadDouble> x(static_cast<std::size_t>(n)), y(static_cast<std::size_t>(n));
    for (Index r = 0; r < n; ++r)
    {
        x[static_cast<std::size_t>(r)] = QuadDouble(startValue(p, block.first + r));
    }
    // T x, rho = x^T T x / x^T x and ||T x - rho x|| / ||x||; the residual's components into r (if not null).
    QuadDouble rho;
    const auto residual = [&](std::vector<DoubleDouble> *r) {
        PentadiagonalKernels::apply<QuadDouble>(band, x.data(), y.data());
        ++statistics.products;
        QuadDouble xy(0.0), xx(0.0);
        for (Index k = 0; k < n; ++k)
        {
            const QuadDouble &xk = x[static_cast<std::size_t>(k)];
            xy += xk * y[static_cast<std::size_t>(k)];
            xx += xk * xk;
        }
        rho = xy / xx;
        double squares = 0.0;
        for (Index k = 0; k < n; ++k)
        {
            const QuadDouble value = y[static_cast<std::size_t>(k)] - rho * x[static_cast<std::size_t>(k)];
            const double rounded = value.toDouble();
            squares += rounded * rounded;
            if (r != nullptr)
            {
                (*r)[static_cast<std::size_t>(k)] = value.toDoubleDouble();
            }
        }
        return std::sqrt(squares / xx.toDouble());
    };
    // x := x / ||x|| (approximately: only the scale of the next step).
    const auto rescale = [&]() {
        double squares = 0.0;
        for (const QuadDouble &value : x)
        {
            squares += value.x[0] * value.x[0];
        }
        const double scale = 1.0 / std::sqrt(squares);
        for (QuadDouble &value : x)
        {
            value = value * scale;
        }
    };

    int steps = 0;
    bool converged = false;
    if (distance >= kRefineGap * norm)
    {
        // Residual inverse iteration: the shift, narrowed with double-double counts, fixed.
        const DoubleDouble pivminCount(countPivmin(kEpsDD, norm));
        const QuadDouble narrow(std::max(kRefineNarrowing * distance, kRefineFloor * norm));
        while (hi - lo > narrow)
        {
            const DoubleDouble middle = (lo + (hi - lo) * 0.5).toDoubleDouble();
            ++statistics.countsDD;
            if (PentadiagonalKernels::count<DoubleDouble>(band, middle, pivminCount) > i)
            {
                hi = QuadDouble(middle);
            }
            else
            {
                lo = QuadDouble(middle);
            }
        }
        const DoubleDouble sigma = (lo + (hi - lo) * 0.5).toDoubleDouble();
        PentadiagonalFactors<DoubleDouble> factors;
        PentadiagonalKernels::factorise<DoubleDouble>(band, sigma, DoubleDouble(solvePivmin(kEpsDD, norm)), factors);
        ++statistics.factorisationsDD;
        std::vector<DoubleDouble> r(static_cast<std::size_t>(n));
        while (true)
        {
            if (residual(&r) <= target)
            {
                converged = true;
                break;
            }
            if (steps == kMaxSteps212)
            {
                break;
            }
            PentadiagonalKernels::solve<DoubleDouble>(factors, r.data());
            ++statistics.solvesDD;
            for (Index k = 0; k < n; ++k)
            {
                const DoubleDouble &delta = r[static_cast<std::size_t>(k)];
                x[static_cast<std::size_t>(k)] -= QuadDouble(delta);
            }
            rescale();
            ++steps;
        }
    }
    else
    {
        // Rayleigh quotient iteration in quad-double, the shift kept near eigenvalue i. First the interval
        // narrowed to kRefineNarrowing d with counts in double-double above kIsolationLimit ||B||, in quad-double
        // below: from the isolation's interval (w about d) the midpoint can lie as near to a neighbour as to
        // eigenvalue i.
        ++statistics.quadDoubleVectors;
        const QuadDouble narrow(kRefineNarrowing * distance);
        const QuadDouble limit(kIsolationLimit * norm);
        const DoubleDouble pivminDD(countPivmin(kEpsDD, norm));
        const QuadDouble pivminQD(countPivmin(kEpsQD, norm));
        while (hi - lo > narrow)
        {
            QuadDouble middle = lo + (hi - lo) * 0.5;
            Index c = 0;
            if (hi - lo > limit)
            {
                const DoubleDouble rounded = middle.toDoubleDouble();
                middle = QuadDouble(rounded);
                ++statistics.countsDD;
                c = PentadiagonalKernels::count<DoubleDouble>(band, rounded, pivminDD);
            }
            else
            {
                ++statistics.countsQD;
                c = PentadiagonalKernels::count<QuadDouble>(band, middle, pivminQD);
            }
            if (c > i)
            {
                hi = middle;
            }
            else
            {
                lo = middle;
            }
        }
        const QuadDouble pivmin(solvePivmin(kEpsQD, norm));
        const QuadDouble slack(std::min((hi - lo).toDouble(), kShiftSlack * distance));
        const QuadDouble lowest = lo - slack, highest = hi + slack;
        QuadDouble mu = lo + (hi - lo) * 0.5;
        PentadiagonalFactors<QuadDouble> factors;
        while (true)
        {
            if (steps == kMaxSteps212)
            {
                break;
            }
            PentadiagonalKernels::factorise<QuadDouble>(band, mu, pivmin, factors);
            PentadiagonalKernels::solve<QuadDouble>(factors, x.data());
            ++statistics.factorisationsQD;
            rescale();
            if (residual(nullptr) <= target)
            {
                converged = true;
                ++steps;
                break;
            }
            if (lowest < rho && rho < highest)
            {
                mu = rho;
            }
            ++steps;
        }
    }

    // The vector normalised in quad-double, rounded to double.
    QuadDouble xx(0.0);
    for (const QuadDouble &value : x)
    {
        xx += value * value;
    }
    const QuadDouble length = QuadDouble::sqrt(xx);
    for (Index k = 0; k < n; ++k)
    {
        z[k] = (x[static_cast<std::size_t>(k)] / length).toDouble();
    }
    w = rho.toDouble();
    ++statistics.vectors;
    statistics.mostSteps = std::max(statistics.mostSteps, steps);
    statistics.unconverged += converged ? 0 : 1;
}

std::vector<InverseIteration::NetGroup> InverseIteration::netGroups(const Run &run,
                                                                   const std::vector<Isolation> &isolations,
                                                                   GroupStatistics &statistics) const
{
    const Block &block = m_blocks[static_cast<std::size_t>(blockOf(run.first))];
    const double norm = block.start.norm;
    const Index k = run.size();
    const QuadDouble gap(kNetGap * norm);
    const auto at = [&isolations](Index j) -> const Isolation & { return isolations[static_cast<std::size_t>(j)]; };

    // 1. Ranges [s, t) of the run's members (0 .. k-1) whose eigenvalues lie closer than kNetGap ||B||.
    std::vector<std::pair<Index, Index>> ranges;
    Index first = 0;
    for (Index j = 1; j <= k; ++j)
    {
        if (j < k && at(j).hi - at(j - 1).lo <= gap)
        {
            continue;
        }
        ranges.emplace_back(first, j);
        first = j;
    }
    // A position not isolated but alone in its range (possible only through the widenings): to its nearer
    // neighbour.
    bool changed = true;
    while (changed)
    {
        changed = false;
        for (std::size_t r = 0; r < ranges.size() && ranges.size() > 1; ++r)
        {
            const auto [s, t] = ranges[r];
            if (t - s == 1 && !at(s).isolated)
            {
                const bool down = r + 1 == ranges.size() ||
                                  (r > 0 && (at(s).lo - at(s - 1).hi).toDouble() <= (at(t).lo - at(s).hi).toDouble());
                const std::size_t into = down ? r - 1 : r;
                ranges[into] = {ranges[into].first, ranges[into + 1].second};
                ranges.erase(ranges.begin() + static_cast<std::ptrdiff_t>(into) + 1);
                changed = true;
                break;
            }
        }
    }

    // 2. Margins: the interval of a range, its distances to the next intervals, its rho.
    const double infinity = std::numeric_limits<double>::infinity();
    const auto interval = [&](std::pair<Index, Index> range, QuadDouble &lo, QuadDouble &hi) {
        lo = at(range.first).lo;
        hi = at(range.first).hi;
        for (Index j = range.first + 1; j < range.second; ++j)
        {
            lo = at(j).lo < lo ? at(j).lo : lo;
            hi = at(j).hi > hi ? at(j).hi : hi;
        }
    };
    const auto rhoOf = [&](std::size_t r) {
        QuadDouble lo, hi;
        interval(ranges[r], lo, hi);
        const auto [s, t] = ranges[r];
        double below = infinity, above = infinity;
        if (s > 0)
        {
            below = (lo - at(s - 1).hi).toDouble();
        }
        else if (run.first > block.first)
        {
            below = (lo - QuadDouble(m_upper[static_cast<std::size_t>(run.first - 1)])).toDouble();
        }
        if (t < k)
        {
            above = (at(t).lo - hi).toDouble();
        }
        else if (run.end < block.end)
        {
            above = (QuadDouble(m_lower[static_cast<std::size_t>(run.end)]) - hi).toDouble();
        }
        const double width = (hi - lo).toDouble();
        const double delta = shiftDistance(width, norm, kEpsQD);
        if (!(below > delta))
        {
            return infinity;
        }
        return std::max((delta + width) / (below - delta), (delta + width) / (above + width + delta));
    };
    std::size_t r = 0;
    while (r < ranges.size())
    {
        if (ranges[r].second - ranges[r].first == 1 || rhoOf(r) <= kBlockRho)
        {
            ++r;
            continue;
        }
        const bool hasBelow = r > 0, hasAbove = r + 1 < ranges.size();
        if (!hasBelow && !hasAbove)
        {
            break;  // 3., below
        }
        // The nearer neighbour.
        bool down = hasBelow;
        if (hasBelow && hasAbove)
        {
            QuadDouble lo, hi;
            interval(ranges[r], lo, hi);
            down = (lo - at(ranges[r].first - 1).hi).toDouble() <= (at(ranges[r].second).lo - hi).toDouble();
        }
        const std::size_t into = down ? r - 1 : r;
        ranges[into] = {ranges[into].first, ranges[into + 1].second};
        ranges.erase(ranges.begin() + static_cast<std::ptrdiff_t>(into) + 1);
        ++statistics.absorbed;
        r = into > 0 ? into - 1 : 0;  // the merged range's neighbours look again
    }

    // 3. Sub-groups that cannot be computed; the result.
    std::vector<NetGroup> result;
    for (std::size_t q = 0; q < ranges.size(); ++q)
    {
        NetGroup net;
        net.first = run.first + ranges[q].first;
        net.end = run.first + ranges[q].second;
        if (net.end - net.first > 1)
        {
            QuadDouble lo, hi;
            interval(ranges[q], lo, hi);
            net.rho = rhoOf(q);
            const double width = (hi - lo).toDouble();
            if (!(net.rho <= kBlockRho) || width > kEps * norm)
            {
                Log::fail("InverseIteration: " + std::to_string(net.end - net.first) + " eigenvalues of rows " +
                              std::to_string(block.first) + " .. " + std::to_string(block.end - 1) +
                              " closer than quad-double separates cannot be computed: their sub-group is " +
                              (width > kEps * norm ? "wider than eps ||B||" : "too close to its neighbours") +
                              " (an input built against the safety net; optimisation.md, Q26). Use the "
                              "divide-and-conquer stage.",
                          m_grid.comm(), 2);
            }
        }
        result.push_back(net);
    }
    return result;
}

void InverseIteration::netVectors(const NetGroup &net, const QuadDouble &lo, const QuadDouble &hi, double *z,
                                  Index ldz, GroupStatistics &statistics)
{
    const Block &block = m_blocks[static_cast<std::size_t>(blockOf(net.first))];
    const PentadiagonalBand band = blockBand(block);
    const Index n = block.size();
    const double norm = block.start.norm;
    // The shift below the sub-group, as netGroups measured its margin.
    const QuadDouble delta(shiftDistance((hi - lo).toDouble(), norm, kEpsQD));
    const QuadDouble pivmin(solvePivmin(kEpsQD, norm));
    PentadiagonalFactors<QuadDouble> factors;
    PentadiagonalKernels::factorise<QuadDouble>(band, lo - delta, pivmin, factors);
    ++statistics.factorisationsQD;
    // rho^steps <= kNetDamping, at least kMinSteps.
    int steps = kMinSteps;
    if (net.rho > 0.0)
    {
        steps = std::max(steps, static_cast<int>(std::ceil(std::log(kNetDamping) / std::log(net.rho))));
    }
    const Index size = net.end - net.first;
    const auto row = static_cast<std::size_t>(block.first);
    std::vector<std::vector<QuadDouble>> vectors;
    std::vector<QuadDouble> y(static_cast<std::size_t>(n));
    for (Index start = 0; start < size; start += kNetBlock)
    {
        const Index count = std::min(kNetBlock, size - start);
        vectors.assign(static_cast<std::size_t>(count), std::vector<QuadDouble>(static_cast<std::size_t>(n)));
        for (Index j = 0; j < count; ++j)
        {
            for (Index r = 0; r < n; ++r)
            {
                vectors[static_cast<std::size_t>(j)][static_cast<std::size_t>(r)] =
                    QuadDouble(startValue(net.first + start + j, block.first + r));
            }
        }
        for (int step = 0; step < steps; ++step)
        {
            for (Index j = 0; j < count; ++j)
            {
                std::vector<QuadDouble> &v = vectors[static_cast<std::size_t>(j)];
                PentadiagonalKernels::solve<QuadDouble>(factors, v.data());
                for (int pass = 0; pass < 2; ++pass)
                {
                    // Against the earlier blocks, as stored in Z.
                    for (Index q = net.first; q < net.first + start; ++q)
                    {
                        const double *zq = z + q * ldz + row;
                        QuadDouble dot(0.0);
                        for (Index r = 0; r < n; ++r)
                        {
                            dot += v[static_cast<std::size_t>(r)] * zq[r];
                        }
                        for (Index r = 0; r < n; ++r)
                        {
                            v[static_cast<std::size_t>(r)] -= dot * zq[r];
                        }
                    }
                    // Against this block's vectors before it.
                    for (Index i = 0; i < j; ++i)
                    {
                        const std::vector<QuadDouble> &u = vectors[static_cast<std::size_t>(i)];
                        QuadDouble dot(0.0);
                        for (Index r = 0; r < n; ++r)
                        {
                            dot += v[static_cast<std::size_t>(r)] * u[static_cast<std::size_t>(r)];
                        }
                        for (Index r = 0; r < n; ++r)
                        {
                            v[static_cast<std::size_t>(r)] -= dot * u[static_cast<std::size_t>(r)];
                        }
                    }
                }
                QuadDouble squares(0.0);
                for (const QuadDouble &value : v)
                {
                    squares += value * value;
                }
                const QuadDouble length = QuadDouble::sqrt(squares);
                for (QuadDouble &value : v)
                {
                    value /= length;
                }
            }
        }
        // Into Z, and the Rayleigh quotients as the eigenvalues.
        for (Index j = 0; j < count; ++j)
        {
            const std::vector<QuadDouble> &v = vectors[static_cast<std::size_t>(j)];
            PentadiagonalKernels::apply<QuadDouble>(band, v.data(), y.data());
            ++statistics.products;
            QuadDouble vy(0.0);
            for (Index r = 0; r < n; ++r)
            {
                vy += v[static_cast<std::size_t>(r)] * y[static_cast<std::size_t>(r)];
            }
            const Index p = net.first + start + j;
            m_w[static_cast<std::size_t>(p)] = vy.toDouble();
            double *column = z + p * ldz;
            for (Index r = 0; r < n; ++r)
            {
                column[row + static_cast<std::size_t>(r)] = v[static_cast<std::size_t>(r)].toDouble();
            }
        }
    }
    ++statistics.nets;
    statistics.netVectors += size;
    statistics.largestNet = std::max(statistics.largestNet, size);
    statistics.netSteps = std::max(statistics.netSteps, steps);
}

InverseIteration::GroupStatistics InverseIteration::grouped(double *z, Index ldz)
{
    // The groups of the block path; the positions of the others, and their isolations.
    std::vector<Run> blockRuns;
    std::vector<Run> runs212;
    std::vector<Index> positions;
    for (const Run &run : m_runs)
    {
        if (run.size() < 2)
        {
            continue;
        }
        if (m_blockPath && takesBlockPath(run))
        {
            blockRuns.push_back(run);
            continue;
        }
        runs212.push_back(run);
        for (Index p = run.first; p < run.end; ++p)
        {
            positions.push_back(p);
        }
    }
    const auto count = static_cast<Index>(positions.size());
    std::vector<Isolation> isolations(static_cast<std::size_t>(count));
    GroupStatistics total;
#pragma omp parallel for schedule(dynamic)
    for (Index k = 0; k < count; ++k)
    {
        GroupStatistics statistics;
        isolations[static_cast<std::size_t>(k)] = isolate(positions[static_cast<std::size_t>(k)], statistics);
        statistics.notIsolated += isolations[static_cast<std::size_t>(k)].isolated ? 0 : 1;
#pragma omp critical(InverseIterationGrouped)
        total.add(statistics);
    }

    // The sub-groups of the safety net, group by group (the same on every process: the isolations are).
    std::vector<NetGroup> items;
    std::vector<Index> offsets;  // of each item's first position in positions
    {
        Index offset = 0;
        for (const Run &run : runs212)
        {
            const std::vector<Isolation> slice(isolations.begin() + offset,
                                               isolations.begin() + offset + run.size());
            for (const NetGroup &net : netGroups(run, slice, total))
            {
                items.push_back(net);
                offsets.push_back(offset + (net.first - run.first));
            }
            offset += run.size();
        }
    }

    // The vectors: single positions and sub-groups.
    const auto itemCount = static_cast<Index>(items.size());
#pragma omp parallel for schedule(dynamic)
    for (Index k = 0; k < itemCount; ++k)
    {
        const NetGroup &item = items[static_cast<std::size_t>(k)];
        const Index offset = offsets[static_cast<std::size_t>(k)];
        GroupStatistics statistics;
        for (Index p = item.first; p < item.end; ++p)
        {
            std::fill(z + p * ldz, z + p * ldz + m_n, 0.0);
        }
        if (item.end - item.first == 1)
        {
            const Block &block = m_blocks[static_cast<std::size_t>(blockOf(item.first))];
            double w = 0.0;
            groupVector(item.first, isolations[static_cast<std::size_t>(offset)], z + item.first * ldz + block.first,
                        w, statistics);
            m_w[static_cast<std::size_t>(item.first)] = w;
        }
        else
        {
            QuadDouble lo = isolations[static_cast<std::size_t>(offset)].lo;
            QuadDouble hi = isolations[static_cast<std::size_t>(offset)].hi;
            for (Index j = 1; j < item.end - item.first; ++j)
            {
                const Isolation &isolation = isolations[static_cast<std::size_t>(offset + j)];
                lo = isolation.lo < lo ? isolation.lo : lo;
                hi = isolation.hi > hi ? isolation.hi : hi;
            }
            netVectors(item, lo, hi, z, ldz, statistics);
        }
#pragma omp critical(InverseIterationGrouped)
        total.add(statistics);
    }

    // The groups of the block path, each on one thread.
    const auto blockCount = static_cast<Index>(blockRuns.size());
#pragma omp parallel for schedule(dynamic)
    for (Index k = 0; k < blockCount; ++k)
    {
        GroupStatistics statistics;
        blockVectors(blockRuns[static_cast<std::size_t>(k)], z, ldz, statistics);
#pragma omp critical(InverseIterationGrouped)
        total.add(statistics);
    }

#ifndef NDEBUG
    // Q24 (c): every sub-group's vectors against all vectors of their group, in double-double.
    for (const NetGroup &net : items)
    {
        if (net.end - net.first < 2)
        {
            continue;
        }
        const Run &run = *std::find_if(m_runs.begin(), m_runs.end(),
                                       [&net](const Run &candidate) { return candidate.end > net.first; });
        double worst = 0.0;
        for (Index j = net.first; j < net.end; ++j)
        {
            for (Index q = run.first; q < run.end; ++q)
            {
                DoubleDouble dot(0.0);
                for (Index r = 0; r < m_n; ++r)
                {
                    dot += DoubleDouble::twoProduct(z[j * ldz + r], z[q * ldz + r]);
                }
                worst = std::max(worst, std::abs(dot.toDouble() - (j == q ? 1.0 : 0.0)));
            }
        }
        if (!(worst <= kNetCheck))
        {
            Log::fail("InverseIteration: the check of the safety net failed (rows " + std::to_string(net.first) +
                          " .. " + std::to_string(net.end - 1) + ": " + std::to_string(worst) + ")",
                      m_grid.comm(), 2);
        }
    }
#endif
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
