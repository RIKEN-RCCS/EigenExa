/**
 * @file BisectAndInvIter.cpp
 * @brief Bisection and inverse iteration (B&II) for the pentadiagonal T: route P
 *        (see BisectAndInvIter.hpp).
 */
#include "BisectAndInvIter.hpp"

#include "EigenExa/Log.hpp"
#include "Lapack.hpp"
#include "Math.hpp"
#include "MPI.hpp"
#include "ProcessGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <limits>
#include <queue>
#include <string>
#include <utility>

namespace EigenExa
{

BisectAndInvIter::BisectAndInvIter(const ProcessGrid &grid, Index n, bool timed, std::size_t roundBytes) :
    m_grid(grid),
    m_n(n),
    m_timed(timed),
    m_roundBatch(roundBatch(n, roundBytes))
{
    // nop.
}

Index BisectAndInvIter::roundBatch(Index n, std::size_t roundBytes)
{
    const std::size_t perVector = static_cast<std::size_t>(kRoundShare) * sizeof(double) *
                                  static_cast<std::size_t>(std::max<Index>(n, 1));
    return std::clamp(static_cast<Index>(roundBytes / perVector), Index{1}, kExchangeBatch);
}

std::size_t BisectAndInvIter::workspaceBytes(const GridPlace &grid, Index n, int threads, std::size_t roundBytes)
{
    constexpr std::size_t kDouble = sizeof(double);
    constexpr std::size_t kDD = sizeof(DoubleDouble);
    constexpr std::size_t kQD = sizeof(QuadDouble);
    const auto size = static_cast<std::size_t>(n);
    const auto processes = static_cast<std::size_t>(grid.size());
    const auto threadCount = static_cast<std::size_t>(threads);
    const auto localRows = static_cast<std::size_t>(rowsIn(0, n, grid.myRow, grid.rows));
    const auto rowsPerProcess = static_cast<std::size_t>(Math::ceilDiv(n, Index{grid.rows}));

    // The arrays of every position (on every process): m_d, m_e, m_f, m_lower, m_upper, m_w; m_column, m_runs,
    // m_blocks; the items of plan() and their rounds (assign(), itemsOf); the isolations (as if every position
    // took the 212-bit path); order() and arrange(): their permutations and the moves.
    const std::size_t positions = size * (6 * kDouble + sizeof(Index) + sizeof(Run) + sizeof(Block) + sizeof(Item) +
                                          sizeof(int) + 2 * sizeof(Index) + sizeof(Isolation) + 6 * sizeof(Index) +
                                          sizeof(Move) + 1);
    // Per thread, the dearest path's vectors and factors: a separated eigenvalue (double-double factors, x and y),
    // the 212-bit path (quad-double factors, x and y, the double-double residual), a sub-group of the net
    // (quad-double factors, kNetBlock quad-double vectors and y), and a group of the block path (its factors in
    // double-double, x and y in double-double, r, H and its eigenvectors, kInPlaceRows rows of V; V itself is the
    // group's part of the round's buffer, Q43; LAPACK's work is small).
    const auto blockColumns = static_cast<std::size_t>(std::clamp<double>(
        std::floor(kBlockBudget / static_cast<double>(kDouble * std::max<std::size_t>(size, 1))), 1.0,
        static_cast<double>(std::min(kBlockPathCap, std::max<Index>(n, 1)))));
    const std::size_t separatedBytes = size * (7 * kDD + 2 * kDD);
    const std::size_t bits212Bytes = size * (7 * kQD + 2 * kQD + kDD);
    const std::size_t netBytes = size * (7 * kQD + static_cast<std::size_t>(kNetBlock) * kQD + kQD);
    const std::size_t blockBytes = size * (7 * kDD + 2 * kDD + kDouble) +
                                   blockColumns * blockColumns * kDouble * 2 +
                                   static_cast<std::size_t>(kInPlaceRows) * blockColumns * kDouble;
    const std::size_t perThread = std::max({separatedBytes, bits212Bytes, netBytes, blockBytes});
    // The rounds' buffers (step 4): this process's vectors (their block rows) and the packed send buffer, each at
    // most kRoundShare roundBatch() vectors plus the largest item (a group of the block path); the receive buffer,
    // this grid column's share of a round's vectors (p roundBatch() plus the largest item), its local rows.
    const auto batch = static_cast<std::size_t>(roundBatch(n, roundBytes));
    const std::size_t largestItem = blockColumns;
    const std::size_t ownVectors = static_cast<std::size_t>(kRoundShare) * batch + largestItem;
    const std::size_t roundVectors = processes * batch + largestItem;
    const std::size_t columnShare = (roundVectors + static_cast<std::size_t>(grid.cols) - 1) /
                                    static_cast<std::size_t>(grid.cols);
    const std::size_t buffers = kDouble * (2 * ownVectors * size + columnShare * rowsPerProcess);
    // The moves of step 6: two buffers of kExchangeBatch local columns and two held columns.
    const std::size_t moveBytes = kDouble * (2 * static_cast<std::size_t>(kExchangeBatch) + 2) * localRows;
    return positions + threadCount * perThread + buffers + moveBytes;
}

BisectAndInvIter::Interval BisectAndInvIter::startInterval(const PentadiagonalBand &band)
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

bool BisectAndInvIter::isCut(const PentadiagonalBand &band, Index i, double tau)
{
    return std::abs(band.e[i]) <= tau && std::abs(band.f[i]) <= tau && (i == 0 || std::abs(band.f[i - 1]) <= tau);
}

void BisectAndInvIter::split(const PentadiagonalBand &band)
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

PentadiagonalBand BisectAndInvIter::blockBand(const Block &block) const
{
    const auto first = static_cast<std::size_t>(block.first);
    return {block.size(), &m_d[first], &m_e[first], &m_f[first]};
}

Index BisectAndInvIter::blockOf(Index position) const
{
    const auto after = std::upper_bound(m_blocks.begin(), m_blocks.end(), position,
                                        [](Index p, const Block &block) { return p < block.first; });
    return static_cast<Index>(after - m_blocks.begin()) - 1;
}

double BisectAndInvIter::countPivmin(double eps, double norm)
{
    return std::max(eps * eps * norm, std::numeric_limits<double>::min());
}

double BisectAndInvIter::solvePivmin(double eps, double norm)
{
    return std::max(eps * norm, std::numeric_limits<double>::min());
}

double BisectAndInvIter::bracketWidth(double norm)
{
    return 2.0 * kEps * norm;
}

BisectAndInvIter::BisectionCounts BisectAndInvIter::bisectRange(Index first, Index last, double *lower,
                                                                double *upper) const
{
    // The roots: the starting interval of every block, with its indices among first .. last - 1.
    std::vector<Branch> level, next;
    for (Index b = 0; b < static_cast<Index>(m_blocks.size()); ++b)
    {
        const Block &block = m_blocks[static_cast<std::size_t>(b)];
        const Index begin = std::max(first, block.first);
        const Index end = std::min(last, block.end);
        if (begin < end)
        {
            level.push_back({.block = b,
                             .first = begin - block.first,
                             .end = end - block.first,
                             .low = block.start.low,
                             .high = block.start.high});
        }
    }

    const auto blockOfBranch = [&](const Branch &branch) -> const Block & {
        return m_blocks[static_cast<std::size_t>(branch.block)];
    };
    const auto middleOf = [](const Branch &branch) { return branch.low + 0.5 * (branch.high - branch.low); };
    // Final at 2 eps ||B||, or where no double lies between the ends (B = 0).
    const auto isFinal = [&](const Branch &branch) {
        const double middle = middleOf(branch);
        return !(branch.high - branch.low > bracketWidth(blockOfBranch(branch).start.norm) && branch.low < middle &&
                 middle < branch.high);
    };
    // Midpoints counted together: the intervals open[first] .. open[first + size - 1] of the level, in one block.
    struct Batch
    {
        std::size_t first = 0;
        int size = 0;
    };

    // Level by level: the count at the midpoint of every interval that is not final (-1 for a final one), then
    // the split, in the order of the intervals. The midpoints are counted kCountBatch at a time where so many
    // consecutive intervals that are not final lie in the same block (the intervals of a block are consecutive),
    // the rest one by one; both give the same counts (PentadiagonalKernels::countBatch). The threads take the
    // batches.
    BisectionCounts counts;
    std::vector<Index> below;
    std::vector<std::size_t> open;
    std::vector<Batch> batches;
    while (!level.empty())
    {
        below.assign(level.size(), -1);
        open.clear();
        for (std::size_t k = 0; k < level.size(); ++k)
        {
            if (!isFinal(level[k]))
            {
                open.push_back(k);
            }
        }
        batches.clear();
        std::size_t start = 0;
        while (start < open.size())
        {
            const Index block = level[open[start]].block;
            std::size_t end = start + 1;
            while (end < open.size() && level[open[end]].block == block)
            {
                ++end;
            }
            for (; start + kCountBatch <= end; start += kCountBatch)
            {
                batches.push_back({.first = start, .size = kCountBatch});
            }
            for (; start < end; ++start)
            {
                batches.push_back({.first = start, .size = 1});
            }
        }

#pragma omp parallel for schedule(dynamic)
        for (std::size_t b = 0; b < batches.size(); ++b)
        {
            const Batch &batch = batches[b];
            const Block &block = blockOfBranch(level[open[batch.first]]);
            const PentadiagonalBand band = blockBand(block);
            const double pivmin = countPivmin(kEps, block.start.norm);
            if (batch.size == kCountBatch)
            {
                std::array<double, kCountBatch> middles{};
                std::array<Index, kCountBatch> counted{};
                for (std::size_t j = 0; j < middles.size(); ++j)
                {
                    middles[j] = middleOf(level[open[batch.first + j]]);
                }
                PentadiagonalKernels::countBatch<double, kCountBatch>(band, middles.data(), pivmin, counted.data());
                for (std::size_t j = 0; j < counted.size(); ++j)
                {
                    below[open[batch.first + j]] = counted[j];
                }
            }
            else
            {
                const std::size_t k = open[batch.first];
                below[k] = PentadiagonalKernels::count<double>(band, middleOf(level[k]), pivmin);
            }
        }
        counts.counts += static_cast<Index>(open.size());
        for (const Batch &batch : batches)
        {
            counts.batched += batch.size == kCountBatch ? kCountBatch : 0;
        }

        next.clear();
        for (std::size_t k = 0; k < level.size(); ++k)
        {
            const Branch &branch = level[k];
            const Index offset = blockOfBranch(branch).first - first;
            if (below[k] < 0)
            {
                for (Index i = branch.first; i < branch.end; ++i)
                {
                    lower[offset + i] = branch.low;
                    upper[offset + i] = branch.high;
                }
                continue;
            }
            // Index i goes up if the count at the midpoint is at most i, down otherwise.
            const double middle = middleOf(branch);
            const Index split = std::clamp(below[k], branch.first, branch.end);
            if (branch.first < split)
            {
                next.push_back({.block = branch.block, .first = branch.first, .end = split, .low = branch.low,
                                .high = middle});
            }
            if (split < branch.end)
            {
                next.push_back({.block = branch.block, .first = split, .end = branch.end, .low = middle,
                                .high = branch.high});
            }
        }
        level.swap(next);
    }
    return counts;
}

void BisectAndInvIter::bisect(const PentadiagonalBand &band)
{
    const Index n = band.n;
    const MPI_Comm comm = m_grid.comm();
    split(band);

    // The same numbers on every process: all fail together, or none.
    if (!(m_norm <= 0.25 * std::numeric_limits<double>::max()))
    {
        Log::fail("BisectAndInvIter: the bound of T's eigenvalues by Gershgorin's discs is not finite or too large "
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
            Log::fail("BisectAndInvIter: the counts at the ends of Gershgorin's interval of rows " +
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

std::vector<BisectAndInvIter::Run> BisectAndInvIter::findGroups(const double *lower, const double *upper, Index n,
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

void BisectAndInvIter::group()
{
    m_runs.clear();
    for (const Block &block : m_blocks)
    {
        const auto first = static_cast<std::size_t>(block.first);
        for (Run run : findGroups(&m_lower[first], &m_upper[first], block.size(), block.start.norm))
        {
            run.first += block.first;
            run.end += block.first;
            m_runs.push_back(run);
        }
    }
}

double BisectAndInvIter::startValue(Index position, Index row)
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

BisectAndInvIter::VectorStatistics BisectAndInvIter::separatedVector(Index p, double *z, double &w) const
{
    const Block &block = m_blocks[static_cast<std::size_t>(blockOf(p))];
    const PentadiagonalBand band = blockBand(block);
    const Index n = block.size();
    const double norm = block.start.norm;
    const double low = m_lower[static_cast<std::size_t>(p)];
    const double high = m_upper[static_cast<std::size_t>(p)];
    const double middle = low + 0.5 * (high - low);
    VectorStatistics statistics;

    // A block of one row is solved exactly; B = 0 is such a block (zero couplings are cut), and the iteration
    // below would overflow on it (its pivmin is the smallest normal double).
    if (n == 1)
    {
        z[0] = 1.0;
        w = band.d[0];
        statistics.converged = true;
        return statistics;
    }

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

void BisectAndInvIter::SeparatedStatistics::add(const VectorStatistics &vector)
{
    ++vectors;
    steps += vector.steps;
    mostSteps = std::max(mostSteps, vector.steps);
    unconverged += vector.converged ? 0 : 1;
    worstResidual = std::max(worstResidual, vector.residual);
}

void BisectAndInvIter::GroupStatistics::add(const GroupStatistics &other)
{
    vectors += other.vectors;
    countsDD += other.countsDD;
    countsQD += other.countsQD;
    countsShared += other.countsShared;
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

double BisectAndInvIter::shiftDistance(double width, double norm, double eps)
{
    return std::max(kShiftWidths * width, kShiftFloor * eps * norm);
}

double BisectAndInvIter::blockRho(const Run &run) const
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

bool BisectAndInvIter::takesBlockPath(const Run &run) const
{
    const Block &block = m_blocks[static_cast<std::size_t>(blockOf(run.first))];
    const Index c = run.size();
    return blockRho(run) <= kBlockRho && c <= kBlockPathCap &&
           static_cast<double>(block.size()) * static_cast<double>(c) * sizeof(double) <= kBlockBudget;
}

void BisectAndInvIter::blockVectors(const Run &run, double *z, Index ldz, GroupStatistics &statistics)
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
    const Lapack::Int m = Lapack::toInt(n, "BisectAndInvIter: block rows", comm);
    const Lapack::Int columns = Lapack::toInt(c, "BisectAndInvIter: group size", comm);
    const Lapack::Int ldzInt = Lapack::toInt(ldz, "BisectAndInvIter: ldz", comm);

    // One shift below the group, one factorisation in double-double.
    const DoubleDouble mu = DoubleDouble(low) - DoubleDouble(shiftDistance(high - low, norm, kEps));
    PentadiagonalFactors<DoubleDouble> factors;
    const DoubleDouble pivmin(solvePivmin(kEpsDD, norm));
    PentadiagonalKernels::factorise<DoubleDouble>(band, mu, pivmin, factors);

    // V: n x c, column j from the start vector of position run.first + j (L10). V lives in z, the group's part of
    // the round's buffer, so that the block path needs no copy of its vectors (Q43).
    double *const v = z;
    for (Index j = 0; j < c; ++j)
    {
        for (Index r = 0; r < n; ++r)
        {
            v[r + j * ldz] = startValue(run.first + j, block.first + r);
        }
    }
    std::vector<DoubleDouble> x(static_cast<std::size_t>(n));
    std::vector<double> tau(static_cast<std::size_t>(c));
    Lapack::Int lwork = -1, info = 0;
    double query = 0.0;
    dgeqrf_(&m, &columns, v, &ldzInt, tau.data(), &query, &lwork, &info);
    double queryQ = 0.0;
    dorgqr_(&m, &columns, &columns, v, &ldzInt, tau.data(), &queryQ, &lwork, &info);
    lwork = static_cast<Lapack::Int>(std::max({query, queryQ, 1.0}));
    std::vector<double> work(static_cast<std::size_t>(lwork));
    for (int step = 0; step < steps; ++step)
    {
        for (Index j = 0; j < c; ++j)
        {
            double *column = &v[j * ldz];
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
        dgeqrf_(&m, &columns, v, &ldzInt, tau.data(), work.data(), &lwork, &info);
        dorgqr_(&m, &columns, &columns, v, &ldzInt, tau.data(), work.data(), &lwork, &info);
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
        const double *column = &v[j * ldz];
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
        dgemv_(&transpose, &m, &columns, &alpha, v, &ldzInt, r.data(), &one, &beta,
               &h[static_cast<std::size_t>(j * c)], &one, 1);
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

    // z := V Y in place, kInPlaceRows rows at a time (each row of z is its row of V times Y); the eigenvalues
    // mu + theta.
    std::vector<double> rowsOfV(static_cast<std::size_t>(std::min(n, kInPlaceRows) * c));
    for (Index first = 0; first < n; first += kInPlaceRows)
    {
        const Index count = std::min(kInPlaceRows, n - first);
        for (Index j = 0; j < c; ++j)
        {
            std::copy_n(&v[first + j * ldz], count, &rowsOfV[static_cast<std::size_t>(j * count)]);
        }
        const Lapack::Int countInt = static_cast<Lapack::Int>(count);
        dgemm_("N", "N", &countInt, &columns, &columns, &alpha, rowsOfV.data(), &countInt, h.data(), &columns, &beta,
               &z[first], &ldzInt, 1, 1);
    }

    // Gram-Schmidt twice in double-double (Q28): column j against the final columns before it.
    for (Index j = 0; j < c; ++j)
    {
        double *column = &z[j * ldz];
        for (Index k = 0; k < n; ++k)
        {
            x[static_cast<std::size_t>(k)] = DoubleDouble(column[k]);
        }
        for (int pass = 0; pass < 2; ++pass)
        {
            for (Index i = 0; i < j; ++i)
            {
                const double *earlier = &z[i * ldz];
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

BisectAndInvIter::Isolation BisectAndInvIter::isolate(Index p, CountMemo &memo, GroupStatistics &statistics) const
{
    const Index blockIndex = blockOf(p);
    const Block &block = m_blocks[static_cast<std::size_t>(blockIndex)];
    const PentadiagonalBand band = blockBand(block);
    const Index i = p - block.first;
    const double norm = block.start.norm;
    const DoubleDouble pivminDD(countPivmin(kEpsDD, norm));
    const QuadDouble pivminQD(countPivmin(kEpsQD, norm));
    const QuadDouble limit(kIsolationLimit * norm);
    const QuadDouble floor(kIsolationFloor * norm);
    if (memo.size() > kCountMemoLimit)
    {
        memo.clear();
    }

    // The count at x in the current precision; in double-double at x rounded to a double-double, which then is x.
    // From the memo if counted before, otherwise counted and added to it.
    bool quad = false;
    const auto count = [&](QuadDouble &x) {
        const DoubleDouble rounded = x.toDoubleDouble();
        if (!quad)
        {
            x = QuadDouble(rounded);
        }
        const CountPoint point{.block = blockIndex, .quad = quad, .x = {x.x[0], x.x[1], x.x[2], x.x[3]}};
        const auto found = memo.find(point);
        if (found != memo.end())
        {
            ++statistics.countsShared;
            return found->second;
        }
        Index below = 0;
        if (quad)
        {
            ++statistics.countsQD;
            below = PentadiagonalKernels::count<QuadDouble>(band, x, pivminQD);
        }
        else
        {
            ++statistics.countsDD;
            below = PentadiagonalKernels::count<DoubleDouble>(band, rounded, pivminDD);
        }
        memo.emplace(point, below);
        return below;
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

void BisectAndInvIter::groupVector(Index p, const Isolation &isolation, double *z, double &w,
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

    // The vector normalised in quad-double (by the reciprocal of its length: one division, S12c), rounded to double.
    QuadDouble xx(0.0);
    for (const QuadDouble &value : x)
    {
        xx += value * value;
    }
    const QuadDouble reciprocal = QuadDouble(1.0) / QuadDouble::sqrt(xx);
    for (Index k = 0; k < n; ++k)
    {
        z[k] = (x[static_cast<std::size_t>(k)] * reciprocal).toDouble();
    }
    w = rho.toDouble();
    ++statistics.vectors;
    statistics.mostSteps = std::max(statistics.mostSteps, steps);
    statistics.unconverged += converged ? 0 : 1;
}

std::vector<BisectAndInvIter::NetGroup> BisectAndInvIter::netGroups(const Run &run,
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
                Log::fail("BisectAndInvIter: " + std::to_string(net.end - net.first) + " eigenvalues of rows " +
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

void BisectAndInvIter::netVectors(const NetGroup &net, const QuadDouble &lo, const QuadDouble &hi, double *z,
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
                    // Against the earlier blocks, as stored in z.
                    for (Index q = 0; q < start; ++q)
                    {
                        const double *zq = &z[q * ldz];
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
        // Into z, and the Rayleigh quotients as the eigenvalues.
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
            double *column = &z[(start + j) * ldz];
            for (Index r = 0; r < n; ++r)
            {
                column[r] = v[static_cast<std::size_t>(r)].toDouble();
            }
        }
    }
    ++statistics.nets;
    statistics.netVectors += size;
    statistics.largestNet = std::max(statistics.largestNet, size);
    statistics.netSteps = std::max(statistics.netSteps, steps);
}

void BisectAndInvIter::SeparatedStatistics::add(const SeparatedStatistics &other)
{
    vectors += other.vectors;
    steps += other.steps;
    mostSteps = std::max(mostSteps, other.mostSteps);
    unconverged += other.unconverged;
    worstResidual = std::max(worstResidual, other.worstResidual);
}

void BisectAndInvIter::Statistics::reduce(MPI_Comm comm)
{
    Index *const sums[] = {&separated.vectors,         &separated.steps,         &separated.unconverged,
                           &groups.vectors,            &groups.countsDD,         &groups.countsQD,
                           &groups.widenings,          &groups.factorisationsDD, &groups.solvesDD,
                           &groups.products,           &groups.factorisationsQD, &groups.quadDoubleVectors,
                           &groups.unconverged,        &groups.notIsolated,      &groups.nets,
                           &groups.netVectors,         &groups.absorbed,         &groups.blockGroups,
                           &groups.blockVectors,       &groups.countsShared};
    Index *const largest[] = {&groups.largestNet, &groups.largestBlock, &largestRound};
    int *const most[] = {&separated.mostSteps, &groups.mostSteps, &groups.netSteps, &groups.blockSteps};

    std::vector<Index> values;
    for (const Index *value : sums)
    {
        values.push_back(*value);
    }
    MPI::allreduceInPlace(values.data(), static_cast<Index>(values.size()), MPI_SUM, comm);
    for (std::size_t k = 0; k < values.size(); ++k)
    {
        *sums[k] = values[k];
    }

    values.clear();
    for (const Index *value : largest)
    {
        values.push_back(*value);
    }
    for (const int *value : most)
    {
        values.push_back(*value);
    }
    MPI::allreduceInPlace(values.data(), static_cast<Index>(values.size()), MPI_MAX, comm);
    std::size_t k = 0;
    for (Index *value : largest)
    {
        *value = values[k++];
    }
    for (int *value : most)
    {
        *value = static_cast<int>(values[k++]);
    }
    MPI::allreduceInPlace(&separated.worstResidual, 1, MPI_MAX, comm);
}

void BisectAndInvIter::order()
{
    std::vector<double> middle(static_cast<std::size_t>(m_n));
    for (Index p = 0; p < m_n; ++p)
    {
        const auto k = static_cast<std::size_t>(p);
        middle[k] = m_lower[k] + 0.5 * (m_upper[k] - m_lower[k]);
    }
    const std::vector<Index> sorted = ascendingOrder(middle);
    m_column.assign(static_cast<std::size_t>(m_n), 0);
    for (Index k = 0; k < m_n; ++k)
    {
        m_column[static_cast<std::size_t>(sorted[static_cast<std::size_t>(k)])] = k;
    }
}

double BisectAndInvIter::cost(const Item &item) const
{
    double weight = kCostSeparated;
    switch (item.path)
    {
    case Path::Separated:
        weight = kCostSeparated;
        break;
    case Path::Bits212:
    case Path::Net:
        weight = kCost212;
        break;
    case Path::Block:
        weight = kCostBlock;
        break;
    }
    const Index rows = m_blocks[static_cast<std::size_t>(blockOf(item.first))].size();
    return weight * static_cast<double>(item.size()) * static_cast<double>(rows);
}

std::vector<int> BisectAndInvIter::assign(const std::vector<Item> &items, std::vector<Index> &roundStarts) const
{
    const int processes = m_grid.size();
    const auto count = static_cast<Index>(items.size());
    const Index roundVectors = static_cast<Index>(processes) * m_roundBatch;
    const Index share = kRoundShare * m_roundBatch;

    // The rounds: about p m_roundBatch vectors each, in the order of the positions.
    roundStarts.assign(1, 0);
    Index inRound = 0;
    for (Index k = 0; k < count; ++k)
    {
        const Index size = items[static_cast<std::size_t>(k)].size();
        if (inRound > 0 && inRound + size > roundVectors)
        {
            roundStarts.push_back(k);
            inRound = 0;
        }
        inRound += size;
    }
    if (count > 0)
    {
        roundStarts.push_back(count);
    }

    // Each round: its items by estimated cost, largest first (ties in the order of the positions), each to the
    // process with the least estimated work among those with fewer than `share` vectors of the round (ties: the
    // lower rank). A full process stays full for the rest of the round, so it leaves the heap.
    std::vector<int> assignment(static_cast<std::size_t>(count), 0);
    std::vector<double> costs(static_cast<std::size_t>(count));
    for (Index k = 0; k < count; ++k)
    {
        costs[static_cast<std::size_t>(k)] = cost(items[static_cast<std::size_t>(k)]);
    }
    using Load = std::pair<double, int>;  // (estimated work, rank)
    std::vector<Index> order;
    std::vector<Index> vectors(static_cast<std::size_t>(processes));
    for (std::size_t r = 0; r + 1 < roundStarts.size(); ++r)
    {
        order.clear();
        for (Index k = roundStarts[r]; k < roundStarts[r + 1]; ++k)
        {
            order.push_back(k);
        }
        std::stable_sort(order.begin(), order.end(), [&costs](Index a, Index b) {
            return costs[static_cast<std::size_t>(a)] > costs[static_cast<std::size_t>(b)];
        });
        std::priority_queue<Load, std::vector<Load>, std::greater<Load>> open;
        for (int q = 0; q < processes; ++q)
        {
            open.push({0.0, q});
        }
        std::fill(vectors.begin(), vectors.end(), 0);
        for (const Index k : order)
        {
            if (open.empty())
            {
                // Not reached: a round has at most p m_roundBatch vectors plus one item, below p `share`.
                for (int q = 0; q < processes; ++q)
                {
                    open.push({0.0, q});
                }
            }
            const auto [load, process] = open.top();
            open.pop();
            assignment[static_cast<std::size_t>(k)] = process;
            Index &held = vectors[static_cast<std::size_t>(process)];
            held += items[static_cast<std::size_t>(k)].size();
            if (held < share)
            {
                open.push({load + costs[static_cast<std::size_t>(k)], process});
            }
        }
    }
    return assignment;
}

Index BisectAndInvIter::firstOf(Index first, Index residue, Index period)
{
    return first + ((residue - first % period) % period + period) % period;
}

Index BisectAndInvIter::rowsIn(Index first, Index end, Index residue, Index period)
{
    const Index start = firstOf(first, residue, period);
    return start < end ? (end - 1 - start) / period + 1 : 0;
}

std::vector<BisectAndInvIter::Item> BisectAndInvIter::plan(std::vector<Isolation> &isolations, GroupStatistics &work,
                                                           Index &absorbed)
{
    const int processes = m_grid.size();
    const int me = m_grid.rank();

    // The paths of the runs; the positions of the 212-bit path, ascending.
    std::vector<Item> items;
    std::vector<Run> runs212;
    std::vector<Index> positions;
    for (const Run &run : m_runs)
    {
        if (run.size() == 1)
        {
            items.push_back({.first = run.first, .end = run.end, .path = Path::Separated});
            continue;
        }
        if (m_blockPath && takesBlockPath(run))
        {
            items.push_back({.first = run.first, .end = run.end, .path = Path::Block});
            continue;
        }
        runs212.push_back(run);
        for (Index p = run.first; p < run.end; ++p)
        {
            positions.push_back(p);
        }
    }

    // The positions are cut into contiguous ranges, one per process, of equal size up to one (S12c, Q32): process q
    // takes q count / p .. (q + 1) count / p - 1. Each isolates its own, packed by process, in the order of the
    // positions.
    const auto count = static_cast<Index>(positions.size());
    std::vector<int> owners(static_cast<std::size_t>(count));
    std::vector<Index> counts(static_cast<std::size_t>(processes), 0);
    std::vector<Index> mine;
    for (int q = 0; q < processes; ++q)
    {
        const Index first = q * count / processes;
        const Index end = (q + 1) * count / processes;
        for (Index k = first; k < end; ++k)
        {
            owners[static_cast<std::size_t>(k)] = q;
            counts[static_cast<std::size_t>(q)] += kIsolationDoubles;
            if (q == me)
            {
                mine.push_back(k);
            }
        }
    }
    std::vector<Index> displacements(static_cast<std::size_t>(processes), 0);
    for (int q = 1; q < processes; ++q)
    {
        displacements[static_cast<std::size_t>(q)] =
            displacements[static_cast<std::size_t>(q - 1)] + counts[static_cast<std::size_t>(q - 1)];
    }
    const auto mineCount = static_cast<Index>(mine.size());
    std::vector<double> packed(static_cast<std::size_t>(mineCount * kIsolationDoubles));
    // The threads take chunks of kIsolationChunk consecutive positions, each thread with its memo of counts.
#pragma omp parallel
    {
        CountMemo memo;
        GroupStatistics statistics;
#pragma omp for schedule(dynamic, kIsolationChunk)
        for (Index m = 0; m < mineCount; ++m)
        {
            const Isolation isolation =
                isolate(positions[static_cast<std::size_t>(mine[static_cast<std::size_t>(m)])], memo, statistics);
            statistics.notIsolated += isolation.isolated ? 0 : 1;
            double *values = &packed[static_cast<std::size_t>(m * kIsolationDoubles)];
            for (int c = 0; c < 4; ++c)
            {
                values[c] = isolation.lo.x[c];
                values[4 + c] = isolation.hi.x[c];
            }
            values[8] = isolation.distance;
            values[9] = isolation.isolated ? 1.0 : 0.0;
        }
#pragma omp critical(BisectAndInvIterPlan)
        work.add(statistics);
    }
    std::vector<double> gathered(static_cast<std::size_t>(count * kIsolationDoubles));
    MPI::allgatherv(packed.data(), gathered.data(), counts.data(), displacements.data(), m_grid.comm());
    isolations.assign(static_cast<std::size_t>(count), Isolation());
    std::vector<Index> next = displacements;
    for (Index k = 0; k < count; ++k)
    {
        Index &at = next[static_cast<std::size_t>(owners[static_cast<std::size_t>(k)])];
        const double *values = &gathered[static_cast<std::size_t>(at)];
        at += kIsolationDoubles;
        Isolation &isolation = isolations[static_cast<std::size_t>(k)];
        isolation.lo = QuadDouble(values[0], values[1], values[2], values[3]);
        isolation.hi = QuadDouble(values[4], values[5], values[6], values[7]);
        isolation.distance = values[8];
        isolation.isolated = values[9] != 0.0;
    }

    // The sub-groups of the net, group by group: the same on every process (the isolations are).
    Index offset = 0;
    for (const Run &run : runs212)
    {
        const std::vector<Isolation> slice(isolations.begin() + offset, isolations.begin() + offset + run.size());
        GroupStatistics decided;
        for (const NetGroup &net : netGroups(run, slice, decided))
        {
            items.push_back({.first = net.first,
                             .end = net.end,
                             .path = net.end - net.first == 1 ? Path::Bits212 : Path::Net,
                             .rho = net.rho,
                             .isolation = offset + (net.first - run.first)});
        }
        absorbed += decided.absorbed;
        offset += run.size();
    }
    std::sort(items.begin(), items.end(), [](const Item &a, const Item &b) { return a.first < b.first; });
    return items;
}

void BisectAndInvIter::computeItem(const Item &item, const std::vector<Isolation> &isolations, double *z,
                                   Statistics &statistics)
{
    const Block &block = m_blocks[static_cast<std::size_t>(blockOf(item.first))];
    double w = 0.0;
    switch (item.path)
    {
    case Path::Separated:
        statistics.separated.add(separatedVector(item.first, z, w));
        m_w[static_cast<std::size_t>(item.first)] = w;
        break;
    case Path::Bits212:
        groupVector(item.first, isolations[static_cast<std::size_t>(item.isolation)], z, w, statistics.groups);
        m_w[static_cast<std::size_t>(item.first)] = w;
        break;
    case Path::Net:
    {
        // The interval of the sub-group: the hull of its isolations.
        QuadDouble lo = isolations[static_cast<std::size_t>(item.isolation)].lo;
        QuadDouble hi = isolations[static_cast<std::size_t>(item.isolation)].hi;
        for (Index j = 1; j < item.size(); ++j)
        {
            const Isolation &isolation = isolations[static_cast<std::size_t>(item.isolation + j)];
            lo = isolation.lo < lo ? isolation.lo : lo;
            hi = isolation.hi > hi ? isolation.hi : hi;
        }
        netVectors({.first = item.first, .end = item.end, .rho = item.rho}, lo, hi, z, block.size(),
                   statistics.groups);
        break;
    }
    case Path::Block:
        blockVectors({.first = item.first, .end = item.end}, z, block.size(), statistics.groups);
        break;
    }
}

BisectAndInvIter::Statistics BisectAndInvIter::vectors(double *z, Index ldz)
{
    const MPI_Comm comm = m_grid.comm();
    const int processes = m_grid.size();
    const int me = m_grid.rank();
    const Index rows = m_grid.rows();
    const Index cols = m_grid.cols();
    const Index myRow = m_grid.myRow();
    const Index myCol = m_grid.myCol();
    Statistics statistics;
    order();
    m_w.assign(static_cast<std::size_t>(m_n), 0.0);
    std::vector<Isolation> isolations;
    Index absorbed = 0;
    const std::vector<Item> items = plan(isolations, statistics.groups, absorbed);
    m_timer.lap(m_timings.grouping);

    // Z := 0: only the vectors' block rows arrive.
    const Index localRows = rowsIn(0, m_n, myRow, rows);
    const Index localColumns = rowsIn(0, m_n, myCol, cols);
    for (Index c = 0; c < localColumns; ++c)
    {
        std::fill_n(&z[c * ldz], localRows, 0.0);
    }

    // The rounds and the processes of the items (Q31, assign()); every process's items (indices into items) in
    // the order of the rounds and of their positions: round r of process q is itemsOf[q][bounds[q][r] ..
    // bounds[q][r + 1]), possibly empty.
    std::vector<Index> roundStarts;
    const std::vector<int> assignment = assign(items, roundStarts);
    const auto rounds = static_cast<Index>(roundStarts.size()) - 1;
    std::vector<std::vector<Index>> itemsOf(static_cast<std::size_t>(processes));
    std::vector<std::vector<Index>> bounds(static_cast<std::size_t>(processes), std::vector<Index>{0});
    for (Index r = 0; r < rounds; ++r)
    {
        for (Index k = roundStarts[static_cast<std::size_t>(r)]; k < roundStarts[static_cast<std::size_t>(r + 1)];
             ++k)
        {
            itemsOf[static_cast<std::size_t>(assignment[static_cast<std::size_t>(k)])].push_back(k);
        }
        for (int q = 0; q < processes; ++q)
        {
            bounds[static_cast<std::size_t>(q)].push_back(
                static_cast<Index>(itemsOf[static_cast<std::size_t>(q)].size()));
        }
    }
    // The items of process q in round r: itemsOf[q][begin .. end).
    const auto roundOf = [&](int q, Index r, Index &begin, Index &end) {
        const std::vector<Index> &bound = bounds[static_cast<std::size_t>(q)];
        begin = bound[static_cast<std::size_t>(r)];
        end = bound[static_cast<std::size_t>(r + 1)];
    };

    std::vector<double> computed, sendBuffer, receiveBuffer;
    std::vector<Index> offsets;
    std::vector<Index> sendCounts(static_cast<std::size_t>(processes)), sendDisplacements(sendCounts.size());
    std::vector<Index> receiveCounts(sendCounts.size()), receiveDisplacements(sendCounts.size());
    const std::vector<Index> &own = itemsOf[static_cast<std::size_t>(me)];
    m_timer.lap(m_timings.exchange);
    for (Index r = 0; r < rounds; ++r)
    {
        // 1. This process's items of the round, each into its part of computed (the block's rows per vector).
        Index begin = 0, end = 0;
        roundOf(me, r, begin, end);
        offsets.clear();
        Index total = 0, inRound = 0;
        for (Index k = begin; k < end; ++k)
        {
            const Item &item = items[static_cast<std::size_t>(own[static_cast<std::size_t>(k)])];
            offsets.push_back(total);
            total += item.size() * m_blocks[static_cast<std::size_t>(blockOf(item.first))].size();
            inRound += item.size();
        }
        statistics.largestRound = std::max(statistics.largestRound, inRound);
        computed.resize(static_cast<std::size_t>(total));
#pragma omp parallel for schedule(dynamic)
        for (Index k = begin; k < end; ++k)
        {
            Statistics itemStatistics;
            const Index offset = offsets[static_cast<std::size_t>(k - begin)];
            computeItem(items[static_cast<std::size_t>(own[static_cast<std::size_t>(k)])], isolations,
                        &computed[static_cast<std::size_t>(offset)], itemStatistics);
#pragma omp critical(BisectAndInvIterVectors)
            {
                statistics.separated.add(itemStatistics.separated);
                statistics.groups.add(itemStatistics.groups);
            }
        }
        m_timer.lap(m_timings.vectors);

        // 2. Each vector's rows to their processes: by rank, within a rank in the order of the items, the
        //    positions and the rows.
        std::fill(sendCounts.begin(), sendCounts.end(), 0);
        for (Index k = begin; k < end; ++k)
        {
            const Item &item = items[static_cast<std::size_t>(own[static_cast<std::size_t>(k)])];
            const Block &block = m_blocks[static_cast<std::size_t>(blockOf(item.first))];
            for (Index p = item.first; p < item.end; ++p)
            {
                const Index column = m_column[static_cast<std::size_t>(p)];
                for (Index row = 0; row < rows; ++row)
                {
                    sendCounts[static_cast<std::size_t>(m_grid.rankOf(static_cast<int>(row),
                                                                      static_cast<int>(column % cols)))] +=
                        rowsIn(block.first, block.end, row, rows);
                }
            }
        }
        for (int q = 1; q < processes; ++q)
        {
            sendDisplacements[static_cast<std::size_t>(q)] =
                sendDisplacements[static_cast<std::size_t>(q - 1)] + sendCounts[static_cast<std::size_t>(q - 1)];
        }
        sendBuffer.resize(static_cast<std::size_t>(sendDisplacements.back() + sendCounts.back()));
        std::vector<Index> next = sendDisplacements;
        for (Index k = begin; k < end; ++k)
        {
            const Item &item = items[static_cast<std::size_t>(own[static_cast<std::size_t>(k)])];
            const Block &block = m_blocks[static_cast<std::size_t>(blockOf(item.first))];
            for (Index p = item.first; p < item.end; ++p)
            {
                const Index offset = offsets[static_cast<std::size_t>(k - begin)] + (p - item.first) * block.size();
                const double *vector = &computed[static_cast<std::size_t>(offset)];
                const auto col = static_cast<int>(m_column[static_cast<std::size_t>(p)] % cols);
                for (Index i = block.first; i < block.end; ++i)
                {
                    Index &at = next[static_cast<std::size_t>(m_grid.rankOf(static_cast<int>(i % rows), col))];
                    sendBuffer[static_cast<std::size_t>(at++)] = vector[i - block.first];
                }
            }
        }

        // 3. What arrives: every process's vectors of the round in this grid column, their rows in this grid row.
        for (int q = 0; q < processes; ++q)
        {
            Index count = 0;
            Index first = 0, last = 0;
            roundOf(q, r, first, last);
            for (Index k = first; k < last; ++k)
            {
                const Item &item = items[static_cast<std::size_t>(
                    itemsOf[static_cast<std::size_t>(q)][static_cast<std::size_t>(k)])];
                const Block &block = m_blocks[static_cast<std::size_t>(blockOf(item.first))];
                for (Index p = item.first; p < item.end; ++p)
                {
                    if (m_column[static_cast<std::size_t>(p)] % cols == myCol)
                    {
                        count += rowsIn(block.first, block.end, myRow, rows);
                    }
                }
            }
            receiveCounts[static_cast<std::size_t>(q)] = count;
        }
        for (int q = 1; q < processes; ++q)
        {
            receiveDisplacements[static_cast<std::size_t>(q)] = receiveDisplacements[static_cast<std::size_t>(q - 1)] +
                                                                receiveCounts[static_cast<std::size_t>(q - 1)];
        }
        receiveBuffer.resize(static_cast<std::size_t>(receiveDisplacements.back() + receiveCounts.back()));
        MPI::alltoallv(sendBuffer.data(), sendCounts.data(), sendDisplacements.data(), receiveBuffer.data(),
                       receiveCounts.data(), receiveDisplacements.data(), comm);

        // 4. Into Z, in the same order.
        Index at = 0;
        for (int q = 0; q < processes; ++q)
        {
            Index first = 0, last = 0;
            roundOf(q, r, first, last);
            for (Index k = first; k < last; ++k)
            {
                const Item &item = items[static_cast<std::size_t>(
                    itemsOf[static_cast<std::size_t>(q)][static_cast<std::size_t>(k)])];
                const Block &block = m_blocks[static_cast<std::size_t>(blockOf(item.first))];
                for (Index p = item.first; p < item.end; ++p)
                {
                    const Index column = m_column[static_cast<std::size_t>(p)];
                    if (column % cols != myCol)
                    {
                        continue;
                    }
                    double *local = &z[(column / cols) * ldz];
                    for (Index i = firstOf(block.first, myRow, rows); i < block.end; i += rows)
                    {
                        local[i / rows] = receiveBuffer[static_cast<std::size_t>(at++)];
                    }
                }
            }
        }
        m_timer.lap(m_timings.exchange);
    }

    // 5. The eigenvalues of every process's items, on every process (in the order of its items).
    std::vector<Index> counts(static_cast<std::size_t>(processes), 0);
    std::vector<Index> displacements(static_cast<std::size_t>(processes), 0);
    for (int q = 0; q < processes; ++q)
    {
        for (const Index k : itemsOf[static_cast<std::size_t>(q)])
        {
            counts[static_cast<std::size_t>(q)] += items[static_cast<std::size_t>(k)].size();
        }
        if (q > 0)
        {
            displacements[static_cast<std::size_t>(q)] =
                displacements[static_cast<std::size_t>(q - 1)] + counts[static_cast<std::size_t>(q - 1)];
        }
    }
    std::vector<double> mineW;
    for (const Index k : own)
    {
        const Item &item = items[static_cast<std::size_t>(k)];
        for (Index p = item.first; p < item.end; ++p)
        {
            mineW.push_back(m_w[static_cast<std::size_t>(p)]);
        }
    }
    std::vector<double> gathered(static_cast<std::size_t>(m_n));
    MPI::allgatherv(mineW.data(), gathered.data(), counts.data(), displacements.data(), comm);
    Index at = 0;
    for (int q = 0; q < processes; ++q)
    {
        for (const Index k : itemsOf[static_cast<std::size_t>(q)])
        {
            const Item &item = items[static_cast<std::size_t>(k)];
            for (Index p = item.first; p < item.end; ++p)
            {
                m_w[static_cast<std::size_t>(p)] = gathered[static_cast<std::size_t>(at++)];
            }
        }
    }

    m_timer.lap(m_timings.exchange);

    // 6. The order of the eigenvalues (L17, Q29).
    Index moved = 0, orderRounds = 0;
    arrange(z, ldz, moved, orderRounds);
    m_timer.lap(m_timings.order);

#ifndef NDEBUG
    checkNets(items, z, ldz);
#endif
    statistics.reduce(comm);
    statistics.groups.absorbed += absorbed;
    statistics.blocks = static_cast<Index>(m_blocks.size());
    statistics.items = static_cast<Index>(items.size());
    statistics.rounds = rounds;
    statistics.moved = moved;
    statistics.orderRounds = orderRounds;
    return statistics;
}

void BisectAndInvIter::arrange(double *z, Index ldz, Index &moved, Index &rounds)
{
    const Index cols = m_grid.cols();
    const Index myCol = m_grid.myCol();
    const Index localRows = rowsIn(0, m_n, m_grid.myRow(), m_grid.rows());

    // Where every column goes (target), and the final columns.
    const std::vector<Index> sorted = ascendingOrder(m_w);
    std::vector<Index> target(static_cast<std::size_t>(m_n));
    for (Index k = 0; k < m_n; ++k)
    {
        const auto p = static_cast<std::size_t>(sorted[static_cast<std::size_t>(k)]);
        target[static_cast<std::size_t>(m_column[p])] = k;
        m_column[p] = k;
    }

    // The moves, cycle after cycle in the order of their first columns. A cycle a_0 -> a_1 -> ... -> a_(L-1) ->
    // a_0 is taken from its end: a_(L-1) -> a_0 first (held by its receiver: a_0 is still to be sent), then
    // a_(L-2) -> a_(L-1), ..., a_0 -> a_1, so every other column is sent before its place is overwritten.
    std::vector<Move> moves;
    std::vector<bool> seen(static_cast<std::size_t>(m_n), false);
    std::vector<Index> cycle;
    for (Index c = 0; c < m_n; ++c)
    {
        if (seen[static_cast<std::size_t>(c)] || target[static_cast<std::size_t>(c)] == c)
        {
            continue;
        }
        cycle.clear();
        for (Index k = c; !seen[static_cast<std::size_t>(k)]; k = target[static_cast<std::size_t>(k)])
        {
            seen[static_cast<std::size_t>(k)] = true;
            cycle.push_back(k);
        }
        const auto length = static_cast<Index>(cycle.size());
        const Index end = static_cast<Index>(moves.size()) + length;
        moves.push_back({.from = cycle.back(), .to = c, .cycleEnd = end, .closing = true});
        for (Index i = length - 2; i >= 0; --i)
        {
            moves.push_back({.from = cycle[static_cast<std::size_t>(i)],
                             .to = cycle[static_cast<std::size_t>(i + 1)],
                             .cycleEnd = end,
                             .closing = false});
        }
    }
    moved = static_cast<Index>(moves.size());
    rounds = Math::ceilDiv(moved, kExchangeBatch);

    // Round r: moves[r kExchangeBatch ..], each column's local rows from its grid column to its target's, within
    // the grid row (rowComm: rank = grid column), by grid column in the order of the moves. Without local rows
    // nothing is copied (the buffers are empty), but the exchange is collective.
    std::vector<double> sendBuffer, receiveBuffer;
    std::vector<Index> sendCounts(static_cast<std::size_t>(cols)), sendDisplacements(sendCounts.size());
    std::vector<Index> receiveCounts(sendCounts.size()), receiveDisplacements(sendCounts.size());
    std::vector<Held> held;
    for (Index r = 0; r < rounds; ++r)
    {
        const Index begin = r * kExchangeBatch;
        const Index end = std::min(begin + kExchangeBatch, moved);
        std::fill(sendCounts.begin(), sendCounts.end(), 0);
        std::fill(receiveCounts.begin(), receiveCounts.end(), 0);
        for (Index k = begin; k < end; ++k)
        {
            const Move &move = moves[static_cast<std::size_t>(k)];
            if (move.from % cols == myCol)
            {
                sendCounts[static_cast<std::size_t>(move.to % cols)] += localRows;
            }
            if (move.to % cols == myCol)
            {
                receiveCounts[static_cast<std::size_t>(move.from % cols)] += localRows;
            }
        }
        for (Index q = 1; q < cols; ++q)
        {
            const auto at = static_cast<std::size_t>(q);
            sendDisplacements[at] = sendDisplacements[at - 1] + sendCounts[at - 1];
            receiveDisplacements[at] = receiveDisplacements[at - 1] + receiveCounts[at - 1];
        }
        sendBuffer.resize(static_cast<std::size_t>(sendDisplacements.back() + sendCounts.back()));
        receiveBuffer.resize(static_cast<std::size_t>(receiveDisplacements.back() + receiveCounts.back()));

        std::vector<Index> next = sendDisplacements;
        for (Index k = begin; k < end && localRows > 0; ++k)
        {
            const Move &move = moves[static_cast<std::size_t>(k)];
            if (move.from % cols == myCol)
            {
                Index &at = next[static_cast<std::size_t>(move.to % cols)];
                std::copy_n(&z[(move.from / cols) * ldz], localRows, &sendBuffer[static_cast<std::size_t>(at)]);
                at += localRows;
            }
        }
        MPI::alltoallv(sendBuffer.data(), sendCounts.data(), sendDisplacements.data(), receiveBuffer.data(),
                       receiveCounts.data(), receiveDisplacements.data(), m_grid.rowComm());
        next = receiveDisplacements;
        for (Index k = begin; k < end && localRows > 0; ++k)
        {
            const Move &move = moves[static_cast<std::size_t>(k)];
            if (move.to % cols != myCol)
            {
                continue;
            }
            Index &at = next[static_cast<std::size_t>(move.from % cols)];
            const double *received = &receiveBuffer[static_cast<std::size_t>(at)];
            at += localRows;
            if (move.closing)
            {
                held.push_back(
                    {.column = move.to, .cycleEnd = move.cycleEnd, .rows = {received, received + localRows}});
            }
            else
            {
                std::copy_n(received, localRows, &z[(move.to / cols) * ldz]);
            }
        }

        // The held columns of the cycles completed in this round, into their places (their columns are sent).
        for (auto entry = held.begin(); entry != held.end();)
        {
            if (entry->cycleEnd <= end)
            {
                std::copy_n(entry->rows.data(), localRows, &z[(entry->column / cols) * ldz]);
                entry = held.erase(entry);
            }
            else
            {
                ++entry;
            }
        }
    }
}

std::string BisectAndInvIter::Statistics::describe() const
{
    const auto perVector = [](Index work, Index vectors) {
        return vectors > 0 ? static_cast<double>(work) / static_cast<double>(vectors) : 0.0;
    };
    char line[640];
    std::snprintf(line, sizeof(line),
                  "%lld blocks; %lld separated eigenvalues (%.1f double-double steps per vector); 212-bit path %lld "
                  "vectors (%.1f + %.1f counts in double-double + quad-double per vector, %.1f more shared, %lld by "
                  "quad-double Rayleigh quotients), safety net %lld sub-groups (%lld vectors, largest %lld, %lld "
                  "absorbed); block path %lld groups (%lld vectors, largest %lld); %lld items in %lld rounds (%lld vectors in one "
                  "round at most); %lld columns moved into the order in %lld rounds",
                  static_cast<long long>(blocks), static_cast<long long>(separated.vectors),
                  perVector(separated.steps, separated.vectors), static_cast<long long>(groups.vectors),
                  perVector(groups.countsDD, groups.vectors), perVector(groups.countsQD, groups.vectors),
                  perVector(groups.countsShared, groups.vectors), static_cast<long long>(groups.quadDoubleVectors),
                  static_cast<long long>(groups.nets), static_cast<long long>(groups.netVectors),
                  static_cast<long long>(groups.largestNet),
                  static_cast<long long>(groups.absorbed), static_cast<long long>(groups.blockGroups),
                  static_cast<long long>(groups.blockVectors), static_cast<long long>(groups.largestBlock),
                  static_cast<long long>(items), static_cast<long long>(rounds), static_cast<long long>(largestRound),
                  static_cast<long long>(moved), static_cast<long long>(orderRounds));
    return line;
}

void BisectAndInvIter::solve(const PentadiagonalBand &band, double *w, double *z, Index ldz)
{
    if (band.n != m_n)
    {
        Log::fail("BisectAndInvIter::solve: T has " + std::to_string(band.n) + " rows, the stage was prepared for " +
                      std::to_string(m_n),
                  m_grid.comm(), 1);
    }
    // The parts' times (m_timings): each lap is the time since the previous one.
    m_timings = Timings{};
    m_timer = Timer(m_timed);
    bisect(band);
    m_timer.lap(m_timings.bisection);
    group();
    m_timer.lap(m_timings.grouping);
    m_statistics = vectors(z, ldz);
    for (Index p = 0; p < m_n; ++p)
    {
        w[m_column[static_cast<std::size_t>(p)]] = m_w[static_cast<std::size_t>(p)];
    }
}

std::vector<double> BisectAndInvIter::wholeColumn(const double *z, Index ldz, Index column) const
{
    const Index rows = m_grid.rows();
    const Index cols = m_grid.cols();
    std::vector<double> whole(static_cast<std::size_t>(m_n), 0.0);
    if (column % cols == m_grid.myCol())
    {
        const double *local = &z[(column / cols) * ldz];
        for (Index i = m_grid.myRow(); i < m_n; i += rows)
        {
            whole[static_cast<std::size_t>(i)] = local[i / rows];
        }
    }
    // One process contributes each entry: the sum is exact.
    MPI::allreduceInPlace(whole.data(), m_n, MPI_SUM, m_grid.comm());
    return whole;
}

void BisectAndInvIter::checkNets(const std::vector<Item> &items, const double *z, Index ldz) const
{
    for (const Item &net : items)
    {
        if (net.path != Path::Net)
        {
            continue;
        }
        const Run &run = *std::find_if(m_runs.begin(), m_runs.end(),
                                       [&net](const Run &candidate) { return candidate.end > net.first; });
        std::vector<std::vector<double>> group;
        for (Index q = run.first; q < run.end; ++q)
        {
            group.push_back(wholeColumn(z, ldz, m_column[static_cast<std::size_t>(q)]));
        }
        double worst = 0.0;
        for (Index j = net.first; j < net.end; ++j)
        {
            const std::vector<double> &zj = group[static_cast<std::size_t>(j - run.first)];
            for (Index q = run.first; q < run.end; ++q)
            {
                const std::vector<double> &zq = group[static_cast<std::size_t>(q - run.first)];
                DoubleDouble dot(0.0);
                for (Index r = 0; r < m_n; ++r)
                {
                    dot += DoubleDouble::twoProduct(zj[static_cast<std::size_t>(r)], zq[static_cast<std::size_t>(r)]);
                }
                worst = std::max(worst, std::abs(dot.toDouble() - (j == q ? 1.0 : 0.0)));
            }
        }
        if (!(worst <= kNetCheck))
        {
            Log::fail("BisectAndInvIter: the check of the safety net failed (rows " + std::to_string(net.first) +
                          " .. " + std::to_string(net.end - 1) + ": " + std::to_string(worst) + ")",
                      m_grid.comm(), 2);
        }
    }
}

std::vector<Index> BisectAndInvIter::ascendingOrder(const std::vector<double> &w)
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
