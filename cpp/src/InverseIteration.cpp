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

double InverseIteration::bisectionPivmin(double norm)
{
    return kEps * kEps * std::max(norm, std::numeric_limits<double>::min() / (kEps * kEps));
}

double InverseIteration::bracketWidth(double norm)
{
    return 2.0 * kEps * norm;
}

Index InverseIteration::bisectRange(const PentadiagonalBand &band, const Interval &start, Index first, Index last,
                                    double *lower, double *upper)
{
    const double pivmin = bisectionPivmin(start.norm);
    const double width = bracketWidth(start.norm);
    Index counts = 0;
#pragma omp parallel for schedule(static) reduction(+ : counts)
    for (Index i = first; i < last; ++i)
    {
        // Invariant: count(low) <= i < count(high).
        double low = start.low;
        double high = start.high;
        while (high - low > width)
        {
            const double middle = low + 0.5 * (high - low);
            if (!(low < middle && middle < high))
            {
                break;  // no double between low and high (T = 0)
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
        lower[i - first] = low;
        upper[i - first] = high;
    }
    return counts;
}

void InverseIteration::bisect(const PentadiagonalBand &band)
{
    const Index n = band.n;
    const MPI_Comm comm = m_grid.comm();
    const Interval start = startInterval(band);

    // The same numbers on every process: all fail together, or none.
    if (!(start.norm <= 0.25 * std::numeric_limits<double>::max()))
    {
        Log::fail("InverseIteration: the bound of T's eigenvalues by Gershgorin's discs is not finite or too large "
                  "for the bisection (" + std::to_string(start.norm) + ")",
                  comm, 2);
    }
    const double pivmin = bisectionPivmin(start.norm);
    const Index belowLow = PentadiagonalKernels::count<double>(band, start.low, pivmin);
    const Index belowHigh = PentadiagonalKernels::count<double>(band, start.high, pivmin);
    if (belowLow != 0 || belowHigh != n)
    {
        Log::fail("InverseIteration: the counts at the ends of Gershgorin's interval are " +
                      std::to_string(belowLow) + " and " + std::to_string(belowHigh) + " instead of 0 and " +
                      std::to_string(n) + " (non-finite entries in T, or broken arithmetic)",
                  comm, 2);
    }

    // Contiguous blocks of indices: process k does n k / p .. n (k + 1) / p - 1.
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
    m_bisectionCounts = bisectRange(band, start, first, first + mine, lower.data(), upper.data());

    m_norm = start.norm;
    m_lower.assign(static_cast<std::size_t>(n), 0.0);
    m_upper.assign(static_cast<std::size_t>(n), 0.0);
    MPI::allgatherv(lower.data(), m_lower.data(), counts.data(), displacements.data(), comm);
    MPI::allgatherv(upper.data(), m_upper.data(), counts.data(), displacements.data(), comm);
}

double InverseIteration::shiftDistance(double low, double high, double norm)
{
    return std::max(4.0 * (high - low), 16.0 * kEps * norm);
}

std::vector<InverseIteration::Run> InverseIteration::findGroups(const double *lower, const double *upper, Index n,
                                                                double norm)
{
    // Rule 1: the runs of neighbours at most kGroupGap eps ||T|| apart.
    std::vector<Run> close;
    const double gap = kGroupGap * kEps * norm;
    Index first = 0;
    for (Index i = 1; i <= n; ++i)
    {
        if (i == n || !(lower[i] - upper[i - 1] <= gap))
        {
            close.push_back({first, i});
            first = i;
        }
    }

    // Rule 2, in one pass: `settled` holds the runs left of `current` (a
    // stack, the last one adjacent to it), close[next ..] those right of it,
    // untouched by rule 2 so far.
    std::vector<Run> settled;
    std::size_t next = 0;
    while (next < close.size())
    {
        Run current = close[next++];
        while (current.size() > 1)
        {
            const double need = kGroupSeparation * shiftDistance(lower[current.first], upper[current.end - 1], norm);
            if (!settled.empty() && lower[current.first] - upper[current.first - 1] < need)
            {
                current.first = settled.back().first;  // absorb the left neighbour ...
                settled.pop_back();
                continue;                              // ... and look at the larger group again
            }
            if (next < close.size() && lower[current.end] - upper[current.end - 1] < need)
            {
                current.end = close[next++].end;  // absorb the right neighbour
                continue;
            }
            break;
        }
        settled.push_back(current);
    }
    return settled;
}

void InverseIteration::group()
{
    m_runs = findGroups(m_lower.data(), m_upper.data(), m_n, m_norm);
}

}  // namespace EigenExa
