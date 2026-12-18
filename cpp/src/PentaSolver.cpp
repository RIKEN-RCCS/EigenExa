/**
 * @file PentaSolver.cpp
 * @brief Distributed dense symmetric eigensolver (see EigenExa/PentaSolver.hpp).
 */
#include "EigenExa/PentaSolver.hpp"

#include "BackTransformation.hpp"
#include "DivideAndConquer.hpp"
#include "EigenExa/Log.hpp"
#include "BisectAndInvIter.hpp"
#include "Lapack.hpp"
#include "MPI.hpp"
#include "Math.hpp"
#include "PentadiagonalReduction.hpp"
#include "ProcessGrid.hpp"
#include "Scaling.hpp"
#include "Timer.hpp"

#include <omp.h>

#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

namespace EigenExa
{

PentaSolver::PentaSolver(MPI_Comm comm) :
    PentaSolver(comm, Options{})
{
    // nop.
}

PentaSolver::PentaSolver(MPI_Comm comm, const Options &options) :
    m_options(options),
    m_grid(std::make_unique<ProcessGrid>(comm, options.gridOrder))
{
    const MPI_Comm solverComm = m_grid->comm();
    if (m_options.reductionBlockSize < 1 || m_options.backTransformBlockSize < 1)
    {
        Log::fail("PentaSolver: block sizes must be positive (reduction " +
                      std::to_string(m_options.reductionBlockSize) + ", back-transformation " +
                      std::to_string(m_options.backTransformBlockSize) + ")",
                  solverComm, 1);
    }
    // The reduction works on pairs of columns, panel by panel; with an odd
    // block size the reference computes wrong eigenpairs (doc/C++PORT.md, D22).
    if (m_options.reductionBlockSize % 2 != 0)
    {
        Log::fail("PentaSolver: the reduction block size must be even (" +
                      std::to_string(m_options.reductionBlockSize) + " given)",
                  solverComm, 1);
    }
}

PentaSolver::~PentaSolver() = default;

LocalLayout PentaSolver::layout(Index n) const
{
    return LocalLayout(n, m_grid->rows(), m_grid->cols(), m_grid->myRow(), m_grid->myCol(),
                       m_options.backTransformBlockSize);
}

static_assert(PentaSolver::Options{}.bisectAndInvIterRoundBytes == BisectAndInvIter::kRoundBytes,
              "the default of Options::bisectAndInvIterRoundBytes is BisectAndInvIter's");

std::size_t PentaSolver::MemoryEstimate::solver() const
{
    return band + std::max({reduction, pentaEigenproblem, backTransformation});
}

std::size_t PentaSolver::MemoryEstimate::peak() const
{
    return matrices + eigenvalues + solver();
}

PentaSolver::MemoryEstimate PentaSolver::memoryEstimateAt(Index n, const GridPlace &place, int threads,
                                                          const Options &options)
{
    MemoryEstimate estimate;
    if (n == 0)
    {
        return estimate;
    }
    constexpr std::size_t kDouble = sizeof(double);
    const LocalLayout local(n, place.rows, place.cols, place.myRow, place.myCol, options.backTransformBlockSize);
    estimate.matrices = 2 * kDouble * static_cast<std::size_t>(local.localSize());
    estimate.eigenvalues = kDouble * static_cast<std::size_t>(n);
    // As solve(): d (n), e and the shifted e (2 lde each).
    estimate.band = kDouble * static_cast<std::size_t>(n + 4 * Math::roundUp(n, 4));
    estimate.reduction = PentadiagonalReduction::workspaceBytes(place, n, options.reductionBlockSize);
    if (options.pentaEigensolver == PentaEigensolver::BisectAndInvIter)
    {
        estimate.pentaEigenproblem =
            BisectAndInvIter::workspaceBytes(place, n, threads, options.bisectAndInvIterRoundBytes);
        estimate.inputDependent = true;
    }
    else
    {
        estimate.pentaEigenproblem = DivideAndConquer::workspaceBytes(place, n, threads);
    }
    estimate.backTransformation =
        BackTransformation::workspaceBytes(place, n, options.backTransformBlockSize, kHalfBandwidth);
    return estimate;
}

PentaSolver::MemoryEstimate PentaSolver::memoryEstimate(Index n, int processes, int threads, const Options &options)
{
    if (n < 0 || processes < 1 || threads < 1)
    {
        Log::fail("PentaSolver::memoryEstimate: n = " + std::to_string(n) + ", processes = " +
                      std::to_string(processes) + ", threads = " + std::to_string(threads) +
                      " (n >= 0 and at least one process and thread needed)",
                  MPI_COMM_SELF, 1);
    }
    const int rows = ProcessGrid::rowsFor(processes);
    const int cols = processes / rows;
    MemoryEstimate largest;
    for (int col = 0; col < cols; ++col)
    {
        for (int row = 0; row < rows; ++row)
        {
            const MemoryEstimate estimate =
                memoryEstimateAt(n, {.rows = rows, .cols = cols, .myRow = row, .myCol = col}, threads, options);
            if (estimate.peak() > largest.peak())
            {
                largest = estimate;
            }
        }
    }
    return largest;
}

void PentaSolver::checkThreads() const
{
    // As the reference (eigen_init_omp_setup): the size of a parallel team.
    // `single` rather than the reference's `master` (deprecated since
    // OpenMP 5.1; its replacement `masked` needs 5.1 compilers).
    int threads = 1;
#pragma omp parallel
    {
#pragma omp single
        threads = omp_get_num_threads();
    }
    int extremes[2] = {threads, -threads};  // max of both: max and -min
    MPI::allreduceInPlace(extremes, 2, MPI_MAX, m_grid->comm());
    if (extremes[0] != -extremes[1])
    {
        Log::fail("PentaSolver: all processes must run the same number of OpenMP threads (between " +
                      std::to_string(-extremes[1]) + " and " + std::to_string(extremes[0]) + " found)",
                  m_grid->comm(), 1);
    }
}

void PentaSolver::logStageTimes(Index n) const
{
    char method[384];
    if (m_options.pentaEigensolver == PentaEigensolver::BisectAndInvIter)
    {
        const BisectAndInvIterTimings &parts = m_timings.bisectAndInvIter;
        std::snprintf(method, sizeof(method),
                      "B&II %.3f s (bisection %.3f s, grouping %.3f s, vectors %.3f s, exchange %.3f s, "
                      "order %.3f s)",
                      m_timings.pentaEigenproblem, parts.bisection, parts.grouping, parts.vectors, parts.exchange,
                      parts.order);
    }
    else
    {
        const DivideAndConquerTimings &parts = m_timings.divideAndConquer;
        std::snprintf(method, sizeof(method),
                      "divide-and-conquer %.3f s (leaves %.3f s, deflation %.3f s, secular %.3f s, pdgemm %.3f s, "
                      "%.3g GFLOP, sort %.3f s, redistribute %.3f s)",
                      m_timings.pentaEigenproblem, parts.leaves, parts.deflation, parts.secular, parts.pdgemm,
                      1e-9 * parts.pdgemmFlops, parts.sort, parts.redistribute);
    }
    const ReductionTimings &reduction = m_timings.reductionParts;
    const BackTransformationTimings &back = m_timings.backTransformationParts;
    char line[1024];
    std::snprintf(line, sizeof(line),
                  "solve n = %lld: scaling %.3f s, reduction %.3f s (multiply %.3f s, trailing %.3f s, panel %.3f s, "
                  "communication %.3f s), %s, back-transformation %.3f s (single %.3f s, gather %.3f s, "
                  "products %.3f s, allreduce %.3f s, update %.3f s), total %.3f s",
                  static_cast<long long>(n), m_timings.scaling, m_timings.reduction, reduction.multiply,
                  reduction.trailing, reduction.panel, reduction.communication, method, m_timings.backTransformation,
                  back.single, back.gather, back.products, back.allreduce, back.update, m_timings.total);
    Log::info(line, m_grid->comm());
}

void PentaSolver::solve(Index n, double *a, Index lda, double *w, double *z, Index ldz)
{
    // The times (m_timings), only with Options::logTimings (Q34): the whole
    // solve() and, by laps, its stages.
    m_timings = Timings{};
    Timer totalTimer(m_options.logTimings);
    const MPI_Comm comm = m_grid->comm();
    if (n < 0)
    {
        Log::fail("PentaSolver::solve: n = " + std::to_string(n) + " is negative", comm, 1);
    }
    if (n == 0)
    {
        return;
    }
    const LocalLayout local = layout(n);
    if (lda < local.ld() || ldz < local.ld())
    {
        Log::fail("PentaSolver::solve: leading dimensions lda = " + std::to_string(lda) + ", ldz = " +
                      std::to_string(ldz) + " must be at least layout(n).ld() = " + std::to_string(local.ld()),
                  comm, 1);
    }
    checkThreads();
    // The integers of the linked libraries (LP64), before any work: n (B&II's
    // block path and the D&C pass it to LAPACK), the leading dimensions, and
    // the stage with the largest arrays addressed by them, the
    // divide-and-conquer (steps 6.0, 6.4; S13a3: every other size passed to
    // BLAS, LAPACK or ScaLAPACK is at most n or a leading dimension).
    const bool bisectAndInvIter = m_options.pentaEigensolver == PentaEigensolver::BisectAndInvIter;
    Lapack::toInt(n, "PentaSolver::solve: n", comm);
    Lapack::toInt(lda, "PentaSolver::solve: lda", comm);
    Lapack::toInt(ldz, "PentaSolver::solve: ldz", comm);
    if (!bisectAndInvIter)
    {
        DivideAndConquer::checkIntegerLimits(*m_grid, n);
    }

    // The former body of eigen_sx (src/eigen_sx.F), mode 'A'.

    // Scaling into a safe range: A := 2^scaleExponent A (upper triangle).
    // Fails on NaN or infinite elements (the reference returned NaN
    // eigenvalues; Kon, step 1.5 review).
    Timer stageTimer(m_options.logTimings);
    const int scaleExponent = Scaling::scaleMatrix(*m_grid, n, a, lda);
    stageTimer.lap(m_timings.scaling);

    // Reduction to pentadiagonal form: diagonal d, subdiagonals in e (two
    // parts of length lde, a multiple of 4 as in the reference: nme); the
    // reflectors of Q stay in A.
    const Index lde = Math::roundUp(n, 4);
    std::vector<double> d(static_cast<std::size_t>(n));
    std::vector<double> e(static_cast<std::size_t>(2 * lde));
    {
        PentadiagonalReduction reduction(*m_grid, n, m_options.reductionBlockSize, m_options.logTimings);
        reduction.reduce(a, lda, d.data(), e.data(), lde);
        m_timings.reductionParts = reduction.timings();
        if (m_options.logTimings)
        {
            Log::info("reduction n = " + std::to_string(n) + ": dependent pairs (C12) " +
                          std::to_string(reduction.dependentPairs()),
                      comm);
        }
    }
    stageTimer.lap(m_timings.reduction);

    // Subdiagonals as the divide-and-conquer expects them (e2 in eigen_sx):
    // first part e[1 .. n-1], second part e[lde+2 .. lde+n-1], zero-padded.
    // The index arithmetic reproduces the reference exactly, also for n <= 2.
    // B&II takes the same (PentadiagonalBand: n entries
    // each, zero-padded).
    std::vector<double> shifted(static_cast<std::size_t>(2 * lde));
    for (Index i = 0; i < n - 1; ++i)
    {
        shifted[static_cast<std::size_t>(i)] = e[static_cast<std::size_t>(i + 1)];
    }
    shifted[static_cast<std::size_t>(n - 1)] = 0.0;
    for (Index i = 0; i < n - 2; ++i)
    {
        shifted[static_cast<std::size_t>(lde + i)] = e[static_cast<std::size_t>(lde + i + 2)];
    }
    shifted[static_cast<std::size_t>(lde + n - 2)] = 0.0;
    shifted[static_cast<std::size_t>(lde + n - 1)] = 0.0;

    if (bisectAndInvIter)
    {
        // B&II, bisection and inverse iteration (optimisation.md, route P): eigenvalues w and eigenvectors z of T.
        BisectAndInvIter stage(*m_grid, n, m_options.logTimings, m_options.bisectAndInvIterRoundBytes);
        stage.solve({.n = n, .d = d.data(), .e = shifted.data(), .f = &shifted[static_cast<std::size_t>(lde)]}, w,
                    z, ldz);
        m_timings.bisectAndInvIter = stage.timings();
        if (m_options.logTimings)
        {
            Log::info("B&II n = " + std::to_string(n) + ": " + stage.statistics().describe(), comm);
        }
    }
    else
    {
        // Divide-and-conquer: eigenvalues w and eigenvectors z of T.
        for (Index i = 0; i < n; ++i)
        {
            w[i] = d[static_cast<std::size_t>(i)];
        }
        DivideAndConquer divideAndConquer(*m_grid, n, ldz, m_options.logTimings);
        const Index info = divideAndConquer.solve(w, shifted.data(), lde, z);
        m_timings.divideAndConquer = divideAndConquer.timings();
        if (m_options.logTimings)
        {
            Log::info("D&C n = " + std::to_string(n) + ": " + divideAndConquer.statistics().describe(), comm);
        }
        if (info != 0)
        {
            Log::fail("PentaSolver::solve: the divide-and-conquer failed (info = " + std::to_string(info) + ")", comm,
                      2);
        }
    }

    stageTimer.lap(m_timings.pentaEigenproblem);

    // Back-transformation: Z := Q Z, with the reflectors left in A and the
    // second half of e (normalised in place).
    BackTransformation backTransformation(*m_grid, n, m_options.backTransformBlockSize, kHalfBandwidth,
                                          m_options.logTimings);
    backTransformation.apply(a, lda, &e[static_cast<std::size_t>(lde)], z, ldz);
    m_timings.backTransformationParts = backTransformation.timings();
    stageTimer.lap(m_timings.backTransformation);

    // Eigenvalues of A from those of the scaled matrix.
    Scaling::unscaleEigenvalues(scaleExponent, n, w);
    stageTimer.lap(m_timings.scaling);
    totalTimer.lap(m_timings.total);
    if (m_options.logTimings)
    {
        logStageTimes(n);
    }
}

}  // namespace EigenExa
