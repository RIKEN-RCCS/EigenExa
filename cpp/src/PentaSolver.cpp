/**
 * @file PentaSolver.cpp
 * @brief Distributed dense symmetric eigensolver (see EigenExa/PentaSolver.hpp).
 */
#include "EigenExa/PentaSolver.hpp"

#include "BackTransformation.hpp"
#include "EigenExa/Config.hpp"
#include "EigenExa/Log.hpp"
#include "MPI.hpp"
#include "Math.hpp"
#include "PentadiagonalReduction.hpp"
#include "ProcessGrid.hpp"
#include "Scaling.hpp"

#if EIGENEXA_HAVE_FORTRAN_STAGES
#include "FortranStages.hpp"
#endif

#include <omp.h>

#include <cstdio>
#include <string>
#include <vector>

namespace EigenExa
{

PentaSolver::PentaSolver(MPI_Comm comm) : PentaSolver(comm, Options{})
{
}

PentaSolver::PentaSolver(MPI_Comm comm, const Options& options)
    : m_options(options),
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

#if EIGENEXA_HAVE_FORTRAN_STAGES
    // The reference's global state for the Fortran stages (its grid equals
    // ProcessGrid on MPI_COMM_WORLD, tested in test_reference_grid).
    FortranStages::init(solverComm, m_options.gridOrder);
#endif
}

PentaSolver::~PentaSolver()
{
#if EIGENEXA_HAVE_FORTRAN_STAGES
    FortranStages::free();
#endif
}

LocalLayout PentaSolver::layout(Index n) const
{
    return LocalLayout(n, m_grid->rows(), m_grid->cols(), m_grid->myRow(), m_grid->myCol(),
                       m_options.backTransformBlockSize);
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
    char line[256];
    std::snprintf(line, sizeof(line),
                  "solve n = %lld: scaling %.3f s, reduction %.3f s, divide-and-conquer %.3f s, "
                  "back-transformation %.3f s, total %.3f s",
                  static_cast<long long>(n), m_timings.scaling, m_timings.reduction, m_timings.divideAndConquer,
                  m_timings.backTransformation, m_timings.total);
    Log::info(line, m_grid->comm());
}

void PentaSolver::solve(Index n, double* a, Index lda, double* w, double* z, Index ldz)
{
    const double start = MPI_Wtime();
    m_timings = Timings{};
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

#if EIGENEXA_HAVE_FORTRAN_STAGES
    // The former body of eigen_sx (src/eigen_sx.F), mode 'A'.

    // Scaling into a safe range: A := 2^scaleExponent A (upper triangle).
    // Fails on NaN or infinite elements (the reference returned NaN
    // eigenvalues; Kon, step 1.5 review).
    double t0 = MPI_Wtime();
    const int scaleExponent = Scaling::scaleMatrix(*m_grid, n, a, lda);

    // Reduction to pentadiagonal form: diagonal d, subdiagonals in e (two
    // parts of length lde, a multiple of 4 as in the reference: nme); the
    // reflectors of Q stay in A.
    double t1 = MPI_Wtime();
    m_timings.scaling = t1 - t0;
    const Index lde = Math::roundUp(n, 4);
    std::vector<double> d(static_cast<std::size_t>(n));
    std::vector<double> e(static_cast<std::size_t>(2 * lde));
    {
        PentadiagonalReduction reduction(*m_grid, n, m_options.reductionBlockSize);
        reduction.reduce(a, lda, d.data(), e.data(), lde);
    }
    t0 = MPI_Wtime();
    m_timings.reduction = t0 - t1;

    // Subdiagonals as the divide-and-conquer expects them (e2 in eigen_sx):
    // first part e[1 .. n-1], second part e[lde+2 .. lde+n-1], zero-padded.
    // The index arithmetic reproduces the reference exactly, also for n <= 2.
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

    // Divide-and-conquer: eigenvalues w and eigenvectors z of T.
    for (Index i = 0; i < n; ++i)
    {
        w[i] = d[static_cast<std::size_t>(i)];
    }
    const int info = FortranStages::divideAndConquer(n, w, shifted.data(), lde, z, ldz);
    if (info != 0)
    {
        Log::fail("PentaSolver::solve: the divide-and-conquer failed (info = " + std::to_string(info) + ")", comm,
                  2);
    }

    t1 = MPI_Wtime();
    m_timings.divideAndConquer = t1 - t0;

    // Back-transformation: Z := Q Z, with the reflectors left in A and the
    // second half of e (normalised in place).
    BackTransformation backTransformation(*m_grid, n, m_options.backTransformBlockSize, kHalfBandwidth);
    backTransformation.apply(a, lda, e.data() + lde, z, ldz);
    t0 = MPI_Wtime();
    m_timings.backTransformation = t0 - t1;

    // Eigenvalues of A from those of the scaled matrix.
    Scaling::unscaleEigenvalues(scaleExponent, n, w);
    m_timings.scaling += MPI_Wtime() - t0;
    m_timings.total = MPI_Wtime() - start;
    if (m_options.logTimings)
    {
        logStageTimes(n);
    }
#else
    (void)start;
    (void)a;
    (void)w;
    (void)z;
    Log::fail("PentaSolver::solve: this build has no solver stages yet (they come from the Fortran reference "
              "until they are ported; configure with EIGENEXA_WITH_REFERENCE=ON)",
              comm, 1);
#endif
}

}  // namespace EigenExa
