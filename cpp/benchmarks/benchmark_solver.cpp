/**
 * @file benchmark_solver.cpp
 * @brief Runs PentaSolver or the Fortran reference eigen_sx on a test matrix:
 *        time (total and per stage), memory, accuracy.
 *
 * Usage (under mpiexec):
 *   benchmark_solver [--impl penta|reference] [--penta-eigensolver dc|bi2] [--n N] [--seed S]
 *                    [--magnitude M] [--order C|R] [--mf M] [--mb M] [--repeat R] [--check]
 *                    [--eigenvalues FILE] [--tol-residual T] [--tol-orthogonality T]
 *                    [--check-samples K] [--digest] [--log-timings] [--bandwidth] [--spectrum FAMILY]
 *                    [--bi2-round-mib M]
 *   benchmark_solver --dryrun [--processes P] [--threads T] [--memory-per-process GIB]
 *                    [--penta-eigensolver dc|bi2] [--n N] [--mf M] [--mb M]
 *
 *   --impl           solver: PentaSolver (penta, default) or the reference's eigen_sx
 *                    (reference: only in builds with the reference, n < 2^31)
 *   --penta-eigensolver
 *                    PentaSolver's method for the pentadiagonal T
 *                    (Options::pentaEigensolver): dc, the divide-and-conquer,
 *                    or bi2, BI2 (optimisation.md, route P); default: the
 *                    library's default (bi2, Q36), with --impl reference dc
 *                    (the reference has only its D&C)
 *   --bi2-round-mib  BI2: Options::bisectAndInvIterRoundBytes in MiB (default
 *                    256; Q43): smaller makes its exchange take more rounds
 *                    from smaller n on, to measure their cost
 *   --n, --seed      test matrix (support/TestMatrix.hpp); default 1000, 1
 *   --magnitude      the matrix is the test matrix times M (default 1), e.g. to
 *                    exercise the scaling stage
 *   --order          process grid order; default C
 *   --mf, --mb       block sizes of reduction / back-transformation; default 48, 128
 *   --repeat         number of timed solves (A is refilled before each); default 1
 *   --check          compute residual and orthogonality (support/Verification.hpp)
 *                    and fail if they exceed the tolerances; with LP64 libraries
 *                    (without --check-samples) the local arrays must have
 *                    fewer than 2^31 elements (PBLAS), checked at the start
 *   --check-samples  with --check: estimate both from K random vectors, O(K n^2),
 *                    instead of computing them with PDGEMM, O(n^3) and slow for
 *                    large n (step 6.4); default 0 (computed)
 *   --eigenvalues    write the eigenvalues (raw little-endian doubles) to FILE,
 *                    for tests/python/eigenexa_check.py
 *   --digest         add digest_w and digest_z to the summary: 64-bit digests
 *                    (support/Digest.hpp) of the eigenvalues and of all local
 *                    eigenvectors (each process's local rows and columns, no
 *                    padding, combined in rank order) of the last solve, to
 *                    compare builds bit for bit (LP64 against ILP64, step 6.2);
 *                    with the build settings that decide the bits (integers,
 *                    FMA contraction, architecture): digests are comparable
 *                    only between runs with the same three and the same
 *                    numbers of processes and threads (with bi2 the eigenvalues
 *                    and the eigenvectors of T are the same on every grid, but
 *                    the reduction's and back-transformation's are not)
 *   --log-timings    PentaSolver's Options::logTimings: the stages and their
 *                    parts are measured (the stage keys below), and after every
 *                    solve an INFO line with the stage times, one with the
 *                    reduction's dependent pairs (C12), with dc one with the
 *                    deflation per level of merges (N4), with bi2 one with
 *                    BI2's statistics (blocks, paths, rounds)
 *   --bandwidth      after the solves (and peak_rss_mib), measure the memory
 *                    bandwidth of the run's own configuration: a STREAM-like
 *                    triad over 3 x 32 MiB per thread in every process and
 *                    thread at once (optimisation.md 5.2.5, step A0.2e)
 *   --spectrum       instead of the test matrix, the matrix with the known
 *                    eigenvalues of one of the tests' families
 *                    (support/KnownSpectrum.hpp; Spectrum::families(), its
 *                    name with '_' for ' ', e.g. cluster_1e-10, rank_5,
 *                    all_scales; the reflectors from --seed); adds the largest
 *                    eigenvalue error, relative to the largest |eigenvalue|
 *   --dryrun         solve nothing and allocate nothing: print PentaSolver's
 *                    memory estimate (PentaSolver::memoryEstimate,
 *                    optimisation.md S13a2) for the process with the largest
 *                    peak, by part, and end; from one process, to check a job
 *                    before it is submitted. Only with --impl penta; the
 *                    arrays of --check and --spectrum are not counted.
 *   --processes      with --dryrun: the processes of the job (default: those
 *                    of this run)
 *   --threads        with --dryrun: the OpenMP threads per process (default:
 *                    those of this run)
 *   --memory-per-process
 *                    with --dryrun: the memory available per process, in GiB
 *                    (e.g. a node's memory over its processes); adds
 *                    limit_mib and fits to the summary, and the exit code is 1
 *                    if the estimated peak exceeds it
 *
 * The last line of the output is a machine-readable summary, e.g.
 *   RESULT impl=penta n=1000 p=4 grid=2x2 threads=1 time=0.84 ... residual=... ...
 *
 * time: wall-clock time of the solve (minimum over the repeats), measured
 * between barriers. nominal_gflops: (10/3) n^3 / time, i.e. the reduction
 * (4/3 n^3) and the back-transformation (2 n^3), without the data-dependent
 * D&C, so that it is comparable between implementations. With --log-timings
 * (PentaSolver measures its times only then, Q34) also scaling, reduction,
 * penta_eigenproblem, backtransform: stage times of PentaSolver in the
 * fastest repeat (PentaSolver::Timings, maximum over the processes); -1 for
 * the reference, whose stage times need a timer build (cpp/README.md);
 * with penta also red_multiply, red_trailing, red_panel, red_comm: the parts
 * of reduction (PentaSolver::ReductionTimings; the compute parts without
 * their communication, red_comm with the waiting for slower processes), and
 * bt_single, bt_gather, bt_products, bt_allreduce, bt_update: the parts of
 * backtransform (PentaSolver::BackTransformationTimings; bt_gather and
 * bt_allreduce its communication of the blocks, with the waiting); with
 * the D&C also dc_leaves, dc_deflation, dc_secular, dc_pdgemm, dc_sort,
 * dc_redistribute: the parts of penta_eigenproblem
 * (PentaSolver::DivideAndConquerTimings, each phase with its
 * communication) and dc_pdgemm_gflop, the GFLOP of its pdgemm calls;
 * with bi2 also bi2_bisection, bi2_grouping, bi2_vectors, bi2_exchange,
 * bi2_order: the parts of penta_eigenproblem
 * (PentaSolver::BisectAndInvIterTimings). Each part is the maximum over the
 * processes, so the parts of a stage may add up to more than the stage.
 * With penta and --log-timings also the rates from the operation counts
 * of optimisation.md 5.2.1 (leading terms): red_gflops = (4/3) n^3 /
 * reduction, red_trailing_gflops = (2/3) n^3 / red_trailing (the half of
 * the reduction's flops in the trailing update), red_multiply_gbs =
 * (2/3) n^3 bytes / red_multiply (the upper triangle read once per pair by
 * v := A u, the bound of 5.2.1, to compare with bandwidth_gbs), with the
 * D&C dc_pdgemm_gflops = dc_pdgemm_gflop / dc_pdgemm (counted flops), and
 * bt_gflops = 2 n^3 / backtransform; GFLOP/s and GB/s of all processes
 * together. bandwidth_gbs (with --bandwidth): the triad's bandwidth of all
 * processes together, in GB/s (24 bytes per element, as STREAM).
 * peak_rss_mib: peak resident memory of the largest process, measured right
 * after the solves (before the accuracy check).
 *
 * With --dryrun the summary is, e.g.,
 *   RESULT dryrun impl=penta penta_eigensolver=bi2 n=575000 p=960 grid=30x32 threads=2 matrices_mib=...
 * in MiB per process: matrices (A and Z), eigenvalues (w), band (T),
 * reduction, penta_eigenproblem, backtransform (the stages' workspaces),
 * solver (band plus the largest stage) and peak (all of them);
 * input_dependent=1 with bi2 (PentaSolver::MemoryEstimate::inputDependent).
 */
#include "BuildDetails.hpp"
#include "Digest.hpp"
#include "EigenExa/Config.hpp"
#include "EigenExa/Log.hpp"
#include "EigenExa/PentaSolver.hpp"
#include "KnownSpectrum.hpp"
#include "Lapack.hpp"
#include "ProcessGrid.hpp"
#include "RawFile.hpp"
#include "ResidentMemory.hpp"
#include "TestMatrix.hpp"
#include "Verification.hpp"

#if EIGENEXA_TEST_WITH_REFERENCE
#include "Reference.hpp"
#endif

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace EigenExa::Benchmarks
{

using Testing::Digest;
using Testing::KnownSpectrumMatrix;
using Testing::RawFile;
using Testing::ResidentMemory;
using Testing::Spectrum;
using Testing::TestMatrix;
using Testing::Verification;

/// The solver benchmark (static members only).
class SolverBenchmark
{
private:
    /// Name in the messages about the command line.
    static inline const std::string kProgram = "benchmark_solver";

    struct Options
    {
        std::string impl = "penta";
        Index n = 1000;
        std::uint64_t seed = 1;
        double magnitude = 1.0;
        char order = 'C';
        int mForward = 48;
        int mBackward = 128;
        int repeat = 1;
        bool check = false;
        Index checkSamples = 0;  // 0: computed; otherwise estimated from this many random vectors
        std::string eigenvaluesFile;
        double tolResidual = 1e-12;
        double tolOrthogonality = 1e-12;
        bool digest = false;
        std::string pentaEigensolver;  // dc or bi2; empty until parsed: the default of the implementation
        double bi2RoundMib = 0.0;      // --bi2-round-mib; 0: the library's default
        bool logTimings = false;
        bool bandwidth = false;
        std::string spectrum;  // empty: the test matrix; otherwise a key of spectrumKey()
        bool dryrun = false;
        int processes = 0;              // with --dryrun; 0: those of this run
        int threads = 0;                // with --dryrun; 0: those of this run
        double memoryPerProcessGiB = 0.0;  // with --dryrun; 0: no limit
    };

    /// The key of a family of known spectra on the command line: its name with '_' for ' '.
    static std::string spectrumKey(const Spectrum &spectrum)
    {
        std::string key = spectrum.name();
        std::replace(key.begin(), key.end(), ' ', '_');
        return key;
    }

    /// The family of the key @p key (spectrumKey); ends the job (Log::fail, error code 2) on an unknown one.
    static Spectrum spectrumOf(const std::string &key)
    {
        std::string keys;
        for (const Spectrum &spectrum : Spectrum::families())
        {
            if (spectrumKey(spectrum) == key)
            {
                return spectrum;
            }
            keys += " " + spectrumKey(spectrum);
        }
        Log::fail(kProgram + ": unknown --spectrum " + key + " (known:" + keys + ")", MPI_COMM_WORLD, 2);
        return Spectrum::uniform();
    }

    /// The options from the command line; ends the job (Log::fail, error code 2) on a wrong one.
    static Options parse(int argc, char **argv)
    {
        Options o;
        for (int i = 1; i < argc; ++i)
        {
            const std::string arg = argv[i];
            const bool hasValue = i + 1 < argc;
            if (arg == "--impl" && hasValue)
            {
                o.impl = argv[++i];
            }
            else if (arg == "--n" && hasValue)
            {
                o.n = std::strtoll(argv[++i], nullptr, 10);
            }
            else if (arg == "--seed" && hasValue)
            {
                o.seed = std::strtoull(argv[++i], nullptr, 10);
            }
            else if (arg == "--magnitude" && hasValue)
            {
                o.magnitude = std::strtod(argv[++i], nullptr);
            }
            else if (arg == "--order" && hasValue)
            {
                o.order = argv[++i][0];
            }
            else if (arg == "--mf" && hasValue)
            {
                o.mForward = std::atoi(argv[++i]);
            }
            else if (arg == "--mb" && hasValue)
            {
                o.mBackward = std::atoi(argv[++i]);
            }
            else if (arg == "--repeat" && hasValue)
            {
                o.repeat = std::max(1, std::atoi(argv[++i]));
            }
            else if (arg == "--check")
            {
                o.check = true;
            }
            else if (arg == "--check-samples" && hasValue)
            {
                o.checkSamples = std::strtoll(argv[++i], nullptr, 10);
            }
            else if (arg == "--eigenvalues" && hasValue)
            {
                o.eigenvaluesFile = argv[++i];
            }
            else if (arg == "--tol-residual" && hasValue)
            {
                o.tolResidual = std::strtod(argv[++i], nullptr);
            }
            else if (arg == "--tol-orthogonality" && hasValue)
            {
                o.tolOrthogonality = std::strtod(argv[++i], nullptr);
            }
            else if (arg == "--digest")
            {
                o.digest = true;
            }
            else if (arg == "--penta-eigensolver" && hasValue)
            {
                o.pentaEigensolver = argv[++i];
            }
            else if (arg == "--bi2-round-mib" && hasValue)
            {
                o.bi2RoundMib = std::strtod(argv[++i], nullptr);
                if (!(o.bi2RoundMib > 0.0))
                {
                    Log::fail(kProgram + ": --bi2-round-mib must be positive", MPI_COMM_WORLD, 2);
                }
            }
            else if (arg == "--log-timings")
            {
                o.logTimings = true;
            }
            else if (arg == "--bandwidth")
            {
                o.bandwidth = true;
            }
            else if (arg == "--spectrum" && hasValue)
            {
                o.spectrum = argv[++i];
            }
            else if (arg == "--dryrun")
            {
                o.dryrun = true;
            }
            else if (arg == "--processes" && hasValue)
            {
                o.processes = std::atoi(argv[++i]);
            }
            else if (arg == "--threads" && hasValue)
            {
                o.threads = std::atoi(argv[++i]);
            }
            else if (arg == "--memory-per-process" && hasValue)
            {
                o.memoryPerProcessGiB = std::strtod(argv[++i], nullptr);
            }
            else
            {
                Log::fail(kProgram + ": unknown or incomplete option: " + arg, MPI_COMM_WORLD, 2);
            }
        }
        if (o.impl != "penta" && o.impl != "reference")
        {
            Log::fail(kProgram + ": --impl must be penta or reference", MPI_COMM_WORLD, 2);
        }
        if (o.pentaEigensolver.empty())
        {
            const bool libraryDc = PentaSolver::Options{}.pentaEigensolver ==
                                   PentaSolver::PentaEigensolver::DivideAndConquer;
            o.pentaEigensolver = o.impl == "reference" || libraryDc ? "dc" : "bi2";
        }
        if (o.pentaEigensolver != "dc" && o.pentaEigensolver != "bi2")
        {
            Log::fail(kProgram + ": --penta-eigensolver must be dc or bi2", MPI_COMM_WORLD, 2);
        }
        if (o.impl == "reference" && o.pentaEigensolver != "dc")
        {
            Log::fail(kProgram + ": --penta-eigensolver bi2 needs --impl penta", MPI_COMM_WORLD, 2);
        }
        if (!o.spectrum.empty())
        {
            spectrumOf(o.spectrum);
        }
        if (o.impl == "reference" && !EIGENEXA_TEST_WITH_REFERENCE)
        {
            Log::fail(kProgram + ": --impl reference: this build has no reference (EIGENEXA_WITH_REFERENCE=OFF)",
                      MPI_COMM_WORLD, 2);
        }
        if (o.n <= 0)
        {
            Log::fail(kProgram + ": --n must be positive", MPI_COMM_WORLD, 2);
        }
        if (o.checkSamples < 0)
        {
            Log::fail(kProgram + ": --check-samples must not be negative", MPI_COMM_WORLD, 2);
        }
        if (o.impl == "reference" && o.n > std::numeric_limits<int>::max())
        {
            Log::fail(kProgram + ": --impl reference: --n must be below 2^31 (32-bit Fortran)", MPI_COMM_WORLD, 2);
        }
        if (o.dryrun && o.impl != "penta")
        {
            Log::fail(kProgram + ": --dryrun needs --impl penta", MPI_COMM_WORLD, 2);
        }
        if (!o.dryrun && (o.processes != 0 || o.threads != 0 || o.memoryPerProcessGiB != 0.0))
        {
            Log::fail(kProgram + ": --processes, --threads and --memory-per-process need --dryrun", MPI_COMM_WORLD, 2);
        }
        if (o.processes < 0 || o.threads < 0 || o.memoryPerProcessGiB < 0.0)
        {
            Log::fail(kProgram + ": --processes, --threads and --memory-per-process must be positive", MPI_COMM_WORLD,
                      2);
        }
        return o;
    }

    /// PentaSolver's options from the command line's.
    static PentaSolver::Options pentaOptions(const Options &o)
    {
        PentaSolver::Options options;
        options.reductionBlockSize = o.mForward;
        options.backTransformBlockSize = o.mBackward;
        options.gridOrder = EigenExa::ProcessGrid::orderFromLetter(o.order);
        options.pentaEigensolver = o.pentaEigensolver == "bi2" ? PentaSolver::PentaEigensolver::BisectAndInvIter
                                                              : PentaSolver::PentaEigensolver::DivideAndConquer;
        options.logTimings = o.logTimings;
        if (o.bi2RoundMib > 0.0)
        {
            options.bisectAndInvIterRoundBytes = static_cast<std::size_t>(o.bi2RoundMib * 1024.0 * 1024.0);
        }
        return options;
    }

    /// --dryrun: prints the memory estimate on rank 0; returns whether it fits --memory-per-process.
    static bool dryrun(const Options &o, int size, int rank)
    {
        const int processes = o.processes > 0 ? o.processes : size;
        const int threads = o.threads > 0 ? o.threads : omp_get_max_threads();
        const PentaSolver::MemoryEstimate estimate =
            PentaSolver::memoryEstimate(o.n, processes, threads, pentaOptions(o));
        const int rows = EigenExa::ProcessGrid::rowsFor(processes);
        constexpr double kMiB = 1024.0 * 1024.0;
        const auto mib = [](std::size_t bytes) { return static_cast<double>(bytes) / kMiB; };
        const double limitMiB = o.memoryPerProcessGiB * 1024.0;
        const bool fits = limitMiB == 0.0 || mib(estimate.peak()) <= limitMiB;
        if (rank == 0)
        {
            std::printf("PentaSolver (%s): memory estimate for n = %lld, p = %d (grid %d x %d), %d thread(s), "
                        "mf = %d, mb = %d; MiB per process, the process with the largest peak\n",
                        o.pentaEigensolver.c_str(), static_cast<long long>(o.n), processes, rows, processes / rows,
                        threads, o.mForward, o.mBackward);
            std::printf("  A and Z (the caller's)      %12.1f\n", mib(estimate.matrices));
            std::printf("  w (the caller's)            %12.1f\n", mib(estimate.eigenvalues));
            std::printf("  T (all stages)              %12.1f\n", mib(estimate.band));
            std::printf("  reduction                   %12.1f\n", mib(estimate.reduction));
            std::printf("  eigenproblem of T           %12.1f%s\n", mib(estimate.pentaEigenproblem),
                        estimate.inputDependent ? " (depends on the input: PentaSolver::MemoryEstimate)" : "");
            std::printf("  back-transformation         %12.1f\n", mib(estimate.backTransformation));
            std::printf("  solver (T + largest stage)  %12.1f\n", mib(estimate.solver()));
            std::printf("  peak                        %12.1f\n", mib(estimate.peak()));
            if (limitMiB > 0.0)
            {
                std::printf("  available                   %12.1f: %s\n", limitMiB, fits ? "fits" : "DOES NOT FIT");
            }
            std::printf("RESULT dryrun impl=penta penta_eigensolver=%s n=%lld p=%d grid=%dx%d threads=%d mf=%d mb=%d "
                        "matrices_mib=%.1f eigenvalues_mib=%.1f band_mib=%.1f reduction_mib=%.1f "
                        "penta_eigenproblem_mib=%.1f backtransform_mib=%.1f solver_mib=%.1f peak_mib=%.1f "
                        "input_dependent=%d",
                        o.pentaEigensolver.c_str(), static_cast<long long>(o.n), processes, rows, processes / rows,
                        threads, o.mForward, o.mBackward, mib(estimate.matrices), mib(estimate.eigenvalues),
                        mib(estimate.band), mib(estimate.reduction), mib(estimate.pentaEigenproblem),
                        mib(estimate.backTransformation), mib(estimate.solver()), mib(estimate.peak()),
                        estimate.inputDependent ? 1 : 0);
            if (limitMiB > 0.0)
            {
                std::printf(" limit_mib=%.1f fits=%d", limitMiB, fits ? 1 : 0);
            }
            std::printf("\n");
            std::fflush(stdout);
        }
        return fits;
    }

    /**
     * One of the two solvers behind a common interface: process grid, local
     * array dimensions and solve(). The solver lives as long as this object.
     */
    class Solver
    {
    private:
        const Options &m_options;
        std::unique_ptr<PentaSolver> m_penta;  // null for the reference
        int m_gridRows = 0;
        int m_gridCols = 0;
        int m_myRow = 0;
        int m_myCol = 0;
        Index m_ld = 0;
        Index m_colCapacity = 0;

    public:
        explicit Solver(const Options &o) :
            m_options(o)
        {
            if (o.impl == "penta")
            {
                m_penta = std::make_unique<PentaSolver>(MPI_COMM_WORLD, pentaOptions(o));
                const LocalLayout layout = m_penta->layout(o.n);
                m_gridRows = layout.gridRows();
                m_gridCols = layout.gridCols();
                m_myRow = layout.myGridRow();
                m_myCol = layout.myGridCol();
                m_ld = layout.ld();
                m_colCapacity = layout.colCapacity();
            }
            else
            {
#if EIGENEXA_TEST_WITH_REFERENCE
                eigenexa_reference_init(MPI_Comm_c2f(MPI_COMM_WORLD), o.order);
                eigenexa_reference_get_grid(&m_gridRows, &m_gridCols, &m_myRow, &m_myCol);
                int nx = 0, ny = 0;
                eigenexa_reference_get_matdims(static_cast<int>(o.n), &nx, &ny, o.mForward, o.mBackward, 'O');
                if (nx <= 0 || ny <= 0)
                {
                    std::fprintf(stderr, "eigen_get_matdims refused n = %lld (nx = %d, ny = %d)\n",
                                 static_cast<long long>(o.n), nx, ny);
                    MPI_Abort(MPI_COMM_WORLD, 1);
                }
                m_ld = nx;
                m_colCapacity = ny;
#endif
            }
        }

        ~Solver()
        {
#if EIGENEXA_TEST_WITH_REFERENCE
            if (!m_penta)
            {
                eigenexa_reference_free();
            }
#endif
        }

        Solver(const Solver &) = delete;
        Solver &operator=(const Solver &) = delete;

        int gridRows() const { return m_gridRows; }
        int gridCols() const { return m_gridCols; }
        int myRow() const { return m_myRow; }
        int myCol() const { return m_myCol; }
        Index ld() const { return m_ld; }
        Index colCapacity() const { return m_colCapacity; }

        /// Solves; returns the stage times (all -1 for the reference).
        PentaSolver::Timings solve(double *a, double *w, double *z)
        {
            if (m_penta)
            {
                m_penta->solve(m_options.n, a, m_ld, w, z, m_ld);
                return m_penta->lastTimings();
            }
#if EIGENEXA_TEST_WITH_REFERENCE
            eigenexa_reference_sx(static_cast<int>(m_options.n), a, static_cast<int>(m_ld), w, z,
                                  static_cast<int>(m_ld), m_options.mForward, m_options.mBackward);
#endif
            return PentaSolver::Timings{-1.0,
                                        -1.0,
                                        -1.0,
                                        -1.0,
                                        -1.0,
                                        {-1.0, -1.0, -1.0, -1.0},
                                        {-1.0, -1.0, -1.0, -1.0, -1.0},
                                        {-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0},
                                        {-1.0, -1.0, -1.0, -1.0, -1.0}};
        }
    };

    /// The triad's doubles per thread and array: 32 MiB, far beyond the caches.
    static constexpr Index kTriadLength = Index{1} << 22;
    /// The triad's repeats; the fastest counts.
    static constexpr int kTriadRepeats = 10;

    /**
     * @brief The memory bandwidth of the run's own configuration
     *        (optimisation.md 5.2.5), in GB/s, all processes together.
     *        Collective.
     *
     * A STREAM-like triad a := b + s c over three arrays of kTriadLength
     * doubles per thread, in every process and thread at once (the threads
     * touch their parts first, as in the solve, with the same pinning); the
     * fastest of kTriadRepeats, each between barriers; 24 bytes per element
     * (STREAM's count, without the write-allocate of a).
     */
    static double measureBandwidth()
    {
        int size = 0;
        MPI_Comm_size(MPI_COMM_WORLD, &size);
        const Index length = kTriadLength * omp_get_max_threads();
        const auto count = static_cast<std::size_t>(length);
        std::unique_ptr<double[]> a(new double[count]);
        std::unique_ptr<double[]> b(new double[count]);
        std::unique_ptr<double[]> c(new double[count]);
        constexpr double kScalar = 3.0;
#pragma omp parallel for schedule(static)
        for (Index i = 0; i < length; ++i)
        {
            a[i] = 0.0;
            b[i] = 1.0;
            c[i] = 2.0;
        }
        double best = std::numeric_limits<double>::infinity();
        for (int r = 0; r < kTriadRepeats; ++r)
        {
            MPI_Barrier(MPI_COMM_WORLD);
            const double start = MPI_Wtime();
#pragma omp parallel for schedule(static)
            for (Index i = 0; i < length; ++i)
            {
                a[i] = b[i] + kScalar * c[i];
            }
            MPI_Barrier(MPI_COMM_WORLD);
            best = std::min(best, MPI_Wtime() - start);
        }
        // a is read back, so the triad cannot be left out: b + 3 c = 7 everywhere.
        if (a[0] != 7.0 || a[count - 1] != 7.0)
        {
            Log::fail("benchmark_solver: the triad's result is wrong", MPI_COMM_WORLD, 2);
        }
        return 1e-9 * 24.0 * static_cast<double>(length) * static_cast<double>(size) / best;
    }

    /// @p amount / @p seconds, or 0 if @p seconds is not positive.
    static double rate(double amount, double seconds) { return seconds > 0.0 ? amount / seconds : 0.0; }

public:
    SolverBenchmark() = delete;

    /// Runs the benchmark; returns the exit code (1 if the accuracy check failed).
    static int run(int argc, char **argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
        int rank = 0;
        int size = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        MPI_Comm_size(MPI_COMM_WORLD, &size);

        const Options o = parse(argc, argv);
        if (o.dryrun)
        {
            const bool fits = dryrun(o, size, rank);
            MPI_Finalize();
            return fits ? 0 : 1;
        }
        bool passed = true;
        double bestTime = std::numeric_limits<double>::infinity();
        double sumTime = 0.0;
        // scaling, reduction, the eigenproblem of T, back-transformation; BI2's parts; the reduction's parts;
        // the back-transformation's parts; the D&C's parts and its pdgemm flops.
        constexpr int kStages = 25;
        double bestStages[kStages];
        std::fill(bestStages, bestStages + kStages, -1.0);
        const bool bisectAndInvIter = o.impl == "penta" && o.pentaEigensolver == "bi2";
        double peakRss = 0.0;
        double residual = -1.0, orthogonality = -1.0;
        double eigenvalueError = -1.0;  // with --spectrum
        std::uint64_t digestW = 0, digestZ = 0;
        int gridRows = 0, gridCols = 0;

        {
            Solver solver(o);
            gridRows = solver.gridRows();
            gridCols = solver.gridCols();
            const Index ld = solver.ld();
            // --check without samples: PBLAS addresses the local arrays (Verification) in Lapack::Int; an LP64
            // build fails here, not after the solve (S13a3).
            if (o.check && o.checkSamples == 0)
            {
                Lapack::toInt(ld * solver.colCapacity(),
                              kProgram + " --check: a local array (addressed by PBLAS; --check-samples avoids it)",
                              MPI_COMM_WORLD);
            }
            const std::size_t localSize = static_cast<std::size_t>(ld * solver.colCapacity());
            std::vector<double> a(localSize);
            std::vector<double> z(localSize);
            std::vector<double> w(static_cast<std::size_t>(o.n));

            if (rank == 0)
            {
                std::printf("%s: n = %lld, seed = %llu, p = %d (grid %d x %d, order %c), %d thread(s), "
                            "ld = %lld, column capacity = %lld, mf = %d, mb = %d\n",
                            o.impl == "penta" ? "PentaSolver" : "reference eigen_sx", static_cast<long long>(o.n),
                            static_cast<unsigned long long>(o.seed), size, gridRows, gridCols, o.order,
                            omp_get_max_threads(), static_cast<long long>(ld),
                            static_cast<long long>(solver.colCapacity()), o.mForward, o.mBackward);
                std::fflush(stdout);
            }

            // The test matrix times the magnitude.
            // The matrix with a known spectrum (--spectrum), formed once: its constructor costs O(n^2).
            std::unique_ptr<KnownSpectrumMatrix> known;
            if (!o.spectrum.empty())
            {
                known = std::make_unique<KnownSpectrumMatrix>(spectrumOf(o.spectrum).values(o.n), o.seed);
            }
            const LocalLayout local(o.n, gridRows, gridCols, solver.myRow(), solver.myCol(), o.mBackward);
            const auto fill = [&]()
            {
                if (!known)
                {
                    TestMatrix::fillLocal(o.n, o.seed, gridRows, gridCols, solver.myRow(), solver.myCol(), a.data(),
                                          ld, o.magnitude);
                    return;
                }
                known->fillLocal(gridRows, gridCols, solver.myRow(), solver.myCol(), a.data(), ld);
                for (Index c = 0; c < local.localCols() && o.magnitude != 1.0; ++c)
                {
                    for (Index r = 0; r < local.localRows(); ++r)
                    {
                        a[static_cast<std::size_t>(r + c * ld)] *= o.magnitude;
                    }
                }
            };

            for (int r = 0; r < o.repeat; ++r)
            {
                fill();
                MPI_Barrier(MPI_COMM_WORLD);
                const double t0 = MPI_Wtime();
                const PentaSolver::Timings timings = solver.solve(a.data(), w.data(), z.data());
                MPI_Barrier(MPI_COMM_WORLD);
                const double t = MPI_Wtime() - t0;

                // Stage times: maximum over the processes.
                const PentaSolver::BisectAndInvIterTimings &parts = timings.bisectAndInvIter;
                const PentaSolver::ReductionTimings &reduction = timings.reductionParts;
                const PentaSolver::BackTransformationTimings &back = timings.backTransformationParts;
                const PentaSolver::DivideAndConquerTimings &dc = timings.divideAndConquer;
                double stages[kStages] = {timings.scaling,           timings.reduction,     timings.pentaEigenproblem,
                                          timings.backTransformation, parts.bisection,       parts.grouping,
                                          parts.vectors,              parts.exchange,        parts.order,
                                          reduction.multiply,         reduction.trailing,    reduction.panel,
                                          reduction.communication,    back.single,           back.gather,
                                          back.products,              back.allreduce,        back.update,
                                          dc.leaves,                  dc.deflation,          dc.secular,
                                          dc.pdgemm,                  dc.sort,               dc.redistribute,
                                          dc.pdgemmFlops};
                MPI_Allreduce(MPI_IN_PLACE, stages, kStages, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
                if (t < bestTime)
                {
                    bestTime = t;
                    std::copy(stages, stages + kStages, bestStages);
                }
                sumTime += t;
                if (rank == 0 && (o.repeat > 1 || o.impl == "penta"))
                {
                    std::printf("  solve %d: %.3f s", r + 1, t);
                    if (o.impl == "penta" && o.logTimings)
                    {
                        std::printf(" (scaling %.3f, reduction %.3f, %s %.3f, back-transformation %.3f)", stages[0],
                                    stages[1], bisectAndInvIter ? "BI2" : "D&C", stages[2], stages[3]);
                        std::printf("; reduction: multiply %.3f, trailing %.3f, panel %.3f, communication %.3f",
                                    stages[9], stages[10], stages[11], stages[12]);
                        std::printf("; back-transformation: single %.3f, gather %.3f, products %.3f, allreduce %.3f, "
                                    "update %.3f",
                                    stages[13], stages[14], stages[15], stages[16], stages[17]);
                        if (!bisectAndInvIter)
                        {
                            std::printf("; D&C: leaves %.3f, deflation %.3f, secular %.3f, pdgemm %.3f (%.3g GFLOP), "
                                        "sort %.3f, redistribute %.3f",
                                        stages[18], stages[19], stages[20], stages[21], 1e-9 * stages[24], stages[22],
                                        stages[23]);
                        }
                        if (bisectAndInvIter)
                        {
                            std::printf("; BI2: bisection %.3f, grouping %.3f, vectors %.3f, exchange "
                                        "%.3f, order %.3f",
                                        stages[4], stages[5], stages[6], stages[7], stages[8]);
                        }
                    }
                    std::printf("\n");
                    std::fflush(stdout);
                }
            }

            peakRss = ResidentMemory::peakMiB();
            MPI_Allreduce(MPI_IN_PLACE, &peakRss, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);

            // The eigenvalues against the prescribed ones (--spectrum).
            if (known)
            {
                double largest = 0.0;
                for (std::size_t i = 0; i < w.size(); ++i)
                {
                    const double lambda = o.magnitude * known->eigenvalues()[i];
                    largest = std::max(largest, std::abs(lambda));
                    eigenvalueError = std::max(eigenvalueError, std::abs(w[i] - lambda));
                }
                eigenvalueError /= largest > 0.0 ? largest : 1.0;
                if (rank == 0)
                {
                    std::printf("largest eigenvalue error against the prescribed spectrum %.3e, relative to the "
                                "largest |eigenvalue|\n",
                                eigenvalueError);
                }
            }

            if (o.digest)
            {
                // The eigenvalues are the same on every process (rank 0's are printed);
                // the eigenvectors without the padding of the local arrays.
                digestW = Digest::ofDoubles(w.data(), o.n);
                digestZ = Digest::overProcesses(Digest::ofLocalMatrix(z.data(), local.localRows(),
                                                                      local.localCols(), ld),
                                                MPI_COMM_WORLD);
            }

            if (o.check)
            {
                const ProcessGrid grid(MPI_COMM_WORLD, ProcessGrid::orderFromLetter(o.order));
                if (grid.rows() != gridRows || grid.cols() != gridCols || grid.myRow() != solver.myRow() ||
                    grid.myCol() != solver.myCol())
                {
                    std::fprintf(stderr, "rank %d: ProcessGrid differs from the solver's grid\n", rank);
                    MPI_Abort(MPI_COMM_WORLD, 1);
                }
                fill();  // A was destroyed
                const double checkStart = MPI_Wtime();
                if (o.checkSamples > 0)
                {
                    residual = Verification::sampledResidual(grid, o.n, a.data(), ld, w.data(), z.data(), ld,
                                                             o.checkSamples);
                    orthogonality =
                        Verification::sampledOrthogonalityError(grid, o.n, z.data(), ld, o.checkSamples);
                }
                else
                {
                    residual = Verification::relativeResidual(grid, o.n, a.data(), ld, w.data(), z.data(), ld);
                    orthogonality = Verification::orthogonalityError(grid, o.n, z.data(), ld);
                }
                const double checkTime = MPI_Wtime() - checkStart;
                const std::string how = o.checkSamples > 0 ? "estimated from " + std::to_string(o.checkSamples) +
                                                                 " random vectors"
                                                           : "computed";
                passed = residual <= o.tolResidual && orthogonality <= o.tolOrthogonality;
                if (rank == 0)
                {
                    std::printf("residual %.3e (tolerance %.0e), orthogonality %.3e (tolerance %.0e): %s (%s, %.1f s)\n",
                                residual, o.tolResidual, orthogonality, o.tolOrthogonality, passed ? "ok" : "FAILED",
                                how.c_str(), checkTime);
                }
            }

            if (rank == 0 && !o.eigenvaluesFile.empty() &&
                !RawFile::writeDoubles(o.eigenvaluesFile, w.data(), w.size()))
            {
                std::fprintf(stderr, "cannot write %s\n", o.eigenvaluesFile.c_str());
                passed = false;
            }
        }  // the solver is released here, before MPI_Finalize

        // After the solves and the measurement of peak_rss_mib, which the triad's arrays would raise.
        const double bandwidth = o.bandwidth ? measureBandwidth() : -1.0;
        if (rank == 0 && o.bandwidth)
        {
            std::printf("memory bandwidth (triad, %d processes x %d threads): %.1f GB/s\n", size,
                        omp_get_max_threads(), bandwidth);
        }

        if (rank == 0)
        {
            const double nominalFlops =
                10.0 / 3.0 * static_cast<double>(o.n) * static_cast<double>(o.n) * static_cast<double>(o.n);
            std::printf("RESULT impl=%s penta_eigensolver=%s matrix=%s n=%lld seed=%llu p=%d grid=%dx%d order=%c "
                        "threads=%d "
                        "time=%.6f mean_time=%.6f nominal_gflops=%.3f "
                        "peak_rss_mib=%.1f residual=%.3e orthogonality=%.3e",
                        o.impl.c_str(), o.pentaEigensolver.c_str(), o.spectrum.empty() ? "test" : o.spectrum.c_str(),
                        static_cast<long long>(o.n),
                        static_cast<unsigned long long>(o.seed), size, gridRows, gridCols, o.order,
                        omp_get_max_threads(), bestTime, sumTime / o.repeat, 1e-9 * nominalFlops / bestTime, peakRss,
                        residual, orthogonality);
            if (o.bandwidth)
            {
                std::printf(" bandwidth_gbs=%.3f", bandwidth);
            }
            if (o.logTimings)
            {
                std::printf(" scaling=%.6f reduction=%.6f penta_eigenproblem=%.6f backtransform=%.6f", bestStages[0],
                            bestStages[1], bestStages[2], bestStages[3]);
            }
            // The rates from the counts of optimisation.md 5.2.1 (GFLOP and GB of all processes).
            const double cube = 1e-9 * nominalFlops * 3.0 / 10.0;  // n^3 / 1e9
            if (o.impl == "penta" && o.logTimings)
            {
                std::printf(" red_multiply=%.6f red_trailing=%.6f red_panel=%.6f red_comm=%.6f", bestStages[9],
                            bestStages[10], bestStages[11], bestStages[12]);
                std::printf(" red_gflops=%.3f red_trailing_gflops=%.3f red_multiply_gbs=%.3f",
                            rate(4.0 / 3.0 * cube, bestStages[1]), rate(2.0 / 3.0 * cube, bestStages[10]),
                            rate(2.0 / 3.0 * cube, bestStages[9]));
                std::printf(" bt_single=%.6f bt_gather=%.6f bt_products=%.6f bt_allreduce=%.6f bt_update=%.6f",
                            bestStages[13], bestStages[14], bestStages[15], bestStages[16], bestStages[17]);
                std::printf(" bt_gflops=%.3f", rate(2.0 * cube, bestStages[3]));
            }
            if (o.impl == "penta" && !bisectAndInvIter && o.logTimings)
            {
                std::printf(" dc_leaves=%.6f dc_deflation=%.6f dc_secular=%.6f dc_pdgemm=%.6f dc_pdgemm_gflop=%.3f "
                            "dc_sort=%.6f dc_redistribute=%.6f",
                            bestStages[18], bestStages[19], bestStages[20], bestStages[21], 1e-9 * bestStages[24],
                            bestStages[22], bestStages[23]);
                std::printf(" dc_pdgemm_gflops=%.3f", rate(1e-9 * bestStages[24], bestStages[21]));
            }
            if (bisectAndInvIter && o.logTimings)
            {
                std::printf(" bi2_bisection=%.6f bi2_grouping=%.6f bi2_vectors=%.6f bi2_exchange=%.6f bi2_order=%.6f",
                            bestStages[4], bestStages[5], bestStages[6], bestStages[7], bestStages[8]);
            }
            if (!o.spectrum.empty())
            {
                std::printf(" eigenvalue_error=%.3e", eigenvalueError);
            }
            if (o.digest)
            {
                // With the build settings that decide the bits (D5, D18, C1):
                // digests compare only between runs with the same three (and the same machine with "native").
                std::printf(" integers=%s contract=%s arch=%s digest_w=%016llx digest_z=%016llx",
                            EIGENEXA_ILP64 ? "ilp64" : "lp64", EIGENEXA_FP_CONTRACT_ENABLED ? "on" : "off",
                            EIGENEXA_ARCH_NAME,
                            static_cast<unsigned long long>(digestW), static_cast<unsigned long long>(digestZ));
            }
            std::printf("\n");
        }

        int ok = passed ? 1 : 0;
        MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        MPI_Finalize();
        return ok ? 0 : 1;
    }
};

}  // namespace EigenExa::Benchmarks

int main(int argc, char **argv)
{
    return EigenExa::Benchmarks::SolverBenchmark::run(argc, argv);
}
