/**
 * @file PentaSolver.hpp
 * @brief All eigenvalues and eigenvectors of a distributed dense symmetric
 *        matrix, via reduction to pentadiagonal form.
 *
 * Replaces the reference's eigen_init / eigen_get_matdims / eigen_sx /
 * eigen_free (src/eigen_libs.F, src/eigen_sx.F) for mode 'A'.
 *
 * Usage:
 * @code
 *   EigenExa::PentaSolver solver(comm);             // collective
 *   const EigenExa::LocalLayout layout = solver.layout(n);
 *   std::vector<double> a(layout.localSize()), z(layout.localSize()), w(n);
 *   // fill a: local element (i, j) at a[i + j * layout.ld()] is global element
 *   // (layout.globalRow(i), layout.globalCol(j)), for i < localRows(), j < localCols()
 *   solver.solve(n, a.data(), layout.ld(), w.data(), z.data(), layout.ld());  // collective
 * @endcode
 *
 * Requirements (README, section 3.4): MPI initialised with at least
 * MPI_THREAD_FUNNELED (the solver calls MPI only from the calling thread,
 * outside its OpenMP parallel regions); the same number of OpenMP threads
 * on every process; the solver destroyed before MPI_Finalize. Errors are
 * fatal: the solver writes one line to stderr and calls MPI_Abort.
 *
 * Sizes: every size, index and offset is 64-bit (Index). With LP64 BLAS,
 * LAPACK and ScaLAPACK (32-bit integers) every size passed to them must fit,
 * and so must the divide-and-conquer's local block of about n^2 / p
 * elements, which ScaLAPACK addresses with 32-bit offsets; solve() checks
 * this before it starts. With ILP64 libraries (EIGENEXA_ILP64) only memory
 * limits the size. Libraries of the other integer width than the build's
 * are detected when the solver is created (a fatal error naming the
 * library, rather than a crash or wrong results; Version::ilp64() tells
 * the build's width).
 */
#pragma once

#include "EigenExa/LocalLayout.hpp"
#include "EigenExa/Types.hpp"

#include <mpi.h>

#include <cstddef>
#include <memory>

namespace EigenExa
{

class ProcessGrid;
struct GridPlace;

/// Distributed dense symmetric eigensolver (all eigenvalues and eigenvectors).
class PentaSolver
{
public:
    /**
     * The method for the eigenproblem of the pentadiagonal matrix T: the
     * reference's divide-and-conquer (D&C), or bisection and inverse
     * iteration (BI2), which needs memory independent of the input and
     * gives the same bits on every grid. BI2 is the default; the D&C is the
     * user's choice, without an automatic switch between them. BI2 suits
     * all inputs: it is the faster above n of about 6000 for most spectra
     * and about 15000 for tight clusters, with about half the D&C's memory.
     * The D&C pays off only for spectra known to be highly degenerate (many
     * equal eigenvalues), where it deflates nearly everything; there BI2 is
     * slower by a share that falls with n (2.6 times at n = 20000, a few
     * per cent at n = 500000). BI2 reads B I I = B I^2, named like MR^3; the
     * identifier BisectAndInvIter is abbreviated to mirror DivideAndConquer.
     */
    enum class PentaEigensolver
    {
        DivideAndConquer,
        BisectAndInvIter
    };

    /// Tuning parameters; the defaults are those of the reference, but for the method for T (BI2).
    struct Options
    {
        /// Block size of the reduction (m_forward); even, as the reduction works on pairs of columns.
        Index reductionBlockSize = 48;
        Index backTransformBlockSize = 128;            ///< Block size of the back-transformation (m_backward).
        GridOrder gridOrder = GridOrder::ColumnMajor;  ///< Rank order of the process grid (Types.hpp).
        PentaEigensolver pentaEigensolver = PentaEigensolver::BisectAndInvIter;  ///< The method for T.
        /// Measure the times of the stages and their parts (lastTimings(); otherwise they are all 0) and,
        /// after each solve(), write the times and the statistics to stderr on rank 0: the reduction's
        /// dependent pairs of columns, with the divide-and-conquer its deflation per level of merges, with
        /// BI2 its blocks, paths and rounds. Without it the solver writes nothing, but for a fatal error.
        bool logTimings = false;
        /// BI2 only: about the bytes of a process's vectors in one round of its exchange, a bound of its two
        /// buffers of the round (plus one item each). Below the default of 256 MiB only from n of about 262000
        /// on: then fewer vectors per round, more rounds (one MPI_Alltoallv each); the results do not depend on
        /// it.
        std::size_t bisectAndInvIterRoundBytes = std::size_t{256} << 20;
    };

    /**
     * @brief Wall-clock times of the parts of the reduction in one solve()
     *        on the calling process, in seconds (MPI_Wtime, no extra
     *        synchronisation); measured only with Options::logTimings,
     *        otherwise all zero.
     *
     * The compute parts are measured without their communication, so the
     * four add up to the reduction's own work (Timings::reduction adds its
     * set-up); communication includes the waiting for slower processes.
     */
    struct ReductionTimings
    {
        double multiply = 0.0;       ///< v := A u, the products with the remaining matrix, pair by pair.
        double trailing = 0.0;       ///< The trailing update after each panel (two dgemm per block).
        double panel = 0.0;          ///< The rest: reflectors, update vectors, panel update and load/store.
        double communication = 0.0;  ///< All MPI calls (broadcasts, sums, the vectors' redistribution).
    };

    /**
     * @brief Wall-clock times of the parts of the back-transformation in
     *        one solve() on the calling process, in seconds (MPI_Wtime, no
     *        extra synchronisation); measured only with Options::logTimings,
     *        otherwise all zero.
     *
     * Consecutive, so they add up to the back-transformation's own work
     * (Timings::backTransformation adds its set-up); the two communication
     * parts include the waiting for slower processes.
     */
    struct BackTransformationTimings
    {
        double single = 0.0;     ///< The normalisation and the reflectors applied one by one, with their MPI calls.
        double gather = 0.0;     ///< The blocks of reflectors into the grid rows (pack, MPI_Allgather, unpack).
        double products = 0.0;   ///< S := -V^T V and W := V^T Z of each block (dgemm).
        double allreduce = 0.0;  ///< The sums of S and W over the grid columns.
        double update = 0.0;     ///< V := V S^-1 (dtrsm) and Z := Z + V W (dgemm) of each block.
    };

    /**
     * @brief Wall-clock times of the parts of the divide-and-conquer in one
     *        solve() on the calling process, in seconds (MPI_Wtime, no
     *        extra synchronisation), and the flops of its pdgemm; measured
     *        only with Options::logTimings, otherwise all zero, and all zero
     *        with BI2.
     *
     * Consecutive phases, each with its own communication (which is
     * interleaved with the computing there), so they add up to the
     * divide-and-conquer's own work (Timings::pentaEigenproblem adds its
     * set-up).
     */
    struct DivideAndConquerTimings
    {
        double leaves = 0.0;        ///< The scaling and tearing of T, the leaves' eigenproblems (dstedc).
        double deflation = 0.0;     ///< Each merge's z, the deflation with its rotations and the column grouping.
        double secular = 0.0;       ///< Each merge's secular equation: roots, Loewner factors, the vectors U.
        double pdgemm = 0.0;        ///< Each merge's Q := Q2 U (pdgemm), and its deflated columns back.
        double sort = 0.0;          ///< The eigenpairs into ascending order, and the unscaling.
        double redistribute = 0.0;  ///< Z into the caller's element-cyclic layout, the eigenvalues' broadcast.
        double pdgemmFlops = 0.0;   ///< Not a time: the flops of all pdgemm calls, 2 m n k each (all processes).
    };

    /**
     * @brief Wall-clock times of the parts of BI2 in one solve() on the
     *        calling process, in seconds (MPI_Wtime, no extra
     *        synchronisation); measured only with Options::logTimings,
     *        otherwise all zero, and all zero with the divide-and-conquer.
     */
    struct BisectAndInvIterTimings
    {
        double bisection = 0.0;  ///< The splitting of T and the brackets of all eigenvalues.
        double grouping = 0.0;   ///< The groups, their paths, the isolations (with their gather), the safety net.
        double vectors = 0.0;    ///< The eigenvectors of all paths, round by round.
        double exchange = 0.0;   ///< The rounds' exchange of the eigenvectors, and the gather of the eigenvalues.
        double order = 0.0;      ///< The moves of columns into the order of the eigenvalues.
    };

    /**
     * @brief Wall-clock times of the stages of one solve() on the calling
     *        process, in seconds (MPI_Wtime, no extra synchronisation);
     *        measured only with Options::logTimings, otherwise all zero
     *        (the measuring is a service, not part of the solve).
     *
     * The stages are collective, so the times of different processes are
     * similar but not equal; benchmarks take the maximum over the processes.
     */
    struct Timings
    {
        double scaling = 0.0;             ///< Scaling of A and unscaling of the eigenvalues.
        double reduction = 0.0;           ///< Reduction to pentadiagonal form.
        double pentaEigenproblem = 0.0;   ///< The eigenproblem of T (Options::pentaEigensolver), with its input.
        double backTransformation = 0.0;  ///< Back-transformation of the eigenvectors.
        double total = 0.0;               ///< The whole solve(), including the argument checks.
        ReductionTimings reductionParts;                    ///< The parts of reduction.
        BackTransformationTimings backTransformationParts;  ///< The parts of backTransformation.
        DivideAndConquerTimings divideAndConquer;           ///< The parts of pentaEigenproblem with the D&C.
        BisectAndInvIterTimings bisectAndInvIter;           ///< The parts of pentaEigenproblem with BI2.
    };

    /**
     * @brief An estimate of the memory of one process in a solve(), in bytes
     *        (memoryEstimate()).
     *
     * The arrays the solver allocates, by stage; the stages run one after
     * another and free their memory, so the solver's peak is the band plus
     * the largest stage. Not counted: the memory of the MPI library, of
     * BLAS, LAPACK and ScaLAPACK (their buffers, e.g. pdgemm's in the
     * divide-and-conquer), and the program's code, stacks and heap
     * overhead. A page the solver allocates but never touches counts too:
     * the estimate bounds the resident memory rather than predicts it.
     */
    struct MemoryEstimate
    {
        std::size_t matrices = 0;     ///< A and Z, the caller's: 2 layout(n).localSize() doubles.
        std::size_t eigenvalues = 0;  ///< w, the caller's: n doubles.
        std::size_t band = 0;         ///< T (d, e and the shifted e), held during all stages.
        std::size_t reduction = 0;    ///< The reduction's workspace (without A).
        /// The eigenproblem of T (without Z, which holds the D&C's Q); with BI2 see inputDependent.
        std::size_t pentaEigenproblem = 0;
        std::size_t backTransformation = 0;  ///< The back-transformation's workspace (without A and Z).
        /**
         * True with BI2: its estimate assumes that no group of close
         * eigenvalues needs more than its block path's 128 vectors at once
         * (a larger sub-group of its safety net adds n doubles per vector on
         * one process), and every thread on its
         * dearest path at once. The D&C's sizes do not depend on the input.
         */
        bool inputDependent = false;

        /// The solver's own memory at its peak: the band plus the largest stage.
        std::size_t solver() const;
        /// With the caller's arrays: matrices + eigenvalues + solver().
        std::size_t peak() const;
    };

private:
    /// Half-bandwidth of the pentadiagonal matrix (MBAND).
    static constexpr Index kHalfBandwidth = 2;

    Options m_options;
    std::unique_ptr<ProcessGrid> m_grid;
    Timings m_timings;

    /// Writes m_timings for a solve of size @p n to stderr (rank 0 only).
    void logStageTimes(Index n) const;

    /// memoryEstimate() for the process at @p place.
    static MemoryEstimate memoryEstimateAt(Index n, const GridPlace &place, int threads, const Options &options);

    /// A fatal error unless all processes run the same number of OpenMP threads. Collective.
    void checkThreads() const;

public:
    /**
     * @brief Sets up the solver on @p comm. Collective over @p comm.
     *
     * Duplicates @p comm (the solver's messages never mix with the caller's)
     * and builds the process grid: rows x cols processes, rows the largest
     * divisor of the number of processes p with rows^2 <= p. Fails (a
     * fatal error) if the options are invalid (a block size below 1, an odd
     * reduction block size) or if the linked BLAS/LAPACK/ScaLAPACK use the
     * other integer width than this build. One solver solves any number
     * of matrices, of any sizes.
     *
     * @param comm    Communicator of the processes that solve together.
     * @param options Tuning parameters.
     */
    PentaSolver(MPI_Comm comm, const Options &options);

    /// Same with the default options (those of the reference).
    explicit PentaSolver(MPI_Comm comm);

    /// Releases the communicators and the process grid. Collective; before MPI_Finalize.
    ~PentaSolver();

    PentaSolver(const PentaSolver &) = delete;
    PentaSolver &operator=(const PentaSolver &) = delete;
    PentaSolver(PentaSolver &&) = delete;
    PentaSolver &operator=(PentaSolver &&) = delete;

    /// The options given at construction.
    const Options &options() const { return m_options; }

    /// Stage times of the last solve() on this process (all zero before the first, and without logTimings).
    const Timings &lastTimings() const { return m_timings; }

    /**
     * @brief Local storage this process provides for an n x n matrix, and the
     *        local <-> global index mapping (replaces eigen_get_matdims).
     *
     * The arrays a and z of solve() need layout(n).localSize() elements each:
     * the solver uses them as workspace beyond the matrix itself.
     */
    LocalLayout layout(Index n) const;

    /**
     * @brief All eigenvalues and eigenvectors of the symmetric matrix A. Collective.
     *
     * Fails (a fatal error) if A contains a NaN or an infinite element, if lda
     * or ldz is below layout(n).ld(), if the processes run different numbers
     * of OpenMP threads, if a size exceeds the integers of LP64 libraries,
     * or if the divide-and-conquer fails; with BI2 also on the rare inputs
     * it does not support (a sub-group of its safety net without a margin or
     * wider than eps ||T||; not met in any test or run so far).
     *
     * @param n   Matrix size (n >= 0; nothing is done for n = 0).
     * @param a   In: local part of A (full storage: both triangles).
     *            Out: destroyed. At least lda * layout(n).colCapacity() elements;
     *            the padding rows (local rows layout(n).localRows() .. lda - 1)
     *            are not touched (they are not part of the matrix).
     * @param lda Leading dimension of @p a, at least layout(n).ld().
     * @param w   Out: all n eigenvalues in ascending order, on every process.
     * @param z   Out: local part of the eigenvectors (column j belongs to w[j]),
     *            same layout as A. At least ldz * layout(n).colCapacity() elements;
     *            also used as workspace, so its padding holds intermediate values
     *            afterwards.
     * @param ldz Leading dimension of @p z, at least layout(n).ld().
     */
    void solve(Index n, double *a, Index lda, double *w, double *z, Index ldz);

    /**
     * @brief The memory a solve() of size @p n would take per process, on
     *        @p processes processes with @p threads OpenMP threads each
     *        and these @p options: the estimate of the process with the
     *        largest peak (MemoryEstimate).
     *
     * Allocates and communicates nothing, so a job can be checked before
     * it runs, from one process (benchmark_solver --dryrun). The grid is the
     * one the constructor would build (rows the largest divisor of
     * @p processes with rows^2 <= processes); leading dimensions as
     * layout(n).ld(). Fails (a fatal error, on MPI_COMM_SELF) for n < 0,
     * processes < 1 or threads < 1.
     */
    static MemoryEstimate memoryEstimate(Index n, int processes, int threads, const Options &options);
};

}  // namespace EigenExa
