/**
 * @file PentaSolver.hpp
 * @brief All eigenvalues and eigenvectors of a distributed dense symmetric
 *        matrix, via reduction to pentadiagonal form (doc/C++PORT.md, D9).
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
 * During the port, solve() calls the stages of the Fortran reference that are
 * not ported yet (doc/C++PORT.md, D14), with their limitations: only one
 * PentaSolver at a time, a communicator with all processes of MPI_COMM_WORLD
 * in the same order, local arrays below 2^31 elements, leading dimensions
 * that are multiples of 8 (the reference's code compiled with Intel
 * compilers assumes aligned columns; layout(n).ld() always is one), and no
 * solve() in builds without the reference (ILP64). These are not checked:
 * the intermediate library is for testing only.
 */
#pragma once

#include "EigenExa/LocalLayout.hpp"
#include "EigenExa/Types.hpp"

#include <mpi.h>

#include <memory>

namespace EigenExa
{

class ProcessGrid;

/// Distributed dense symmetric eigensolver (all eigenvalues and eigenvectors).
class PentaSolver
{
public:
    /// Tuning parameters; the defaults are those of the reference.
    struct Options
    {
        Index reductionBlockSize = 48;                 ///< Block size of the reduction (m_forward).
        Index backTransformBlockSize = 128;            ///< Block size of the back-transformation (m_backward).
        GridOrder gridOrder = GridOrder::ColumnMajor;  ///< Rank order of the process grid (D12).
    };

private:
    /// Half-bandwidth of the pentadiagonal matrix (MBAND).
    static constexpr Index kHalfBandwidth = 2;

    Options m_options;
    std::unique_ptr<ProcessGrid> m_grid;

    /// Log::fail unless all processes run the same number of OpenMP threads. Collective.
    void checkThreads() const;

public:
    /**
     * @brief Sets up the solver on @p comm. Collective over @p comm.
     *
     * Duplicates @p comm (the solver's messages never mix with the caller's)
     * and builds the process grid.
     *
     * @param comm    Communicator of the processes that solve together.
     * @param options Tuning parameters.
     */
    PentaSolver(MPI_Comm comm, const Options& options);

    /// Same with the default options (those of the reference).
    explicit PentaSolver(MPI_Comm comm);

    /// Releases the communicators and the process grid. Collective; before MPI_Finalize.
    ~PentaSolver();

    PentaSolver(const PentaSolver&) = delete;
    PentaSolver& operator=(const PentaSolver&) = delete;
    PentaSolver(PentaSolver&&) = delete;
    PentaSolver& operator=(PentaSolver&&) = delete;

    /// The options given at construction.
    const Options& options() const { return m_options; }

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
     * Fails (Log::fail) if A contains a NaN or an infinite element.
     *
     * @param n   Matrix size (n >= 0; nothing is done for n = 0).
     * @param a   In: local part of A (full storage: both triangles).
     *            Out: destroyed. At least lda * layout(n).colCapacity() elements.
     * @param lda Leading dimension of @p a, at least layout(n).ld().
     * @param w   Out: all n eigenvalues in ascending order, on every process.
     * @param z   Out: local part of the eigenvectors (column j belongs to w[j]),
     *            same layout as A. At least ldz * layout(n).colCapacity() elements.
     * @param ldz Leading dimension of @p z, at least layout(n).ld().
     */
    void solve(Index n, double* a, Index lda, double* w, double* z, Index ldz);
};

}  // namespace EigenExa
