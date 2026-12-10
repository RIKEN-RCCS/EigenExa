/**
 * @file test_penta_solver.cpp
 * @brief Tests of EigenExa::PentaSolver (step 1.5: the C++ driver; all its
 *        stages C++ since step 5.9, in every build since step 6.1).
 *
 * Default mode: for both grid orders, several block sizes and matrix sizes
 * n = 1 .. 400 (test matrices), with leading dimensions larger than
 * layout(n).ld(), and with small and large matrices (magnitudes 1e-150 ..
 * 1e100):
 *  - the residual and the orthogonality error are below 1e-12, also with
 *    an odd padding of the leading dimensions (no alignment assumed);
 *  - in builds with the reference (EIGENEXA_TEST_WITH_REFERENCE; not ILP64):
 *    PentaSolver::solve gives bit-for-bit the eigenvalues and eigenvectors
 *    of the reference's eigen_sx on the same input, except for matrices that
 *    the port's scaling scales (outside [2^-200, 8.2e76], D15), and on grids
 *    where the reference's reduction sums by hand
 *    (ReferenceSums::byHandInReduction: icpx builds with 3 or more processes
 *    in a grid row or column; doc/C++PORT.md, D16 and step 4.6): there the
 *    eigenvalues within kEigenvalueTolerance relative to the largest
 *    |eigenvalue|, and the eigenvectors only through the residual and the
 *    orthogonality;
 *  - layout(n) equals a LocalLayout built from the solver's process grid;
 *  - without Options::logTimings the times (lastTimings()) are not
 *    measured: all zero (Q34);
 *  - every case again with B&II for T
 *    (Options::pentaEigensolver; optimisation.md, route P): the residual and
 *    the orthogonality error below 1e-12, the eigenvalues ascending and
 *    within kEigenvalueTolerance of the divide-and-conquer's, relative to
 *    the largest |eigenvalue|.
 *
 * --log-timings: one solve with Options::logTimings (CTest checks the INFO line);
 * --log-timings-bii: the same with B&II for T (CTest checks the
 * INFO line of the times, with B&II's parts); both check that the times
 * were measured: the stages positive and together at most the total, the
 * parts of the reduction, the back-transformation and the method for T
 * (D&C or B&II, the other's zero) positive and together at most their
 * stage.
 *
 * Other modes end the job through Log::fail; CTest checks the message:
 *   --nan                a NaN in the matrix;
 *   --small-lda          lda below layout(n).ld();
 *   --odd-block-size     an odd reduction block size (D22);
 *   --threads            a different number of OpenMP threads per process
 *                        (2+ processes);
 *   --lp64-limit         n = 46400 on one process, beyond the D&C's LP64
 *                        limit (DivideAndConquer::checkIntegerLimits): the
 *                        solve fails before it touches A or Z, which are
 *                        mapped untouched (LargeArray, 16 GiB each; LP64
 *                        builds only).
 *
 * Returns 0 on every rank if all checks pass.
 */
#include "Checks.hpp"
#include "EigenExa/PentaSolver.hpp"
#include "LargeArray.hpp"
#include "ProcessGrid.hpp"
#include "ReferenceSums.hpp"
#include "TestMatrix.hpp"
#include "Verification.hpp"

#if EIGENEXA_TEST_WITH_REFERENCE
#include "Reference.hpp"
#endif

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <initializer_list>
#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// The tests of PentaSolver (static members only).
class PentaSolverTest
{
private:
    /// This process's rank in MPI_COMM_WORLD.
    static inline int m_rank = 0;

    /// layout(n) of the solver equals the LocalLayout of its process grid.
    static void checkLayout(const PentaSolver &solver, const ProcessGrid &grid)
    {
        for (const Index n : {1, 2, 5, 100, 1000, 12345})
        {
            const LocalLayout got = solver.layout(n);
            const LocalLayout expected(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(),
                                       solver.options().backTransformBlockSize);
            Checks::check(got.ld() == expected.ld() && got.colCapacity() == expected.colCapacity() &&
                              got.localRows() == expected.localRows() && got.localCols() == expected.localCols(),
                          "layout(" + std::to_string(n) + ")");
        }
    }

    /// Result of one solve: eigenvalues and the local part of the eigenvectors.
    struct Solution
    {
        std::vector<double> w;
        std::vector<double> z;
    };

    /// A case of solveCases: the solver's options, the padding of the leading dimensions, the matrix.
    struct Case
    {
        GridOrder order;
        Index reductionBlockSize;
        Index backTransformBlockSize;
        Index extraLd;
        double magnitude;      // the matrix is the test matrix times this (scaling stage)
        bool sameAsReference;  // compared with eigen_sx where available (false where the scaling differs, D15,
                               // or the reference cannot run the case)
    };

    /// Solves with PentaSolver (a solver alive only during this call).
    static Solution solveWithPentaSolver(Index n, std::uint64_t seed, const PentaSolver::Options &options,
                                         Index extraLd, double magnitude, double &residual, double &orthogonality)
    {
        PentaSolver solver(MPI_COMM_WORLD, options);
        const LocalLayout layout = solver.layout(n);
        const Index ld = layout.ld() + extraLd;
        std::vector<double> a = TestMatrix::local(n, seed, layout, ld, magnitude);
        Solution s{std::vector<double>(static_cast<std::size_t>(n)),
                   std::vector<double>(static_cast<std::size_t>(ld * layout.colCapacity()))};
        solver.solve(n, a.data(), ld, s.w.data(), s.z.data(), ld);

        // Without Options::logTimings no times are measured (Q34).
        Checks::check(options.logTimings || measuredTimes(solver.lastTimings()) == 0,
                      "times without logTimings, n = " + std::to_string(n));

        const ProcessGrid grid(MPI_COMM_WORLD, options.gridOrder);
        a = TestMatrix::local(n, seed, layout, ld, magnitude);
        residual = Verification::relativeResidual(grid, n, a.data(), ld, s.w.data(), s.z.data(), ld);
        orthogonality = Verification::orthogonalityError(grid, n, s.z.data(), ld);
        return s;
    }

    /**
     * Tolerance of the eigenvalues, relative to the largest |eigenvalue|:
     * where the reference's reduction sums by hand, both pentadiagonal T are
     * orthogonally similar to A up to the backward error of the reduction
     * (about n eps ||A||_2; the eigenvalues of T differed by at most 1.5e-14
     * relative for n <= 1000 in step 4.6); between the divide-and-conquer
     * and B&II on the same T, their errors (a few eps ||T||).
     */
    static constexpr double kEigenvalueTolerance = 1e-12;

#if EIGENEXA_TEST_WITH_REFERENCE

    /// Solves with the reference's eigen_sx (eigen_init / eigen_free around it).
    static Solution solveWithReference(Index n, std::uint64_t seed, const PentaSolver::Options &options, Index extraLd,
                                       double magnitude, const LocalLayout &layout)
    {
        eigenexa_reference_init(static_cast<int>(MPI_Comm_c2f(MPI_COMM_WORLD)),
                                ProcessGrid::orderLetter(options.gridOrder));
        const Index ld = layout.ld() + extraLd;
        std::vector<double> a = TestMatrix::local(n, seed, layout, ld, magnitude);
        Solution s{std::vector<double>(static_cast<std::size_t>(n)),
                   std::vector<double>(static_cast<std::size_t>(ld * layout.colCapacity()))};
        eigenexa_reference_sx(static_cast<int>(n), a.data(), static_cast<int>(ld), s.w.data(), s.z.data(),
                              static_cast<int>(ld), static_cast<int>(options.reductionBlockSize),
                              static_cast<int>(options.backTransformBlockSize));
        eigenexa_reference_free();
        return s;
    }

    /**
     * The port's solution @p port of case @p c against eigen_sx's on the same
     * input: bit for bit, or by the eigenvalues within kEigenvalueTolerance
     * where the reference's reduction sums by hand (it counts the one or the
     * other).
     */
    static void compareWithReference(const Case &c, const PentaSolver::Options &options, Index n, std::uint64_t seed,
                                     const Solution &port, const std::string &where, int &compared,
                                     int &comparedEigenvalues)
    {
        const ProcessGrid grid(MPI_COMM_WORLD, c.order);
        const LocalLayout layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), c.backTransformBlockSize);
        if (m_rank == 0)
        {
            std::printf("%s: eigen_sx\n", where.c_str());
            std::fflush(stdout);
        }
        const Solution reference = solveWithReference(n, seed, options, c.extraLd, c.magnitude, layout);

        if (ReferenceSums::byHandInReduction(grid.rows(), grid.cols()))
        {
            double difference = 0.0;
            for (std::size_t i = 0; i < port.w.size(); ++i)
            {
                const double d = std::abs(port.w[i] - reference.w[i]);
                difference = std::max(difference, std::isnan(d) ? HUGE_VAL : d);
            }
            const double scale = std::max(std::abs(reference.w.front()), std::abs(reference.w.back()));
            Checks::check(difference <= kEigenvalueTolerance * scale,
                          where + ": eigenvalues differ from eigen_sx beyond the tolerance (max difference " +
                              std::to_string(difference) + ", largest |eigenvalue| " +
                              std::to_string(scale) + ")");
            ++comparedEigenvalues;
            return;
        }

        // Bit-for-bit comparison; the largest difference is reported if any.
        double maxDiffW = 0.0;
        for (std::size_t i = 0; i < port.w.size(); ++i)
        {
            if (std::memcmp(&port.w[i], &reference.w[i], sizeof(double)) != 0)
            {
                maxDiffW = std::max(maxDiffW, std::isnan(port.w[i] - reference.w[i])
                                                  ? HUGE_VAL
                                                  : std::abs(port.w[i] - reference.w[i]));
            }
        }
        const Index ld = layout.ld() + c.extraLd;
        double maxDiffZ = 0.0;
        for (Index j = 0; j < layout.localCols(); ++j)
        {
            for (Index i = 0; i < layout.localRows(); ++i)
            {
                const double p = port.z[static_cast<std::size_t>(i + j * ld)];
                const double r = reference.z[static_cast<std::size_t>(i + j * ld)];
                if (std::memcmp(&p, &r, sizeof(double)) != 0)
                {
                    maxDiffZ = std::max(maxDiffZ, std::isnan(p - r) ? HUGE_VAL : std::abs(p - r));
                }
            }
        }
        Checks::check(maxDiffW == 0.0, where + ": eigenvalues differ from eigen_sx (max difference " +
                                           std::to_string(maxDiffW) + ")");
        Checks::check(maxDiffZ == 0.0, where + ": eigenvectors differ from eigen_sx (max difference " +
                                           std::to_string(maxDiffZ) + ")");
        ++compared;
    }

#endif  // EIGENEXA_TEST_WITH_REFERENCE

    /**
     * Case @p c solved again with B&II for T
     * (Options::pentaEigensolver): the residual and the orthogonality error,
     * the eigenvalues ascending and within kEigenvalueTolerance (relative to
     * the largest |eigenvalue|) of the divide-and-conquer's @p dc, which
     * solves the same T.
     */
    static void checkBisectAndInvIter(const Case &c, PentaSolver::Options options, Index n, std::uint64_t seed,
                                      const Solution &dc, const std::string &where)
    {
        options.pentaEigensolver = PentaSolver::PentaEigensolver::BisectAndInvIter;
        double residual = 0.0, orthogonality = 0.0;
        const Solution bii = solveWithPentaSolver(n, seed, options, c.extraLd, c.magnitude, residual, orthogonality);
        const std::string at = where + ", B&II";
        Checks::check(residual < 1e-12, at + ": residual " + std::to_string(residual));
        Checks::check(orthogonality < 1e-12, at + ": orthogonality " + std::to_string(orthogonality));
        bool ascending = true;
        double difference = 0.0;
        for (std::size_t i = 0; i < bii.w.size(); ++i)
        {
            ascending = ascending && (i == 0 || bii.w[i - 1] <= bii.w[i]);
            const double d = std::abs(bii.w[i] - dc.w[i]);
            difference = std::max(difference, std::isnan(d) ? HUGE_VAL : d);
        }
        const double scale = std::max(std::abs(dc.w.front()), std::abs(dc.w.back()));
        Checks::check(ascending, at + ": eigenvalues not ascending");
        Checks::check(difference <= kEigenvalueTolerance * scale,
                      at + ": eigenvalues differ from the divide-and-conquer's (max difference " +
                          std::to_string(difference) + ", largest |eigenvalue| " + std::to_string(scale) + ")");
    }

    /**
     * All cases: the residual and the orthogonality error in every build;
     * with the reference, also the comparison with eigen_sx; every case
     * again with B&II (checkBisectAndInvIter).
     */
    static void solveCases()
    {
        const Case cases[] = {
            {GridOrder::ColumnMajor, 48, 128, 0, 1.0, true},
            {GridOrder::RowMajor, 48, 128, 0, 1.0, true},
            {GridOrder::ColumnMajor, 32, 64, 0, 1.0, true},
            // Extra padding by a multiple of 8: the reference's Intel-compiled
            // code assumes 64-byte aligned columns (doc/C++PORT.md, D14).
            {GridOrder::ColumnMajor, 48, 128, 32, 1.0, true},
            // An odd padding: the port (all C++ since step 5.9) assumes no
            // alignment; the reference would crash with Intel compilers, so
            // only the accuracy is checked.
            {GridOrder::ColumnMajor, 48, 128, 5, 1.0, false},
            // Small and large matrices inside the scaling bounds [2^-200, 8.2e76]:
            // neither the port nor the reference scales them.
            {GridOrder::ColumnMajor, 48, 128, 0, 1e-50, true},
            {GridOrder::RowMajor, 48, 128, 0, 1e70, true},
            // Outside the bounds the port scales by a power of two (D15), so the
            // results differ from eigen_sx; only the accuracy is checked. For
            // 1e-150 the reference returns NaN, for 1e-70 it does not scale.
            {GridOrder::ColumnMajor, 48, 128, 0, 1e-70, false},
            {GridOrder::ColumnMajor, 48, 128, 0, 1e-150, false},
            {GridOrder::RowMajor, 48, 128, 0, 1e100, false},
        };
        int solves = 0;
        int compared = 0;
        int comparedEigenvalues = 0;
        for (const Case &c : cases)
        {
            PentaSolver::Options options;
            options.gridOrder = c.order;
            options.reductionBlockSize = c.reductionBlockSize;
            options.backTransformBlockSize = c.backTransformBlockSize;
            for (const Index n : {1, 2, 3, 4, 5, 8, 16, 47, 100, 211, 400})
            {
                const std::uint64_t seed = 1000 + static_cast<std::uint64_t>(n);
                const std::string where = std::string("order ") + ProcessGrid::orderLetter(c.order) +
                                          ", blocks " + std::to_string(c.reductionBlockSize) + "/" +
                                          std::to_string(c.backTransformBlockSize) + ", ld + " +
                                          std::to_string(c.extraLd) +
                                          (c.magnitude != 1.0 ? ", magnitude " + std::to_string(c.magnitude) : "") +
                                          ", n = " + std::to_string(n);

                // Progress, so that the output of a crashed run shows the case.
                if (m_rank == 0)
                {
                    std::printf("%s: PentaSolver\n", where.c_str());
                    std::fflush(stdout);
                }
                double residual = 0.0, orthogonality = 0.0;
                const Solution port =
                    solveWithPentaSolver(n, seed, options, c.extraLd, c.magnitude, residual, orthogonality);

                Checks::check(residual < 1e-12, where + ": residual " + std::to_string(residual));
                Checks::check(orthogonality < 1e-12, where + ": orthogonality " + std::to_string(orthogonality));
                ++solves;
                checkBisectAndInvIter(c, options, n, seed, port, where);
#if EIGENEXA_TEST_WITH_REFERENCE
                if (c.sameAsReference)
                {
                    compareWithReference(c, options, n, seed, port, where, compared, comparedEigenvalues);
                }
#endif
            }
        }
        if (m_rank == 0)
        {
            std::printf("%d solves checked for accuracy; %d compared with eigen_sx bit for bit, %d by the "
                        "eigenvalues\n",
                        solves, compared, comparedEigenvalues);
        }
    }

    /// Runs one of the modes that are expected to end in Log::fail.
    static void runFailureMode(const std::string &mode)
    {
        if (mode == "--lp64-limit")
        {
            // Q's local array: 46400^2 > 2^31 elements on one process.
            const Index n = 46400;
            PentaSolver solver(MPI_COMM_WORLD);
            const LocalLayout layout = solver.layout(n);
            LargeArray a(layout.localSize()), z(layout.localSize());
            std::vector<double> w(static_cast<std::size_t>(n));
            if (a.data() != nullptr && z.data() != nullptr)
            {
                solver.solve(n, a.data(), layout.ld(), w.data(), z.data(), layout.ld());
            }
            std::printf("rank %d: mode %s did not fail\n", m_rank, mode.c_str());
            return;
        }
        if (mode == "--odd-block-size")
        {
            PentaSolver::Options options;
            options.reductionBlockSize = 47;
            PentaSolver solver(MPI_COMM_WORLD, options);
            std::printf("rank %d: mode %s did not fail\n", m_rank, mode.c_str());
            return;
        }
        const Index n = 10;
        PentaSolver solver(MPI_COMM_WORLD);
        const LocalLayout layout = solver.layout(n);
        std::vector<double> a = TestMatrix::local(n, 1, layout, layout.ld());
        std::vector<double> w(static_cast<std::size_t>(n));
        std::vector<double> z(a.size());
        Index ld = layout.ld();
        if (mode == "--small-lda")
        {
            ld = layout.ld() - 1;
        }
        else if (mode == "--threads")
        {
            omp_set_num_threads(1 + m_rank % 2);
        }
        else if (mode == "--nan")
        {
            // Global element (0, n-1): the scaling checks the upper triangle.
            if (layout.rowOwner(0) == layout.myGridRow() && layout.colOwner(n - 1) == layout.myGridCol())
            {
                a[static_cast<std::size_t>(layout.localRow(0) + layout.localCol(n - 1) * ld)] = std::nan("");
            }
        }
        solver.solve(n, a.data(), ld, w.data(), z.data(), ld);
        std::printf("rank %d: mode %s did not fail\n", m_rank, mode.c_str());
    }

public:
    PentaSolverTest() = delete;

    /// The number of nonzero times in @p t (stages and their parts).
    static int measuredTimes(const PentaSolver::Timings &t)
    {
        const PentaSolver::ReductionTimings &reduction = t.reductionParts;
        const PentaSolver::BackTransformationTimings &back = t.backTransformationParts;
        const PentaSolver::DivideAndConquerTimings &dc = t.divideAndConquer;
        const PentaSolver::BisectAndInvIterTimings &parts = t.bisectAndInvIter;
        int count = 0;
        for (const double time : {t.scaling, t.reduction, t.pentaEigenproblem, t.backTransformation, t.total,
                                  reduction.multiply, reduction.trailing, reduction.panel, reduction.communication,
                                  back.single, back.gather, back.products, back.allreduce, back.update, dc.leaves,
                                  dc.deflation, dc.secular, dc.pdgemm, dc.sort, dc.redistribute, dc.pdgemmFlops,
                                  parts.bisection, parts.grouping, parts.vectors, parts.exchange, parts.order})
        {
            count += time != 0.0 ? 1 : 0;
        }
        return count;
    }

    /// Runs the comparisons (or one of the modes, see the file comment); returns the exit code.
    static int run(int argc, char **argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
        MPI_Comm_rank(MPI_COMM_WORLD, &m_rank);

        const bool logBisectAndInvIter = argc > 1 && std::strcmp(argv[1], "--log-timings-bii") == 0;
        if (argc > 1 && (std::strcmp(argv[1], "--log-timings") == 0 || logBisectAndInvIter))
        {
            // One solve with Options::logTimings; CTest checks the INFO line.
            {
                PentaSolver::Options options;
                options.logTimings = true;
                if (logBisectAndInvIter)
                {
                    options.pentaEigensolver = PentaSolver::PentaEigensolver::BisectAndInvIter;
                }
                PentaSolver solver(MPI_COMM_WORLD, options);
                const Index n = 100;
                const LocalLayout layout = solver.layout(n);
                std::vector<double> a = TestMatrix::local(n, 1, layout, layout.ld());
                std::vector<double> w(static_cast<std::size_t>(n));
                std::vector<double> z(a.size());
                solver.solve(n, a.data(), layout.ld(), w.data(), z.data(), layout.ld());
                // With logTimings the times are measured: the stages non-negative and together at most the
                // positive total; with B&II its parts so within its stage, positive (zero with the D&C).
                const PentaSolver::Timings &t = solver.lastTimings();
                const PentaSolver::BisectAndInvIterTimings &parts = t.bisectAndInvIter;
                const double partsSum =
                    parts.bisection + parts.grouping + parts.vectors + parts.exchange + parts.order;
                Checks::check(t.scaling >= 0.0 && t.reduction >= 0.0 && t.pentaEigenproblem >= 0.0 &&
                                  t.backTransformation >= 0.0 && t.total > 0.0 &&
                                  t.scaling + t.reduction + t.pentaEigenproblem + t.backTransformation <= t.total,
                              "with logTimings, the stage times are measured");
                const PentaSolver::ReductionTimings &reduction = t.reductionParts;
                Checks::check(reduction.multiply >= 0.0 && reduction.trailing >= 0.0 && reduction.panel >= 0.0 &&
                                  reduction.communication >= 0.0 &&
                                  reduction.multiply + reduction.trailing + reduction.panel + reduction.communication >
                                      0.0 &&
                                  reduction.multiply + reduction.trailing + reduction.panel + reduction.communication <=
                                      t.reduction,
                              "with logTimings, the times of the reduction's parts are measured");
                const PentaSolver::BackTransformationTimings &back = t.backTransformationParts;
                const double backSum = back.single + back.gather + back.products + back.allreduce + back.update;
                Checks::check(back.single >= 0.0 && back.gather >= 0.0 && back.products >= 0.0 &&
                                  back.allreduce >= 0.0 && back.update >= 0.0 && backSum > 0.0 &&
                                  backSum <= t.backTransformation,
                              "with logTimings, the times of the back-transformation's parts are measured");
                // The D&C's parts with the D&C (positive, within the stage; pdgemm flops counted), zero with B&II.
                const PentaSolver::DivideAndConquerTimings &dc = t.divideAndConquer;
                const double dcSum = dc.leaves + dc.deflation + dc.secular + dc.pdgemm + dc.sort + dc.redistribute;
                Checks::check(dc.leaves >= 0.0 && dc.deflation >= 0.0 && dc.secular >= 0.0 && dc.pdgemm >= 0.0 &&
                                  dc.sort >= 0.0 && dc.redistribute >= 0.0 && dcSum <= t.pentaEigenproblem &&
                                  (logBisectAndInvIter ? dcSum == 0.0 && dc.pdgemmFlops == 0.0
                                                       : dcSum > 0.0 && dc.pdgemmFlops > 0.0),
                              "with logTimings, the times of the divide-and-conquer's parts are measured");
                Checks::check(parts.bisection >= 0.0 && parts.grouping >= 0.0 && parts.vectors >= 0.0 &&
                                  parts.exchange >= 0.0 && parts.order >= 0.0 && partsSum <= t.pentaEigenproblem &&
                                  (logBisectAndInvIter ? partsSum > 0.0 : partsSum == 0.0),
                              "with logTimings, the times of B&II's parts are measured");
            }
            MPI_Finalize();
            return 0;
        }
        else if (argc > 1)
        {
            runFailureMode(argv[1]);
            MPI_Finalize();
            return 1;
        }

        {
            const PentaSolver solver(MPI_COMM_WORLD);
            const ProcessGrid grid(MPI_COMM_WORLD, GridOrder::ColumnMajor);
            checkLayout(solver, grid);
        }
        solveCases();

        const int result = Checks::summarise("PentaSolver");
        MPI_Finalize();
        return result;
    }
};

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::PentaSolverTest::run(argc, argv);
}
