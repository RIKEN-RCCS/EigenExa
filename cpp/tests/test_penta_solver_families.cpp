/**
 * @file test_penta_solver_families.cpp
 * @brief Accuracy of the whole solver on matrices with known eigenvalues, by
 *        mathematics alone (optimisation.md, 5.1, P3, step A0.1c).
 *
 * The solver: PentaSolver::solve, with the divide-and-conquer and with B&II
 * for T (Options::pentaEigensolver), default options otherwise.
 *
 * The matrices A, with their eigenvalues:
 *  - every family of Spectrum::families() (support/KnownSpectrum.hpp),
 *    A = Q diag(lambda) Q^T, the eigenvalues prescribed;
 *  - MinMatrix, A_ij = min(i, j) + 1, the eigenvalues in closed form;
 *  - A already tridiagonal (the band of width 1 of the test matrix), the
 *    eigenvalues from serial LAPACK (dsyevd), and the all-ones matrix,
 *    eigenvalues 0 (n - 1 times) and n (C12);
 *  - the random test matrix (TestMatrix, seed 1), the eigenvalues from
 *    serial LAPACK (dsyevd) on the full matrix.
 *
 * The measures (support/Verification.hpp): worst residual
 * max_i ||A z_i - w_i z_i||_2 / ||A||_F, worst pair max |(Z^T Z - I)_ij|,
 * residual and orthogonality (Frobenius), w ascending, and the eigenvalue
 * error max |w_i - lambda_i| / max |lambda_i|.
 *
 * The reduction's dependent pairs (C12): this test found the first of them
 * (cluster 1e-14 and degenerate spectra, step A0.1c); since the fix of step
 * C12 they are checked as every other matrix, and the inputs that also
 * failed (test_reduction_invariants, A0.1d) are here too: A already
 * tridiagonal, and the all-ones matrix (eigenvalues 0 and n).
 *
 * Tolerances (step A0.1c; optimisation.md 5.1, P5): 10 times the worst value
 * of each measure that either solver reached over all matrices, sizes and
 * grid orders of the default run on 1, 2, 4 processes and 6 processes of 2
 * threads (Claude's sandbox, Netlib LAPACK; before C12, without the failing
 * cases),
 * rounded up; to be confirmed by Kon's runs, as in A0.1f:
 *
 *     measure                      worst measured           tolerance
 *     worst residual               2.3e-15 (rank 5)         3e-14
 *     worst pair                   6.7e-15 (rank 1, B&II)   7e-14
 *     residual (Frobenius)         4.2e-15 (rank 5)         5e-14
 *     orthogonality (Frobenius)    1.1e-15 (rank 1, B&II)   2e-14
 *     eigenvalue error             3.3 n eps (n <= 3),      2 n eps, at least 32 eps
 *                                  0.24 n eps (n >= 63)
 *
 * The eigenvalue tolerance is A0.1f's: at n <= 3 the floor of 32 eps
 * applies, from n = 63 on it is 8 times the worst measured.
 *
 * Runs, both grid orders:
 *  - default: n = 1, 2, 3, 7, 63, 64, 65, 130, 200, every matrix, both
 *    solvers; rank 0 prints per solver and matrix the worst value of every
 *    measure over the sizes and grid orders (the baseline);
 *  - "--n N": only that size, grid order 'C', one line per solver and
 *    matrix.
 *
 * Returns 0 on every rank if all checks pass.
 */
#include "Checks.hpp"
#include "KnownSpectrum.hpp"
#include "ProcessGrid.hpp"
#include "TestMatrix.hpp"
#include "Verification.hpp"

#include "EigenExa/LocalLayout.hpp"
#include "EigenExa/PentaSolver.hpp"

#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// The tests of the whole solver on matrices with known eigenvalues (static members only).
class PentaSolverFamiliesTest
{
private:
    static constexpr double kEps = std::numeric_limits<double>::epsilon();
    // Tolerances of the measures (A0.1c; see the file comment).
    static constexpr double kWorstResidualTolerance = 3e-14;
    static constexpr double kWorstPairTolerance = 7e-14;
    static constexpr double kResidualTolerance = 5e-14;
    static constexpr double kOrthogonalityTolerance = 2e-14;
    /// Eigenvalue error, in units of n eps (at least kEigenvalueFloor eps).
    static constexpr double kEigenvalueTolerance = 2.0;
    static constexpr Index kEigenvalueFloor = 32;
    /// Seed of the known-spectrum matrices and the test matrix.
    static constexpr std::uint64_t kSeed = 1;

    static inline int m_rank = 0;

    /// A test matrix: its name, its eigenvalues, and a function that fills a process's part.
    struct Matrix
    {
        std::string name;
        std::vector<double> lambda;
        std::function<std::vector<double>(const ProcessGrid &grid, const LocalLayout &layout, Index ld)> local;
    };

    /// The measures of one solve.
    struct Measures
    {
        double worstResidual = 0.0;
        double worstPair = 0.0;
        double residual = 0.0;
        double orthogonality = 0.0;
        double eigenvalueError = 0.0;
        bool ascending = true;

        /// The worse of both, measure by measure (NaN counts as worst).
        void include(const Measures &m)
        {
            const auto worse = [](double a, double b) { return std::isnan(a) || std::isnan(b) ? NAN : std::max(a, b); };
            worstResidual = worse(worstResidual, m.worstResidual);
            worstPair = worse(worstPair, m.worstPair);
            residual = worse(residual, m.residual);
            orthogonality = worse(orthogonality, m.orthogonality);
            eigenvalueError = worse(eigenvalueError, m.eigenvalueError);
            ascending = ascending && m.ascending;
        }
    };

    /// The eigensolvers for T: name and option.
    struct Solver
    {
        std::string name;
        PentaSolver::PentaEigensolver eigensolver;
    };

    static std::vector<Solver> solvers()
    {
        return {{"divide-and-conquer", PentaSolver::PentaEigensolver::DivideAndConquer},
                {"B&II", PentaSolver::PentaEigensolver::BisectAndInvIter}};
    }

    /**
     * A matrix given element by element, f(i, j) for i <= j (A is symmetric),
     * with the eigenvalues @p lambda, or, if empty, those of serial LAPACK
     * (dsyevd) on the full matrix.
     */
    static Matrix byElements(Index n, const std::string &name, std::function<double(Index, Index)> f,
                             std::vector<double> lambda)
    {
        if (lambda.empty())
        {
            std::vector<double> full(static_cast<std::size_t>(n * n));
            for (Index j = 0; j < n; ++j)
            {
                for (Index i = 0; i < n; ++i)
                {
                    full[static_cast<std::size_t>(i + j * n)] = f(std::min(i, j), std::max(i, j));
                }
            }
            Checks::check(Verification::serialEigensystem(n, full, lambda, nullptr) == 0,
                          "dsyevd of the " + name + " matrix, n = " + std::to_string(n));
        }
        return {name, lambda, [f](const ProcessGrid &, const LocalLayout &layout, Index ld) {
                    std::vector<double> a(static_cast<std::size_t>(ld * layout.colCapacity()), 0.0);
                    for (Index jl = 0; jl < layout.localCols(); ++jl)
                    {
                        const Index j = layout.globalCol(jl);
                        for (Index il = 0; il < layout.localRows(); ++il)
                        {
                            const Index i = layout.globalRow(il);
                            a[static_cast<std::size_t>(il + jl * ld)] = f(std::min(i, j), std::max(i, j));
                        }
                    }
                    return a;
                }};
    }

    /// The matrices of size @p n (the same on every process).
    static std::vector<Matrix> matrices(Index n)
    {
        std::vector<Matrix> all;
        for (const Spectrum &spectrum : Spectrum::families())
        {
            auto known = std::make_shared<KnownSpectrumMatrix>(spectrum.values(n), kSeed);
            all.push_back({spectrum.name(), known->eigenvalues(),
                           [known](const ProcessGrid &, const LocalLayout &layout, Index ld) {
                               return known->local(layout, ld);
                           }});
        }
        all.push_back({"min(i, j) + 1", MinMatrix::eigenvalues(n),
                       [n](const ProcessGrid &grid, const LocalLayout &layout, Index ld) {
                           std::vector<double> a(static_cast<std::size_t>(ld * layout.colCapacity()), 0.0);
                           MinMatrix::fillLocal(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), a.data(),
                                                ld);
                           return a;
                       }});
        // A already tridiagonal (the test matrix's band of width 1) and the all-ones matrix (C12).
        const auto tridiagonal = [](Index i, Index j) { return j - i <= 1 ? TestMatrix::element(kSeed, j, i) : 0.0; };
        all.push_back(byElements(n, "tridiagonal", tridiagonal, {}));
        std::vector<double> ones(static_cast<std::size_t>(n), 0.0);
        if (n > 0)
        {
            ones.back() = static_cast<double>(n);
        }
        all.push_back(byElements(n, "all ones", [](Index, Index) { return 1.0; }, ones));
        std::vector<double> lambda;
        Checks::check(Verification::serialEigensystem(n, TestMatrix::full(n, kSeed), lambda, nullptr) == 0,
                      "dsyevd of the test matrix, n = " + std::to_string(n));
        all.push_back({"test matrix", lambda, [](const ProcessGrid &, const LocalLayout &layout, Index ld) {
                           return TestMatrix::local(layout.n(), kSeed, layout, ld);
                       }});
        return all;
    }

    /// Eigenvalue tolerance: kEigenvalueTolerance n eps, at least kEigenvalueFloor eps.
    static double eigenvalueTolerance(Index n)
    {
        return kEigenvalueTolerance * static_cast<double>(std::max(n, kEigenvalueFloor)) * kEps;
    }

    static std::string format(const char *pattern, double value)
    {
        char text[64];
        std::snprintf(text, sizeof(text), pattern, value);
        return text;
    }

    // ---- One solve and its measures ----------------------------------------------

    static Measures solveAndMeasure(const Solver &solver, GridOrder gridOrder, const Matrix &matrix, Index n)
    {
        PentaSolver::Options options;
        options.gridOrder = gridOrder;
        options.pentaEigensolver = solver.eigensolver;
        PentaSolver pentaSolver(MPI_COMM_WORLD, options);
        const ProcessGrid grid(MPI_COMM_WORLD, gridOrder);
        const LocalLayout layout = pentaSolver.layout(n);
        const Index ld = layout.ld();
        std::vector<double> a = matrix.local(grid, layout, ld);
        std::vector<double> w(static_cast<std::size_t>(n));
        std::vector<double> z(static_cast<std::size_t>(ld * layout.colCapacity()), 0.0);
        pentaSolver.solve(n, a.data(), ld, w.data(), z.data(), ld);

        // The solve overwrites A with its reflectors: A again for the measures.
        a = matrix.local(grid, layout, ld);
        Measures m;
        m.worstResidual = Verification::worstResidual(grid, n, a.data(), ld, w.data(), z.data(), ld);
        m.worstPair = Verification::worstPair(grid, n, z.data(), ld);
        m.residual = Verification::relativeResidual(grid, n, a.data(), ld, w.data(), z.data(), ld);
        m.orthogonality = Verification::orthogonalityError(grid, n, z.data(), ld);
        m.ascending = Verification::ascending(w.data(), n);
        m.eigenvalueError = Verification::eigenvalueError(w.data(), matrix.lambda.data(), n);
        return m;
    }

    static void check(const Measures &m, Index n, const std::string &where)
    {
        Checks::check(m.ascending, where + ": eigenvalues not ascending");
        Checks::check(m.worstResidual <= kWorstResidualTolerance,
                      where + format(": worst residual %.2e", m.worstResidual) +
                          format(", tolerance %.0e", kWorstResidualTolerance));
        Checks::check(m.worstPair <= kWorstPairTolerance, where + format(": worst pair %.2e", m.worstPair) +
                                                              format(", tolerance %.0e", kWorstPairTolerance));
        Checks::check(m.residual <= kResidualTolerance,
                      where + format(": residual %.2e", m.residual) + format(", tolerance %.0e", kResidualTolerance));
        Checks::check(m.orthogonality <= kOrthogonalityTolerance,
                      where + format(": orthogonality %.2e", m.orthogonality) +
                          format(", tolerance %.0e", kOrthogonalityTolerance));
        Checks::check(m.eigenvalueError <= eigenvalueTolerance(n),
                      where + format(": eigenvalue error %.2e", m.eigenvalueError) +
                          format(", tolerance %.2e", eigenvalueTolerance(n)));
    }

    static void printHeader()
    {
        std::printf("%-20s %-20s %9s %9s %9s %9s %9s %9s\n", "solver", "matrix", "worst res", "worst pair",
                    "residual", "orthog.", "eig. err", "(n eps)");
    }

    static void printLine(const std::string &solver, const std::string &matrix, const Measures &m, Index n)
    {
        std::printf("%-20s %-20s %9.2e %9.2e %9.2e %9.2e %9.2e %9.3f\n", solver.c_str(), matrix.c_str(),
                    m.worstResidual, m.worstPair, m.residual, m.orthogonality, m.eigenvalueError,
                    m.eigenvalueError / (static_cast<double>(std::max<Index>(n, 1)) * kEps));
    }

public:
    PentaSolverFamiliesTest() = delete;

    /// Runs all checks; returns the exit code.
    static int run(int argc, char **argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
        MPI_Comm_rank(MPI_COMM_WORLD, &m_rank);

        Index onlyN = 0;
        for (int i = 1; i + 1 < argc; ++i)
        {
            if (std::strcmp(argv[i], "--n") == 0)
            {
                onlyN = std::atoll(argv[++i]);
            }
        }

        if (onlyN > 0)
        {
            // One size, grid order 'C', one line per solver and matrix.
            const ProcessGrid grid(MPI_COMM_WORLD, GridOrder::ColumnMajor);
            if (m_rank == 0)
            {
                std::printf("n = %lld, grid %d x %d\n", static_cast<long long>(onlyN), grid.rows(), grid.cols());
                printHeader();
            }
            for (const Matrix &matrix : matrices(onlyN))
            {
                for (const Solver &solver : solvers())
                {
                    const Measures m = solveAndMeasure(solver, GridOrder::ColumnMajor, matrix, onlyN);
                    check(m, onlyN, solver.name + ", " + matrix.name + ", n = " + std::to_string(onlyN));
                    if (m_rank == 0)
                    {
                        printLine(solver.name, matrix.name, m, onlyN);
                        std::fflush(stdout);
                    }
                }
            }
        }
        else
        {
            // All sizes, both grid orders; the worst values per solver and matrix (the eigenvalue error in
            // units of n eps at the size where it is largest in those units).
            std::vector<std::string> order;            // matrices in their first order
            std::map<std::string, Measures> worst;     // key: solver + "\t" + matrix
            std::map<std::string, double> worstInNEps; // the eigenvalue error in units of n eps
            for (const GridOrder gridOrder : {GridOrder::ColumnMajor, GridOrder::RowMajor})
            {
                for (const Index n : {1, 2, 3, 7, 63, 64, 65, 130, 200})
                {
                    for (const Matrix &matrix : matrices(n))
                    {
                        if (std::find(order.begin(), order.end(), matrix.name) == order.end())
                        {
                            order.push_back(matrix.name);
                        }
                        for (const Solver &solver : solvers())
                        {
                            const Measures m = solveAndMeasure(solver, gridOrder, matrix, n);
                            check(m, n,
                                  solver.name + ", " + matrix.name + ", order " +
                                      ProcessGrid::orderLetter(gridOrder) + ", n = " + std::to_string(n));
                            const std::string key = solver.name + "\t" + matrix.name;
                            worst[key].include(m);
                            worstInNEps[key] = std::max(worstInNEps[key],
                                                        m.eigenvalueError / (static_cast<double>(n) * kEps));
                        }
                    }
                }
            }
            if (m_rank == 0)
            {
                std::printf("worst values over n = 1 .. 200 and both grid orders "
                            "(tolerances %.0e, %.0e, %.0e, %.0e, %.0f n eps):\n",
                            kWorstResidualTolerance, kWorstPairTolerance, kResidualTolerance,
                            kOrthogonalityTolerance, kEigenvalueTolerance);
                printHeader();
                for (const Solver &solver : solvers())
                {
                    for (const std::string &matrix : order)
                    {
                        const std::string key = solver.name + "\t" + matrix;
                        Measures m = worst[key];
                        // The last column: the eigenvalue error in n eps, worst over the sizes.
                        m.eigenvalueError = worstInNEps[key];
                        std::printf("%-20s %-20s %9.2e %9.2e %9.2e %9.2e %9s %9.3f\n", solver.name.c_str(),
                                    matrix.c_str(), m.worstResidual, m.worstPair, m.residual, m.orthogonality,
                                    format("%.2e", worst[key].eigenvalueError).c_str(), m.eigenvalueError);
                    }
                }
            }
        }

        const int result = Checks::summarise("PentaSolver on the families");
        MPI_Finalize();
        return result;
    }
};

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::PentaSolverFamiliesTest::run(argc, argv);
}
