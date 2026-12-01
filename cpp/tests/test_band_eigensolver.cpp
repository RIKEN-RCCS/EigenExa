/**
 * @file test_band_eigensolver.cpp
 * @brief Accuracy of an eigensolver for the pentadiagonal T, by mathematics
 *        alone (optimisation.md, 5.1, P4 and step A0.1e; 6.4.4).
 *
 * An eigensolver here has the interface of DivideAndConquer::solve: T's
 * diagonal d and subdiagonals e (e[i] = T(i, i+1), e[lde + i] = T(i, i+2))
 * on every process, the eigenvalues ascending in d and the eigenvectors in
 * the element-cyclic Z on return. solvers() lists them; so far the
 * divide-and-conquer (route P's stage joins in step S5).
 *
 * The matrices T:
 *  - reduced: A of a known spectrum (KnownSpectrumMatrix, every family of
 *    Spectrum::families(), and MinMatrix), and the random test matrix
 *    (TestMatrix, seed 1), reduced to T by PentadiagonalReduction as in
 *    PentaSolver::solve. The eigenvalues of T are those of A up to the
 *    rounding errors of the reduction: the prescribed ones, or for the
 *    random matrix LAPACK's DSYEVD of A;
 *  - direct: T generated band by band (random entries from TestMatrix, seed
 *    2): random; tridiagonal (second subdiagonal 0); split (the couplings
 *    of the D&C's leaves of 64 rows 0); deflating (diagonal 1, couplings
 *    1e-15); clustered (diagonal -1, 0 or 1, couplings 1e-10); glued
 *    (blocks of 21 rows with diagonal |10 - position| and couplings 1,
 *    glued by 1e-8: the glued Wilkinson-type matrix of the prototype,
 *    6.3); identity; zero diagonal with couplings 1. Their eigenvalues:
 *    DSYEVD of the dense T.
 *
 * The measures (support/Verification.hpp) with T in place of A: worst
 * residual, worst pair, residual and orthogonality (Frobenius), w
 * ascending, and the eigenvalue error against the eigenvalues above; and
 * the solver's info, which must be 0.
 *
 * Tolerances (step A0.1f; optimisation.md 5.1, P5 and Q4): 10 times the
 * worst value of each measure that the divide-and-conquer reached over all
 * matrices, sizes and grid orders of the default run, on Claude's sandbox
 * (Netlib LAPACK) and on Kon's workstation (MKL), rounded up:
 *
 *     measure                      worst measured   tolerance
 *     worst residual               7.9e-16          8e-15
 *     worst pair                   5.2e-15          5e-14
 *     residual (Frobenius)         2.1e-15          2e-14
 *     orthogonality (Frobenius)    4.5e-16          5e-15
 *     eigenvalue error             0.14 n eps       2 n eps, at least 32 eps
 *
 * One tolerance per measure for all matrices: per matrix they differ by at
 * most a factor of 3. The worst pair grows with n (Kon, n = 2000: 9.2e-15);
 * far beyond n = 2000 its tolerance would have to grow too.
 *
 * Runs, both grid orders:
 *  - default: n = 1, 2, 3, 7, 63, 64, 65, 130, 200, every matrix; rank 0
 *    prints per solver and matrix the worst value of every measure over
 *    the sizes and grid orders (the baseline of step A0.1f);
 *  - "--n N": only that size, grid order 'C', one line per matrix;
 *  - "--n N --export DIR": also writes, on rank 0, DIR/<matrix>_n<N>.bin per
 *    matrix: 4 n raw doubles, d, e[0 .. n-1], e[lde .. lde+n-1] and the
 *    reference eigenvalues, for the prototype of route P (prototype/).
 *
 * Returns 0 on every rank if all checks pass.
 */
#include "Checks.hpp"
#include "DivideAndConquer.hpp"
#include "KnownSpectrum.hpp"
#include "Math.hpp"
#include "PentadiagonalReduction.hpp"
#include "ProcessGrid.hpp"
#include "RawFile.hpp"
#include "TestMatrix.hpp"
#include "Verification.hpp"

#include "EigenExa/LocalLayout.hpp"

#include <mpi.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <map>
#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// The tests of eigensolvers for the pentadiagonal T (static members only).
class BandEigensolverTest
{
private:
    static constexpr double kEps = std::numeric_limits<double>::epsilon();
    // Tolerances of the measures (A0.1f; see the file comment).
    static constexpr double kWorstResidualTolerance = 8e-15;
    static constexpr double kWorstPairTolerance = 5e-14;
    static constexpr double kResidualTolerance = 2e-14;
    static constexpr double kOrthogonalityTolerance = 5e-15;
    static constexpr Index kReductionBlockSize = 48;       ///< PentaSolver's default.
    static constexpr Index kBackTransformBlockSize = 128;  ///< PentaSolver's default (enters LocalLayout).

    static int m_rank;

    /// A pentadiagonal T with the eigenvalues to compare with.
    struct Band
    {
        std::vector<double> d;       ///< n
        std::vector<double> e;       ///< 2 lde: e[i] = T(i, i+1), e[lde + i] = T(i, i+2), zero-padded
        Index lde = 0;
        std::vector<double> lambda;  ///< The reference eigenvalues, ascending
    };

    /// An eigensolver for T with the interface of DivideAndConquer::solve.
    struct Solver
    {
        std::string name;
        std::function<Index(const ProcessGrid &, Index n, Index ldz, double *d, double *e, Index lde, double *z)>
            solve;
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
        Index info = 0;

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
            info = info != 0 ? info : m.info;
        }
    };

    static std::vector<Solver> solvers()
    {
        return {{"divide-and-conquer",
                 [](const ProcessGrid &grid, Index n, Index ldz, double *d, double *e, Index lde, double *z) {
                     DivideAndConquer divideAndConquer(grid, n, ldz);
                     return divideAndConquer.solve(d, e, lde, z);
                 }}};
    }

    /// Eigenvalue tolerance: 2 n eps, at least 32 eps (as test_known_spectrum).
    static double eigenvalueTolerance(Index n) { return static_cast<double>(std::max<Index>(2 * n, 32)) * kEps; }

    static std::string format(const char *pattern, double value)
    {
        char text[64];
        std::snprintf(text, sizeof(text), pattern, value);
        return text;
    }

    // ---- The matrices ----------------------------------------------------------

    /// The dense n x n T of @p band, column-major.
    static std::vector<double> dense(Index n, const Band &band)
    {
        std::vector<double> t(static_cast<std::size_t>(n * n), 0.0);
        const auto at = [&t, n](Index i, Index j) -> double & { return t[static_cast<std::size_t>(i + j * n)]; };
        for (Index i = 0; i < n; ++i)
        {
            at(i, i) = band.d[static_cast<std::size_t>(i)];
            if (i + 1 < n)
            {
                at(i, i + 1) = at(i + 1, i) = band.e[static_cast<std::size_t>(i)];
            }
            if (i + 2 < n)
            {
                at(i, i + 2) = at(i + 2, i) = band.e[static_cast<std::size_t>(band.lde + i)];
            }
        }
        return t;
    }

    /// The reference eigenvalues of @p band by DSYEVD of the dense T.
    static std::vector<double> eigenvaluesOf(Index n, const Band &band)
    {
        std::vector<double> w;
        Checks::check(Verification::serialEigensystem(n, dense(n, band), w, nullptr) == 0, "DSYEVD failed");
        return w;
    }

    /**
     * @brief T of the symmetric A, whose local part @p a (layout of @p grid,
     *        leading dimension ld) is overwritten: PentadiagonalReduction, then
     *        the subdiagonals shifted as PentaSolver::solve does.
     */
    static Band reduce(const ProcessGrid &grid, Index n, std::vector<double> &a, Index ld)
    {
        Band band;
        band.lde = Math::roundUp(n, 4);
        band.d.assign(static_cast<std::size_t>(n), 0.0);
        std::vector<double> e(static_cast<std::size_t>(2 * band.lde), 0.0);
        {
            PentadiagonalReduction reduction(grid, n, kReductionBlockSize);
            reduction.reduce(a.data(), ld, band.d.data(), e.data(), band.lde);
        }
        // As PentaSolver::solve: e[i] = T(i, i+1) = e(i+1), e[lde + i] = T(i, i+2) = e(lde + i + 2).
        band.e.assign(static_cast<std::size_t>(2 * band.lde), 0.0);
        for (Index i = 0; i + 1 < n; ++i)
        {
            band.e[static_cast<std::size_t>(i)] = e[static_cast<std::size_t>(i + 1)];
        }
        for (Index i = 0; i + 2 < n; ++i)
        {
            band.e[static_cast<std::size_t>(band.lde + i)] = e[static_cast<std::size_t>(band.lde + i + 2)];
        }
        return band;
    }

    /// The direct kinds, generated band by band.
    static std::vector<std::string> directKinds()
    {
        return {"random", "tridiagonal", "split", "deflating", "clustered", "glued", "identity", "zero diagonal"};
    }

    static Band direct(const std::string &kind, Index n)
    {
        constexpr std::uint64_t kSeed = 2;
        constexpr Index kLeaf = 64;   // the D&C's leaf size
        constexpr Index kGlued = 21;  // block of the glued kind
        Band band;
        band.lde = Math::roundUp(n, 4);
        band.d.assign(static_cast<std::size_t>(n), 0.0);
        band.e.assign(static_cast<std::size_t>(2 * band.lde), 0.0);
        for (Index i = 0; i < n; ++i)
        {
            double d = TestMatrix::element(kSeed, i, i);
            double first = i + 1 < n ? TestMatrix::element(kSeed, i, i + 1) : 0.0;
            double second = i + 2 < n ? TestMatrix::element(kSeed, i, i + 2) : 0.0;
            if (kind == "tridiagonal")
            {
                second = 0.0;
            }
            else if (kind == "split")
            {
                if ((i + 1) % kLeaf == 0)
                {
                    first = second = 0.0;
                }
                if ((i + 2) % kLeaf == 0)
                {
                    second = 0.0;
                }
            }
            else if (kind == "deflating")
            {
                d = 1.0;
                first *= 1e-15;
                second *= 1e-15;
            }
            else if (kind == "clustered")
            {
                d = std::floor(1.5 * d + 0.5);  // -1, 0 or 1
                first *= 1e-10;
                second *= 1e-10;
            }
            else if (kind == "glued")
            {
                const Index position = i % kGlued;
                d = static_cast<double>(std::abs(kGlued / 2 - position));
                first = position == kGlued - 1 ? 1e-8 : 1.0;
                second = position >= kGlued - 2 ? 1e-8 : 1.0;
            }
            else if (kind == "identity")
            {
                d = 1.0;
                first = second = 0.0;
            }
            else if (kind == "zero diagonal")
            {
                d = 0.0;
                first = second = 1.0;
            }
            band.d[static_cast<std::size_t>(i)] = d;
            if (i + 1 < n)
            {
                band.e[static_cast<std::size_t>(i)] = first;
            }
            if (i + 2 < n)
            {
                band.e[static_cast<std::size_t>(band.lde + i)] = second;
            }
        }
        band.lambda = eigenvaluesOf(n, band);
        return band;
    }

    /// Every matrix for one size: name and T.
    static std::vector<std::pair<std::string, Band>> matrices(const ProcessGrid &grid, Index n)
    {
        std::vector<std::pair<std::string, Band>> result;
        const LocalLayout layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), kBackTransformBlockSize);
        const Index ld = layout.ld();

        for (const Spectrum &family : Spectrum::families())
        {
            const KnownSpectrumMatrix matrix(family.values(n), 3);
            std::vector<double> a = matrix.local(layout, ld);
            Band band = reduce(grid, n, a, ld);
            band.lambda = matrix.eigenvalues();
            result.emplace_back("reduced " + family.name(), std::move(band));
        }
        {
            std::vector<double> a(static_cast<std::size_t>(ld * layout.colCapacity()), 0.0);
            MinMatrix::fillLocal(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), a.data(), ld);
            Band band = reduce(grid, n, a, ld);
            band.lambda = MinMatrix::eigenvalues(n);
            result.emplace_back("reduced min(i, j) + 1", std::move(band));
        }
        {
            std::vector<double> a = TestMatrix::local(n, 1, layout, ld);
            Band band = reduce(grid, n, a, ld);
            Checks::check(Verification::serialEigensystem(n, TestMatrix::full(n, 1), band.lambda, nullptr) == 0,
                          "DSYEVD of the test matrix failed");
            result.emplace_back("reduced random", std::move(band));
        }
        for (const std::string &kind : directKinds())
        {
            result.emplace_back(kind, direct(kind, n));
        }
        return result;
    }

    // ---- One solve and its measures ----------------------------------------------

    static Measures solveAndMeasure(const Solver &solver, const ProcessGrid &grid, Index n, const Band &band)
    {
        const LocalLayout layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), kBackTransformBlockSize);
        const Index ld = layout.ld();
        std::vector<double> w = band.d;
        std::vector<double> e = band.e;
        std::vector<double> z(static_cast<std::size_t>(ld * layout.colCapacity()), 0.0);

        Measures m;
        m.info = solver.solve(grid, n, ld, w.data(), e.data(), band.lde, z.data());

        // T as a dense element-cyclic matrix, for the measures.
        const std::vector<double> full = dense(n, band);
        std::vector<double> t(static_cast<std::size_t>(ld * layout.colCapacity()), 0.0);
        for (Index lj = 0; lj < layout.localCols(); ++lj)
        {
            const Index j = lj * grid.cols() + grid.myCol();
            for (Index li = 0; li < layout.localRows(); ++li)
            {
                const Index i = li * grid.rows() + grid.myRow();
                t[static_cast<std::size_t>(li + lj * ld)] = full[static_cast<std::size_t>(i + j * n)];
            }
        }
        m.worstResidual = Verification::worstResidual(grid, n, t.data(), ld, w.data(), z.data(), ld);
        m.worstPair = Verification::worstPair(grid, n, z.data(), ld);
        m.residual = Verification::relativeResidual(grid, n, t.data(), ld, w.data(), z.data(), ld);
        m.orthogonality = Verification::orthogonalityError(grid, n, z.data(), ld);
        m.ascending = Verification::ascending(w.data(), n);
        m.eigenvalueError = Verification::eigenvalueError(w.data(), band.lambda.data(), n);
        return m;
    }

    static void check(const Measures &m, Index n, const std::string &where)
    {
        Checks::check(m.info == 0, where + ": info " + std::to_string(m.info));
        Checks::check(m.ascending, where + ": eigenvalues not ascending");
        Checks::check(m.worstResidual <= kWorstResidualTolerance,
                      where + format(": worst residual %.2e", m.worstResidual) +
                          format(", tolerance %.0e", kWorstResidualTolerance));
        Checks::check(m.worstPair <= kWorstPairTolerance, where + format(": worst pair %.2e", m.worstPair) +
                                                              format(", tolerance %.0e", kWorstPairTolerance));
        Checks::check(m.residual <= kResidualTolerance, where + format(": residual %.2e", m.residual) +
                                                            format(", tolerance %.0e", kResidualTolerance));
        Checks::check(m.orthogonality <= kOrthogonalityTolerance,
                      where + format(": orthogonality %.2e", m.orthogonality) +
                          format(", tolerance %.0e", kOrthogonalityTolerance));
        Checks::check(m.eigenvalueError <= eigenvalueTolerance(n),
                      where + format(": eigenvalue error %.2e", m.eigenvalueError) +
                          format(", tolerance %.2e", eigenvalueTolerance(n)));
    }

    static void printHeader()
    {
        std::printf("%-20s %-28s %9s %9s %9s %9s %9s\n", "solver", "matrix", "worst res", "worst pair", "residual",
                    "orthog.", "eig. err");
    }

    static void printLine(const std::string &solver, const std::string &matrix, const Measures &m)
    {
        std::printf("%-20s %-28s %9.2e %9.2e %9.2e %9.2e %9.2e\n", solver.c_str(), matrix.c_str(), m.worstResidual,
                    m.worstPair, m.residual, m.orthogonality, m.eigenvalueError);
    }

    /// File name of an export: the matrix name with spaces and other punctuation as '_'.
    static std::string exportName(const std::string &directory, const std::string &matrix, Index n)
    {
        std::string name = matrix;
        for (char &c : name)
        {
            if (!std::isalnum(static_cast<unsigned char>(c)) && c != '.' && c != '-')
            {
                c = '_';
            }
        }
        return directory + "/" + name + "_n" + std::to_string(n) + ".bin";
    }

    static void exportBand(const std::string &directory, const std::string &matrix, Index n, const Band &band)
    {
        std::vector<double> data(static_cast<std::size_t>(4 * n));
        for (Index i = 0; i < n; ++i)
        {
            data[static_cast<std::size_t>(i)] = band.d[static_cast<std::size_t>(i)];
            data[static_cast<std::size_t>(n + i)] = band.e[static_cast<std::size_t>(i)];
            data[static_cast<std::size_t>(2 * n + i)] = band.e[static_cast<std::size_t>(band.lde + i)];
            data[static_cast<std::size_t>(3 * n + i)] = band.lambda[static_cast<std::size_t>(i)];
        }
        const std::string path = exportName(directory, matrix, n);
        Checks::check(RawFile::writeDoubles(path, data.data(), data.size()), "cannot write " + path);
    }

public:
    BandEigensolverTest() = delete;

    /// Runs all checks; returns the exit code.
    static int run(int argc, char **argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
        MPI_Comm_rank(MPI_COMM_WORLD, &m_rank);

        Index onlyN = 0;
        std::string exportDirectory;
        for (int i = 1; i + 1 < argc; ++i)
        {
            if (std::strcmp(argv[i], "--n") == 0)
            {
                onlyN = std::atoll(argv[++i]);
            }
            else if (std::strcmp(argv[i], "--export") == 0)
            {
                exportDirectory = argv[++i];
            }
        }

        if (onlyN > 0)
        {
            // One size, grid order 'C', one line per matrix.
            const ProcessGrid grid(MPI_COMM_WORLD, GridOrder::ColumnMajor);
            if (m_rank == 0)
            {
                std::printf("n = %lld, grid %d x %d\n", static_cast<long long>(onlyN), grid.rows(), grid.cols());
                printHeader();
            }
            for (const auto &[matrix, band] : matrices(grid, onlyN))
            {
                if (m_rank == 0 && !exportDirectory.empty())
                {
                    exportBand(exportDirectory, matrix, onlyN, band);
                }
                for (const Solver &solver : solvers())
                {
                    const Measures m = solveAndMeasure(solver, grid, onlyN, band);
                    check(m, onlyN, solver.name + ", " + matrix + ", n = " + std::to_string(onlyN));
                    if (m_rank == 0)
                    {
                        printLine(solver.name, matrix, m);
                    }
                }
            }
        }
        else
        {
            // All sizes, both grid orders; the worst values per solver and matrix.
            std::vector<std::string> order;                 // matrices in their first order
            std::map<std::string, Measures> worst;          // key: solver + "\t" + matrix
            for (const GridOrder gridOrder : {GridOrder::ColumnMajor, GridOrder::RowMajor})
            {
                const ProcessGrid grid(MPI_COMM_WORLD, gridOrder);
                for (const Index n : {1, 2, 3, 7, 63, 64, 65, 130, 200})
                {
                    for (const auto &[matrix, band] : matrices(grid, n))
                    {
                        if (std::find(order.begin(), order.end(), matrix) == order.end())
                        {
                            order.push_back(matrix);
                        }
                        for (const Solver &solver : solvers())
                        {
                            const Measures m = solveAndMeasure(solver, grid, n, band);
                            check(m, n,
                                  solver.name + ", " + matrix + ", order " + ProcessGrid::orderLetter(gridOrder) +
                                      ", n = " + std::to_string(n));
                            worst[solver.name + "\t" + matrix].include(m);
                        }
                    }
                }
            }
            if (m_rank == 0)
            {
                std::printf("worst values over n = 1 .. 200 and both grid orders "
                            "(tolerances %.0e, %.0e, %.0e, %.0e, 2 n eps):\n",
                            kWorstResidualTolerance, kWorstPairTolerance, kResidualTolerance,
                            kOrthogonalityTolerance);
                printHeader();
                for (const Solver &solver : solvers())
                {
                    for (const std::string &matrix : order)
                    {
                        printLine(solver.name, matrix, worst[solver.name + "\t" + matrix]);
                    }
                }
            }
        }

        const int result = Checks::summarise("band eigensolvers");
        MPI_Finalize();
        return result;
    }
};

int BandEigensolverTest::m_rank = 0;

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::BandEigensolverTest::run(argc, argv);
}
