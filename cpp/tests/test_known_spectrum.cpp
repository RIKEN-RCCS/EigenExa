/**
 * @file test_known_spectrum.cpp
 * @brief Tests of the matrices with known eigenvalues (support/KnownSpectrum.hpp;
 *        optimisation.md, 5.1, step A0.1b).
 *
 * On every process (no communication), n = 1, 2, 3, 7, 37, 100:
 *  1. Spectrum: every family gives n finite eigenvalues in ascending order,
 *     with the properties that define it (range, cluster width, the gaps of
 *     the pairs, the multiplicities, the zeros of the low-rank family, ...).
 *  2. Sine transform and Q: S^T S - I and Q^T Q - I are at rounding level
 *     (below 1e-14 entry by entry); Q equals S H_1 H_2 H_3 formed here
 *     explicitly by applying the reflectors one after the other (entries
 *     within 1e-14); Q differs from S (the reflectors act); and the columns
 *     of Q are spread out: their median participation ratio
 *     1 / sum_i q_ik^4 is at least n / 4 for n >= 37 (unit vectors give 1;
 *     the generator of 3 reflectors alone gave 1.0).
 *  3. Eigenvalues: for every family, LAPACK DSYEVD of the full A gives the
 *     prescribed eigenvalues within tolerance(n) max|lambda|; A is
 *     symmetric to rounding level (max |A_ij - A_ji| below 1e-14
 *     max|lambda|).
 *  4. MinMatrix: its entries, and its eigenvalues against DSYEVD within
 *     tolerance(n) max|lambda|.
 * tolerance(n) = 2 n eps, at least 32 eps. The error measured here is
 * mostly DSYEVD's own: in extended precision (optimisation.md, 5.1,
 * A0.1b) the generator's entries were within 1.6 eps of the exact
 * Q diag(lambda) Q^T and its eigenvalues within 1.0 eps of lambda (cluster
 * 1e-6, n = 100), while DSYEVD added 10 eps (OpenBLAS) to 68 eps (Netlib
 * LAPACK). D8's n eps leaves too little room at small n, where the
 * rounding is a few eps whatever n is (n = 3: up to 11 eps).
 * On the process grid, both grid orders, n = 37 and 100, padded local
 * arrays:
 *  5. Every process's part of A (fillLocal) agrees with the full A within
 *     1e-14 max|lambda| (bits may differ: dgemm on other shapes), for every
 *     family; MinMatrix's part is bit for bit the full matrix's; padding
 *     rows are not touched.
 * Rank 0 prints, for n = 100, the eigenvalue error and Q's orthogonality
 * per family. Returns 0 on every rank if all checks pass.
 */
#include "Checks.hpp"
#include "KnownSpectrum.hpp"
#include "Lapack.hpp"
#include "Math.hpp"
#include "ProcessGrid.hpp"
#include "Verification.hpp"

#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// The tests of KnownSpectrum.hpp (static members only).
class KnownSpectrumTest
{
private:
    static constexpr double kEps = std::numeric_limits<double>::epsilon();
    static constexpr double kMarker = -12345.0;  ///< Value of the padding rows.

    static int m_rank;

    /// Tolerance of the eigenvalue errors (see the file comment): 2 n eps, at least 32 eps.
    static double tolerance(Index n) { return static_cast<double>(std::max<Index>(2 * n, 32)) * kEps; }

    static double maxAbs(const std::vector<double> &x)
    {
        double m = 0.0;
        for (const double v : x)
        {
            m = std::max(m, std::abs(v));
        }
        return m;
    }

    static std::string format(const char *pattern, double value)
    {
        char text[64];
        std::snprintf(text, sizeof(text), pattern, value);
        return text;
    }

    /// max |X^T X - I| for the column-major n x n matrix X.
    static double orthogonality(Index n, const std::vector<double> &x)
    {
        double worst = 0.0;
        for (Index j = 0; j < n; ++j)
        {
            for (Index i = 0; i < n; ++i)
            {
                double dot = 0.0;
                for (Index r = 0; r < n; ++r)
                {
                    dot += x[static_cast<std::size_t>(r + i * n)] * x[static_cast<std::size_t>(r + j * n)];
                }
                worst = std::max(worst, std::abs(dot - (i == j ? 1.0 : 0.0)));
            }
        }
        return worst;
    }

    /// 1. The defining properties of every family.
    static void checkSpectrum(const Spectrum &family, Index n)
    {
        const std::string where = family.name() + ", n = " + std::to_string(n);
        const std::vector<double> lambda = family.values(n);
        Checks::check(static_cast<Index>(lambda.size()) == n, where + ": wrong number of eigenvalues");
        bool finite = true;
        for (const double v : lambda)
        {
            finite = finite && std::isfinite(v);
        }
        Checks::check(finite, where + ": eigenvalue not finite");
        Checks::check(Verification::ascending(lambda.data(), n), where + ": not ascending");
        if (n < 2)
        {
            return;
        }
        const auto countIf = [&lambda](auto predicate) {
            return static_cast<Index>(std::count_if(lambda.begin(), lambda.end(), predicate));
        };
        const double p = family.parameter();
        switch (family.kind())
        {
        case Spectrum::Kind::Uniform:
            Checks::check(lambda.front() == -1.0 && lambda.back() == 1.0, where + ": not [-1, 1]");
            break;
        case Spectrum::Kind::Geometric:
        {
            double smallest = HUGE_VAL;
            for (const double v : lambda)
            {
                smallest = std::min(smallest, std::abs(v));
            }
            Checks::check(maxAbs(lambda) == 1.0, where + ": largest magnitude not 1");
            Checks::check(std::abs(smallest * p - 1.0) < 1e-12, where + format(": smallest magnitude %.3e", smallest));
            break;
        }
        case Spectrum::Kind::Cluster:
        {
            const Index m = std::min(n, std::max<Index>(n / 10, 2));
            const Index inside = countIf([p](double v) { return std::abs(v - 1.0) <= p * (1.0 + 1e-6); });
            Checks::check(inside == m, where + ": " + std::to_string(inside) + " values in the cluster, expected " +
                                           std::to_string(m));
            break;
        }
        case Spectrum::Kind::Pairs:
        case Spectrum::Kind::Double:
        {
            Index pairs = 0;
            for (Index i = 0; i + 1 < n; i += 2)
            {
                const double gap = lambda[static_cast<std::size_t>(i + 1)] - lambda[static_cast<std::size_t>(i)];
                pairs += family.kind() == Spectrum::Kind::Double ? (gap == 0.0) : (std::abs(gap - p) <= 1e-3 * p);
            }
            Checks::check(pairs == n / 2, where + ": " + std::to_string(pairs) + " pairs, expected " +
                                              std::to_string(n / 2));
            break;
        }
        case Spectrum::Kind::Degenerate:
            for (const double value : {-1.0, 0.0, 1.0})
            {
                const Index count = countIf([value](double v) { return v == value; });
                Checks::check(count >= n / 3 && count <= n / 3 + 1, where + format(": value %g", value) + " " +
                                                                         std::to_string(count) + " times");
            }
            break;
        case Spectrum::Kind::Identity:
            Checks::check(countIf([](double v) { return v == 1.0; }) == n, where + ": not all 1");
            break;
        case Spectrum::Kind::LowRank:
        {
            const Index rank = std::min(n, static_cast<Index>(p));
            Checks::check(countIf([](double v) { return v == 0.0; }) == n - rank, where + ": wrong number of zeros");
            break;
        }
        case Spectrum::Kind::AllScales:
        {
            Checks::check(lambda.front() == 0.0 && lambda.back() == 1.0, where + ": not [0, 1]");
            if (n >= 100)
            {
                double smallestGap = HUGE_VAL;
                for (Index i = 0; i + 1 < n; ++i)
                {
                    smallestGap = std::min(smallestGap, lambda[static_cast<std::size_t>(i + 1)] -
                                                            lambda[static_cast<std::size_t>(i)]);
                }
                Checks::check(smallestGap < 1e-14, where + format(": smallest gap %.2e, expected below 1e-14",
                                                                  smallestGap));
            }
            break;
        }
        }
    }

    /// 2. The sine transform and Q, for one n.
    static void checkQ(Index n)
    {
        const std::string where = "Q, n = " + std::to_string(n);
        const KnownSpectrumMatrix matrix(Spectrum::uniform().values(n), 7);

        std::vector<double> s(static_cast<std::size_t>(n * n));
        for (Index k = 0; k < n; ++k)
        {
            for (Index i = 0; i < n; ++i)
            {
                s[static_cast<std::size_t>(i + k * n)] = KnownSpectrumMatrix::sine(n, i, k);
            }
        }
        const double orthogonalS = orthogonality(n, s);
        Checks::check(orthogonalS < 1e-14, where + format(": S^T S - I %.2e", orthogonalS));

        const std::vector<double> q = matrix.qFull();
        const double orthogonalQ = orthogonality(n, q);
        Checks::check(orthogonalQ < 1e-14, where + format(": Q^T Q - I %.2e", orthogonalQ));

        // X := S H_1 H_2 H_3, one reflector after the other: X := X - 2 (X u) u^T.
        std::vector<double> x = s;
        for (Index r = 0; r < KnownSpectrumMatrix::kReflectors; ++r)
        {
            const double *u = matrix.reflector(r);
            for (Index i = 0; i < n; ++i)
            {
                double dot = 0.0;
                for (Index k = 0; k < n; ++k)
                {
                    dot += x[static_cast<std::size_t>(i + k * n)] * u[k];
                }
                for (Index k = 0; k < n; ++k)
                {
                    x[static_cast<std::size_t>(i + k * n)] -= 2.0 * dot * u[k];
                }
            }
        }
        double differenceQ = 0.0, differenceS = 0.0;
        for (std::size_t e = 0; e < q.size(); ++e)
        {
            differenceQ = std::max(differenceQ, std::abs(q[e] - x[e]));
            differenceS = std::max(differenceS, std::abs(q[e] - s[e]));
        }
        Checks::check(differenceQ < 1e-14, where + format(": Q against S H_1 H_2 H_3 %.2e", differenceQ));
        if (n >= 7)
        {
            Checks::check(differenceS > 1e-2, where + format(": Q hardly differs from S (%.2e)", differenceS));
        }
        if (n >= 37)
        {
            std::vector<double> participation(static_cast<std::size_t>(n));
            for (Index k = 0; k < n; ++k)
            {
                double sum = 0.0;
                for (Index i = 0; i < n; ++i)
                {
                    const double v = q[static_cast<std::size_t>(i + k * n)];
                    sum += v * v * v * v;
                }
                participation[static_cast<std::size_t>(k)] = 1.0 / sum;
            }
            std::nth_element(participation.begin(), participation.begin() + n / 2, participation.end());
            const double median = participation[static_cast<std::size_t>(n / 2)];
            Checks::check(median >= 0.25 * static_cast<double>(n),
                          where + format(": median participation ratio %.1f", median) + ", expected at least n / 4");
            if (m_rank == 0 && n == 100)
            {
                std::printf("%s: S^T S - I %.2e, Q^T Q - I %.2e, median participation %.1f\n", where.c_str(),
                            orthogonalS, orthogonalQ, median);
            }
        }
    }

    /// 3. The eigenvalues of the full A for one family; returns the eigenvalue error.
    static double checkEigenvalues(const Spectrum &family, Index n)
    {
        const std::string where = family.name() + ", n = " + std::to_string(n);
        const KnownSpectrumMatrix matrix(family.values(n), 3);
        const std::vector<double> a = matrix.full();
        const double scale = std::max(maxAbs(matrix.eigenvalues()), std::numeric_limits<double>::min());

        double asymmetry = 0.0;
        for (Index j = 0; j < n; ++j)
        {
            for (Index i = 0; i < j; ++i)
            {
                asymmetry = std::max(asymmetry, std::abs(a[static_cast<std::size_t>(i + j * n)] -
                                                         a[static_cast<std::size_t>(j + i * n)]));
            }
        }
        Checks::check(asymmetry <= 1e-14 * scale, where + format(": asymmetry %.2e", asymmetry / scale));

        std::vector<double> w;
        Checks::check(Verification::serialEigensystem(n, a, w, nullptr) == 0, where + ": DSYEVD failed");
        const double error = Verification::eigenvalueError(w.data(), matrix.eigenvalues().data(), n);
        Checks::check(error <= tolerance(n), where + format(": eigenvalue error %.2e", error) +
                                                 format(", tolerance %.2e", tolerance(n)));
        return error;
    }

    /// 4. MinMatrix, for one n.
    static void checkMinMatrix(Index n)
    {
        const std::string where = "min(i, j) + 1, n = " + std::to_string(n);
        const std::vector<double> a = MinMatrix::full(n);
        bool exact = true;
        for (Index j = 0; j < n; ++j)
        {
            for (Index i = 0; i < n; ++i)
            {
                exact = exact && a[static_cast<std::size_t>(i + j * n)] == static_cast<double>(std::min(i, j) + 1);
            }
        }
        Checks::check(exact, where + ": wrong entries");
        std::vector<double> w;
        Checks::check(Verification::serialEigensystem(n, a, w, nullptr) == 0, where + ": DSYEVD failed");
        const std::vector<double> lambda = MinMatrix::eigenvalues(n);
        const double error = Verification::eigenvalueError(w.data(), lambda.data(), n);
        Checks::check(error <= tolerance(n), where + format(": eigenvalue error %.2e", error));
        if (m_rank == 0 && n == 100)
        {
            std::printf("%s: eigenvalue error %.2e (tolerance %.2e)\n", where.c_str(), error, tolerance(n));
        }
    }

    /// 5. Every process's part against the full matrix, for one grid order.
    static void checkDistributed(GridOrder order)
    {
        const ProcessGrid grid(MPI_COMM_WORLD, order);
        const std::string where0 = std::string("order ") + ProcessGrid::orderLetter(order) + ", grid " +
                                   std::to_string(grid.rows()) + " x " + std::to_string(grid.cols());
        for (const Index n : {37, 100})
        {
            const Index localRows = Math::cyclicCount(n, grid.rows(), grid.myRow());
            const Index localCols = Math::cyclicCount(n, grid.cols(), grid.myCol());
            const Index ld = localRows + 3;  // padded
            const auto compare = [&](const std::string &where, const std::vector<double> &full,
                                     const std::vector<double> &local, double limit) {
                double difference = 0.0;
                bool padding = true;
                for (Index lj = 0; lj < localCols; ++lj)
                {
                    const Index j = lj * grid.cols() + grid.myCol();
                    for (Index li = 0; li < localRows; ++li)
                    {
                        const Index i = li * grid.rows() + grid.myRow();
                        difference = std::max(difference, std::abs(local[static_cast<std::size_t>(li + lj * ld)] -
                                                                   full[static_cast<std::size_t>(i + j * n)]));
                    }
                    for (Index li = localRows; li < ld; ++li)
                    {
                        padding = padding && local[static_cast<std::size_t>(li + lj * ld)] == kMarker;
                    }
                }
                Checks::check(difference <= limit, where + format(": local part differs by %.2e", difference));
                Checks::check(padding, where + ": padding rows touched");
            };
            for (const Spectrum &family : Spectrum::families())
            {
                const std::string where = where0 + ", " + family.name() + ", n = " + std::to_string(n);
                const KnownSpectrumMatrix matrix(family.values(n), 3);
                std::vector<double> local(static_cast<std::size_t>(ld * std::max<Index>(localCols, 1)), kMarker);
                matrix.fillLocal(grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), local.data(), ld);
                compare(where, matrix.full(), local, 1e-14 * maxAbs(matrix.eigenvalues()));
            }
            std::vector<double> local(static_cast<std::size_t>(ld * std::max<Index>(localCols, 1)), kMarker);
            MinMatrix::fillLocal(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), local.data(), ld);
            compare(where0 + ", min(i, j) + 1, n = " + std::to_string(n), MinMatrix::full(n), local, 0.0);
        }
    }

public:
    KnownSpectrumTest() = delete;

    /// Runs all checks; returns the exit code.
    static int run(int argc, char **argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
        MPI_Comm_rank(MPI_COMM_WORLD, &m_rank);

        for (const Index n : {1, 2, 3, 7, 37, 100})
        {
            for (const Spectrum &family : Spectrum::families())
            {
                checkSpectrum(family, n);
            }
            checkQ(n);
            checkMinMatrix(n);
            for (const Spectrum &family : Spectrum::families())
            {
                const double error = checkEigenvalues(family, n);
                if (m_rank == 0 && n == 100)
                {
                    std::printf("%-16s n = 100: eigenvalue error %.2e (tolerance %.2e)\n",
                                family.name().c_str(), error, tolerance(100));
                }
            }
        }
        checkDistributed(GridOrder::ColumnMajor);
        checkDistributed(GridOrder::RowMajor);

        const int result = Checks::summarise("known spectra");
        MPI_Finalize();
        return result;
    }
};

int KnownSpectrumTest::m_rank = 0;

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::KnownSpectrumTest::run(argc, argv);
}
