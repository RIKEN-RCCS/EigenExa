/**
 * @file Verification.cpp
 * @brief Accuracy measures of a computed eigendecomposition (see Verification.hpp).
 */
#include "Verification.hpp"

#include "MPI.hpp"
#include "Math.hpp"
#include "TestMatrix.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <utility>
#include <vector>

namespace EigenExa::Testing
{

// ---- Verification::CyclicDescriptor ----------------------------------------

Verification::CyclicDescriptor::CyclicDescriptor(const ProcessGrid &grid, Index n, Index ld)
{
    const Lapack::Int m = n;
    const Lapack::Int one = 1;
    const Lapack::Int zero = 0;
    const Lapack::Int context = grid.blacsContext();
    const Lapack::Int lld = std::max<Index>(ld, 1);
    Lapack::Int info = 0;
    descinit_(m_desc, &m, &m, &one, &one, &zero, &zero, &context, &lld, &info);
    if (info != 0)
    {
        std::fprintf(stderr, "descinit failed with info = %lld\n", static_cast<long long>(info));
        MPI_Abort(grid.comm(), 1);
    }
}

// ---- Verification -----------------------------------------------------------

double Verification::frobeniusNorm(Index n, const double *a, const CyclicDescriptor &desc)
{
    const Lapack::Int m = n;
    const Lapack::Int one = 1;
    double work = 0.0;  // not referenced for the Frobenius norm
    return pdlange_("F", &m, &m, a, &one, &one, desc.data(), &work, 1);
}

std::vector<double> Verification::residualMatrix(const ProcessGrid &grid, Index n, const double *a, Index lda,
                                                 const double *w, const double *z, Index ldz, Index &ldr)
{
    const Index localRows = Math::cyclicCount(n, grid.rows(), grid.myRow());
    const Index localCols = Math::cyclicCount(n, grid.cols(), grid.myCol());
    ldr = std::max<Index>(localRows, 1);
    std::vector<double> r(static_cast<std::size_t>(ldr * std::max<Index>(localCols, 1)), 0.0);

    const CyclicDescriptor descA(grid, n, lda);
    const CyclicDescriptor descZ(grid, n, ldz);
    const CyclicDescriptor descR(grid, n, ldr);

    // R := A Z
    const Lapack::Int m = n;
    const Lapack::Int one = 1;
    const double alpha = 1.0;
    const double beta = 0.0;
    pdgemm_("N", "N", &m, &m, &m, &alpha, a, &one, &one, descA.data(), z, &one, &one, descZ.data(),
            &beta, r.data(), &one, &one, descR.data(), 1, 1);

    // R := R - Z diag(w): column j of Z is scaled by w[j], with j the global column.
    for (Index lj = 0; lj < localCols; ++lj)
    {
        const Index j = lj * grid.cols() + grid.myCol();
        for (Index li = 0; li < localRows; ++li)
        {
            r[static_cast<std::size_t>(li + lj * ldr)] -= z[li + lj * ldz] * w[j];
        }
    }
    return r;
}

std::vector<double> Verification::gramMatrix(const ProcessGrid &grid, Index n, const double *z, Index ldz,
                                             Index &ldg)
{
    const Index localRows = Math::cyclicCount(n, grid.rows(), grid.myRow());
    const Index localCols = Math::cyclicCount(n, grid.cols(), grid.myCol());
    ldg = std::max<Index>(localRows, 1);
    std::vector<double> g(static_cast<std::size_t>(ldg * std::max<Index>(localCols, 1)), 0.0);

    const CyclicDescriptor descZ(grid, n, ldz);
    const CyclicDescriptor descG(grid, n, ldg);

    // G := Z^T Z
    const Lapack::Int m = n;
    const Lapack::Int one = 1;
    const double alpha = 1.0;
    const double beta = 0.0;
    pdgemm_("T", "N", &m, &m, &m, &alpha, z, &one, &one, descZ.data(), z, &one, &one, descZ.data(),
            &beta, g.data(), &one, &one, descG.data(), 1, 1);

    // G := G - I on the locally owned diagonal entries.
    for (Index lj = 0; lj < localCols; ++lj)
    {
        const Index j = lj * grid.cols() + grid.myCol();
        for (Index li = 0; li < localRows; ++li)
        {
            if (li * grid.rows() + grid.myRow() == j)
            {
                g[static_cast<std::size_t>(li + lj * ldg)] -= 1.0;
            }
        }
    }
    return g;
}

double Verification::relativeResidual(const ProcessGrid &grid, Index n, const double *a, Index lda,
                                      const double *w, const double *z, Index ldz)
{
    if (n == 0)
    {
        return 0.0;
    }
    Index ldr = 1;
    const std::vector<double> r = residualMatrix(grid, n, a, lda, w, z, ldz, ldr);
    const double normA = frobeniusNorm(n, a, CyclicDescriptor(grid, n, lda));
    const double normR = frobeniusNorm(n, r.data(), CyclicDescriptor(grid, n, ldr));
    return normA > 0.0 ? normR / normA : normR;
}

double Verification::orthogonalityError(const ProcessGrid &grid, Index n, const double *z, Index ldz)
{
    if (n == 0)
    {
        return 0.0;
    }
    Index ldg = 1;
    const std::vector<double> g = gramMatrix(grid, n, z, ldz, ldg);
    return frobeniusNorm(n, g.data(), CyclicDescriptor(grid, n, ldg)) / static_cast<double>(n);
}

double Verification::maxWithNaN(double worst, double value)
{
    return std::isnan(worst) || std::isnan(value) ? std::numeric_limits<double>::quiet_NaN()
                                                  : std::max(worst, value);
}

double Verification::maximumOverProcesses(double local, MPI_Comm comm)
{
    double values[2] = {std::isnan(local) ? 0.0 : local, std::isnan(local) ? 1.0 : 0.0};
    MPI::allreduceInPlace(values, 2, MPI_MAX, comm);
    return values[1] > 0.0 ? std::numeric_limits<double>::quiet_NaN() : values[0];
}

double Verification::frobeniusNormOfLocal(const ProcessGrid &grid, Index n, const double *a, Index lda)
{
    const Index localRows = Math::cyclicCount(n, grid.rows(), grid.myRow());
    const Index localCols = Math::cyclicCount(n, grid.cols(), grid.myCol());
    double sum = 0.0;
    for (Index j = 0; j < localCols; ++j)
    {
        for (Index i = 0; i < localRows; ++i)
        {
            sum += a[i + j * lda] * a[i + j * lda];
        }
    }
    MPI::allreduceInPlace(&sum, 1, MPI_SUM, grid.comm());
    return std::sqrt(sum);
}

double Verification::worstResidual(const ProcessGrid &grid, Index n, const double *a, Index lda, const double *w,
                                   const double *z, Index ldz)
{
    if (n == 0)
    {
        return 0.0;
    }
    Index ldr = 1;
    const std::vector<double> r = residualMatrix(grid, n, a, lda, w, z, ldz, ldr);

    // Squared norms of the columns of R: the local rows of each local column,
    // summed over the processes (every column of R in one vector of length n).
    const Index localRows = Math::cyclicCount(n, grid.rows(), grid.myRow());
    const Index localCols = Math::cyclicCount(n, grid.cols(), grid.myCol());
    std::vector<double> squares(static_cast<std::size_t>(n), 0.0);
    for (Index lj = 0; lj < localCols; ++lj)
    {
        double sum = 0.0;
        for (Index li = 0; li < localRows; ++li)
        {
            const double value = r[static_cast<std::size_t>(li + lj * ldr)];
            sum += value * value;
        }
        squares[static_cast<std::size_t>(lj * grid.cols() + grid.myCol())] = sum;
    }
    MPI::allreduceInPlace(squares.data(), n, MPI_SUM, grid.comm());

    double worst = 0.0;
    for (const double square : squares)
    {
        worst = maxWithNaN(worst, std::sqrt(square));
    }
    const double normA = frobeniusNormOfLocal(grid, n, a, lda);
    return normA > 0.0 ? worst / normA : worst;
}

double Verification::worstPair(const ProcessGrid &grid, Index n, const double *z, Index ldz)
{
    if (n == 0)
    {
        return 0.0;
    }
    Index ldg = 1;
    const std::vector<double> g = gramMatrix(grid, n, z, ldz, ldg);
    const Index localRows = Math::cyclicCount(n, grid.rows(), grid.myRow());
    const Index localCols = Math::cyclicCount(n, grid.cols(), grid.myCol());
    double worst = 0.0;
    for (Index lj = 0; lj < localCols; ++lj)
    {
        for (Index li = 0; li < localRows; ++li)
        {
            worst = maxWithNaN(worst, std::abs(g[static_cast<std::size_t>(li + lj * ldg)]));
        }
    }
    return maximumOverProcesses(worst, grid.comm());
}

std::vector<Index> Verification::chooseColumns(Index n, Index count, std::uint64_t seed)
{
    std::vector<Index> all(static_cast<std::size_t>(n));
    for (Index j = 0; j < n; ++j)
    {
        all[static_cast<std::size_t>(j)] = j;
    }
    if (count >= n)
    {
        return all;
    }
    // Partial Fisher-Yates: position k gets a random one of positions k .. n-1.
    for (Index k = 0; k < count; ++k)
    {
        const std::uint64_t h = TestMatrix::splitMix64(seed ^ TestMatrix::splitMix64(static_cast<std::uint64_t>(k)));
        const Index pick = k + static_cast<Index>(h % static_cast<std::uint64_t>(n - k));
        std::swap(all[static_cast<std::size_t>(k)], all[static_cast<std::size_t>(pick)]);
    }
    all.resize(static_cast<std::size_t>(std::max<Index>(count, 0)));
    std::sort(all.begin(), all.end());
    return all;
}

std::vector<double> Verification::gatherColumns(const ProcessGrid &grid, Index n, const double *z, Index ldz,
                                                const std::vector<Index> &columns)
{
    const Index count = static_cast<Index>(columns.size());
    const Index localRows = Math::cyclicCount(n, grid.rows(), grid.myRow());
    std::vector<double> x(static_cast<std::size_t>(n * count), 0.0);
    for (Index s = 0; s < count; ++s)
    {
        const Index j = columns[static_cast<std::size_t>(s)];
        if (j % grid.cols() != grid.myCol())
        {
            continue;
        }
        const double *column = &z[(j / grid.cols()) * ldz];
        for (Index li = 0; li < localRows; ++li)
        {
            x[static_cast<std::size_t>(s * n + li * grid.rows() + grid.myRow())] = column[li];
        }
    }
    // Every element has exactly one owner; the others contribute zeros.
    MPI::allreduceInPlace(x.data(), n * count, MPI_SUM, grid.comm());
    return x;
}

double Verification::sampledWorstResidual(const ProcessGrid &grid, Index n, const double *a, Index lda,
                                          const double *w, const double *z, Index ldz, Index count,
                                          std::uint64_t seed)
{
    if (n == 0 || count <= 0)
    {
        return 0.0;
    }
    const std::vector<Index> columns = chooseColumns(n, count, seed);
    const Index k = static_cast<Index>(columns.size());
    const std::vector<double> x = gatherColumns(grid, n, z, ldz, columns);
    const std::vector<double> ax = multiply(grid, n, a, lda, false, x, k);
    double worst = 0.0;
    for (Index s = 0; s < k; ++s)
    {
        const double lambda = w[columns[static_cast<std::size_t>(s)]];
        double sum = 0.0;
        for (Index i = 0; i < n; ++i)
        {
            const std::size_t at = static_cast<std::size_t>(s * n + i);
            const double value = ax[at] - lambda * x[at];
            sum += value * value;
        }
        worst = maxWithNaN(worst, std::sqrt(sum));
    }
    const double normA = frobeniusNormOfLocal(grid, n, a, lda);
    return normA > 0.0 ? worst / normA : worst;
}

double Verification::sampledWorstPair(const ProcessGrid &grid, Index n, const double *z, Index ldz, Index count,
                                      std::uint64_t seed)
{
    if (n == 0 || count <= 0)
    {
        return 0.0;
    }
    const std::vector<Index> columns = chooseColumns(n, count, seed);
    const Index k = static_cast<Index>(columns.size());
    const std::vector<double> x = gatherColumns(grid, n, z, ldz, columns);
    // Column s of Z^T X holds z_i^T z_j for all i, with j = columns[s].
    const std::vector<double> g = multiply(grid, n, z, ldz, true, x, k);
    double worst = 0.0;
    for (Index s = 0; s < k; ++s)
    {
        const Index j = columns[static_cast<std::size_t>(s)];
        for (Index i = 0; i < n; ++i)
        {
            const double value = g[static_cast<std::size_t>(s * n + i)] - (i == j ? 1.0 : 0.0);
            worst = maxWithNaN(worst, std::abs(value));
        }
    }
    return worst;
}

bool Verification::ascending(const double *w, Index n)
{
    for (Index i = 0; i < n; ++i)
    {
        if (std::isnan(w[i]) || (i > 0 && w[i] < w[i - 1]))
        {
            return false;
        }
    }
    return true;
}

double Verification::eigenvalueError(const double *w, const double *lambda, Index n)
{
    double difference = 0.0;
    double scale = 0.0;
    for (Index i = 0; i < n; ++i)
    {
        difference = maxWithNaN(difference, std::abs(w[i] - lambda[i]));
        scale = maxWithNaN(scale, std::abs(lambda[i]));
    }
    return scale > 0.0 ? difference / scale : difference;
}

std::vector<double> Verification::randomVectors(Index n, Index samples, std::uint64_t seed)
{
    constexpr double kTwoPi = 6.283185307179586;
    constexpr double kUnit = 1.0 / 9007199254740992.0;  // 2^-53
    std::vector<double> x(static_cast<std::size_t>(n * samples));
    for (Index k = 0; k < n * samples; ++k)
    {
        // Two uniform numbers in (0, 1] from the top 53 bits of two hashes.
        const std::uint64_t h = TestMatrix::splitMix64(seed ^ TestMatrix::splitMix64(static_cast<std::uint64_t>(k)));
        const double u1 = static_cast<double>((h >> 11) + 1) * kUnit;
        const double u2 = static_cast<double>((TestMatrix::splitMix64(h) >> 11) + 1) * kUnit;
        x[static_cast<std::size_t>(k)] = std::sqrt(-2.0 * std::log(u1)) * std::cos(kTwoPi * u2);
    }
    return x;
}

std::vector<double> Verification::multiply(const ProcessGrid &grid, Index n, const double *m, Index ld,
                                           bool transposed, const std::vector<double> &x, Index samples)
{
    const Index localRows = Math::cyclicCount(n, grid.rows(), grid.myRow());
    const Index localCols = Math::cyclicCount(n, grid.cols(), grid.myCol());
    const auto globalRow = [&grid](Index i) { return i * grid.rows() + grid.myRow(); };
    const auto globalCol = [&grid](Index j) { return j * grid.cols() + grid.myCol(); };
    std::vector<double> y(static_cast<std::size_t>(n * samples), 0.0);

    if (!transposed)
    {
        // This process's part of M X: its local rows, summed over its local
        // columns; chunks of rows per thread, each column read once.
        constexpr Index kChunk = 512;
        std::vector<double> local(static_cast<std::size_t>(localRows * samples), 0.0);
#pragma omp parallel for schedule(static)
        for (Index first = 0; first < localRows; first += kChunk)
        {
            const Index last = std::min(first + kChunk, localRows);
            for (Index j = 0; j < localCols; ++j)
            {
                const double *column = &m[j * ld];
                for (Index s = 0; s < samples; ++s)
                {
                    const double xj = x[static_cast<std::size_t>(s * n + globalCol(j))];
                    double *out = &local[static_cast<std::size_t>(s * localRows)];
                    for (Index i = first; i < last; ++i)
                    {
                        out[i] += column[i] * xj;
                    }
                }
            }
        }
        for (Index s = 0; s < samples; ++s)
        {
            for (Index i = 0; i < localRows; ++i)
            {
                y[static_cast<std::size_t>(s * n + globalRow(i))] = local[static_cast<std::size_t>(s * localRows + i)];
            }
        }
    }
    else
    {
        // This process's part of M^T X: dot products of its local columns
        // with X's entries of its local rows.
        std::vector<double> xRows(static_cast<std::size_t>(localRows * samples));
        for (Index s = 0; s < samples; ++s)
        {
            for (Index i = 0; i < localRows; ++i)
            {
                xRows[static_cast<std::size_t>(s * localRows + i)] = x[static_cast<std::size_t>(s * n + globalRow(i))];
            }
        }
#pragma omp parallel for schedule(static)
        for (Index j = 0; j < localCols; ++j)
        {
            const double *column = &m[j * ld];
            for (Index s = 0; s < samples; ++s)
            {
                // X's entries of sample s (by index: there may be no local rows, and xRows is empty).
                const Index in = s * localRows;
                double dot = 0.0;
                for (Index i = 0; i < localRows; ++i)
                {
                    dot += column[i] * xRows[static_cast<std::size_t>(in + i)];
                }
                y[static_cast<std::size_t>(s * n + globalCol(j))] = dot;
            }
        }
    }
    MPI::allreduceInPlace(y.data(), n * samples, MPI_SUM, grid.comm());
    return y;
}

double Verification::sampledNorm(const std::vector<double> &v, Index samples)
{
    double sum = 0.0;
    for (const double x : v)
    {
        sum += x * x;
    }
    return std::sqrt(sum / static_cast<double>(samples));
}

double Verification::sampledResidual(const ProcessGrid &grid, Index n, const double *a, Index lda, const double *w,
                                     const double *z, Index ldz, Index samples, std::uint64_t seed)
{
    if (n == 0)
    {
        return 0.0;
    }
    // (A Z - Z diag(w)) X = A (Z X) - Z (diag(w) X).
    std::vector<double> x = randomVectors(n, samples, seed);
    const std::vector<double> az = multiply(grid, n, a, lda, false, multiply(grid, n, z, ldz, false, x, samples),
                                            samples);
    for (Index k = 0; k < n * samples; ++k)
    {
        x[static_cast<std::size_t>(k)] *= w[k % n];
    }
    std::vector<double> r = multiply(grid, n, z, ldz, false, x, samples);
    for (std::size_t k = 0; k < r.size(); ++k)
    {
        r[k] = az[k] - r[k];
    }

    const double normA = frobeniusNormOfLocal(grid, n, a, lda);
    const double normR = sampledNorm(r, samples);
    return normA > 0.0 ? normR / normA : normR;
}

double Verification::sampledOrthogonalityError(const ProcessGrid &grid, Index n, const double *z, Index ldz,
                                               Index samples, std::uint64_t seed)
{
    if (n == 0)
    {
        return 0.0;
    }
    // (Z^T Z - I) X = Z^T (Z X) - X.
    const std::vector<double> x = randomVectors(n, samples, seed);
    std::vector<double> g = multiply(grid, n, z, ldz, true, multiply(grid, n, z, ldz, false, x, samples), samples);
    for (std::size_t k = 0; k < g.size(); ++k)
    {
        g[k] -= x[k];
    }
    return sampledNorm(g, samples) / static_cast<double>(n);
}

Lapack::Int Verification::serialEigensystem(Index n, std::vector<double> a, std::vector<double> &w,
                                            std::vector<double> *z)
{
    const char *job = z != nullptr ? "V" : "N";
    const Lapack::Int nn = Lapack::toInt(n, "n", MPI_COMM_SELF);
    w.assign(static_cast<std::size_t>(n), 0.0);
    Lapack::Int lwork = -1, liwork = -1, info = 0, iworkQuery = 0;
    double workQuery = 0.0;
    dsyevd_(job, "L", &nn, a.data(), &nn, w.data(), &workQuery, &lwork, &iworkQuery, &liwork, &info, 1, 1);
    lwork = static_cast<Lapack::Int>(workQuery);
    liwork = iworkQuery;
    std::vector<double> work(static_cast<std::size_t>(lwork));
    std::vector<Lapack::Int> iwork(static_cast<std::size_t>(liwork));
    dsyevd_(job, "L", &nn, a.data(), &nn, w.data(), work.data(), &lwork, iwork.data(), &liwork, &info, 1, 1);
    if (z != nullptr)
    {
        *z = std::move(a);
    }
    return info;
}

}  // namespace EigenExa::Testing
