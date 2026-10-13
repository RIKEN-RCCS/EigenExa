/**
 * @file Verification.cpp
 * @brief Accuracy measures of a computed eigendecomposition (see Verification.hpp).
 */
#include "Verification.hpp"

#include "Math.hpp"
#include "TestMatrix.hpp"

#include <algorithm>
#include <cstdio>
#include <utility>
#include <vector>

namespace EigenExa::Testing
{

// ---- Verification::CyclicDescriptor ----------------------------------------

Verification::CyclicDescriptor::CyclicDescriptor(const ProcessGrid& grid, Index n, Index ld)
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

double Verification::frobeniusNorm(Index n, const double* a, const CyclicDescriptor& desc)
{
    const Lapack::Int m = n;
    const Lapack::Int one = 1;
    double work = 0.0;  // not referenced for the Frobenius norm
    return pdlange_("F", &m, &m, a, &one, &one, desc.data(), &work, 1);
}

double Verification::relativeResidual(const ProcessGrid& grid, Index n, const double* a, Index lda,
                                      const double* w, const double* z, Index ldz)
{
    if (n == 0)
    {
        return 0.0;
    }
    const Index localRows = Math::cyclicCount(n, grid.rows(), grid.myRow());
    const Index localCols = Math::cyclicCount(n, grid.cols(), grid.myCol());
    const Index ldr = std::max<Index>(localRows, 1);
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

    const double normA = frobeniusNorm(n, a, descA);
    const double normR = frobeniusNorm(n, r.data(), descR);
    return normA > 0.0 ? normR / normA : normR;
}

double Verification::orthogonalityError(const ProcessGrid& grid, Index n, const double* z, Index ldz)
{
    if (n == 0)
    {
        return 0.0;
    }
    const Index localRows = Math::cyclicCount(n, grid.rows(), grid.myRow());
    const Index localCols = Math::cyclicCount(n, grid.cols(), grid.myCol());
    const Index ldg = std::max<Index>(localRows, 1);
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

    return frobeniusNorm(n, g.data(), descG) / static_cast<double>(n);
}

Lapack::Int Verification::serialEigensystem(Index n, std::vector<double> a, std::vector<double>& w,
                                            std::vector<double>* z)
{
    const char* job = z != nullptr ? "V" : "N";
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
