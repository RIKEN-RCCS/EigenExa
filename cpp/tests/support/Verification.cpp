/**
 * @file Verification.cpp
 * @brief Accuracy measures of a computed eigendecomposition (see Verification.hpp).
 */
#include "Verification.hpp"

#include "TestMatrix.hpp"

#include <algorithm>
#include <cstdio>
#include <vector>

namespace EigenExa::Testing {

namespace {

/// ScaLAPACK descriptor of an n x n matrix in the element-cyclic layout (block size 1).
struct CyclicDescriptor {
    LapackInt desc[kDescriptorLength];

    CyclicDescriptor(const TestGrid& grid, std::int64_t n, std::int64_t ld)
    {
        const LapackInt m = n;
        const LapackInt one = 1;
        const LapackInt zero = 0;
        const LapackInt context = grid.blacsContext();
        const LapackInt lld = std::max<std::int64_t>(ld, 1);
        LapackInt info = 0;
        descinit_(desc, &m, &m, &one, &one, &zero, &zero, &context, &lld, &info);
        if (info != 0) {
            std::fprintf(stderr, "descinit failed with info = %lld\n", static_cast<long long>(info));
            MPI_Abort(grid.comm(), 1);
        }
    }
};

/// Frobenius norm of a distributed n x n matrix.
double frobeniusNorm(std::int64_t n, const double* a, const CyclicDescriptor& desc)
{
    const LapackInt m = n;
    const LapackInt one = 1;
    double work = 0.0;  // not referenced for the Frobenius norm
    return pdlange_("F", &m, &m, a, &one, &one, desc.desc, &work, 1);
}

}  // namespace

double relativeResidual(const TestGrid& grid, std::int64_t n, const double* a, std::int64_t lda,
                        const double* w, const double* z, std::int64_t ldz)
{
    if (n == 0) {
        return 0.0;
    }
    const std::int64_t localRows = cyclicLocalCount(n, grid.rows(), grid.myRow());
    const std::int64_t localCols = cyclicLocalCount(n, grid.cols(), grid.myCol());
    const std::int64_t ldr = std::max<std::int64_t>(localRows, 1);
    std::vector<double> r(static_cast<std::size_t>(ldr * std::max<std::int64_t>(localCols, 1)), 0.0);

    const CyclicDescriptor descA(grid, n, lda);
    const CyclicDescriptor descZ(grid, n, ldz);
    const CyclicDescriptor descR(grid, n, ldr);

    // R := A Z
    const LapackInt m = n;
    const LapackInt one = 1;
    const double alpha = 1.0;
    const double beta = 0.0;
    pdgemm_("N", "N", &m, &m, &m, &alpha, a, &one, &one, descA.desc, z, &one, &one, descZ.desc,
            &beta, r.data(), &one, &one, descR.desc, 1, 1);

    // R := R - Z diag(w): column j of Z is scaled by w[j], with j the global column.
    for (std::int64_t lj = 0; lj < localCols; ++lj) {
        const std::int64_t j = lj * grid.cols() + grid.myCol();
        for (std::int64_t li = 0; li < localRows; ++li) {
            r[static_cast<std::size_t>(li + lj * ldr)] -= z[li + lj * ldz] * w[j];
        }
    }

    const double normA = frobeniusNorm(n, a, descA);
    const double normR = frobeniusNorm(n, r.data(), descR);
    return normA > 0.0 ? normR / normA : normR;
}

double orthogonalityError(const TestGrid& grid, std::int64_t n, const double* z, std::int64_t ldz)
{
    if (n == 0) {
        return 0.0;
    }
    const std::int64_t localRows = cyclicLocalCount(n, grid.rows(), grid.myRow());
    const std::int64_t localCols = cyclicLocalCount(n, grid.cols(), grid.myCol());
    const std::int64_t ldg = std::max<std::int64_t>(localRows, 1);
    std::vector<double> g(static_cast<std::size_t>(ldg * std::max<std::int64_t>(localCols, 1)), 0.0);

    const CyclicDescriptor descZ(grid, n, ldz);
    const CyclicDescriptor descG(grid, n, ldg);

    // G := Z^T Z
    const LapackInt m = n;
    const LapackInt one = 1;
    const double alpha = 1.0;
    const double beta = 0.0;
    pdgemm_("T", "N", &m, &m, &m, &alpha, z, &one, &one, descZ.desc, z, &one, &one, descZ.desc,
            &beta, g.data(), &one, &one, descG.desc, 1, 1);

    // G := G - I on the locally owned diagonal entries.
    for (std::int64_t lj = 0; lj < localCols; ++lj) {
        const std::int64_t j = lj * grid.cols() + grid.myCol();
        for (std::int64_t li = 0; li < localRows; ++li) {
            if (li * grid.rows() + grid.myRow() == j) {
                g[static_cast<std::size_t>(li + lj * ldg)] -= 1.0;
            }
        }
    }

    return frobeniusNorm(n, g.data(), descG) / static_cast<double>(n);
}

}  // namespace EigenExa::Testing
