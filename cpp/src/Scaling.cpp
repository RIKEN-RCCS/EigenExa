/**
 * @file Scaling.cpp
 * @brief Scaling into a safe range (see Scaling.hpp).
 */
#include "Scaling.hpp"

#include "EigenExa/Log.hpp"
#include "MPI.hpp"
#include "Math.hpp"
#include "ProcessGrid.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace EigenExa
{

double Scaling::upperBound()
{
    // DLAMCH('Safe minimum') and DLAMCH('Precision') for IEEE double.
    const double safeMinimum = std::numeric_limits<double>::min();
    const double precision = std::numeric_limits<double>::epsilon();
    const double bigNumber = 1.0 / (safeMinimum / precision);
    return std::min(std::sqrt(bigNumber), 1.0 / std::sqrt(std::sqrt(safeMinimum)));
}

Index Scaling::upperRows(const ProcessGrid &grid, Index globalCol)
{
    // Global rows 0 .. globalCol owned by this grid row (eigen_loop_end(i, 'X')).
    return Math::cyclicCount(globalCol + 1, grid.rows(), grid.myRow());
}

int Scaling::scaleMatrix(const ProcessGrid &grid, Index n, double *a, Index lda)
{
    const Index localCols = Math::cyclicCount(n, grid.cols(), grid.myCol());

    // Largest absolute finite element of the upper triangle, and whether
    // there is a non-finite one (as doubles, for one MPI reduction).
    double maxAbs = 0.0;
    double nonFinite = 0.0;
#pragma omp parallel for reduction(max : maxAbs, nonFinite)
    for (Index lj = 0; lj < localCols; ++lj)
    {
        const Index rows = upperRows(grid, lj * grid.cols() + grid.myCol());
        const double *column = &a[lj * lda];
        for (Index li = 0; li < rows; ++li)
        {
            const double value = column[li];
            if (std::isfinite(value))
            {
                maxAbs = std::max(maxAbs, std::abs(value));
            }
            else
            {
                nonFinite = 1.0;
            }
        }
    }
    double extremes[2] = {maxAbs, nonFinite};
    MPI::allreduceInPlace(extremes, 2, MPI_MAX, grid.comm());
    maxAbs = extremes[0];
    if (extremes[1] != 0.0)
    {
        Log::fail("Scaling: the matrix contains NaN or infinite elements", grid.comm(), 3);
    }

    if (maxAbs == 0.0 || (maxAbs >= kLowerBound && maxAbs <= upperBound()))
    {
        return 0;
    }

    // maxAbs = m 2^e with m in [0.5, 1), so 2^(1-e) maxAbs lies in [1, 2).
    // std::ldexp rather than a multiplication by 2^k: for a subnormal maxAbs,
    // k exceeds 1023 and 2^k is not a double.
    int e = 0;
    std::frexp(maxAbs, &e);
    const int exponent = 1 - e;

#pragma omp parallel for
    for (Index lj = 0; lj < localCols; ++lj)
    {
        const Index rows = upperRows(grid, lj * grid.cols() + grid.myCol());
        double *column = &a[lj * lda];
        for (Index li = 0; li < rows; ++li)
        {
            column[li] = std::ldexp(column[li], exponent);
        }
    }
    return exponent;
}

void Scaling::unscaleEigenvalues(int exponent, Index n, double *w)
{
    if (exponent == 0)
    {
        return;
    }
    for (Index i = 0; i < n; ++i)
    {
        w[i] = std::ldexp(w[i], -exponent);
    }
}

}  // namespace EigenExa
