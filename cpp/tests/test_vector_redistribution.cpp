/**
 * @file test_vector_redistribution.cpp
 * @brief Tests of the row-to-column redistribution of vectors
 *        (src/VectorRedistribution.hpp) and of the diagonal bookkeeping
 *        (LocalLayout::firstDiagonal, firstOwnDiagonal, diagonalPeriod);
 *        roadmap phase 4, step 4.1.
 *
 * Without MPI:
 *  - LocalLayout::firstDiagonal agrees with a search over [0, lcm) for all
 *    grids up to 12 x 12 and all positions.
 *
 * On the current process grid, both grid orders:
 *  - the own diagonal elements enumerated from firstOwnDiagonal(0) in steps
 *    of diagonalPeriod() are exactly the g < n with g mod rows = myRow and
 *    g mod cols = myCol, for n = 1 .. 300; firstOwnDiagonal(from) is the
 *    first of them >= from;
 *  - rowsToColumns for lengths 1 .. 300 and some larger ones, with the
 *    values f0(g), f1(g) in x0, x1 and a marker in their padding: y0, y1
 *    hold f0(g), f1(g) at local column g div cols, zeros up to
 *    ceil(length / cols), and are untouched beyond;
 *  - padRows / padColumns zero exactly [localCount, ceil(length / p)).
 *
 * With the Fortran reference, additionally bit for bit:
 *  - the diagonal enumeration equals eigen_diag_loop_info(1, lend) for
 *    lend = 1 .. 300;
 *  - y0, y1 equal those of datacast_dbl2 followed by eigen_vector_zeropad_y
 *    (over the common local length ceil(length / cols));
 *  - padRows / padColumns equal eigen_vector_zeropad_x / _y.
 *
 * CTest runs it on 1, 2 and 4 processes (one source per grid column: copy or
 * MPI_Bcast) and on 6 (a 2 x 3 grid: MPI_Allgatherv). Returns 0 on every
 * rank if all checks pass.
 */
#include "EigenExa/Config.hpp"
#include "EigenExa/LocalLayout.hpp"
#include "ProcessGrid.hpp"
#include "VectorRedistribution.hpp"

#if EIGENEXA_HAVE_FORTRAN_STAGES
#include "Reference.hpp"
#endif

#include <mpi.h>

#include <cstddef>
#include <cstdio>
#include <cstring>
#include <numeric>
#include <string>
#include <vector>

using namespace EigenExa;

namespace
{

int failures = 0;
int shownFailures = 0;
int rank = 0;

void check(bool condition, const std::string& what)
{
    if (!condition)
    {
        if (shownFailures++ < 20)
        {
            std::printf("rank %d: FAILED: %s\n", rank, what.c_str());
        }
        ++failures;
    }
}

/// Marker for entries that must not be read or must stay untouched.
constexpr double kMarker = -12345.75;

/// Distinct test values of the two vectors.
double f0(Index g) { return 1.0 + 0.125 * static_cast<double>(g); }
double f1(Index g) { return -3.0 - 0.0625 * static_cast<double>(g); }

Index ceilDiv(Index a, Index b) { return (a + b - 1) / b; }

/// A non-negative Index as a vector size or position.
std::size_t toSize(Index i) { return static_cast<std::size_t>(i); }

/// LocalLayout::firstDiagonal for all grids up to 12 x 12.
void checkFirstDiagonal()
{
    for (int rows = 1; rows <= 12; ++rows)
    {
        for (int cols = 1; cols <= 12; ++cols)
        {
            const Index period = std::lcm(rows, cols);
            for (int row = 0; row < rows; ++row)
            {
                for (int col = 0; col < cols; ++col)
                {
                    Index expected = -1;
                    for (Index g = 0; g < period && expected < 0; ++g)
                    {
                        if (g % rows == row && g % cols == col)
                        {
                            expected = g;
                        }
                    }
                    check(LocalLayout::firstDiagonal(rows, cols, row, col) == expected,
                          "firstDiagonal(" + std::to_string(rows) + ", " + std::to_string(cols) + ", " +
                              std::to_string(row) + ", " + std::to_string(col) + ")");
                }
            }
        }
    }
}

/// The diagonal enumeration of LocalLayout on the grid (and of the reference's eigen_diag_loop_info).
void checkDiagonals(const ProcessGrid& grid, const std::string& where)
{
    for (Index n = 1; n <= 300; ++n)
    {
        const LocalLayout layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), 128);
        std::vector<Index> expected;
        for (Index g = 0; g < n; ++g)
        {
            if (layout.rowOwner(g) == grid.myRow() && layout.colOwner(g) == grid.myCol())
            {
                expected.push_back(g);
            }
        }
        std::vector<Index> got;
        for (Index g = layout.firstOwnDiagonal(0); g >= 0 && g < n; g += layout.diagonalPeriod())
        {
            got.push_back(g);
        }
        const std::string at = where + ", n = " + std::to_string(n);
        check(got == expected, at + ": own diagonal elements");

        if (n <= 3 * layout.diagonalPeriod() + 2)
        {
            // firstOwnDiagonal(from) for every from: the first own diagonal >= from.
            for (Index from = 0; from < n; ++from)
            {
                Index first = -1;
                for (const Index g : expected)
                {
                    if (g >= from)
                    {
                        first = g;
                        break;
                    }
                }
                const Index result = layout.firstOwnDiagonal(from);
                check(first < 0 ? (result < 0 || result >= n) : result == first,
                      at + ": firstOwnDiagonal(" + std::to_string(from) + ") = " + std::to_string(result));
            }
        }

#if EIGENEXA_HAVE_FORTRAN_STAGES
        int kStart = 0, kEnd = 0, iStart = 0, iStep = 0, jStart = 0, jStep = 0;
        eigenexa_reference_diag_loop_info(1, static_cast<int>(n), &kStart, &kEnd, &iStart, &iStep, &jStart, &jStep);
        std::vector<Index> reference;
        for (int k = kStart; k <= kEnd; ++k)
        {
            // 1-based local column and row of the reference -> global index.
            const Index localCol = iStart - 1 + Index{k} * iStep;
            const Index localRow = jStart - 1 + Index{k} * jStep;
            const Index g = layout.globalCol(localCol);
            check(layout.globalRow(localRow) == g,
                  at + ": eigen_diag_loop_info gives an off-diagonal element at k = " + std::to_string(k));
            reference.push_back(g);
        }
        check(reference == expected, at + ": differs from eigen_diag_loop_info");
#endif
    }
}

/// rowsToColumns, padRows and padColumns for one length.
void checkLength(const ProcessGrid& grid, VectorRedistribution& redistribution, Index length,
                 const std::string& where)
{
    const LocalLayout layout(length, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), 128);
    const Index rowsCommon = ceilDiv(length, grid.rows());
    const Index colsCommon = ceilDiv(length, grid.cols());
    const Index localRows = layout.localRowCount(length);
    const Index localCols = layout.localColCount(length);
    const std::string at = where + ", length = " + std::to_string(length);

    // Inputs with markers in the padding; generously sized (the reference
    // reads beyond the local length on 1 x p grids).
    const Index xSize = length + grid.cols() + 8;
    std::vector<double> x0(toSize(xSize), kMarker), x1(toSize(xSize), kMarker);
    for (Index i = 0; i < localRows; ++i)
    {
        x0[toSize(i)] = f0(layout.globalRow(i));
        x1[toSize(i)] = f1(layout.globalRow(i));
    }
    const Index ySize = colsCommon + 8;
    std::vector<double> y0(toSize(ySize), kMarker), y1(toSize(ySize), kMarker);

    redistribution.rowsToColumns(length, x0.data(), x1.data(), y0.data(), y1.data());

    bool valuesOk = true, paddingOk = true, beyondOk = true;
    for (Index j = 0; j < ySize; ++j)
    {
        const Index g = layout.globalCol(j);
        if (j < localCols)
        {
            valuesOk = valuesOk && y0[toSize(j)] == f0(g) && y1[toSize(j)] == f1(g);
        }
        else if (j < colsCommon)
        {
            paddingOk = paddingOk && y0[toSize(j)] == 0.0 && y1[toSize(j)] == 0.0;
        }
        else
        {
            beyondOk = beyondOk && y0[toSize(j)] == kMarker && y1[toSize(j)] == kMarker;
        }
    }
    check(valuesOk, at + ": rowsToColumns values");
    check(paddingOk, at + ": rowsToColumns padding not zero");
    check(beyondOk, at + ": rowsToColumns wrote beyond the common local length");

    // Zero padding of both distributions.
    std::vector<double> xPadded(toSize(xSize), kMarker), yPadded(toSize(ySize), kMarker);
    redistribution.padRows(xPadded.data(), length);
    redistribution.padColumns(yPadded.data(), length);
    bool padOk = true;
    for (Index i = 0; i < xSize; ++i)
    {
        padOk = padOk && xPadded[toSize(i)] == (i >= localRows && i < rowsCommon ? 0.0 : kMarker);
    }
    for (Index j = 0; j < ySize; ++j)
    {
        padOk = padOk && yPadded[toSize(j)] == (j >= localCols && j < colsCommon ? 0.0 : kMarker);
    }
    check(padOk, at + ": padRows / padColumns");

#if EIGENEXA_HAVE_FORTRAN_STAGES
    std::vector<double> r0(toSize(ySize + length + 8), kMarker), r1(toSize(ySize + length + 8), kMarker);
    std::vector<double> uT(toSize(2 * length + 16)), uS(toSize(2 * length + 16));
    int n32 = static_cast<int>(length);
    int colId = 1;
    comm_datacast_dbl2(r0.data(), r1.data(), x0.data(), x1.data(), uT.data(), uS.data(), &n32, &colId);
    eigenexa_reference_zeropad_y(r0.data(), n32);
    eigenexa_reference_zeropad_y(r1.data(), n32);
    check(std::memcmp(y0.data(), r0.data(), toSize(colsCommon) * sizeof(double)) == 0 &&
              std::memcmp(y1.data(), r1.data(), toSize(colsCommon) * sizeof(double)) == 0,
          at + ": rowsToColumns differs from datacast_dbl2 + eigen_vector_zeropad_y");

    std::vector<double> xReference(toSize(xSize), kMarker), yReference(toSize(ySize), kMarker);
    eigenexa_reference_zeropad_x(xReference.data(), n32);
    eigenexa_reference_zeropad_y(yReference.data(), n32);
    check(std::memcmp(xPadded.data(), xReference.data(), toSize(xSize) * sizeof(double)) == 0,
          at + ": padRows differs from eigen_vector_zeropad_x");
    check(std::memcmp(yPadded.data(), yReference.data(), toSize(ySize) * sizeof(double)) == 0,
          at + ": padColumns differs from eigen_vector_zeropad_y");
#endif
}

}  // namespace

int main(int argc, char** argv)
{
    int provided = MPI_THREAD_SINGLE;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    checkFirstDiagonal();

    std::vector<Index> lengths;
    for (Index length = 1; length <= 300; ++length)
    {
        lengths.push_back(length);
    }
    for (const Index length : {511, 512, 513, 1000, 4097, 10007})
    {
        lengths.push_back(length);
    }

    int rows = 0, cols = 0;
    bool allgatherv = false;
    for (const char order : {'C', 'R'})
    {
        const GridOrder gridOrder = order == 'R' ? GridOrder::RowMajor : GridOrder::ColumnMajor;
#if EIGENEXA_HAVE_FORTRAN_STAGES
        eigenexa_reference_init(static_cast<int>(MPI_Comm_c2f(MPI_COMM_WORLD)), order);
#endif
        {
            const ProcessGrid grid(MPI_COMM_WORLD, gridOrder);
            rows = grid.rows();
            cols = grid.cols();
            allgatherv = std::gcd(rows, cols) < rows;
            const std::string where = std::string("order ") + order;
            checkDiagonals(grid, where);
            VectorRedistribution redistribution(grid, lengths.back());
            for (const Index length : lengths)
            {
                checkLength(grid, redistribution, length, where);
            }
        }
#if EIGENEXA_HAVE_FORTRAN_STAGES
        eigenexa_reference_free();
#endif
    }

    int totalFailures = 0;
    MPI_Allreduce(&failures, &totalFailures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (rank == 0)
    {
        std::printf("VectorRedistribution on a %d x %d grid (%s), %zu lengths%s: %s\n", rows, cols,
                    allgatherv ? "MPI_Allgatherv" : "one source per grid column", lengths.size(),
                    EIGENEXA_HAVE_FORTRAN_STAGES ? ", compared with the reference" : "",
                    totalFailures == 0 ? "all checks passed" : "FAILED");
    }
    MPI_Finalize();
    return totalFailures == 0 ? 0 : 1;
}
