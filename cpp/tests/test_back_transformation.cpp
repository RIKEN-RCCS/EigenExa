/**
 * @file test_back_transformation.cpp
 * @brief Tests of the back-transformation (src/BackTransformation.hpp;
 *        roadmap phase 3) against the reference's eigen_common_trbakwy.
 *
 * The whole stage (steps 3.1 and 3.3): for both grid orders, block sizes
 * 1, 2, 7, 8, 16, 32, 48, 64, 128 and 256 and n = 1 .. 1000, with only
 * single reflectors (n < blockSize + 2) and with blocks: the reflectors come
 * from the reference's own reduction of a test matrix, Z is another test
 * matrix; the reference and BackTransformation run on identical copies, and
 *  - Z is bit for bit the reference's (also the padding rows);
 *  - beta, normalised in place, is bit for bit the reference's;
 *  - Z has changed (for n >= 4; up to n = 3 the matrix is already
 *    pentadiagonal and Q = I).
 * Exception: with blocks of a size not divisible by 16 the reference reads
 * beyond its block of reflectors (undefined behaviour, a crash on macOS;
 * doc/C++PORT.md, step 3.3), so there it runs with block size 16, and Z
 * must agree within kTolerance (relative to max |Z|).
 *
 * Step 3.2: gathering a block of reflectors. For block sizes 7, 8, 63, 64,
 * 128 and 256 (divisible by the number of grid columns or not; the
 * reference then takes another path) and n = 3 blockSize + 5, every block
 * of reflectors (here simply the columns of a test matrix) is gathered by
 * the reference's trbakwy_datacast and by BackTransformation::gatherBlock
 * into zeroed buffers with the reference's leading dimension:
 *  - the rows of the block (as many as its longest reflector has locally)
 *    are bit for bit equal;
 *  - the port leaves the rows below untouched. (The reference may leave
 *    data there: when the grid row's size divides the block size, it packs
 *    the columns for MPI_Allgather into V itself, and the first column keeps
 *    some of that below its rows. The application of the block only reads
 *    the block's rows.)
 *
 * CTest also runs it with 2 OpenMP threads per process, and on 5 processes
 * (a 1 x 5 grid, where the reference gathers with MPI_Allgatherv).
 *
 * Needs the Fortran stages (builds with the reference). Returns 0 on every
 * rank if all checks pass.
 */
#include "BackTransformation.hpp"
#include "EigenExa/LocalLayout.hpp"
#include "FortranStages.hpp"
#include "ProcessGrid.hpp"
#include "Reference.hpp"
#include "TestMatrix.hpp"

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <initializer_list>
#include <string>
#include <utility>
#include <vector>

namespace EigenExa::Testing
{

/// Access to the parts of BackTransformation (a friend of it).
class BackTransformationAccess
{
public:
    BackTransformationAccess() = delete;

    static Index singleReflectorCount(const BackTransformation& backTransformation)
    {
        return backTransformation.singleReflectorCount();
    }

    static Index blockLeadingDimension(Index lda) { return BackTransformation::blockLeadingDimension(lda); }

    static void gatherBlock(BackTransformation& backTransformation, Index first, const double* a, Index lda,
                            double* v, Index ldv)
    {
        backTransformation.gatherBlock(first, a, lda, v, ldv);
    }
};

}  // namespace EigenExa::Testing

using namespace EigenExa;
using namespace EigenExa::Testing;

namespace
{

int failures = 0;
int rank = 0;

/// Largest relative difference (max |Z - Z_ref| / max |Z_ref|) where Z is not bit for bit the reference's.
constexpr double kTolerance = 1e-13;

void check(bool condition, const std::string& what)
{
    if (!condition)
    {
        std::printf("rank %d: FAILED: %s\n", rank, what.c_str());
        ++failures;
    }
}

/// Whether @p condition holds on every process.
bool everywhere(bool condition)
{
    int value = condition ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &value, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    return value == 1;
}

/// Test matrix with seed @p seed in the local layout (padding rows 0).
std::vector<double> testMatrix(Index n, std::uint64_t seed, const LocalLayout& layout)
{
    std::vector<double> a(static_cast<std::size_t>(layout.localSize()), 0.0);
    TestMatrix::fillLocal(n, seed, layout.gridRows(), layout.gridCols(), layout.myGridRow(), layout.myGridCol(),
                          a.data(), layout.ld());
    return a;
}

/// Largest absolute value over all processes.
double globalMaxAbs(const std::vector<double>& values)
{
    double result = 0.0;
    for (const double value : values)
    {
        result = std::max(result, std::abs(value));
    }
    MPI_Allreduce(MPI_IN_PLACE, &result, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    return result;
}

/**
 * One comparison with the reference for matrix size @p n and block size
 * @p blockSize; returns whether it was bit for bit (else with a tolerance).
 */
bool checkOne(const ProcessGrid& grid, char order, Index n, Index blockSize)
{
    constexpr Index halfBandwidth = 2;
    const std::string where =
        "order " + std::string(1, order) + ", n = " + std::to_string(n) + ", block size " + std::to_string(blockSize);
    const LocalLayout layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), blockSize);
    const Index ld = layout.ld();

    // Reflectors and beta from the reference's reduction (as in eigen_sx).
    std::vector<double> a = testMatrix(n, 3, layout);
    const Index lde = ((n - 1) / 4 + 1) * 4;
    std::vector<double> d(static_cast<std::size_t>(n));
    std::vector<double> e(static_cast<std::size_t>(2 * lde));
    FortranStages::reduction(n, a.data(), ld, d.data(), e.data(), lde, 48);
    const std::vector<double> beta(e.begin() + lde, e.begin() + lde + n);
    const std::vector<double> z = testMatrix(n, 11, layout);

    std::vector<double> zPort = z;
    std::vector<double> betaPort = beta;
    BackTransformation backTransformation(grid, n, blockSize, halfBandwidth);
    const bool hasBlocks = BackTransformationAccess::singleReflectorCount(backTransformation) < n;
    backTransformation.apply(a.data(), ld, betaPort.data(), zPort.data(), ld);

    // With blocks and a block size not divisible by 16 the reference reads
    // beyond its block of reflectors (doc/C++PORT.md, step 3.3); there it
    // runs with block size 16, and Z is compared with a tolerance.
    const bool bitwise = !hasBlocks || blockSize % 16 == 0;
    const Index referenceBlockSize = bitwise ? blockSize : 16;
    std::vector<double> zReference = z;
    std::vector<double> betaReference = beta;
    eigen_common_trbakwy_dbl(static_cast<int>(n), static_cast<int>(n), a.data(), static_cast<int>(ld),
                             zReference.data(), static_cast<int>(ld), betaReference.data(),
                             static_cast<int>(referenceBlockSize), static_cast<int>(halfBandwidth));

    if (bitwise)
    {
        check(std::memcmp(zPort.data(), zReference.data(), zPort.size() * sizeof(double)) == 0,
              where + ": Z differs from the reference's");
        check(std::memcmp(betaPort.data(), betaReference.data(), betaPort.size() * sizeof(double)) == 0,
              where + ": beta differs from the reference's");
    }
    else
    {
        std::vector<double> difference(zPort.size());
        for (std::size_t k = 0; k < zPort.size(); ++k)
        {
            difference[k] = zPort[k] - zReference[k];
        }
        const double relative = globalMaxAbs(difference) / globalMaxAbs(zReference);
        check(relative <= kTolerance, where + ": Z differs from the reference's (block size 16) by " +
                                          std::to_string(relative) + " (relative)");
    }
    const bool changed = std::memcmp(zPort.data(), z.data(), z.size() * sizeof(double)) != 0;
    if (n >= 4)
    {
        const bool changedSomewhere = !everywhere(!changed);
        check(changedSomewhere, where + ": Z unchanged");
    }
    return bitwise;
}

/// Step 3.2: every block of n x n reflectors gathered by the reference and by the port.
int checkGather(const ProcessGrid& grid, char order, Index n, Index blockSize)
{
    constexpr Index halfBandwidth = 2;
    const std::string where =
        "order " + std::string(1, order) + ", n = " + std::to_string(n) + ", block size " + std::to_string(blockSize);
    const LocalLayout layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), blockSize);
    const Index ld = layout.ld();
    const std::vector<double> a = testMatrix(n, 5, layout);

    BackTransformation backTransformation(grid, n, blockSize, halfBandwidth);
    const Index ldv = BackTransformationAccess::blockLeadingDimension(ld);
    int referenceLdv = 0;
    CSTAB_get_optdim_c(static_cast<int>(ld), 9, 64, 96, &referenceLdv);
    check(ldv == referenceLdv, where + ": leading dimension of V " + std::to_string(ldv) + ", reference " +
                                   std::to_string(referenceLdv));

    const Index m = std::min<Index>(blockSize, 256);
    trbakwy_alloc_buffer(static_cast<int>(m * ldv));
    std::vector<double> ss(static_cast<std::size_t>(layout.localCols() * m + 65542));
    int blocks = 0;
    for (Index first = BackTransformationAccess::singleReflectorCount(backTransformation); first < n; first += m)
    {
        std::vector<double> vReference(static_cast<std::size_t>(ldv * m), 0.0);
        std::vector<double> vPort(vReference.size(), 0.0);
        trbakwy_datacast_dbl(static_cast<int>(layout.localCols()), static_cast<int>(m), static_cast<int>(first + 1),
                             a.data(), static_cast<int>(ld), vReference.data(), static_cast<int>(ldv), ss.data(),
                             static_cast<int>(halfBandwidth));
        BackTransformationAccess::gatherBlock(backTransformation, first, a.data(), ld, vPort.data(), ldv);
        const Index rows = layout.localRowCount(first + m - halfBandwidth);
        bool same = true;
        bool untouched = true;
        for (Index j = 0; j < m; ++j)
        {
            const double* reference = vReference.data() + j * ldv;
            const double* port = vPort.data() + j * ldv;
            same = same && std::memcmp(port, reference, static_cast<std::size_t>(rows) * sizeof(double)) == 0;
            untouched = untouched && std::all_of(port + rows, port + ldv, [](double x) { return x == 0.0; });
        }
        check(same, where + ": block at column " + std::to_string(first) + " differs from the reference's");
        check(untouched, where + ": block at column " + std::to_string(first) + ": rows below the block written");
        ++blocks;
    }
    check(blocks >= 3, where + ": only " + std::to_string(blocks) + " blocks");
    return blocks;
}

}  // namespace

int main(int argc, char** argv)
{
    int provided = MPI_THREAD_SINGLE;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // The whole stage; up to n = blockSize + 1 all reflectors are single.
    const std::vector<std::pair<Index, std::vector<Index>>> cases = {
        {256, {1, 2, 3, 4, 5, 8, 9, 16, 17, 33, 64, 100, 129, 200, 257, 258, 300, 777}},
        {128, {130, 200, 389, 1000}},
        {64, {3, 10, 63, 65, 66, 200, 500}},
        {48, {50, 200, 500}},
        {32, {34, 100, 301}},
        {16, {18, 40, 100, 333}},
        {8, {3, 5, 9, 10, 50, 123}},
        {7, {9, 26, 100, 1000}},
        {2, {4, 5, 30, 77}},
        {1, {1, 2, 3, 10, 41}},
    };
    // n = 3 blockSize + 5: three blocks after the single reflectors (step 3.2).
    const std::vector<Index> blockSizes = {7, 8, 63, 64, 128, 256};
    int count = 0;
    int bitwise = 0;
    int blocks = 0;
    for (const char order : {'C', 'R'})
    {
        const GridOrder gridOrder = order == 'R' ? GridOrder::RowMajor : GridOrder::ColumnMajor;
        FortranStages::init(MPI_COMM_WORLD, gridOrder);
        {
            const ProcessGrid grid(MPI_COMM_WORLD, gridOrder);
            for (const auto& [blockSize, sizes] : cases)
            {
                for (const Index n : sizes)
                {
                    bitwise += checkOne(grid, order, n, blockSize) ? 1 : 0;
                    ++count;
                }
            }
            for (const Index blockSize : blockSizes)
            {
                blocks += checkGather(grid, order, 3 * blockSize + 5, blockSize);
            }
        }
        FortranStages::free();
    }

    int totalFailures = 0;
    MPI_Allreduce(&failures, &totalFailures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (rank == 0)
    {
        std::printf("BackTransformation, %d thread(s): %d whole stages (%d bit for bit, %d within %.0e) and %d "
                    "gathered blocks (bit for bit): %s\n",
                    omp_get_max_threads(), count, bitwise, count - bitwise, kTolerance, blocks,
                    totalFailures == 0 ? "all checks passed" : "FAILED");
    }
    MPI_Finalize();
    return totalFailures == 0 ? 0 : 1;
}
