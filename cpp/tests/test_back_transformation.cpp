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
 * Built only with the reference (EIGENEXA_WITH_REFERENCE). Returns 0 on
 * every rank if all checks pass.
 */
#include "BackTransformation.hpp"
#include "Checks.hpp"
#include "EigenExa/LocalLayout.hpp"
#include "Math.hpp"
#include "ProcessGrid.hpp"
#include "Reference.hpp"
#include "TestMatrix.hpp"

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

namespace EigenExa::Testing
{

/**
 * The back-transformation of one case (matrix size, block size, grid order)
 * with its checks against the reference. Derives from BackTransformation for
 * its protected parts (singleReflectorCount, blockLeadingDimension,
 * gatherBlock).
 */
class BackTransformationTest : public BackTransformation
{
private:
    /// Half-bandwidth of the pentadiagonal T.
    static constexpr Index kHalfBandwidth = 2;

    /// Largest relative difference (max |Z - Z_ref| / max |Z_ref|) where Z is not bit for bit the reference's.
    static constexpr double kTolerance = 1e-13;

    /// Description of the case for failure messages.
    std::string m_where;

    /// Largest absolute value over all processes.
    static double globalMaxAbs(const std::vector<double> &values)
    {
        double result = 0.0;
        for (const double value : values)
        {
            result = std::max(result, std::abs(value));
        }
        MPI_Allreduce(MPI_IN_PLACE, &result, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        return result;
    }

public:
    /// The case: n x n matrices on @p grid (grid order @p order), block size @p blockSize.
    BackTransformationTest(const ProcessGrid &grid, char order, Index n, Index blockSize) :
        BackTransformation(grid, n, blockSize, kHalfBandwidth, false),
        m_where("order " + std::string(1, order) + ", n = " + std::to_string(n) + ", block size " +
                std::to_string(blockSize))
    {
        // nop.
    }

    /**
     * The whole stage against the reference, on the reflectors of the
     * reference's reduction of a test matrix; returns whether it was bit for
     * bit (else with a tolerance).
     */
    bool checkWholeStage()
    {
        const Index ld = m_layout.ld();

        // Reflectors and beta from the reference's reduction (as in eigen_sx).
        std::vector<double> a = TestMatrix::local(m_n, 3, m_layout, ld);
        const Index lde = Math::roundUp(m_n, 4);
        std::vector<double> d(static_cast<std::size_t>(m_n));
        std::vector<double> e(static_cast<std::size_t>(2 * lde));
        eigenexa_reference_prd(static_cast<int>(m_n), a.data(), static_cast<int>(ld), d.data(), e.data(),
                               static_cast<int>(lde), 48);
        const std::vector<double> beta(e.begin() + lde, e.begin() + lde + m_n);
        const std::vector<double> z = TestMatrix::local(m_n, 11, m_layout, ld);

        std::vector<double> zPort = z;
        std::vector<double> betaPort = beta;
        const bool hasBlocks = singleReflectorCount() < m_n;
        apply(a.data(), ld, betaPort.data(), zPort.data(), ld);

        // With blocks and a block size not divisible by 16 the reference reads
        // beyond its block of reflectors (doc/C++PORT.md, step 3.3); there it
        // runs with block size 16, and Z is compared with a tolerance.
        const bool bitwise = !hasBlocks || m_blockSize % 16 == 0;
        const Index referenceBlockSize = bitwise ? m_blockSize : 16;
        std::vector<double> zReference = z;
        std::vector<double> betaReference = beta;
        eigen_common_trbakwy_dbl(static_cast<int>(m_n), static_cast<int>(m_n), a.data(), static_cast<int>(ld),
                                 zReference.data(), static_cast<int>(ld), betaReference.data(),
                                 static_cast<int>(referenceBlockSize), static_cast<int>(m_halfBandwidth));

        if (bitwise)
        {
            Checks::check(Checks::sameBits(zPort, zReference), m_where + ": Z differs from the reference's");
            Checks::check(Checks::sameBits(betaPort, betaReference), m_where + ": beta differs from the reference's");
        }
        else
        {
            std::vector<double> difference(zPort.size());
            for (std::size_t k = 0; k < zPort.size(); ++k)
            {
                difference[k] = zPort[k] - zReference[k];
            }
            const double relative = globalMaxAbs(difference) / globalMaxAbs(zReference);
            Checks::check(relative <= kTolerance, m_where + ": Z differs from the reference's (block size 16) by " +
                                                      std::to_string(relative) + " (relative)");
        }
        const bool changed = !Checks::sameBits(zPort, z);
        if (m_n >= 4)
        {
            const bool changedSomewhere = !Checks::everywhere(!changed);
            Checks::check(changedSomewhere, m_where + ": Z unchanged");
        }
        return bitwise;
    }

    /// Step 3.2: every block of reflectors (columns of a test matrix) gathered by the reference and by the port.
    int checkGather()
    {
        const Index ld = m_layout.ld();
        const std::vector<double> a = TestMatrix::local(m_n, 5, m_layout, ld);

        const Index ldv = blockLeadingDimension();  // the reference's for lda = ld
        int referenceLdv = 0;
        CSTAB_get_optdim_c(static_cast<int>(ld), 9, 64, 96, &referenceLdv);
        Checks::check(ldv == referenceLdv, m_where + ": leading dimension of V " + std::to_string(ldv) +
                                               ", reference " + std::to_string(referenceLdv));

        const Index m = m_blockSize;
        trbakwy_alloc_buffer(static_cast<int>(m * ldv));
        std::vector<double> ss(static_cast<std::size_t>(m_layout.localCols() * m + 65542));
        int blocks = 0;
        for (Index first = singleReflectorCount(); first < m_n; first += m)
        {
            std::vector<double> vReference(static_cast<std::size_t>(ldv * m), 0.0);
            std::vector<double> vPort(vReference.size(), 0.0);
            trbakwy_datacast_dbl(static_cast<int>(m_layout.localCols()), static_cast<int>(m),
                                 static_cast<int>(first + 1), a.data(), static_cast<int>(ld), vReference.data(),
                                 static_cast<int>(ldv), ss.data(), static_cast<int>(m_halfBandwidth));
            gatherBlock(first, a.data(), ld, vPort.data(), ldv);
            const Index rows = m_layout.localRowCount(first + m - m_halfBandwidth);
            bool same = true;
            bool untouched = true;
            for (Index j = 0; j < m; ++j)
            {
                const double *reference = &vReference[static_cast<std::size_t>(j * ldv)];
                const double *port = &vPort[static_cast<std::size_t>(j * ldv)];
                same = same && Checks::sameBits(port, reference, rows);
                untouched = untouched && std::all_of(port + rows, port + ldv, [](double x) { return x == 0.0; });
            }
            Checks::check(same,
                          m_where + ": block at column " + std::to_string(first) + " differs from the reference's");
            Checks::check(untouched,
                          m_where + ": block at column " + std::to_string(first) + ": rows below the block written");
            ++blocks;
        }
        Checks::check(blocks >= 3, m_where + ": only " + std::to_string(blocks) + " blocks");
        return blocks;
    }

    /// Runs all cases; returns the exit code.
    static int run(int argc, char **argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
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
            const GridOrder gridOrder = ProcessGrid::orderFromLetter(order);
            eigenexa_reference_init(static_cast<int>(MPI_Comm_c2f(MPI_COMM_WORLD)), order);
            {
                const ProcessGrid grid(MPI_COMM_WORLD, gridOrder);
                for (const auto& [blockSize, sizes] : cases)
                {
                    for (const Index n : sizes)
                    {
                        bitwise += BackTransformationTest(grid, order, n, blockSize).checkWholeStage() ? 1 : 0;
                        ++count;
                    }
                }
                for (const Index blockSize : blockSizes)
                {
                    blocks += BackTransformationTest(grid, order, 3 * blockSize + 5, blockSize).checkGather();
                }
            }
            eigenexa_reference_free();
        }

        char summary[160];
        std::snprintf(summary, sizeof(summary),
                      "BackTransformation, %d thread(s): %d whole stages (%d bit for bit, %d within %.0e) and %d "
                      "gathered blocks (bit for bit)",
                      omp_get_max_threads(), count, bitwise, count - bitwise, kTolerance, blocks);
        const int result = Checks::summarise(summary);
        MPI_Finalize();
        return result;
    }
};

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::BackTransformationTest::run(argc, argv);
}
