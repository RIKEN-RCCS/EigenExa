/**
 * @file test_reference_layout.cpp
 * @brief LocalLayout and the cache padding agree exactly with the reference.
 *
 *  - CachePadding::leadingDimension equals the reference's CSTAB_get_optdim for
 *    every minimum size 1 .. 50000 with the arguments the reference uses
 *    (unroll 6, windows 64/128 and 64/96), and for 1 .. 5000 with unroll
 *    factors 1 .. 16;
 *  - LocalLayout::ld() and colCapacity() equal nx and ny of the reference's
 *    eigen_get_matdims0 (mode 'O') on the current process grid, for
 *    n = 1 .. 3000, a set of larger n, and back-transformation block sizes
 *    32, 64, 128 (default) and 256 — wherever the reference does not refuse n
 *    because of its 32-bit limit; except that colCapacity() is larger where
 *    the D&C's padded Q needs more (QLayout, optimisation.md C9b).
 * Also reports how often the public eigen_get_matdims (which adds the FS
 * solver's requirement) differs from eigen_get_matdims0 (information only).
 * Returns 0 on every rank if all checks pass.
 */
#include "CachePadding.hpp"
#include "Checks.hpp"
#include "EigenExa/LocalLayout.hpp"
#include "Math.hpp"
#include "ProcessGrid.hpp"
#include "QLayout.hpp"
#include "Reference.hpp"

#include <mpi.h>

#include <algorithm>
#include <cstdio>
#include <initializer_list>
#include <string>
#include <vector>

using namespace EigenExa;
using EigenExa::Testing::Checks;

int main(int argc, char **argv)
{
    int provided = MPI_THREAD_SINGLE;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Cache padding.
    for (const auto &windows : {std::pair{64, 128}, std::pair{64, 96}})
    {
        for (int minimum = 1; minimum <= 50000; ++minimum)
        {
            int expected = 0;
            CSTAB_get_optdim_c(minimum, 6, windows.first, windows.second, &expected);
            const Index got = CachePadding::leadingDimension(minimum, 6, windows.first, windows.second);
            Checks::check(got == expected, "padding(" + std::to_string(minimum) + ", windows " +
                                               std::to_string(windows.first) + "/" + std::to_string(windows.second) +
                                               ") = " + std::to_string(got) + ", reference " +
                                               std::to_string(expected));
        }
    }

    for (int unroll = 1; unroll <= 16; ++unroll)
    {
        for (int minimum = 1; minimum <= 5000; ++minimum)
        {
            int expected = 0;
            CSTAB_get_optdim_c(minimum, unroll, 64, 128, &expected);
            const Index got = CachePadding::leadingDimension(minimum, unroll, 64, 128);
            Checks::check(got == expected, "padding(" + std::to_string(minimum) + ", unroll " + std::to_string(unroll) +
                                               ") = " + std::to_string(got) + ", reference " +
                                               std::to_string(expected));
        }
    }

    // Layout on the reference's grid (equal to ProcessGrid's, see test_reference_grid).
    eigenexa_reference_init(MPI_Comm_c2f(MPI_COMM_WORLD), 'C');
    {  // scope of the ProcessGrid: freed before MPI_Finalize
        const ProcessGrid grid(MPI_COMM_WORLD, GridOrder::ColumnMajor);

        std::vector<int> sizes;
        for (int n = 1; n <= 3000; ++n)
        {
            sizes.push_back(n);
        }
        for (const int n : {4095, 4096, 4097, 10000, 10007, 20000, 33333, 46340, 50000, 65536, 92681})
        {
            sizes.push_back(n);
        }

        long compared = 0, refused = 0, fsDiffers = 0, grownForQ = 0;
        for (const int mBackward : {32, 64, 128, 256})
        {
            for (const int n : sizes)
            {
                int nx = 0, ny = 0;
                eigenexa_reference_get_matdims0(n, &nx, &ny, 48, mBackward);
                if (nx <= 0 || ny <= 0)
                {
                    ++refused;
                    continue;
                }
                ++compared;
                const LocalLayout layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), mBackward);
                // Where the D&C's padded Q (optimisation.md, C9b) needs more, the capacity covers it.
                const Index qColumns = Math::ceilDiv(QLayout::size(n, grid.rows(), grid.cols()), Index{nx});
                const Index capacity = std::max(Index{ny}, qColumns);
                if (capacity > ny)
                {
                    ++grownForQ;
                }
                Checks::check(layout.ld() == nx && layout.colCapacity() == capacity,
                              "n = " + std::to_string(n) + ", mb = " + std::to_string(mBackward) +
                                  ": (ld, colCapacity) = (" + std::to_string(layout.ld()) + ", " +
                                  std::to_string(layout.colCapacity()) + "), reference (" + std::to_string(nx) + ", " +
                                  std::to_string(ny) + ")");

                if (mBackward == 128)
                {
                    int nxPublic = 0, nyPublic = 0;
                    eigenexa_reference_get_matdims(n, &nxPublic, &nyPublic, 48, mBackward, 'O');
                    if (nxPublic != nx || nyPublic != ny)
                    {
                        ++fsDiffers;
                    }
                }
            }
        }
        if (rank == 0)
        {
            std::printf("grid %d x %d: %ld layouts compared, %ld refused by the reference (32-bit limit), "
                        "%ld with a larger capacity for the D&C's padded Q; "
                        "eigen_get_matdims differs from eigen_get_matdims0 for %ld of %zu sizes (mb = 128)\n",
                        grid.rows(), grid.cols(), compared, refused, grownForQ, fsDiffers, sizes.size());
        }
    }
    eigenexa_reference_free();

    const int result = Checks::summarise("LocalLayout and cache padding against the reference");
    MPI_Finalize();
    return result;
}
