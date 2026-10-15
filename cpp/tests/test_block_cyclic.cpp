/**
 * @file test_block_cyclic.cpp
 * @brief Tests of BlockCyclic (src/BlockCyclic.hpp; roadmap step 5.1)
 *        against ScaLAPACK's index tools (no MPI, no reference).
 *
 * For block sizes 1, 2, 3, 7, 64, 1 .. 7 processes and every source process,
 * against NUMROC, INDXG2P, INDXG2L, INDXL2G and INFOG1L (1-based there,
 * 0-based here):
 *  - owner(g), localIndex(g) for g = 0 .. 3 blockSize processes + 5;
 *  - globalIndex(l, p) for every process p and l = 0 .. 2 blockSize + 3,
 *    and that it inverts owner and localIndex;
 *  - localCount(n, p) for n = 0 .. 3 blockSize processes + 5;
 *  - localCount(g, p) as INFOG1L's local index (minus 1) of the first own
 *    global index >= g, and INFOG1L's owner as owner(g);
 * and the arithmetic stays exact beyond 32 bits (global indices around 2^40;
 * checked against the definitions, since the ScaLAPACK tools of LP64 builds
 * take 32-bit integers).
 * Returns 0 if all checks pass.
 */
#include "BlockCyclic.hpp"
#include "Checks.hpp"
#include "Lapack.hpp"

#include <string>

namespace EigenExa::Testing
{

/// The tests of BlockCyclic (static members only).
class BlockCyclicTest
{
private:
    /// The members against ScaLAPACK for one distribution.
    static void checkAgainstScalapack(Index blockSize, int processes, int source)
    {
        const BlockCyclic distribution(blockSize, processes, source);
        const std::string where = " (block size " + std::to_string(blockSize) + ", " + std::to_string(processes) +
                                  " processes, source " + std::to_string(source) + ")";
        const Lapack::Int nb = static_cast<Lapack::Int>(blockSize);
        const Lapack::Int nprocs = processes;
        const Lapack::Int isrc = source;
        const Index limit = 3 * blockSize * processes + 5;

        for (Index g = 0; g <= limit; ++g)
        {
            const Lapack::Int global = static_cast<Lapack::Int>(g + 1);
            const Lapack::Int any = 0;  // INDXG2L ignores the process arguments
            Checks::check(distribution.owner(g) == indxg2p_(&global, &nb, &any, &isrc, &nprocs),
                          "owner(" + std::to_string(g) + ")" + where);
            Checks::check(distribution.localIndex(g) + 1 == indxg2l_(&global, &nb, &any, &isrc, &nprocs),
                          "localIndex(" + std::to_string(g) + ")" + where);
            for (int p = 0; p < processes; ++p)
            {
                const Lapack::Int process = p;
                Lapack::Int local = 0, owner = 0;
                infog1l_(&global, &nb, &nprocs, &process, &isrc, &local, &owner);
                Checks::check(distribution.localCount(g, p) + 1 == local && distribution.owner(g) == owner,
                              "INFOG1L(" + std::to_string(g) + ", process " + std::to_string(p) + ")" + where);
                const Lapack::Int count = static_cast<Lapack::Int>(g);
                Checks::check(distribution.localCount(g, p) == numroc_(&count, &nb, &process, &isrc, &nprocs),
                              "localCount(" + std::to_string(g) + ", " + std::to_string(p) + ")" + where);
            }
        }

        for (int p = 0; p < processes; ++p)
        {
            const Lapack::Int process = p;
            for (Index l = 0; l <= 2 * blockSize + 3; ++l)
            {
                const Lapack::Int local = static_cast<Lapack::Int>(l + 1);
                const Index g = distribution.globalIndex(l, p);
                Checks::check(g + 1 == indxl2g_(&local, &nb, &process, &isrc, &nprocs),
                              "globalIndex(" + std::to_string(l) + ", " + std::to_string(p) + ")" + where);
                Checks::check(distribution.owner(g) == p && distribution.localIndex(g) == l,
                              "globalIndex(" + std::to_string(l) + ", " + std::to_string(p) + ") inverted" + where);
            }
        }
    }

    /// Indices beyond 32 bits, against the definitions.
    static void checkLarge()
    {
        const BlockCyclic distribution(64, 3, 1);
        const Index g = (Index{1} << 40) + 100;  // block 2^34 + 1, offset 36
        const Index block = g / 64;
        Checks::check(distribution.owner(g) == static_cast<int>((1 + block) % 3), "owner beyond 32 bits");
        Checks::check(distribution.localIndex(g) == block / 3 * 64 + g % 64, "localIndex beyond 32 bits");
        const int p = distribution.owner(g);
        Checks::check(distribution.globalIndex(distribution.localIndex(g), p) == g, "globalIndex beyond 32 bits");
        Index count = 0;  // the own indices below g: whole own blocks before g's block, plus g's offset if own
        for (Index k = 0; k < 3; ++k)
        {
            const Index ownBlocks = (block - k + 2) / 3;  // blocks b < block with b = k mod 3
            count += (1 + k) % 3 == static_cast<Index>(p) ? ownBlocks * 64 : 0;
        }
        count += g % 64;
        Checks::check(distribution.localCount(g, p) == count, "localCount beyond 32 bits");
    }

public:
    BlockCyclicTest() = delete;

    /// Runs all checks; returns the exit code.
    static int run()
    {
        for (const Index blockSize : {1, 2, 3, 7, 64})
        {
            for (int processes = 1; processes <= 7; ++processes)
            {
                for (int source = 0; source < processes; ++source)
                {
                    checkAgainstScalapack(blockSize, processes, source);
                }
            }
        }
        checkLarge();
        return Checks::summarise("BlockCyclic");
    }
};

}  // namespace EigenExa::Testing

int main()
{
    return EigenExa::Testing::BlockCyclicTest::run();
}
