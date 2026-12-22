/**
 * @file BlockCyclic.hpp
 * @brief One dimension of a block-cyclic distribution, as ScaLAPACK's
 *        (library-internal; roadmap step 5.1; doc/C++PORT.md, D25).
 *
 * Global indices 0, 1, ... are cut into blocks of blockSize; block k belongs
 * to process (source + k) mod processes, which stores its blocks one after
 * the other. The divide-and-conquer keeps Q in two of these, one for the
 * rows (over the grid rows) and one for the columns (over the grid
 * columns), as ScaLAPACK's descriptors describe it.
 *
 * Replaces ScaLAPACK's index tools, with 0-based indices throughout:
 *  - owner(g) = INDXG2P(g + 1, ...);
 *  - localIndex(g) = INDXG2L(g + 1, ...) - 1 (for the owner of g; the same
 *    for every process, as in ScaLAPACK);
 *  - globalIndex(l, p) = INDXL2G(l + 1, ..., p, ...) - 1;
 *  - localCount(n, p) = NUMROC(n, ..., p, ...), the number of the global
 *    indices 0 .. n - 1 that process p owns; it is also INFOG1L's local
 *    index (minus 1) of the first own global index >= g, localCount(g, p),
 *    and INFOG2L is INFOG1L for the rows and the columns.
 * Tested against ScaLAPACK (test_block_cyclic).
 */
#pragma once

#include "EigenExa/Types.hpp"

namespace EigenExa
{

/// One dimension of a block-cyclic distribution (immutable).
class BlockCyclic
{
private:
    Index m_blockSize = 1;
    int m_processes = 1;
    int m_source = 0;

    /// Position of process @p process counted from the source: (process - source) mod processes.
    int distance(int process) const { return (process - m_source + m_processes) % m_processes; }

public:
    /**
     * @param blockSize  Indices per block, >= 1.
     * @param processes  Number of processes along this dimension, >= 1.
     * @param source     Process that owns block 0, 0 <= source < processes.
     */
    BlockCyclic(Index blockSize, int processes, int source = 0) :
        m_blockSize(blockSize),
        m_processes(processes),
        m_source(source)
    {
    }

    Index blockSize() const { return m_blockSize; }  ///< Indices per block.
    int processes() const { return m_processes; }    ///< Number of processes along this dimension.
    int source() const { return m_source; }          ///< Owner of block 0.

    /// Process that owns global index @p global (INDXG2P).
    int owner(Index global) const { return static_cast<int>((m_source + global / m_blockSize) % m_processes); }

    /// Local index of global index @p global on its owner (INDXG2L).
    Index localIndex(Index global) const
    {
        return global / (m_blockSize * m_processes) * m_blockSize + global % m_blockSize;
    }

    /// Global index of local index @p local on process @p process (INDXL2G).
    Index globalIndex(Index local, int process) const
    {
        return (local / m_blockSize * m_processes + distance(process)) * m_blockSize + local % m_blockSize;
    }

    /// Number of the global indices 0 .. @p count - 1 that process @p process owns (NUMROC).
    Index localCount(Index count, int process) const;
};

}  // namespace EigenExa
