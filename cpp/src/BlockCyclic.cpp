/**
 * @file BlockCyclic.cpp
 * @brief One dimension of a block-cyclic distribution (see BlockCyclic.hpp).
 */
#include "BlockCyclic.hpp"

namespace EigenExa
{

Index BlockCyclic::localCount(Index count, int process) const
{
    // Whole rounds of blocks over all processes, then the blocks of the last,
    // incomplete round: whole ones before the process, possibly a partial one
    // on it (as NUMROC).
    const Index blocks = count / m_blockSize;
    const Index rounds = blocks / m_processes;
    const Index extraBlocks = blocks % m_processes;
    const int position = distance(process);
    Index result = rounds * m_blockSize;
    if (position < extraBlocks)
    {
        result += m_blockSize;
    }
    else if (position == extraBlocks)
    {
        result += count % m_blockSize;
    }
    return result;
}

}  // namespace EigenExa
