/**
 * @file TreeReduction.cpp
 * @brief The reference's binary-tree reductions (see TreeReduction.hpp).
 */
#include "TreeReduction.hpp"

#include "MPI.hpp"

#include <algorithm>
#include <vector>

namespace EigenExa
{

template <typename Combine>
void TreeReduction::walk(double *data, Index count, MPI_Comm comm, double *received, double *sending, Combine combine)
{
    // A translation of ALLREDUCE_binary_sum and ALLREDUCE_binary_prod
    // (src/comm/comm.hpp; their walks are the same), with their names: the
    // processes beyond the largest power of two 2^i form smaller trees
    // (irank0_master is the first rank of the current one, irank0 its offset
    // from the previous one); messages are tagged with the receiver's rank,
    // as there.
    int rankInt = 0, sizeInt = 1;
    MPI_Comm_rank(comm, &rankInt);
    MPI_Comm_size(comm, &sizeInt);
    const Index rank = rankInt;
    const Index processes = sizeInt;

    const auto receiveAndCombine = [&](Index source)
    {
        MPI::recv(received, count, static_cast<int>(source), rankInt, comm);
        combine(received);
    };
    const auto send = [&](Index destination)
    {
        MPI::send(sending, count, static_cast<int>(destination), static_cast<int>(destination), comm);
    };

    Index stages = 0;  // floor(log2(processes))
    while ((Index{2} << stages) <= processes)
    {
        ++stages;
    }

    Index rankInStage = rank;
    Index treeOffset = 0;  // irank0
    Index treeMaster = 0;  // irank0_master
    for (Index i = stages; i >= 0; --i)
    {
        const Index span = Index{1} << i;
        if (processes < treeMaster + span)
        {
            continue;
        }
        if (rankInStage >= span)
        {
            treeOffset = span;
            treeMaster += treeOffset;
            rankInStage %= span;
            continue;
        }

        // Within this tree: pairs at distance 1, 2, 4, ... (by the global rank).
        for (Index stage = 2; stage <= span; stage *= 2)
        {
            if (rank % stage == 0)
            {
                if (rank == processes - 1)
                {
                    if (treeMaster != rank)
                    {
                        send(treeMaster);
                    }
                    break;
                }
                if (rank + stage / 2 < processes)
                {
                    receiveAndCombine(rank + stage / 2);
                }
            }
            else
            {
                send(rank - stage / 2);
                break;
            }
        }

        // Up to the next tree: its master collects the following tree's
        // result and passes its own on.
        if (treeMaster == rank && rank != 0)
        {
            if (rank + span < processes)
            {
                receiveAndCombine(rank + span);
            }
            send(treeMaster - treeOffset);
        }
        if (rank == 0 && span < processes)
        {
            receiveAndCombine(span);
        }
        break;
    }

    MPI::bcast(data, count, 0, comm);
}

void TreeReduction::sum(double *data, Index count, MPI_Comm comm)
{
    const auto size = static_cast<std::size_t>(count);
    std::vector<double> compensation(size, 0.0);
    std::vector<double> sending(data, data + size);
    std::vector<double> received(size);
    walk(data, count, comm, received.data(), sending.data(), [&](const double *values)
    {
        // Kahan's compensated addition, the compensation kept on this process.
        for (std::size_t k = 0; k < size; ++k)
        {
            const double y = values[k] - compensation[k];
            const double t = data[k] + y;
            compensation[k] = (t - data[k]) - y;
            data[k] = t;
            sending[k] = data[k];
        }
    });
}

void TreeReduction::product(double *data, Index count, MPI_Comm comm)
{
    const auto size = static_cast<std::size_t>(count);
    std::vector<double> sending(data, data + size);
    std::vector<double> received(size);
    walk(data, count, comm, received.data(), sending.data(), [&](const double *values)
    {
        for (std::size_t k = 0; k < size; ++k)
        {
            data[k] = data[k] * values[k];
            sending[k] = data[k];
        }
    });
}

}  // namespace EigenExa
