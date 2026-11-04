/**
 * @file TreeReduction.hpp
 * @brief The reference's hand-written binary-tree reductions, for the
 *        divide-and-conquer only (library-internal; doc/C++PORT.md, D26).
 *
 * The reference's divide-and-conquer sums (and multiplies) vectors over all
 * processes with its own binary tree of point-to-point messages towards rank
 * 0, followed by a broadcast from rank 0 (ALLREDUCE_binary_sum and
 * ALLREDUCE_binary_prod, src/comm/comm.hpp), in every build. Its sum adds
 * with Kahan's compensation, kept per process: the compensation of an
 * addition is applied in that process's next addition, even when that adds
 * a zero, and it is not passed on with the partial sum. So the result is
 * not that of any plain summation order: an entry with two nonzero terms
 * that meet early in the tree can end up one ulp away from their rounded
 * sum (step 5.3). Every process gets rank 0's bits.
 *
 * MPI_Allreduce cannot reproduce that, so until phase 8 the port uses the
 * same tree in the divide-and-conquer, translated operation by operation,
 * to stay bit for bit equal to the reference (Kon, step 5.3; an exception
 * to D16, which otherwise holds; the product since step 5.5). Everywhere
 * else the library reduces with MPI (D16).
 */
#pragma once

#include "EigenExa/Types.hpp"

#include <mpi.h>

namespace EigenExa
{

/// The reference's binary-tree reductions (stateless: static members only).
class TreeReduction
{
private:
    /**
     * @brief The reference's tree (ALLREDUCE_binary_sum / _prod): partial
     *        results travel towards rank 0 along a binary tree over the
     *        largest power of two of processes, the remaining processes
     *        forming smaller trees whose results join at their roots; each
     *        received vector is folded into the process's own with
     *        @p combine(received); finally rank 0's vector is broadcast.
     * @param combine  Called as combine(received) on a process that has
     *                 just received a partial result into @p received
     *                 (count elements); it updates @p data.
     */
    template <typename Combine>
    static void walk(double *data, Index count, MPI_Comm comm, double *received, double *sending, Combine combine);

public:
    TreeReduction() = delete;

    /**
     * @brief data := the sum of data over the processes of @p comm, as the
     *        reference's ALLREDUCE_binary_sum (with its per-process Kahan
     *        compensation), the same bits on every process.
     */
    static void sum(double *data, Index count, MPI_Comm comm);

    /**
     * @brief data := the product of data over the processes of @p comm, as
     *        the reference's ALLREDUCE_binary_prod (the same tree, each
     *        received vector multiplied into the own, own * received; no
     *        compensation), the same bits on every process.
     */
    static void product(double *data, Index count, MPI_Comm comm);
};

}  // namespace EigenExa
