/**
 * @file ReferenceSums.hpp
 * @brief Where the Fortran reference sums over processes with its own
 *        algorithm instead of MPI_Allreduce (doc/C++PORT.md, D16).
 *
 * The port sums with MPI_Allreduce everywhere; where the reference sums by
 * hand, the results can differ at rounding level, and the tests compare
 * with a tolerance there instead of bit for bit.
 */
#pragma once

#include "EigenExa/Types.hpp"

namespace EigenExa::Testing
{

/// The reference's choice of summation algorithm (static members only).
class ReferenceSums
{
public:
    ReferenceSums() = delete;

    /**
     * Whether the reference sums a vector of @p length elements over
     * @p processes processes with its own algorithm, so that the port's
     * MPI_Allreduce can round differently. The reference's C++ reduce
     * (src/comm/comm.hpp, which its Fortran parts call through reduce_dbl_C)
     * does so for vectors of fewer than max(processes, 32) elements when it
     * is compiled by icpx (__INTEL_LLVM_COMPILER: a gather to rank 0, summed
     * in rank order with Kahan's compensation); otherwise, and for longer
     * vectors, it calls MPI_Allreduce as the port. Assumes that the
     * reference's C++ was compiled by the same compiler as the tests, and
     * that no I_MPI_ADJUST_* variable makes it choose its binary tree for the
     * long vectors. With 1 or 2 processes every algorithm gives the same sum.
     */
    static bool byHand(Index length, Index processes);

    /**
     * Whether the reference's reduction (eigen_prd) sums some vector by hand
     * on a grid of @p rows x @p cols processes: with 3 or more processes in
     * a grid row or column, its parts sum vectors shorter than 32 over them
     * (at least for the pairs of columns near the left end of A).
     */
    static bool byHandInReduction(Index rows, Index cols);
};

}  // namespace EigenExa::Testing
