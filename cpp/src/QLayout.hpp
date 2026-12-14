/**
 * @file QLayout.hpp
 * @brief Where the D&C keeps Q in Z's memory (library-internal).
 *
 * The divide-and-conquer stage (DivideAndConquer) builds the eigenvector
 * matrix Q block-cyclically, in blocks of blockSize(n), in the memory of the
 * caller's Z; LocalLayout's column capacity covers it. Both need the same
 * sizes, so they come from here.
 *
 * The reference's leading dimension of Q (lddz in eigen_dcx) is ceil(n /
 * gridRows) rounded up to a multiple of the block size. That is a multiple of
 * 512 doubles (4 KiB) for one value in eight, and then every column of Q
 * falls into the same L1 sets: the D&C's pdgemm ran 11 % slower on Varuna
 * (optimisation.md, C9). So it is padded here as the layout's leading
 * dimension is (CachePadding; step C9b).
 */
#pragma once

#include "EigenExa/Types.hpp"

namespace EigenExa
{

/// Sizes of the D&C's Q in Z's memory (stateless: static members only).
class QLayout
{
public:
    QLayout() = delete;

    /// Block size of Q for n >= 64 (the reference's eigen_NB, also the D&C's leaf size).
    static constexpr Index kBlockSize = 64;

    /// Block size of Q for n x n matrices: min(kBlockSize, n) (the reference's nb).
    static Index blockSize(Index n) { return n < kBlockSize ? n : kBlockSize; }

    /**
     * @brief Leading dimension of Q's local array: ceil(n / gridRows) rounded
     *        up to a multiple of blockSize(n) (at least the local rows of
     *        every process), padded against cache thrashing as
     *        LocalLayout::ld() (CachePadding, unroll 6, windows 64 / 128).
     */
    static Index leadingDimension(Index n, int gridRows);

    /// Storage columns of Q: ceil(n / gridCols) rounded up to a multiple of blockSize(n) (the reference's lddw).
    static Index columnCount(Index n, int gridCols);

    /// Doubles of Z's memory that Q occupies: leadingDimension() columnCount().
    static Index size(Index n, int gridRows, int gridCols)
    {
        return leadingDimension(n, gridRows) * columnCount(n, gridCols);
    }
};

}  // namespace EigenExa
