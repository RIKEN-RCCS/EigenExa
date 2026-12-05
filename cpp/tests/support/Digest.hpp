/**
 * @file Digest.hpp
 * @brief 64-bit digests of results, to compare runs of different builds bit
 *        for bit without saving the results (doc/C++PORT.md, step 6.2).
 *
 * FNV-1a with 64 bits over the bytes of the doubles, in memory order (the
 * byte order of the machine: digests compare runs on the same kind of
 * machine). Not a cryptographic hash: it detects any changed bit, which is
 * all a comparison of two runs needs.
 *
 * The digest of a distributed matrix that does not depend on the grid
 * (route P's step S10b, L10: runs on different grids compare): the sum,
 * modulo 2^64, of a hash of every entry's row, column and bits
 * (TestMatrix::splitMix64), each process summing its own entries. A changed
 * bit, or two entries swapped, change it except with probability about
 * 2^-64.
 */
#pragma once

#include "EigenExa/LocalLayout.hpp"
#include "EigenExa/Types.hpp"

#include <mpi.h>

#include <cstddef>
#include <cstdint>

namespace EigenExa::Testing
{

/// Digests of results (static members only).
class Digest
{
private:
    /// FNV-1a's 64-bit offset basis and prime.
    static constexpr std::uint64_t kOffsetBasis = 0xcbf29ce484222325ULL;
    static constexpr std::uint64_t kPrime = 0x100000001b3ULL;

    /// The hash of entry (@p row, @p column) with value @p value, for ofDistributedMatrix.
    static std::uint64_t ofEntry(Index row, Index column, double value);

public:
    Digest() = delete;

    /// The digest of nothing (FNV-1a's offset basis): the start of a digest built in parts.
    static constexpr std::uint64_t empty() { return kOffsetBasis; }

    /// The digest @p state continued over @p count bytes.
    static std::uint64_t ofBytes(const unsigned char *data, std::size_t count, std::uint64_t state = kOffsetBasis);

    /// The digest @p state continued over the bytes of @p count doubles.
    static std::uint64_t ofDoubles(const double *data, Index count, std::uint64_t state = kOffsetBasis);

    /**
     * @brief The digest of a local column-major matrix: @p rows entries of
     *        each of @p cols columns (leading dimension @p ld), column after
     *        column; the padding below the rows is not looked at.
     */
    static std::uint64_t ofLocalMatrix(const double *a, Index rows, Index cols, Index ld);

    /**
     * @brief The digest of the processes' digests @p local in rank order of
     *        @p comm, on every process. Collective.
     */
    static std::uint64_t overProcesses(std::uint64_t local, MPI_Comm comm);

    /**
     * @brief The digest of a distributed matrix, the same on every grid (see
     *        the file comment): this process's part @p a (leading dimension
     *        @p ld) of the matrix of @p layout, on every process of @p comm
     *        (the grid's processes). Collective.
     */
    static std::uint64_t ofDistributedMatrix(const double *a, Index ld, const LocalLayout &layout, MPI_Comm comm);
};

}  // namespace EigenExa::Testing
