/**
 * @file Digest.hpp
 * @brief 64-bit digests of results, to compare runs of different builds bit
 *        for bit without saving the results (doc/C++PORT.md, step 6.2).
 *
 * FNV-1a with 64 bits over the bytes of the doubles, in memory order (the
 * byte order of the machine: digests compare runs on the same kind of
 * machine). Not a cryptographic hash: it detects any changed bit, which is
 * all a comparison of two runs needs.
 */
#pragma once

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

public:
    Digest() = delete;

    /// The digest of nothing (FNV-1a's offset basis): the start of a digest built in parts.
    static constexpr std::uint64_t empty() { return kOffsetBasis; }

    /// The digest @p state continued over @p count bytes.
    static std::uint64_t ofBytes(const unsigned char* data, std::size_t count, std::uint64_t state = kOffsetBasis);

    /// The digest @p state continued over the bytes of @p count doubles.
    static std::uint64_t ofDoubles(const double* data, Index count, std::uint64_t state = kOffsetBasis);

    /**
     * @brief The digest of a local column-major matrix: @p rows entries of
     *        each of @p cols columns (leading dimension @p ld), column after
     *        column; the padding below the rows is not looked at.
     */
    static std::uint64_t ofLocalMatrix(const double* a, Index rows, Index cols, Index ld);

    /**
     * @brief The digest of the processes' digests @p local in rank order of
     *        @p comm, on every process. Collective.
     */
    static std::uint64_t overProcesses(std::uint64_t local, MPI_Comm comm);
};

}  // namespace EigenExa::Testing
