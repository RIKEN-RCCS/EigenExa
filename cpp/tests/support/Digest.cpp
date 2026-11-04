/**
 * @file Digest.cpp
 * @brief 64-bit digests of results (see Digest.hpp).
 */
#include "Digest.hpp"

#include <vector>

namespace EigenExa::Testing
{

std::uint64_t Digest::ofBytes(const unsigned char *data, std::size_t count, std::uint64_t state)
{
    for (std::size_t k = 0; k < count; ++k)
    {
        state = (state ^ data[k]) * kPrime;
    }
    return state;
}

std::uint64_t Digest::ofDoubles(const double *data, Index count, std::uint64_t state)
{
    return ofBytes(reinterpret_cast<const unsigned char *>(data), static_cast<std::size_t>(count) * sizeof(double),
                   state);
}

std::uint64_t Digest::ofLocalMatrix(const double *a, Index rows, Index cols, Index ld)
{
    std::uint64_t state = kOffsetBasis;
    for (Index j = 0; j < cols; ++j)
    {
        state = ofDoubles(a + j * ld, rows, state);
    }
    return state;
}

std::uint64_t Digest::overProcesses(std::uint64_t local, MPI_Comm comm)
{
    int size = 1;
    MPI_Comm_size(comm, &size);
    std::vector<std::uint64_t> all(static_cast<std::size_t>(size));
    MPI_Allgather(&local, 1, MPI_UINT64_T, all.data(), 1, MPI_UINT64_T, comm);
    return ofBytes(reinterpret_cast<const unsigned char *>(all.data()), all.size() * sizeof(std::uint64_t));
}

}  // namespace EigenExa::Testing
