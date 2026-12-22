/**
 * @file Digest.cpp
 * @brief 64-bit digests of results (see Digest.hpp).
 */
#include "Digest.hpp"

#include "TestMatrix.hpp"

#include <cstring>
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
        state = ofDoubles(&a[j * ld], rows, state);
    }
    return state;
}

std::uint64_t Digest::ofEntry(Index row, Index column, double value)
{
    std::uint64_t bits = 0;
    std::memcpy(&bits, &value, sizeof(bits));
    const std::uint64_t where = TestMatrix::splitMix64(TestMatrix::splitMix64(static_cast<std::uint64_t>(row)) ^
                                                       static_cast<std::uint64_t>(column));
    return TestMatrix::splitMix64(where ^ bits);
}

std::uint64_t Digest::ofDistributedMatrix(const double *a, Index ld, const LocalLayout &layout, MPI_Comm comm)
{
    std::uint64_t sum = 0;
    for (Index c = 0; c < layout.localCols(); ++c)
    {
        for (Index r = 0; r < layout.localRows(); ++r)
        {
            sum += ofEntry(layout.globalRow(r), layout.globalCol(c), a[r + c * ld]);
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, &sum, 1, MPI_UINT64_T, MPI_SUM, comm);
    return sum;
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
