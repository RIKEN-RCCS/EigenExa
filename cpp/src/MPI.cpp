/**
 * @file MPI.cpp
 * @brief MPI calls with 64-bit element counts (see MPI.hpp).
 */
#include "MPI.hpp"

#include "EigenExa/Config.hpp"

#include <algorithm>
#include <cstdint>
#include <vector>

namespace EigenExa
{

// ---- MPI: limits and helpers ---------------------------------------------------

Index MPI::m_chunkLimit = MPI::kDefaultChunkLimit;
bool MPI::m_useLargeCount = EIGENEXA_HAVE_MPI_LARGE_COUNT != 0;

MPI::Path MPI::pathFor(Index count)
{
    if (count <= m_chunkLimit)
    {
        return Path::Classic;
    }
    return (EIGENEXA_HAVE_MPI_LARGE_COUNT && m_useLargeCount) ? Path::LargeCount : Path::Chunks;
}

void *MPI::at(void *data, Index offset, std::size_t elementSize)
{
    return &static_cast<char *>(data)[static_cast<std::size_t>(offset) * elementSize];
}

const void *MPI::at(const void *data, Index offset, std::size_t elementSize)
{
    return &static_cast<const char *>(data)[static_cast<std::size_t>(offset) * elementSize];
}

template <typename Body>
void MPI::forEachChunk(Index count, Body body)
{
    for (Index offset = 0; offset < count; offset += m_chunkLimit)
    {
        body(offset, static_cast<int>(std::min(m_chunkLimit, count - offset)));
    }
}

// ---- MPI: public functions and test switches ----------------------------------

void MPI::barrier(MPI_Comm comm)
{
    MPI_Barrier(comm);
}

bool MPI::largeCountAvailable()
{
    return EIGENEXA_HAVE_MPI_LARGE_COUNT != 0;
}

Index MPI::chunkLimit()
{
    return m_chunkLimit;
}

void MPI::setLimits(Index chunkLimit, bool useLargeCount)
{
    m_chunkLimit = std::max<Index>(chunkLimit, 1);
    m_useLargeCount = useLargeCount;
}

void MPI::resetLimits()
{
    m_chunkLimit = kDefaultChunkLimit;
    m_useLargeCount = EIGENEXA_HAVE_MPI_LARGE_COUNT != 0;
}

// ---- MPI::Requests -----------------------------------------------------------

void MPI::Requests::waitAll()
{
    if (!m_requests.empty())
    {
        MPI_Waitall(static_cast<int>(m_requests.size()), m_requests.data(), MPI_STATUSES_IGNORE);
        m_requests.clear();
    }
}

// ---- MPI::Typeless -----------------------------------------------------------

void MPI::Typeless::bcast(void *data, Index count, MPI_Datatype type, std::size_t elementSize, int root,
                          MPI_Comm comm)
{
    switch (pathFor(count))
    {
    case Path::Classic:
        MPI_Bcast(data, static_cast<int>(count), type, root, comm);
        break;
    case Path::LargeCount:
#if EIGENEXA_HAVE_MPI_LARGE_COUNT
        MPI_Bcast_c(data, static_cast<MPI_Count>(count), type, root, comm);
#endif
        break;
    case Path::Chunks:
        forEachChunk(count, [&](Index offset, int length)
        {
            MPI_Bcast(at(data, offset, elementSize), length, type, root, comm);
        });
        break;
    }
}

void MPI::Typeless::allreduce(const void *send, void *recv, Index count, MPI_Datatype type,
                              std::size_t elementSize, MPI_Op op, MPI_Comm comm)
{
    switch (pathFor(count))
    {
    case Path::Classic:
        MPI_Allreduce(send, recv, static_cast<int>(count), type, op, comm);
        break;
    case Path::LargeCount:
#if EIGENEXA_HAVE_MPI_LARGE_COUNT
        MPI_Allreduce_c(send, recv, static_cast<MPI_Count>(count), type, op, comm);
#endif
        break;
    case Path::Chunks:
        forEachChunk(count, [&](Index offset, int length)
        {
            const void *sendChunk = (send == MPI_IN_PLACE) ? MPI_IN_PLACE : at(send, offset, elementSize);
            MPI_Allreduce(sendChunk, at(recv, offset, elementSize), length, type, op, comm);
        });
        break;
    }
}

void MPI::Typeless::reduce(const void *send, void *recv, Index count, MPI_Datatype type, std::size_t elementSize,
                           MPI_Op op, int root, MPI_Comm comm)
{
    switch (pathFor(count))
    {
    case Path::Classic:
        MPI_Reduce(send, recv, static_cast<int>(count), type, op, root, comm);
        break;
    case Path::LargeCount:
#if EIGENEXA_HAVE_MPI_LARGE_COUNT
        MPI_Reduce_c(send, recv, static_cast<MPI_Count>(count), type, op, root, comm);
#endif
        break;
    case Path::Chunks:
        forEachChunk(count, [&](Index offset, int length)
        {
            // MPI_IN_PLACE on the root; recv is not used (null) elsewhere.
            const void *sendChunk = (send == MPI_IN_PLACE) ? MPI_IN_PLACE : at(send, offset, elementSize);
            void *recvChunk = recv != nullptr ? at(recv, offset, elementSize) : nullptr;
            MPI_Reduce(sendChunk, recvChunk, length, type, op, root, comm);
        });
        break;
    }
}

void MPI::Typeless::send(const void *data, Index count, MPI_Datatype type, std::size_t elementSize,
                         int dest, int tag, MPI_Comm comm)
{
    switch (pathFor(count))
    {
    case Path::Classic:
        MPI_Send(data, static_cast<int>(count), type, dest, tag, comm);
        break;
    case Path::LargeCount:
#if EIGENEXA_HAVE_MPI_LARGE_COUNT
        MPI_Send_c(data, static_cast<MPI_Count>(count), type, dest, tag, comm);
#endif
        break;
    case Path::Chunks:
        forEachChunk(count, [&](Index offset, int length)
        {
            MPI_Send(at(data, offset, elementSize), length, type, dest, tag, comm);
        });
        break;
    }
}

void MPI::Typeless::recv(void *data, Index count, MPI_Datatype type, std::size_t elementSize, int source,
                         int tag, MPI_Comm comm)
{
    switch (pathFor(count))
    {
    case Path::Classic:
        MPI_Recv(data, static_cast<int>(count), type, source, tag, comm, MPI_STATUS_IGNORE);
        break;
    case Path::LargeCount:
#if EIGENEXA_HAVE_MPI_LARGE_COUNT
        MPI_Recv_c(data, static_cast<MPI_Count>(count), type, source, tag, comm, MPI_STATUS_IGNORE);
#endif
        break;
    case Path::Chunks:
        forEachChunk(count, [&](Index offset, int length)
        {
            MPI_Recv(at(data, offset, elementSize), length, type, source, tag, comm, MPI_STATUS_IGNORE);
        });
        break;
    }
}

void MPI::Typeless::isend(const void *data, Index count, MPI_Datatype type, std::size_t elementSize,
                          int dest, int tag, MPI_Comm comm, Requests &requests)
{
    MPI_Request request;
    switch (pathFor(count))
    {
    case Path::Classic:
        MPI_Isend(data, static_cast<int>(count), type, dest, tag, comm, &request);
        requests.add(request);
        break;
    case Path::LargeCount:
#if EIGENEXA_HAVE_MPI_LARGE_COUNT
        MPI_Isend_c(data, static_cast<MPI_Count>(count), type, dest, tag, comm, &request);
        requests.add(request);
#endif
        break;
    case Path::Chunks:
        forEachChunk(count, [&](Index offset, int length)
        {
            MPI_Isend(at(data, offset, elementSize), length, type, dest, tag, comm, &request);
            requests.add(request);
        });
        break;
    }
}

void MPI::Typeless::irecv(void *data, Index count, MPI_Datatype type, std::size_t elementSize,
                          int source, int tag, MPI_Comm comm, Requests &requests)
{
    MPI_Request request;
    switch (pathFor(count))
    {
    case Path::Classic:
        MPI_Irecv(data, static_cast<int>(count), type, source, tag, comm, &request);
        requests.add(request);
        break;
    case Path::LargeCount:
#if EIGENEXA_HAVE_MPI_LARGE_COUNT
        MPI_Irecv_c(data, static_cast<MPI_Count>(count), type, source, tag, comm, &request);
        requests.add(request);
#endif
        break;
    case Path::Chunks:
        forEachChunk(count, [&](Index offset, int length)
        {
            MPI_Irecv(at(data, offset, elementSize), length, type, source, tag, comm, &request);
            requests.add(request);
        });
        break;
    }
}

void MPI::Typeless::allgather(const void *send, Index countPerProcess, void *recv, MPI_Datatype type,
                              std::size_t elementSize, MPI_Comm comm)
{
    int size = 0, rank = 0;
    MPI_Comm_size(comm, &size);
    MPI_Comm_rank(comm, &rank);
    const Index total = countPerProcess * size;

    switch (pathFor(total))
    {
    case Path::Classic:
        MPI_Allgather(send, static_cast<int>(countPerProcess), type, recv, static_cast<int>(countPerProcess),
                      type, comm);
        break;
    case Path::LargeCount:
#if EIGENEXA_HAVE_MPI_LARGE_COUNT
        MPI_Allgather_c(send, static_cast<MPI_Count>(countPerProcess), type, recv,
                        static_cast<MPI_Count>(countPerProcess), type, comm);
#endif
        break;
    case Path::Chunks:
        // Copy the own contribution, then one (chunked) broadcast per process.
        std::copy_n(static_cast<const char *>(send), static_cast<std::size_t>(countPerProcess) * elementSize,
                    static_cast<char *>(at(recv, countPerProcess * rank, elementSize)));
        for (int root = 0; root < size; ++root)
        {
            bcast(at(recv, countPerProcess * root, elementSize), countPerProcess, type, elementSize, root, comm);
        }
        break;
    }
}

void MPI::Typeless::allgatherv(const void *send, void *recv, const Index *counts, const Index *displacements,
                               MPI_Datatype type, std::size_t elementSize, MPI_Comm comm)
{
    int size = 0, rank = 0;
    MPI_Comm_size(comm, &size);
    MPI_Comm_rank(comm, &rank);
    // The receive buffer's extent decides the path: classic counts and
    // displacements are int.
    Index extent = 0;
    for (int p = 0; p < size; ++p)
    {
        extent = std::max(extent, displacements[p] + counts[p]);
    }

    switch (pathFor(extent))
    {
    case Path::Classic:
    {
        std::vector<int> classicCounts(static_cast<std::size_t>(size));
        std::vector<int> classicDisplacements(static_cast<std::size_t>(size));
        for (int p = 0; p < size; ++p)
        {
            classicCounts[static_cast<std::size_t>(p)] = static_cast<int>(counts[p]);
            classicDisplacements[static_cast<std::size_t>(p)] = static_cast<int>(displacements[p]);
        }
        MPI_Allgatherv(send, classicCounts[static_cast<std::size_t>(rank)], type, recv, classicCounts.data(),
                       classicDisplacements.data(), type, comm);
        break;
    }
    case Path::LargeCount:
    {
#if EIGENEXA_HAVE_MPI_LARGE_COUNT
        std::vector<MPI_Count> largeCounts(static_cast<std::size_t>(size));
        std::vector<MPI_Aint> largeDisplacements(static_cast<std::size_t>(size));
        for (int p = 0; p < size; ++p)
        {
            largeCounts[static_cast<std::size_t>(p)] = static_cast<MPI_Count>(counts[p]);
            largeDisplacements[static_cast<std::size_t>(p)] = static_cast<MPI_Aint>(displacements[p]);
        }
        MPI_Allgatherv_c(send, largeCounts[static_cast<std::size_t>(rank)], type, recv, largeCounts.data(),
                         largeDisplacements.data(), type, comm);
#endif
        break;
    }
    case Path::Chunks:
        // As allgather: copy the own contribution, then one (chunked)
        // broadcast per process.
        std::copy_n(static_cast<const char *>(send), static_cast<std::size_t>(counts[rank]) * elementSize,
                    static_cast<char *>(at(recv, displacements[rank], elementSize)));
        for (int root = 0; root < size; ++root)
        {
            bcast(at(recv, displacements[root], elementSize), counts[root], type, elementSize, root, comm);
        }
        break;
    }
}

void MPI::Typeless::alltoallv(const void *send, const Index *sendCounts, const Index *sendDisplacements, void *recv,
                              const Index *recvCounts, const Index *recvDisplacements, MPI_Datatype type,
                              std::size_t elementSize, MPI_Comm comm)
{
    int size = 0, rank = 0;
    MPI_Comm_size(comm, &size);
    MPI_Comm_rank(comm, &rank);
    // The buffers' extents decide the path; every process must take the
    // same, so the largest extent over all processes decides.
    std::int64_t extent = 0;
    for (int p = 0; p < size; ++p)
    {
        extent = std::max<std::int64_t>({extent, sendDisplacements[p] + sendCounts[p],
                                         recvDisplacements[p] + recvCounts[p]});
    }
    MPI_Allreduce(MPI_IN_PLACE, &extent, 1, MPI_INT64_T, MPI_MAX, comm);

    switch (pathFor(extent))
    {
    case Path::Classic:
    {
        std::vector<int> classic(4 * static_cast<std::size_t>(size));
        int *classicSendCounts = classic.data();
        int *classicSendDisplacements = &classicSendCounts[size];
        int *classicRecvCounts = &classicSendDisplacements[size];
        int *classicRecvDisplacements = &classicRecvCounts[size];
        for (int p = 0; p < size; ++p)
        {
            classicSendCounts[p] = static_cast<int>(sendCounts[p]);
            classicSendDisplacements[p] = static_cast<int>(sendDisplacements[p]);
            classicRecvCounts[p] = static_cast<int>(recvCounts[p]);
            classicRecvDisplacements[p] = static_cast<int>(recvDisplacements[p]);
        }
        MPI_Alltoallv(send, classicSendCounts, classicSendDisplacements, type, recv, classicRecvCounts,
                      classicRecvDisplacements, type, comm);
        break;
    }
    case Path::LargeCount:
    {
#if EIGENEXA_HAVE_MPI_LARGE_COUNT
        std::vector<MPI_Count> largeSendCounts(static_cast<std::size_t>(size));
        std::vector<MPI_Count> largeRecvCounts(static_cast<std::size_t>(size));
        std::vector<MPI_Aint> largeSendDisplacements(static_cast<std::size_t>(size));
        std::vector<MPI_Aint> largeRecvDisplacements(static_cast<std::size_t>(size));
        for (int p = 0; p < size; ++p)
        {
            const auto k = static_cast<std::size_t>(p);
            largeSendCounts[k] = static_cast<MPI_Count>(sendCounts[p]);
            largeSendDisplacements[k] = static_cast<MPI_Aint>(sendDisplacements[p]);
            largeRecvCounts[k] = static_cast<MPI_Count>(recvCounts[p]);
            largeRecvDisplacements[k] = static_cast<MPI_Aint>(recvDisplacements[p]);
        }
        MPI_Alltoallv_c(send, largeSendCounts.data(), largeSendDisplacements.data(), type, recv,
                        largeRecvCounts.data(), largeRecvDisplacements.data(), type, comm);
#endif
        break;
    }
    case Path::Chunks:
    {
        // The own part copied; a (chunked) message to and from every other
        // process that has elements for it.
        std::copy_n(static_cast<const char *>(at(send, sendDisplacements[rank], elementSize)),
                    static_cast<std::size_t>(sendCounts[rank]) * elementSize,
                    static_cast<char *>(at(recv, recvDisplacements[rank], elementSize)));
        constexpr int tag = 0;
        Requests requests;
        for (int p = 0; p < size; ++p)
        {
            if (p != rank && recvCounts[p] > 0)
            {
                irecv(at(recv, recvDisplacements[p], elementSize), recvCounts[p], type, elementSize, p, tag, comm,
                      requests);
            }
        }
        for (int p = 0; p < size; ++p)
        {
            if (p != rank && sendCounts[p] > 0)
            {
                isend(at(send, sendDisplacements[p], elementSize), sendCounts[p], type, elementSize, p, tag, comm,
                      requests);
            }
        }
        requests.waitAll();
        break;
    }
    }
}

}  // namespace EigenExa
