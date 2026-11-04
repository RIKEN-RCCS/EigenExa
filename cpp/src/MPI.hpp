/**
 * @file MPI.hpp
 * @brief MPI calls with 64-bit element counts (library-internal; doc/C++PORT.md, D6).
 *
 * Classic MPI functions take `int` counts, so a message is limited to 2^31 - 1
 * elements. The functions of the class MPI take Index counts and choose, per
 * call:
 *  1. count <= chunk limit: the classic MPI function;
 *  2. larger, and the MPI library has the MPI-4 large-count functions
 *     (`MPI_Bcast_c`, ...; detected by CMake, EIGENEXA_HAVE_MPI_LARGE_COUNT):
 *     the large-count function;
 *  3. otherwise: the message is split into chunks of at most the chunk limit,
 *     sent one after another. For allgather, the fallback is one (chunked)
 *     broadcast per process, for alltoallv one (chunked) message to and from
 *     each process: simple rather than fast, since the large-count functions
 *     are expected wherever such sizes occur in practice. For the
 *     collectives with per-process counts the largest buffer extent decides
 *     (allgatherv: the same on every process; alltoallv: agreed by a
 *     maximum over the processes).
 *
 * The chunk limit is 2^28 elements (2 GiB of doubles), a size every MPI
 * implementation handles in one message.
 *
 * Chunked point-to-point messages keep their order (MPI's non-overtaking
 * rule), so the receiver must name the source explicitly (no MPI_ANY_SOURCE)
 * when a message may exceed the chunk limit.
 *
 * MPI errors abort the job (MPI's default error handler), so the functions
 * return nothing.
 *
 * Name clash: MPICH and Intel MPI declare the deprecated MPI C++ bindings in a
 * global namespace `MPI` unless MPICH_SKIP_MPICXX is defined (Open MPI:
 * OMPI_SKIP_MPICXX). CMake defines both for the library and its users, so that
 * `MPI::...` after `using namespace EigenExa;` is not ambiguous.
 */
#pragma once

#include "EigenExa/Types.hpp"

#include <mpi.h>

#include <cstddef>
#include <cstdint>
#include <vector>

namespace EigenExa
{

/// MPI with 64-bit element counts (stateless: static members only).
class MPI
{
protected:
    /// Type-erased implementations of the templates below (MPI.cpp).
    class Typeless;

    /// How a message is transferred.
    enum class Path
    {
        Classic,     ///< one classic MPI call (int count)
        LargeCount,  ///< one MPI-4 large-count call (MPI_Count)
        Chunks       ///< consecutive classic calls of at most m_chunkLimit elements
    };

    /// Default chunk limit: 2^28 elements.
    static constexpr Index kDefaultChunkLimit = Index{1} << 28;

    /// Current chunk limit (one setting per process; changed only by tests).
    static Index m_chunkLimit;

    /// Whether large-count functions may be used (false if unavailable; changed only by tests).
    static bool m_useLargeCount;

    /// How a message of @p count elements is transferred.
    static Path pathFor(Index count);

    /// Address of element @p offset of a buffer with elements of @p elementSize bytes.
    static void *at(void *data, Index offset, std::size_t elementSize);

    /// Address of element @p offset of a buffer with elements of @p elementSize bytes.
    static const void *at(const void *data, Index offset, std::size_t elementSize);

    /// Calls `body(offset, length)` for consecutive chunks covering [0, count) (MPI.cpp only).
    template <typename Body>
    static void forEachChunk(Index count, Body body);

    /// MPI datatype of a C++ type (specialised below for the types used).
    template <typename T>
    static MPI_Datatype datatypeOf();

    /**
     * @brief Sets the chunk limit and whether large-count functions may be
     *        used, so that tests can exercise all three paths with small
     *        messages. resetLimits() restores the defaults. For tests only
     *        (tests/test_mpi_wrappers.cpp derives from MPI).
     */
    static void setLimits(Index chunkLimit, bool useLargeCount);

    /// Restores the default chunk limit and large-count use.
    static void resetLimits();

public:
    MPI() = delete;

    /// Pending non-blocking operations (possibly several MPI requests per message).
    class Requests
    {
    private:
        friend class MPI::Typeless;

        std::vector<MPI_Request> m_requests;

        /// Adds a request (used by MPI::Typeless::isend / irecv).
        void add(MPI_Request request) { m_requests.push_back(request); }

    public:
        Requests() = default;
        Requests(const Requests &) = delete;
        Requests &operator=(const Requests &) = delete;

        /// Waits for anything still pending, so that no buffer is left in use.
        ~Requests() { waitAll(); }

        /// Waits for all pending operations to complete.
        void waitAll();

        /// Number of pending MPI requests.
        std::size_t size() const { return m_requests.size(); }
    };

    /// MPI_Barrier.
    static void barrier(MPI_Comm comm);

    /// Broadcasts @p count elements from @p root to all processes of @p comm.
    template <typename T>
    static void bcast(T *data, Index count, int root, MPI_Comm comm);

    /// recv := op over all processes of send (elementwise), on every process.
    template <typename T>
    static void allreduce(const T *send, T *recv, Index count, MPI_Op op, MPI_Comm comm);

    /// data := op over all processes of data (elementwise), on every process.
    template <typename T>
    static void allreduceInPlace(T *data, Index count, MPI_Op op, MPI_Comm comm);

    /**
     * @brief data := op over all processes of data (elementwise), the same
     *        bits on every process: MPI_Reduce to rank 0 of @p comm, then
     *        MPI_Bcast from it (doc/C++PORT.md, D26). For values every
     *        process takes decisions on (the divide-and-conquer's), where
     *        MPI_Allreduce does not promise identical results.
     */
    template <typename T>
    static void allreduceIdentical(T *data, Index count, MPI_Op op, MPI_Comm comm);

    /// Blocking send of @p count elements to @p dest.
    template <typename T>
    static void send(const T *data, Index count, int dest, int tag, MPI_Comm comm);

    /// Blocking receive of exactly @p count elements from @p source.
    template <typename T>
    static void recv(T *data, Index count, int source, int tag, MPI_Comm comm);

    /// Non-blocking send; completes in requests.waitAll().
    template <typename T>
    static void isend(const T *data, Index count, int dest, int tag, MPI_Comm comm, Requests &requests);

    /// Non-blocking receive of exactly @p count elements; completes in requests.waitAll().
    template <typename T>
    static void irecv(T *data, Index count, int source, int tag, MPI_Comm comm, Requests &requests);

    /**
     * @brief Every process contributes @p countPerProcess elements; afterwards
     *        @p recv holds the contributions of all processes in rank order
     *        (size * countPerProcess elements, on every process).
     */
    template <typename T>
    static void allgather(const T *send, Index countPerProcess, T *recv, MPI_Comm comm);

    /**
     * @brief Process p contributes counts[p] elements (its own from @p send);
     *        afterwards recv[displacements[p] .. displacements[p] + counts[p])
     *        holds the contribution of process p, on every process. Counts may
     *        be 0; @p counts and @p displacements have one entry per process.
     */
    template <typename T>
    static void allgatherv(const T *send, T *recv, const Index *counts, const Index *displacements,
                           MPI_Comm comm);

    /**
     * @brief Personalised all-to-all: to every process q this process sends
     *        sendCounts[q] elements from send + sendDisplacements[q], and from
     *        every process q it receives recvCounts[q] elements into recv +
     *        recvDisplacements[q] (one entry per process in each array; the
     *        counts must match pairwise; counts may be 0). The path (one
     *        classic or large-count MPI_Alltoallv, or messages to and from
     *        each process, chunked) is agreed over the processes by a maximum
     *        of their buffers' extents, so that all take the same.
     */
    template <typename T>
    static void alltoallv(const T *send, const Index *sendCounts, const Index *sendDisplacements, T *recv,
                          const Index *recvCounts, const Index *recvDisplacements, MPI_Comm comm);

    /// True if the MPI library provides the MPI-4 large-count functions.
    static bool largeCountAvailable();

    /// Current chunk limit (elements per classic MPI call).
    static Index chunkLimit();
};

// ---------------------------------------------------------------------------
// Implementation
// ---------------------------------------------------------------------------

/// Type-erased implementations; `elementSize` is sizeof(T).
class MPI::Typeless
{
public:
    Typeless() = delete;

    static void bcast(void *data, Index count, MPI_Datatype type, std::size_t elementSize, int root,
                      MPI_Comm comm);
    static void allreduce(const void *send, void *recv, Index count, MPI_Datatype type,
                          std::size_t elementSize, MPI_Op op, MPI_Comm comm);
    static void reduce(const void *send, void *recv, Index count, MPI_Datatype type, std::size_t elementSize,
                       MPI_Op op, int root, MPI_Comm comm);
    static void send(const void *data, Index count, MPI_Datatype type, std::size_t elementSize, int dest,
                     int tag, MPI_Comm comm);
    static void recv(void *data, Index count, MPI_Datatype type, std::size_t elementSize, int source,
                     int tag, MPI_Comm comm);
    static void isend(const void *data, Index count, MPI_Datatype type, std::size_t elementSize, int dest,
                      int tag, MPI_Comm comm, Requests &requests);
    static void irecv(void *data, Index count, MPI_Datatype type, std::size_t elementSize, int source,
                      int tag, MPI_Comm comm, Requests &requests);
    static void alltoallv(const void *send, const Index *sendCounts, const Index *sendDisplacements, void *recv,
                          const Index *recvCounts, const Index *recvDisplacements, MPI_Datatype type,
                          std::size_t elementSize, MPI_Comm comm);
    static void allgather(const void *send, Index countPerProcess, void *recv, MPI_Datatype type,
                          std::size_t elementSize, MPI_Comm comm);
    static void allgatherv(const void *send, void *recv, const Index *counts, const Index *displacements,
                           MPI_Datatype type, std::size_t elementSize, MPI_Comm comm);
};

template <> inline MPI_Datatype MPI::datatypeOf<double>() { return MPI_DOUBLE; }
template <> inline MPI_Datatype MPI::datatypeOf<float>() { return MPI_FLOAT; }
template <> inline MPI_Datatype MPI::datatypeOf<int>() { return MPI_INT; }
template <> inline MPI_Datatype MPI::datatypeOf<std::int64_t>() { return MPI_INT64_T; }
template <> inline MPI_Datatype MPI::datatypeOf<std::uint64_t>() { return MPI_UINT64_T; }
template <> inline MPI_Datatype MPI::datatypeOf<std::uint8_t>() { return MPI_UINT8_T; }
template <> inline MPI_Datatype MPI::datatypeOf<char>() { return MPI_CHAR; }

template <typename T>
void MPI::bcast(T *data, Index count, int root, MPI_Comm comm)
{
    Typeless::bcast(data, count, datatypeOf<T>(), sizeof(T), root, comm);
}

template <typename T>
void MPI::allreduce(const T *send, T *recv, Index count, MPI_Op op, MPI_Comm comm)
{
    Typeless::allreduce(send, recv, count, datatypeOf<T>(), sizeof(T), op, comm);
}

template <typename T>
void MPI::allreduceInPlace(T *data, Index count, MPI_Op op, MPI_Comm comm)
{
    Typeless::allreduce(MPI_IN_PLACE, data, count, datatypeOf<T>(), sizeof(T), op, comm);
}

template <typename T>
void MPI::allreduceIdentical(T *data, Index count, MPI_Op op, MPI_Comm comm)
{
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    if (rank == 0)
    {
        Typeless::reduce(MPI_IN_PLACE, data, count, datatypeOf<T>(), sizeof(T), op, 0, comm);
    }
    else
    {
        Typeless::reduce(data, nullptr, count, datatypeOf<T>(), sizeof(T), op, 0, comm);
    }
    Typeless::bcast(data, count, datatypeOf<T>(), sizeof(T), 0, comm);
}

template <typename T>
void MPI::send(const T *data, Index count, int dest, int tag, MPI_Comm comm)
{
    Typeless::send(data, count, datatypeOf<T>(), sizeof(T), dest, tag, comm);
}

template <typename T>
void MPI::recv(T *data, Index count, int source, int tag, MPI_Comm comm)
{
    Typeless::recv(data, count, datatypeOf<T>(), sizeof(T), source, tag, comm);
}

template <typename T>
void MPI::isend(const T *data, Index count, int dest, int tag, MPI_Comm comm, Requests &requests)
{
    Typeless::isend(data, count, datatypeOf<T>(), sizeof(T), dest, tag, comm, requests);
}

template <typename T>
void MPI::irecv(T *data, Index count, int source, int tag, MPI_Comm comm, Requests &requests)
{
    Typeless::irecv(data, count, datatypeOf<T>(), sizeof(T), source, tag, comm, requests);
}

template <typename T>
void MPI::allgather(const T *send, Index countPerProcess, T *recv, MPI_Comm comm)
{
    Typeless::allgather(send, countPerProcess, recv, datatypeOf<T>(), sizeof(T), comm);
}

template <typename T>
void MPI::allgatherv(const T *send, T *recv, const Index *counts, const Index *displacements, MPI_Comm comm)
{
    Typeless::allgatherv(send, recv, counts, displacements, datatypeOf<T>(), sizeof(T), comm);
}

template <typename T>
void MPI::alltoallv(const T *send, const Index *sendCounts, const Index *sendDisplacements, T *recv,
                    const Index *recvCounts, const Index *recvDisplacements, MPI_Comm comm)
{
    Typeless::alltoallv(send, sendCounts, sendDisplacements, recv, recvCounts, recvDisplacements, datatypeOf<T>(),
                        sizeof(T), comm);
}

}  // namespace EigenExa
