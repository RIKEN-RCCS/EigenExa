/**
 * @file test_mpi_wrappers.cpp
 * @brief Tests of the MPI wrappers with 64-bit counts (src/MPI.hpp).
 *
 * Every wrapper (bcast, allreduce, allreduceInPlace, allreduceIdentical,
 * send/recv, isend/irecv, allgather, allgatherv, alltoallv) is run on small, exactly checked data in
 * three modes:
 *  - default: classic MPI calls (counts below the chunk limit);
 *  - chunk limit 7, large-count functions allowed: the MPI-4 `_c` functions
 *    (only if the MPI library has them, otherwise this mode is skipped);
 *  - chunk limit 7, no large-count functions: messages split into chunks.
 * Element counts 0, 1, 7, 8, 100 cover empty messages, exact multiples of the
 * chunk limit and remainders. Types: double and Index (int64).
 *
 * With `--large`: real messages of 2^31 + 5 one-byte elements (bcast,
 * allreduceInPlace, send/recv, isend/irecv), checked by a sample of positions.
 * About 2.2 GB per process; registered only with EIGENEXA_LARGE_TESTS=ON.
 *
 * Returns 0 on every rank if all checks pass.
 */
#include "Checks.hpp"
#include "MPI.hpp"

#include <mpi.h>

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <initializer_list>
#include <string>
#include <vector>

namespace EigenExa::Testing
{

/**
 * The tests of MPI (static members only). Derives from MPI for its
 * protected chunk-limit settings (setLimits, resetLimits).
 */
class MPIWrappersTest : public MPI
{
private:
    /// This process's rank and the number of processes in MPI_COMM_WORLD.
    static inline int m_rank = 0;
    static inline int m_size = 0;

    /// Deterministic test value of element i contributed by process p.
    template <typename T>
    static T value(int p, Index i)
    {
        return static_cast<T>(1000 * p + 3 * i + 1);
    }

    template <typename T>
    static void checkAll(Index n, const std::string &mode, const std::string &type)
    {
        const std::string where = mode + ", " + type + ", n = " + std::to_string(n);
        std::vector<T> buffer(static_cast<std::size_t>(n) + 1);

        // bcast from the last rank.
        const int root = m_size - 1;
        for (Index i = 0; i < n; ++i)
        {
            buffer[static_cast<std::size_t>(i)] = (m_rank == root) ? value<T>(root, i) : T(-1);
        }
        MPI::bcast(buffer.data(), n, root, MPI_COMM_WORLD);
        for (Index i = 0; i < n; ++i)
        {
            if (buffer[static_cast<std::size_t>(i)] != value<T>(root, i))
            {
                Checks::check(false, where + ": bcast element " + std::to_string(i));
                break;
            }
        }

        // allreduce (sum, out of place) and allreduceInPlace (max).
        std::vector<T> contribution(static_cast<std::size_t>(n) + 1);
        for (Index i = 0; i < n; ++i)
        {
            contribution[static_cast<std::size_t>(i)] = value<T>(m_rank, i);
        }
        MPI::allreduce(contribution.data(), buffer.data(), n, MPI_SUM, MPI_COMM_WORLD);
        for (Index i = 0; i < n; ++i)
        {
            T expected = 0;
            for (int p = 0; p < m_size; ++p)
            {
                expected += value<T>(p, i);
            }
            if (buffer[static_cast<std::size_t>(i)] != expected)
            {
                Checks::check(false, where + ": allreduce element " + std::to_string(i));
                break;
            }
        }
        std::vector<T> identical(contribution);
        MPI::allreduceInPlace(contribution.data(), n, MPI_MAX, MPI_COMM_WORLD);
        for (Index i = 0; i < n; ++i)
        {
            if (contribution[static_cast<std::size_t>(i)] != value<T>(m_size - 1, i))
            {
                Checks::check(false, where + ": allreduceInPlace element " + std::to_string(i));
                break;
            }
        }

        // allreduceIdentical (sum, in place): the sums of the allreduce above.
        MPI::allreduceIdentical(identical.data(), n, MPI_SUM, MPI_COMM_WORLD);
        for (Index i = 0; i < n; ++i)
        {
            if (identical[static_cast<std::size_t>(i)] != buffer[static_cast<std::size_t>(i)])
            {
                Checks::check(false, where + ": allreduceIdentical element " + std::to_string(i));
                break;
            }
        }

        // isend/irecv around the ring: receive from the left neighbour.
        {
            const int right = (m_rank + 1) % m_size;
            const int left = (m_rank + m_size - 1) % m_size;
            std::vector<T> out(static_cast<std::size_t>(n) + 1), in(static_cast<std::size_t>(n) + 1, T(-1));
            for (Index i = 0; i < n; ++i)
            {
                out[static_cast<std::size_t>(i)] = value<T>(m_rank, i);
            }
            MPI::Requests requests;
            MPI::irecv(in.data(), n, left, 11, MPI_COMM_WORLD, requests);
            MPI::isend(out.data(), n, right, 11, MPI_COMM_WORLD, requests);
            requests.waitAll();
            for (Index i = 0; i < n; ++i)
            {
                if (in[static_cast<std::size_t>(i)] != value<T>(left, i))
                {
                    Checks::check(false, where + ": isend/irecv element " + std::to_string(i));
                    break;
                }
            }
        }

        // Blocking send/recv: pairs (0,1), (2,3), ...; the even rank sends first.
        if (m_size >= 2 && !(m_size % 2 == 1 && m_rank == m_size - 1))
        {
            const int partner = (m_rank % 2 == 0) ? m_rank + 1 : m_rank - 1;
            std::vector<T> out(static_cast<std::size_t>(n) + 1), in(static_cast<std::size_t>(n) + 1, T(-1));
            for (Index i = 0; i < n; ++i)
            {
                out[static_cast<std::size_t>(i)] = value<T>(m_rank, i);
            }
            if (m_rank % 2 == 0)
            {
                MPI::send(out.data(), n, partner, 12, MPI_COMM_WORLD);
                MPI::recv(in.data(), n, partner, 12, MPI_COMM_WORLD);
            }
            else
            {
                MPI::recv(in.data(), n, partner, 12, MPI_COMM_WORLD);
                MPI::send(out.data(), n, partner, 12, MPI_COMM_WORLD);
            }
            for (Index i = 0; i < n; ++i)
            {
                if (in[static_cast<std::size_t>(i)] != value<T>(partner, i))
                {
                    Checks::check(false, where + ": send/recv element " + std::to_string(i));
                    break;
                }
            }
        }

        // allgather.
        {
            std::vector<T> gathered(static_cast<std::size_t>(n * m_size) + 1, T(-1));
            MPI::allgather(contribution.data(), n, gathered.data(), MPI_COMM_WORLD);
            // contribution now holds value<T>(size - 1, i) on every rank (after the max).
            for (int p = 0; p < m_size; ++p)
            {
                for (Index i = 0; i < n; ++i)
                {
                    if (gathered[static_cast<std::size_t>(p * n + i)] != value<T>(m_size - 1, i))
                    {
                        Checks::check(false, where + ": allgather element " + std::to_string(i) + " of rank " +
                                                 std::to_string(p));
                        p = m_size;
                        break;
                    }
                }
            }
            // A second allgather with rank-specific data.
            for (Index i = 0; i < n; ++i)
            {
                contribution[static_cast<std::size_t>(i)] = value<T>(m_rank, i);
            }
            MPI::allgather(contribution.data(), n, gathered.data(), MPI_COMM_WORLD);
            for (int p = 0; p < m_size; ++p)
            {
                for (Index i = 0; i < n; ++i)
                {
                    if (gathered[static_cast<std::size_t>(p * n + i)] != value<T>(p, i))
                    {
                        Checks::check(false, where + ": allgather (rank data) element " + std::to_string(i) +
                                                 " of rank " + std::to_string(p));
                        p = m_size;
                        break;
                    }
                }
            }
        }

        // allgatherv: process p contributes n - p elements (none for p >= n),
        // stored in reverse rank order with a gap of 2 elements after each.
        {
            std::vector<Index> counts(static_cast<std::size_t>(m_size));
            std::vector<Index> displacements(static_cast<std::size_t>(m_size));
            Index offset = 0;
            for (int p = m_size - 1; p >= 0; --p)
            {
                counts[static_cast<std::size_t>(p)] = std::max<Index>(n - p, 0);
                displacements[static_cast<std::size_t>(p)] = offset;
                offset += counts[static_cast<std::size_t>(p)] + 2;
            }
            for (Index i = 0; i < n; ++i)
            {
                contribution[static_cast<std::size_t>(i)] = value<T>(m_rank, i);
            }
            std::vector<T> gathered(static_cast<std::size_t>(offset) + 1, T(-1));
            MPI::allgatherv(contribution.data(), gathered.data(), counts.data(), displacements.data(), MPI_COMM_WORLD);
            bool ok = true;
            for (int p = 0; p < m_size; ++p)
            {
                const Index first = displacements[static_cast<std::size_t>(p)];
                const Index count = counts[static_cast<std::size_t>(p)];
                for (Index i = 0; i < count; ++i)
                {
                    ok = ok && gathered[static_cast<std::size_t>(first + i)] == value<T>(p, i);
                }
                // The gap stays untouched.
                ok = ok && gathered[static_cast<std::size_t>(first + count)] == T(-1) &&
                     gathered[static_cast<std::size_t>(first + count + 1)] == T(-1);
            }
            Checks::check(ok, where + ": allgatherv");
        }

        // alltoallv: process p sends max(n - |p - q|, 0) elements to process
        // q (value<T>(p, q * 1000 + i)); both sides store their parts in
        // reverse rank order with a gap of 1 (send) or 2 (receive) elements.
        {
            const auto count = [n](int p, int q) { return std::max<Index>(n - (p > q ? p - q : q - p), 0); };
            const auto size = static_cast<std::size_t>(m_size);
            std::vector<Index> sendCounts(size), sendDisplacements(size), recvCounts(size), recvDisplacements(size);
            Index sendOffset = 0, recvOffset = 0;
            for (int q = m_size - 1; q >= 0; --q)
            {
                const auto k = static_cast<std::size_t>(q);
                sendCounts[k] = count(m_rank, q);
                sendDisplacements[k] = sendOffset;
                sendOffset += sendCounts[k] + 1;
                recvCounts[k] = count(q, m_rank);
                recvDisplacements[k] = recvOffset;
                recvOffset += recvCounts[k] + 2;
            }
            std::vector<T> outgoing(static_cast<std::size_t>(sendOffset) + 1, T(-2));
            for (int q = 0; q < m_size; ++q)
            {
                const auto k = static_cast<std::size_t>(q);
                for (Index i = 0; i < sendCounts[k]; ++i)
                {
                    outgoing[static_cast<std::size_t>(sendDisplacements[k] + i)] = value<T>(m_rank, q * 1000 + i);
                }
            }
            std::vector<T> incoming(static_cast<std::size_t>(recvOffset) + 1, T(-1));
            MPI::alltoallv(outgoing.data(), sendCounts.data(), sendDisplacements.data(), incoming.data(),
                           recvCounts.data(), recvDisplacements.data(), MPI_COMM_WORLD);
            bool ok = true;
            for (int q = 0; q < m_size; ++q)
            {
                const auto k = static_cast<std::size_t>(q);
                const Index first = recvDisplacements[k];
                for (Index i = 0; i < recvCounts[k]; ++i)
                {
                    ok = ok && incoming[static_cast<std::size_t>(first + i)] == value<T>(q, m_rank * 1000 + i);
                }
                // The gap stays untouched.
                ok = ok && incoming[static_cast<std::size_t>(first + recvCounts[k])] == T(-1) &&
                     incoming[static_cast<std::size_t>(first + recvCounts[k] + 1)] == T(-1);
            }
            Checks::check(ok, where + ": alltoallv");
        }
    }

    static void runMode(const std::string &mode)
    {
        for (const Index n : {0, 1, 7, 8, 100})
        {
            checkAll<double>(n, mode, "double");
            checkAll<Index>(n, mode, "Index");
        }
    }

    /// Value of byte i in the large test.
    static std::uint8_t byteValue(Index i, int p) { return static_cast<std::uint8_t>((i * 31 + 7 * p) % 251); }

    static bool sampleMatches(const std::vector<std::uint8_t> &data, int p, std::uint8_t (*f)(Index, int))
    {
        const Index n = static_cast<Index>(data.size());
        for (Index i : {Index{0}, Index{1}, (Index{1} << 31) - 1, Index{1} << 31, n - 2, n - 1})
        {
            if (data[static_cast<std::size_t>(i)] != f(i, p))
            {
                return false;
            }
        }
        for (Index i = 0; i < n; i += 9973)
        {
            if (data[static_cast<std::size_t>(i)] != f(i, p))
            {
                return false;
            }
        }
        return true;
    }

    static void runLarge()
    {
        const Index n = (Index{1} << 31) + 5;
        std::vector<std::uint8_t> data(static_cast<std::size_t>(n));
        const auto fill = [&](int p)
        {
            for (Index i = 0; i < n; ++i)
            {
                data[static_cast<std::size_t>(i)] = byteValue(i, p);
            }
        };

        // bcast from rank 0.
        if (m_rank == 0)
        {
            fill(0);
        }
        else
        {
            std::memset(data.data(), 0, data.size());
        }
        MPI::bcast(data.data(), n, 0, MPI_COMM_WORLD);
        Checks::check(sampleMatches(data, 0, byteValue), "large bcast");

        // allreduceInPlace (max): every rank contributes rank 0's values or zeros.
        if (m_rank != 0)
        {
            std::memset(data.data(), 0, data.size());
        }
        else
        {
            fill(0);
        }
        MPI::allreduceInPlace(data.data(), n, MPI_MAX, MPI_COMM_WORLD);
        Checks::check(sampleMatches(data, 0, byteValue), "large allreduceInPlace");

        // send/recv and isend/irecv between ranks 0 and 1.
        if (m_size >= 2 && m_rank <= 1)
        {
            if (m_rank == 0)
            {
                fill(5);
                MPI::send(data.data(), n, 1, 21, MPI_COMM_WORLD);
                MPI::Requests requests;
                MPI::isend(data.data(), n, 1, 22, MPI_COMM_WORLD, requests);
                requests.waitAll();
            }
            else
            {
                std::memset(data.data(), 0, data.size());
                MPI::recv(data.data(), n, 0, 21, MPI_COMM_WORLD);
                Checks::check(sampleMatches(data, 5, byteValue), "large send/recv");
                std::memset(data.data(), 0, data.size());
                MPI::Requests requests;
                MPI::irecv(data.data(), n, 0, 22, MPI_COMM_WORLD, requests);
                requests.waitAll();
                Checks::check(sampleMatches(data, 5, byteValue), "large isend/irecv");
            }
        }
    }

public:
    MPIWrappersTest() = delete;

    /// Runs the checks in all modes (or, with --large, the large messages); returns the exit code.
    static int run(int argc, char **argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
        MPI_Comm_rank(MPI_COMM_WORLD, &m_rank);
        MPI_Comm_size(MPI_COMM_WORLD, &m_size);

        std::string summary;
        if (argc > 1 && std::strcmp(argv[1], "--large") == 0)
        {
            runLarge();
            summary = std::string("large messages (2^31 + 5 bytes, ") +
                      (largeCountAvailable() ? "MPI-4 large-count functions" : "chunks") + ")";
        }
        else
        {
            runMode("default");
            if (largeCountAvailable())
            {
                setLimits(7, true);
                runMode("large-count functions");
            }
            setLimits(7, false);
            runMode("chunks of 7");
            resetLimits();
            summary = std::string("MPI wrappers, modes default, ") +
                      (largeCountAvailable() ? "large-count functions, " : "") + "chunks of 7";
        }

        const int result = Checks::summarise(summary);
        MPI_Finalize();
        return result;
    }
};

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::MPIWrappersTest::run(argc, argv);
}
