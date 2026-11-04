/**
 * @file test_digest.cpp
 * @brief Tests of the result digests (tests/support/Digest.hpp; step 6.2).
 *
 *  - ofBytes: FNV-1a 64 of "", "a" and "foobar" equal the published values;
 *  - ofDoubles: the digest of the doubles' bytes;
 *  - ofLocalMatrix: column after column, the padding below the rows not
 *    looked at; one changed bit of an entry changes it;
 *  - overProcesses: the same value on every process, and a change on any
 *    one process changes it.
 * Returns 0 on every rank if all checks pass.
 */
#include "Checks.hpp"
#include "Digest.hpp"

#include <mpi.h>

#include <cstring>
#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// The tests of Digest (static members only).
class DigestTest
{
private:
    /// The digest of a string's bytes.
    static std::uint64_t ofString(const char *text)
    {
        return Digest::ofBytes(reinterpret_cast<const unsigned char *>(text), std::strlen(text));
    }

    /// FNV-1a 64 against its published test values, and the doubles' bytes.
    static void checkBytes()
    {
        Checks::check(ofString("") == 0xcbf29ce484222325ULL && Digest::empty() == 0xcbf29ce484222325ULL,
                      "FNV-1a of \"\"");
        Checks::check(ofString("a") == 0xaf63dc4c8601ec8cULL, "FNV-1a of \"a\"");
        Checks::check(ofString("foobar") == 0x85944171f73967e8ULL, "FNV-1a of \"foobar\"");

        const double values[3] = {1.5, -0.0, 3.0e-300};
        unsigned char bytes[sizeof(values)];
        std::memcpy(bytes, values, sizeof(values));
        Checks::check(Digest::ofDoubles(values, 3) == Digest::ofBytes(bytes, sizeof(bytes)), "ofDoubles");
        // A digest built in parts equals the digest of the whole.
        Checks::check(Digest::ofDoubles(values + 1, 2, Digest::ofDoubles(values, 1)) == Digest::ofDoubles(values, 3),
                      "ofDoubles in parts");
    }

    /// The local matrix: columns in order, padding ignored, every bit counts.
    static void checkMatrix()
    {
        const Index rows = 3, cols = 4, ld = 5;
        std::vector<double> a(static_cast<std::size_t>(ld * cols));
        for (std::size_t k = 0; k < a.size(); ++k)
        {
            a[k] = 0.25 * static_cast<double>(k) - 1.0;
        }
        std::uint64_t columns = Digest::empty();
        for (Index j = 0; j < cols; ++j)
        {
            columns = Digest::ofDoubles(a.data() + j * ld, rows, columns);
        }
        const std::uint64_t digest = Digest::ofLocalMatrix(a.data(), rows, cols, ld);
        Checks::check(digest == columns, "ofLocalMatrix: column after column");

        std::vector<double> padded = a;
        padded[static_cast<std::size_t>(rows + 2 * ld)] = 99.0;  // below the rows of column 2
        Checks::check(Digest::ofLocalMatrix(padded.data(), rows, cols, ld) == digest, "ofLocalMatrix: padding");

        std::vector<double> changed = a;
        std::uint64_t bits = 0;
        std::memcpy(&bits, &changed[static_cast<std::size_t>(1 + 3 * ld)], sizeof(bits));
        bits ^= 1;  // the last bit of the mantissa
        std::memcpy(&changed[static_cast<std::size_t>(1 + 3 * ld)], &bits, sizeof(bits));
        Checks::check(Digest::ofLocalMatrix(changed.data(), rows, cols, ld) != digest, "ofLocalMatrix: one bit");
    }

    /// The combination over the processes.
    static void checkProcesses(int rank, int size)
    {
        const std::uint64_t local = Digest::ofDoubles(nullptr, 0, 1000 + static_cast<std::uint64_t>(rank));
        const std::uint64_t combined = Digest::overProcesses(local, MPI_COMM_WORLD);
        std::uint64_t root = combined;
        MPI_Bcast(&root, 1, MPI_UINT64_T, 0, MPI_COMM_WORLD);
        Checks::check(Checks::everywhere(combined == root), "overProcesses: the same on every process");

        for (int changedRank = 0; changedRank < size; ++changedRank)
        {
            const std::uint64_t other = Digest::overProcesses(rank == changedRank ? local + 1 : local, MPI_COMM_WORLD);
            Checks::check(other != combined,
                          "overProcesses: a change on rank " + std::to_string(changedRank) + " is seen");
        }
    }

public:
    DigestTest() = delete;

    /// Runs all checks; returns the exit code.
    static int run(int argc, char **argv)
    {
        MPI_Init(&argc, &argv);
        int rank = 0, size = 1;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        MPI_Comm_size(MPI_COMM_WORLD, &size);
        checkBytes();
        checkMatrix();
        checkProcesses(rank, size);
        const int result = Checks::summarise("Digest on " + std::to_string(size) + " processes");
        MPI_Finalize();
        return result;
    }
};

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::DigestTest::run(argc, argv);
}
