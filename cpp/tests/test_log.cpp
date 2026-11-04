/**
 * @file test_log.cpp
 * @brief Tests of EigenExa::Log and of the checked conversion Lapack::toInt.
 *
 * Without arguments, each rank redirects its stderr into a temporary file and
 * checks the lines written by Log::info and Log::warning:
 *  - Log::info prints only on rank 0 of the communicator, Log::warning on
 *    the calling rank;
 *  - the line format "YYYY-MM-DD hh:mm:ss.mmm [EigenExa rank r/p] LEVEL: message",
 *    with rank and size taken from the given communicator (also a split one);
 *  - Lapack::toInt passes values at the limits of the 32-bit range unchanged.
 * Returns 0 on every rank if all checks pass.
 *
 * Log::fail always ends the job with MPI_Abort, so it is tested by separate
 * runs that are expected to abort (see tests/CMakeLists.txt, which checks the
 * printed FAIL line):
 *   --fail      rank 0 calls Log::fail("deliberate failure", MPI_COMM_WORLD, 7);
 *   --overflow  rank 0 calls Lapack::toInt(2^40): fails in LP64 builds, prints
 *               the converted value in ILP64 builds.
 * That Log::fail never returns is guaranteed by its implementation (MPI_Abort,
 * then std::abort); it cannot be tested, as returning from a [[noreturn]]
 * function is undefined behaviour.
 */
#include "Checks.hpp"
#include "EigenExa/Log.hpp"
#include "Lapack.hpp"

#include <mpi.h>
#include <unistd.h>

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <regex>
#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// The tests of Log and Lapack::toInt (static members only).
class LogTest
{
private:
    /// Runs `body` with this process's stderr redirected; returns what was written.
    template <typename Body>
    static std::string captureStderr(Body body)
    {
        std::fflush(stderr);
        std::FILE *capture = std::tmpfile();
        const int saved = dup(fileno(stderr));
        dup2(fileno(capture), fileno(stderr));

        body();

        std::fflush(stderr);
        dup2(saved, fileno(stderr));
        close(saved);
        std::string text;
        std::rewind(capture);
        char buffer[4096];
        std::size_t length = 0;
        while ((length = std::fread(buffer, 1, sizeof(buffer), capture)) > 0)
        {
            text.append(buffer, length);
        }
        std::fclose(capture);
        return text;
    }

    static std::vector<std::string> lines(const std::string &text)
    {
        std::vector<std::string> result;
        std::size_t start = 0;
        while (start < text.size())
        {
            const std::size_t end = text.find('\n', start);
            result.push_back(text.substr(start, end - start));
            start = (end == std::string::npos) ? text.size() : end + 1;
        }
        return result;
    }

    static bool matchesLine(const std::string &line, int rank, int size, const std::string &levelAndMessage)
    {
        const std::regex pattern(R"(^\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}\.\d{3} \[EigenExa rank )" +
                                 std::to_string(rank) + "/" + std::to_string(size) + R"(\] )" + levelAndMessage + "$");
        return std::regex_match(line, pattern);
    }

    static void checkLogOn(MPI_Comm comm, const std::string &name)
    {
        int rank = 0, size = 0;
        MPI_Comm_rank(comm, &rank);
        MPI_Comm_size(comm, &size);

        const std::string output = captureStderr(
            [&]
            {
                Log::info("info message", comm);
                Log::warning("warning message", comm);
            });

        const std::vector<std::string> got = lines(output);
        std::vector<std::string> expected;
        if (rank == 0)
        {
            expected.push_back("INFO: info message");
        }
        expected.push_back("WARNING: warning message");

        Checks::check(got.size() == expected.size(), name + ": expected " + std::to_string(expected.size()) +
                                                         " lines, got " + std::to_string(got.size()) + ":\n" + output);
        for (std::size_t i = 0; i < std::min(got.size(), expected.size()); ++i)
        {
            Checks::check(matchesLine(got[i], rank, size, expected[i]), name + ": unexpected line: " + got[i]);
        }
    }

    static void checkLapackToInt()
    {
        const Index inRange[] = {0, 1, -1, 2147483647, -2147483647 - 1};
        for (const Index v : inRange)
        {
            Checks::check(static_cast<Index>(Lapack::toInt(v, "value", MPI_COMM_WORLD)) == v,
                          "Lapack::toInt(" + std::to_string(v) + ")");
        }
    }

public:
    LogTest() = delete;

    /**
     * Runs the test (or, with --fail / --overflow, the mode expected to end
     * the job); returns the exit code.
     */
    static int run(int argc, char **argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
        int rank = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);

        if (argc == 2 && (std::strcmp(argv[1], "--fail") == 0 || std::strcmp(argv[1], "--overflow") == 0))
        {
            if (rank == 0)
            {
                if (std::strcmp(argv[1], "--fail") == 0)
                {
                    Log::fail("deliberate failure", MPI_COMM_WORLD, 7);
                }
                else
                {
                    const Lapack::Int converted = Lapack::toInt(Index{1} << 40, "n", MPI_COMM_WORLD);
                    std::printf("Lapack::toInt(2^40) = %lld\n", static_cast<long long>(converted));
                }
            }
            MPI_Barrier(MPI_COMM_WORLD);
            MPI_Finalize();
            return 0;
        }

        checkLogOn(MPI_COMM_WORLD, "MPI_COMM_WORLD");

        // Split communicator: ranks and sizes in the log lines refer to it.
        MPI_Comm half = MPI_COMM_NULL;
        MPI_Comm_split(MPI_COMM_WORLD, rank % 2, rank, &half);
        checkLogOn(half, "split communicator");
        MPI_Comm_free(&half);

        checkLapackToInt();

        const int result = Checks::summarise("Log and Lapack::toInt");
        MPI_Finalize();
        return result;
    }
};

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::LogTest::run(argc, argv);
}
