/**
 * @file Log.hpp
 * @brief All output and all fatal errors of EigenExa::PentaSolver (doc/C++PORT.md, D13).
 *
 * Internal: not installed (phase 9, P9b). The library prints only with
 * PentaSolver::Options::logTimings, apart from a fatal error's message
 * before MPI_Abort; a program that needs another output or error handling
 * replaces this class.
 *
 * Solver code never prints, never calls MPI_Abort and never exits by itself;
 * it goes through this class, so that the format and the error-handling
 * strategy can change in one place. The class is deliberately simple: a
 * different strategy is a change of this code, not a configuration.
 *
 * Every line has the form
 * @code
 *   2026-10-08 10:56:12.345 [EigenExa rank 3/256] FAIL: message (code 2)
 * @endcode
 * (local time with milliseconds; rank and size within the given communicator)
 * and is written to stderr in a single write, so lines of different
 * processes do not interleave within a line.
 */
#pragma once

#include <mpi.h>

#include <string>
#include <string_view>

namespace EigenExa
{

/// Logging and fatal-error handling (stateless: static members only).
class Log
{
private:
    /// "YYYY-MM-DD hh:mm:ss.mmm" in local time.
    static std::string timestamp();

    /// Rank of the calling process in @p comm.
    static int rankIn(MPI_Comm comm);

    /// Writes one complete line (format above) to stderr, in a single write.
    static void writeLine(std::string_view level, std::string_view message, MPI_Comm comm, int rank,
                          std::string_view suffix = {});

public:
    Log() = delete;

    /**
     * @brief Informational message (e.g. stage timings).
     *
     * Printed only by rank 0 of @p comm; other ranks ignore the call. Not
     * collective: no communication.
     */
    static void info(std::string_view message, MPI_Comm comm);

    /// @brief Non-fatal problem, printed by the calling rank.
    static void warning(std::string_view message, MPI_Comm comm);

    /**
     * @brief Fatal error: prints the message on the calling rank, then calls
     *        MPI_Abort(comm, code), which terminates all processes of the job.
     *
     * Never returns (should MPI_Abort return, std::abort() is called).
     */
    [[noreturn]] static void fail(std::string_view message, MPI_Comm comm, int code);
};

}  // namespace EigenExa
