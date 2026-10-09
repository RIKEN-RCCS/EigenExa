/**
 * @file Log.cpp
 * @brief Logging and fatal-error handling (see EigenExa/Log.hpp).
 */
#include "EigenExa/Log.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <string>

namespace EigenExa {

namespace {

/// "YYYY-MM-DD hh:mm:ss.mmm" in local time.
std::string timestamp()
{
    using namespace std::chrono;
    const auto now = system_clock::now();
    const std::time_t seconds = system_clock::to_time_t(now);
    const auto millis = duration_cast<milliseconds>(now.time_since_epoch()).count() % 1000;

    std::tm local{};
    localtime_r(&seconds, &local);
    char buffer[32];
    const std::size_t length = std::strftime(buffer, sizeof(buffer), "%Y-%m-%d %H:%M:%S", &local);
    char result[48];
    std::snprintf(result, sizeof(result), "%.*s.%03d", static_cast<int>(length), buffer,
                  static_cast<int>(millis));
    return result;
}

/// Writes one complete line to stderr.
void writeLine(std::string_view level, std::string_view message, MPI_Comm comm, int rank,
               std::string_view suffix = {})
{
    int size = 0;
    MPI_Comm_size(comm, &size);
    std::string line = timestamp();
    line += " [EigenExa rank ";
    line += std::to_string(rank);
    line += '/';
    line += std::to_string(size);
    line += "] ";
    line += level;
    line += ": ";
    line += message;
    line += suffix;
    line += '\n';
    std::fwrite(line.data(), 1, line.size(), stderr);
    std::fflush(stderr);
}

int rankIn(MPI_Comm comm)
{
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    return rank;
}

}  // namespace

void Log::info(std::string_view message, MPI_Comm comm)
{
    const int rank = rankIn(comm);
    if (rank == 0) {
        writeLine("INFO", message, comm, rank);
    }
}

void Log::warning(std::string_view message, MPI_Comm comm)
{
    writeLine("WARNING", message, comm, rankIn(comm));
}

void Log::fail(std::string_view message, MPI_Comm comm, int code)
{
    writeLine("FAIL", message, comm, rankIn(comm), " (code " + std::to_string(code) + ")");
    MPI_Abort(comm, code);
    std::abort();  // MPI_Abort should not return
}

}  // namespace EigenExa
