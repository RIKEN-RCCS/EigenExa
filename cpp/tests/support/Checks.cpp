/**
 * @file Checks.cpp
 * @brief Pass/fail bookkeeping of the test programs (see Checks.hpp).
 */
#include "Checks.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>

namespace EigenExa::Testing
{

int Checks::m_failures = 0;
int Checks::m_shown = 0;

bool Checks::mpiActive()
{
    int initialised = 0;
    int finalised = 0;
    MPI_Initialized(&initialised);
    MPI_Finalized(&finalised);
    return initialised != 0 && finalised == 0;
}

void Checks::check(bool condition, const std::string& what)
{
    if (condition)
    {
        return;
    }
    ++m_failures;
    if (m_shown < kMaxShown)
    {
        ++m_shown;
        if (mpiActive())
        {
            int rank = 0;
            MPI_Comm_rank(MPI_COMM_WORLD, &rank);
            std::printf("rank %d: FAILED: %s\n", rank, what.c_str());
        }
        else
        {
            std::printf("FAILED: %s\n", what.c_str());
        }
        std::fflush(stdout);
    }
}

bool Checks::everywhere(bool condition, MPI_Comm comm)
{
    int value = condition ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &value, 1, MPI_INT, MPI_MIN, comm);
    return value == 1;
}

bool Checks::sameBits(double x, double y)
{
    return std::memcmp(&x, &y, sizeof(double)) == 0;
}

bool Checks::sameBits(const double* x, const double* y, Index count)
{
    return count <= 0 || std::memcmp(x, y, static_cast<std::size_t>(count) * sizeof(double)) == 0;
}

bool Checks::sameBits(const std::vector<double>& x, const std::vector<double>& y)
{
    return x.size() == y.size() && sameBits(x.data(), y.data(), static_cast<Index>(x.size()));
}

bool Checks::sameValues(const double* x, const double* y, Index count)
{
    for (Index k = 0; k < count; ++k)
    {
        if (!sameBits(x[k], y[k]) && !(std::isnan(x[k]) && std::isnan(y[k])))
        {
            return false;
        }
    }
    return true;
}

bool Checks::sameValues(const std::vector<double>& x, const std::vector<double>& y)
{
    return x.size() == y.size() && sameValues(x.data(), y.data(), static_cast<Index>(x.size()));
}

int Checks::summarise(const std::string& summary)
{
    int total = m_failures;
    int rank = 0;
    if (mpiActive())
    {
        MPI_Allreduce(&m_failures, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    }
    if (rank == 0)
    {
        if (total == 0)
        {
            std::printf("%s: all checks passed\n", summary.c_str());
        }
        else
        {
            std::printf("%s: FAILED (%d failed check%s)\n", summary.c_str(), total, total == 1 ? "" : "s");
        }
        std::fflush(stdout);
    }
    return total == 0 ? 0 : 1;
}

}  // namespace EigenExa::Testing
