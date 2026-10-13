/**
 * @file Checks.hpp
 * @brief Pass/fail bookkeeping of the test programs.
 *
 * Every test program records its checks here and ends with summarise(),
 * which gives its exit code: 0 if every check passed on every process, 1
 * otherwise (doc/C++PORT.md, D10). Works with and without MPI: when MPI is
 * initialised (and not yet finalised), failure lines carry the rank in
 * MPI_COMM_WORLD and the failures are summed over it.
 */
#pragma once

#include "EigenExa/Types.hpp"

#include <mpi.h>

#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// Pass/fail bookkeeping of a test program, one per process (static members only).
class Checks
{
private:
    /// Failed checks on this process.
    static int m_failures;

    /// Failure lines printed on this process.
    static int m_shown;

    /// At most this many failure lines are printed per process (all are counted).
    static constexpr int kMaxShown = 30;

    /// Whether MPI can be used now (initialised and not finalised).
    static bool mpiActive();

public:
    Checks() = delete;

    /**
     * @brief Records one check: counts a failure if @p condition is false and
     *        prints "rank r: FAILED: <what>" (without "rank r: " outside MPI)
     *        to stdout, for the first kMaxShown failures.
     */
    static void check(bool condition, const std::string& what);

    /// Number of failed checks on this process so far.
    static int failures() { return m_failures; }

    /// Whether @p condition holds on every process of @p comm. Collective.
    static bool everywhere(bool condition, MPI_Comm comm = MPI_COMM_WORLD);

    /// Whether two doubles are bit for bit equal (unlike ==: -0 differs from 0, a NaN equals itself).
    static bool sameBits(double x, double y);

    /// Whether the @p count doubles at @p x and @p y are bit for bit equal.
    static bool sameBits(const double* x, const double* y, Index count);

    /// Whether two vectors have the same length and are bit for bit equal.
    static bool sameBits(const std::vector<double>& x, const std::vector<double>& y);

    /**
     * @brief Whether the @p count doubles at @p x and @p y are bit for bit
     *        equal, except that any two NaNs count as equal: IEEE 754 leaves
     *        the sign and the payload of a computed NaN open, and compilers
     *        differ in them (e.g. -(a b) against (-a) b).
     */
    static bool sameValues(const double* x, const double* y, Index count);

    /// sameValues for two vectors of the same length.
    static bool sameValues(const std::vector<double>& x, const std::vector<double>& y);

    /**
     * @brief Ends the checks: sums the failures over MPI_COMM_WORLD (collective,
     *        when MPI is active), prints "<summary>: all checks passed" or
     *        "<summary>: FAILED (k failed checks)" on rank 0, and returns the
     *        exit code of the test program (0 or 1). Call before MPI_Finalize.
     */
    static int summarise(const std::string& summary);
};

}  // namespace EigenExa::Testing
