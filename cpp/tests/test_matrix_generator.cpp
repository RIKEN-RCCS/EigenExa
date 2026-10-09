/**
 * @file test_matrix_generator.cpp
 * @brief Tests of the deterministic test-matrix generator (support/TestMatrix.hpp).
 *
 * Without arguments, checks:
 *  - SplitMix64 against its published reference outputs;
 *  - a few elements against fixed values (guards against accidental changes
 *    of the definition, which would invalidate stored reference results);
 *  - symmetry and the value range [-1, 1);
 *  - TestMatrix::fillLocal: for several matrix sizes and process grids, the
 *    local parts of all grid positions together reproduce the full matrix
 *    exactly, and padding rows are left untouched.
 * Returns 0 if all checks pass.
 *
 * With `--dump <n> <seed> <file>`, writes the full n x n matrix to <file> as
 * raw little-endian doubles in column-major order. Used by
 * tests/python/eigenexa_test_matrix.py for the bit-for-bit comparison with
 * the Python twin.
 *
 * With `--eigenvalues <n> <seed> <file>`, writes the n eigenvalues of the
 * matrix (ascending, from LAPACK DSYEVD) to <file> as raw little-endian
 * doubles. Used by the self-test of tests/python/eigenexa_check.py.
 */
#include "Lapack.hpp"
#include "TestMatrix.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

using EigenExa::Index;
using EigenExa::Lapack;
using EigenExa::dsyevd_;
using namespace EigenExa::Testing;

namespace
{

int failures = 0;

void check(bool condition, const std::string& what)
{
    if (!condition)
    {
        std::fprintf(stderr, "FAILED: %s\n", what.c_str());
        ++failures;
    }
}

void checkSplitMix64()
{
    // First two outputs of the SplitMix64 generator with state 0.
    check(TestMatrix::splitMix64(0) == 0xE220A8397B1DCDAFULL, "splitMix64(0)");
    check(TestMatrix::splitMix64(0x9E3779B97F4A7C15ULL) == 0x6E789E6AA1B965F4ULL, "splitMix64(gamma)");
}

void checkFixedValues()
{
    struct Case
    {
        std::uint64_t seed;
        Index i, j;
        double value;
    };
    const Case cases[] = {
        {42, 0, 0, -0x1.cef40fb27df88p-3},
        {42, 0, 1, 0x1.b417712e71208p-2},
        {42, 5, 3, 0x1.55cdc782ca328p-2},
        {0, 0, 0, -0x1.71f6290f1c0d2p-1},
        {2026, 123, 456, -0x1.61ad3ab533440p-5},
    };
    for (const Case& c : cases)
    {
        check(TestMatrix::element(c.seed, c.i, c.j) == c.value,
              "fixed value seed " + std::to_string(c.seed) + " (" + std::to_string(c.i) + ", " +
                  std::to_string(c.j) + ")");
    }
}

void checkSymmetryAndRange()
{
    const Index n = 200;
    for (Index j = 0; j < n; ++j)
    {
        for (Index i = 0; i < n; ++i)
        {
            const double a = TestMatrix::element(7, i, j);
            if (a != TestMatrix::element(7, j, i) || !(a >= -1.0 && a < 1.0))
            {
                check(false, "symmetry/range at (" + std::to_string(i) + ", " + std::to_string(j) + ")");
                return;
            }
        }
    }
}

void checkLocalFill()
{
    const std::uint64_t seed = 3;
    const Index sizes[] = {1, 2, 7, 10, 33};
    const Index grids[][2] = {{1, 1}, {1, 3}, {2, 2}, {2, 3}, {3, 2}, {4, 4}};
    const double sentinel = std::numeric_limits<double>::quiet_NaN();

    for (const Index n : sizes)
    {
        for (const auto& grid : grids)
        {
            const Index gridRows = grid[0];
            const Index gridCols = grid[1];
            const std::string where = "n = " + std::to_string(n) + ", grid " +
                                      std::to_string(gridRows) + " x " + std::to_string(gridCols);

            std::vector<int> seen(static_cast<std::size_t>(n * n), 0);
            for (Index r = 0; r < gridRows; ++r)
            {
                for (Index c = 0; c < gridCols; ++c)
                {
                    const Index localRows = TestMatrix::cyclicLocalCount(n, gridRows, r);
                    const Index localCols = TestMatrix::cyclicLocalCount(n, gridCols, c);
                    const Index ld = localRows + 3;  // with padding
                    std::vector<double> local(static_cast<std::size_t>(ld * std::max<Index>(localCols, 1)),
                                              sentinel);
                    TestMatrix::fillLocal(n, seed, gridRows, gridCols, r, c, local.data(), ld);

                    for (Index lj = 0; lj < localCols; ++lj)
                    {
                        for (Index li = 0; li < ld; ++li)
                        {
                            const double v = local[static_cast<std::size_t>(li + lj * ld)];
                            if (li >= localRows)
                            {
                                if (!std::isnan(v))
                                {
                                    check(false, where + ": padding overwritten");
                                }
                                continue;
                            }
                            const Index i = li * gridRows + r;
                            const Index j = lj * gridCols + c;
                            if (v != TestMatrix::element(seed, i, j))
                            {
                                check(false, where + ": wrong value at (" + std::to_string(i) + ", " +
                                                 std::to_string(j) + ")");
                            }
                            ++seen[static_cast<std::size_t>(i + j * n)];
                        }
                    }
                }
            }
            for (const int count : seen)
            {
                if (count != 1)
                {
                    check(false, where + ": an element is owned by " + std::to_string(count) + " processes");
                    break;
                }
            }
        }
    }
}

int dump(Index n, std::uint64_t seed, const char* path)
{
    std::FILE* file = std::fopen(path, "wb");
    if (file == nullptr)
    {
        std::fprintf(stderr, "cannot open %s\n", path);
        return 1;
    }
    std::vector<double> column(static_cast<std::size_t>(n));
    for (Index j = 0; j < n; ++j)
    {
        for (Index i = 0; i < n; ++i)
        {
            column[static_cast<std::size_t>(i)] = TestMatrix::element(seed, i, j);
        }
        // Raw doubles in native byte order: little-endian on all supported platforms.
        std::fwrite(column.data(), sizeof(double), column.size(), file);
    }
    return std::fclose(file) == 0 ? 0 : 1;
}

int writeEigenvalues(Index n, std::uint64_t seed, const char* path)
{
    std::vector<double> a(static_cast<std::size_t>(n * n));
    for (Index j = 0; j < n; ++j)
    {
        for (Index i = 0; i < n; ++i)
        {
            a[static_cast<std::size_t>(i + j * n)] = TestMatrix::element(seed, i, j);
        }
    }
    const Lapack::Int nn = n;
    std::vector<double> w(static_cast<std::size_t>(n));
    Lapack::Int lwork = -1, liwork = -1, info = 0, iworkQuery = 0;
    double workQuery = 0.0;
    dsyevd_("N", "L", &nn, a.data(), &nn, w.data(), &workQuery, &lwork, &iworkQuery, &liwork,
            &info, 1, 1);
    lwork = static_cast<Lapack::Int>(workQuery);
    liwork = iworkQuery;
    std::vector<double> work(static_cast<std::size_t>(lwork));
    std::vector<Lapack::Int> iwork(static_cast<std::size_t>(liwork));
    dsyevd_("N", "L", &nn, a.data(), &nn, w.data(), work.data(), &lwork, iwork.data(), &liwork,
            &info, 1, 1);
    if (info != 0)
    {
        std::fprintf(stderr, "dsyevd failed with info = %lld\n", static_cast<long long>(info));
        return 1;
    }
    std::FILE* file = std::fopen(path, "wb");
    if (file == nullptr)
    {
        std::fprintf(stderr, "cannot open %s\n", path);
        return 1;
    }
    std::fwrite(w.data(), sizeof(double), w.size(), file);
    return std::fclose(file) == 0 ? 0 : 1;
}

}  // namespace

int main(int argc, char** argv)
{
    if (argc == 5 && std::strcmp(argv[1], "--dump") == 0)
    {
        return dump(std::strtoll(argv[2], nullptr, 10), std::strtoull(argv[3], nullptr, 10), argv[4]);
    }
    if (argc == 5 && std::strcmp(argv[1], "--eigenvalues") == 0)
    {
        return writeEigenvalues(std::strtoll(argv[2], nullptr, 10),
                                std::strtoull(argv[3], nullptr, 10), argv[4]);
    }
    if (argc != 1)
    {
        std::fprintf(stderr, "usage: %s [--dump <n> <seed> <file> | --eigenvalues <n> <seed> <file>]\n",
                     argv[0]);
        return 2;
    }

    checkSplitMix64();
    checkFixedValues();
    checkSymmetryAndRange();
    checkLocalFill();

    if (failures == 0)
    {
        std::printf("test matrix generator: all checks passed\n");
    }
    return failures == 0 ? 0 : 1;
}
