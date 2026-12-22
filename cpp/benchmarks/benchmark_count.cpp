/**
 * @file benchmark_count.cpp
 * @brief The eigenvalue count of route P one shift at a time
 *        (PentadiagonalKernels::count) against W shifts at a time
 *        (countBatch, step S12b; optimisation.md, L4): time per row and
 *        shift, and whether the counts agree.
 *
 * Usage (one process, no mpiexec needed):
 *   benchmark_count [--n N] [--shifts S] [--repeat R]
 *
 *   --n       rows of T; default 4000 (T and the factors' rows stay in the
 *             cache: the count is bound by its arithmetic)
 *   --shifts  shifts per measurement; default 512 (a multiple of 8)
 *   --repeat  measurements of each kernel, the fastest is reported;
 *             default 5
 *
 * T has the entries of TestMatrix::element (portable), d, e, f in [-1, 1);
 * the shifts are spread over [-3, 3), where T's eigenvalues lie. The kernels
 * take turns measurement by measurement, so that drift affects all of them
 * alike.
 *
 * Output: one line per kernel, then
 *   RESULT n=4000 shifts=512 plain_ns=13.0 batch2_ns=... batch4_ns=... batch8_ns=... differ=0
 * (ns per row and shift). Exits with 1 if a batched count differs from the
 * plain one.
 */
#include "PentadiagonalKernels.hpp"
#include "TestMatrix.hpp"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iterator>
#include <limits>
#include <string>
#include <vector>

namespace EigenExa::Benchmarks
{

using Testing::TestMatrix;

/// The benchmark (static members only).
class CountBenchmark
{
private:
    static constexpr Index kDefaultRows = 4000;
    static constexpr Index kDefaultShifts = 512;
    static constexpr int kDefaultRepeat = 5;
    static constexpr std::uint64_t kSeed = 5;
    /// The shifts lie in [-kShiftRange, kShiftRange).
    static constexpr double kShiftRange = 3.0;
    static constexpr double kPivmin = 1e-300;

    /// The kernels: 1 is count(), the others countBatch<double, W>.
    static constexpr int kWidths[] = {1, 2, 4, 8};

    /// below[s] for all shifts, W at a time (shifts.size() a multiple of W).
    template <int W>
    static void countAll(const PentadiagonalBand &band, const std::vector<double> &shifts, std::vector<Index> &below)
    {
        for (std::size_t s = 0; s < shifts.size(); s += W)
        {
            PentadiagonalKernels::countBatch<double, W>(band, &shifts[s], kPivmin, &below[s]);
        }
    }

    /// The time in ns per row and shift of one measurement of the kernel of width @p width.
    static double measure(int width, const PentadiagonalBand &band, const std::vector<double> &shifts,
                          std::vector<Index> &below)
    {
        const auto start = std::chrono::steady_clock::now();
        switch (width)
        {
        case 1:
            for (std::size_t s = 0; s < shifts.size(); ++s)
            {
                below[s] = PentadiagonalKernels::count<double>(band, shifts[s], kPivmin);
            }
            break;
        case 2:
            countAll<2>(band, shifts, below);
            break;
        case 4:
            countAll<4>(band, shifts, below);
            break;
        default:
            countAll<8>(band, shifts, below);
            break;
        }
        const auto stop = std::chrono::steady_clock::now();
        const double nanoseconds = std::chrono::duration<double, std::nano>(stop - start).count();
        return nanoseconds / (static_cast<double>(band.n) * static_cast<double>(shifts.size()));
    }

    [[noreturn]] static void usage(const std::string &message)
    {
        std::fprintf(stderr, "benchmark_count: %s\nusage: benchmark_count [--n N] [--shifts S] [--repeat R]\n",
                     message.c_str());
        std::exit(2);
    }

public:
    CountBenchmark() = delete;

    static int run(int argc, char **argv)
    {
        Index n = kDefaultRows;
        Index shiftCount = kDefaultShifts;
        int repeat = kDefaultRepeat;
        for (int k = 1; k < argc; ++k)
        {
            const std::string option = argv[k];
            if (k + 1 >= argc)
            {
                usage("missing value of " + option);
            }
            const long long value = std::atoll(argv[++k]);
            if (option == "--n")
            {
                n = value;
            }
            else if (option == "--shifts")
            {
                shiftCount = value;
            }
            else if (option == "--repeat")
            {
                repeat = static_cast<int>(value);
            }
            else
            {
                usage("unknown option " + option);
            }
        }
        constexpr Index kLargestWidth = 8;
        if (n < 1 || shiftCount < kLargestWidth || shiftCount % kLargestWidth != 0 || repeat < 1)
        {
            usage("--n must be at least 1, --shifts a positive multiple of 8, --repeat at least 1");
        }

        // T, zero-padded (PentadiagonalBand), and the shifts.
        const auto size = static_cast<std::size_t>(n);
        std::vector<double> d(size), e(size, 0.0), f(size, 0.0);
        for (Index i = 0; i < n; ++i)
        {
            d[static_cast<std::size_t>(i)] = TestMatrix::element(kSeed, i, i);
            if (i + 1 < n)
            {
                e[static_cast<std::size_t>(i)] = TestMatrix::element(kSeed, i + 1, i);
            }
            if (i + 2 < n)
            {
                f[static_cast<std::size_t>(i)] = TestMatrix::element(kSeed, i + 2, i);
            }
        }
        const PentadiagonalBand band{.n = n, .d = d.data(), .e = e.data(), .f = f.data()};
        std::vector<double> shifts(static_cast<std::size_t>(shiftCount));
        for (Index s = 0; s < shiftCount; ++s)
        {
            shifts[static_cast<std::size_t>(s)] = kShiftRange * TestMatrix::element(kSeed + 1, s, n + s);
        }

        // The kernels take turns; the fastest measurement of each, and its counts against the plain ones.
        constexpr std::size_t kKernels = std::size(kWidths);
        double fastest[kKernels];
        std::fill(std::begin(fastest), std::end(fastest), std::numeric_limits<double>::infinity());
        std::vector<Index> plain(shifts.size()), below(shifts.size());
        long long differ = 0;
        for (int round = 0; round < repeat; ++round)
        {
            for (std::size_t kernel = 0; kernel < kKernels; ++kernel)
            {
                std::vector<Index> &counts = kernel == 0 ? plain : below;
                fastest[kernel] = std::min(fastest[kernel], measure(kWidths[kernel], band, shifts, counts));
                for (std::size_t s = 0; kernel > 0 && s < shifts.size(); ++s)
                {
                    differ += below[s] != plain[s] ? 1 : 0;
                }
            }
        }

        std::printf("n = %lld, %lld shifts, fastest of %d measurements (ns per row and shift):\n",
                    static_cast<long long>(n), static_cast<long long>(shiftCount), repeat);
        std::printf("  count            %7.2f\n", fastest[0]);
        for (std::size_t kernel = 1; kernel < kKernels; ++kernel)
        {
            std::printf("  countBatch W = %d %7.2f   (%.2f times as fast)\n", kWidths[kernel], fastest[kernel],
                        fastest[0] / fastest[kernel]);
        }
        std::printf("  batched counts that differ from count's: %lld\n", differ);
        std::printf("RESULT n=%lld shifts=%lld plain_ns=%.3f batch2_ns=%.3f batch4_ns=%.3f batch8_ns=%.3f "
                    "differ=%lld\n",
                    static_cast<long long>(n), static_cast<long long>(shiftCount), fastest[0], fastest[1], fastest[2],
                    fastest[3], differ);
        return differ == 0 ? 0 : 1;
    }
};

}  // namespace EigenExa::Benchmarks

int main(int argc, char **argv)
{
    return EigenExa::Benchmarks::CountBenchmark::run(argc, argv);
}
