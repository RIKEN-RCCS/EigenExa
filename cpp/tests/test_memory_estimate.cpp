/**
 * @file test_memory_estimate.cpp
 * @brief PentaSolver::memoryEstimate against the heap the solver allocates
 *        (optimisation.md, S13a2).
 *
 * The program replaces the global operator new and delete (HeapCounter): it
 * counts the bytes alive and their peak. For each case, the peak during
 * solve() above the bytes alive before it, the maximum over the processes,
 * must not exceed the estimate's solver() (band plus the largest stage) by
 * more than kSlackBytes: the small vectors the estimate leaves out (the
 * MPI wrappers' counts, the messages, the timers). The ratio of the two is
 * printed: the estimate should bound the heap, not exceed it by far, and a
 * stage that grows new arrays shows here first.
 *
 * Cases: the test matrix and matrices with clustered and paired
 * eigenvalues (B&II's groups and paths), several sizes, both methods for T,
 * on the grid of the processes with their OpenMP threads.
 *
 * Not measured: what MPI, BLAS, LAPACK and ScaLAPACK allocate with malloc
 * (the estimate leaves it out too).
 */
#include "Checks.hpp"
#include "EigenExa/PentaSolver.hpp"
#include "KnownSpectrum.hpp"
#include "TestMatrix.hpp"

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <new>
#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// The bytes alive on the heap of operator new, and their peak (static members only).
class HeapCounter
{
private:
    /// Bytes before each block: its size and the offset of the allocation (at least the alignment).
    static constexpr std::size_t kHeader = 64;

    static inline std::atomic<std::int64_t> s_live{0};
    static inline std::atomic<std::int64_t> s_peak{0};

    struct Record
    {
        std::size_t size;
        std::size_t offset;
    };

public:
    HeapCounter() = delete;

    /// A block of @p size bytes aligned to @p alignment; nullptr if there is no memory.
    static void *allocate(std::size_t size, std::size_t alignment)
    {
        const std::size_t align = std::max({alignment, alignof(std::max_align_t), sizeof(void *)});
        const std::size_t offset = std::max(kHeader, align);
        void *raw = nullptr;
        if (posix_memalign(&raw, align, offset + std::max<std::size_t>(size, 1)) != 0)
        {
            return nullptr;
        }
        char *user = static_cast<char *>(raw) + offset;
        *reinterpret_cast<Record *>(user - sizeof(Record)) = {size, offset};
        const std::int64_t live = s_live.fetch_add(static_cast<std::int64_t>(size)) + static_cast<std::int64_t>(size);
        std::int64_t peak = s_peak.load();
        while (live > peak && !s_peak.compare_exchange_weak(peak, live))
        {
        }
        return user;
    }

    /// The same, throwing std::bad_alloc if there is no memory.
    static void *allocateOrThrow(std::size_t size, std::size_t alignment)
    {
        void *p = allocate(size, alignment);
        if (p == nullptr)
        {
            throw std::bad_alloc();
        }
        return p;
    }

    /// Frees a block of allocate() (nullptr: nothing).
    static void release(void *p) noexcept
    {
        if (p == nullptr)
        {
            return;
        }
        char *user = static_cast<char *>(p);
        const Record record = *reinterpret_cast<const Record *>(user - sizeof(Record));
        s_live.fetch_sub(static_cast<std::int64_t>(record.size));
        std::free(user - record.offset);
    }

    static std::int64_t live() { return s_live.load(); }
    static std::int64_t peak() { return s_peak.load(); }

    /// The peak from now on: the bytes alive now.
    static void resetPeak() { s_peak.store(s_live.load()); }
};

/// The test (static members only).
class MemoryEstimateTest
{
private:
    /// The estimate may fall short of the measured peak by this much (the small vectors it leaves out).
    static constexpr std::int64_t kSlackBytes = std::int64_t{1} << 20;

    /// The seed of the matrices.
    static constexpr std::uint64_t kSeed = 7;

    static constexpr double kMiB = 1024.0 * 1024.0;

    /// One case: solves, measures, checks and prints.
    static void solveCase(Index n, const Spectrum *spectrum, PentaSolver::PentaEigensolver method, int rank,
                          int processes)
    {
        PentaSolver::Options options;
        options.pentaEigensolver = method;
        PentaSolver solver(MPI_COMM_WORLD, options);
        const LocalLayout layout = solver.layout(n);
        const Index ld = layout.ld();
        std::vector<double> a(static_cast<std::size_t>(layout.localSize()));
        std::vector<double> z(a.size());
        std::vector<double> w(static_cast<std::size_t>(n));
        if (spectrum == nullptr)
        {
            TestMatrix::fillLocal(n, kSeed, layout.gridRows(), layout.gridCols(), layout.myGridRow(),
                                  layout.myGridCol(), a.data(), ld);
        }
        else
        {
            const KnownSpectrumMatrix matrix(spectrum->values(n), kSeed);
            matrix.fillLocal(layout.gridRows(), layout.gridCols(), layout.myGridRow(), layout.myGridCol(), a.data(),
                             ld);
        }

        MPI_Barrier(MPI_COMM_WORLD);
        const std::int64_t before = HeapCounter::live();
        HeapCounter::resetPeak();
        solver.solve(n, a.data(), ld, w.data(), z.data(), ld);
        std::int64_t measured = HeapCounter::peak() - before;
        MPI_Allreduce(MPI_IN_PLACE, &measured, 1, MPI_INT64_T, MPI_MAX, MPI_COMM_WORLD);

        const PentaSolver::MemoryEstimate estimate =
            PentaSolver::memoryEstimate(n, processes, omp_get_max_threads(), options);
        const auto bound = static_cast<std::int64_t>(estimate.solver());
        const bool dc = method == PentaSolver::PentaEigensolver::DivideAndConquer;
        const std::string what = std::string(dc ? "D&C" : "B&II") + ", n = " + std::to_string(n) + ", " +
                                 (spectrum == nullptr ? std::string("test matrix") : spectrum->name());
        Checks::check(measured <= bound + kSlackBytes, what + ": measured heap peak " + std::to_string(measured) +
                                                           " bytes above the estimate " + std::to_string(bound));
        Checks::check(estimate.inputDependent == !dc, what + ": inputDependent");
        if (rank == 0)
        {
            std::printf("%-30s measured %9.3f MiB, estimate %9.3f MiB (band %.3f, reduction %.3f, T %.3f, "
                        "back-transformation %.3f), measured/estimate %.2f\n",
                        what.c_str(), static_cast<double>(measured) / kMiB, static_cast<double>(bound) / kMiB,
                        static_cast<double>(estimate.band) / kMiB, static_cast<double>(estimate.reduction) / kMiB,
                        static_cast<double>(estimate.pentaEigenproblem) / kMiB,
                        static_cast<double>(estimate.backTransformation) / kMiB,
                        static_cast<double>(measured) / static_cast<double>(std::max<std::int64_t>(bound, 1)));
            std::fflush(stdout);
        }
    }

public:
    MemoryEstimateTest() = delete;

    /// Runs the test; returns the exit code.
    static int run(int argc, char **argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
        int rank = 0, processes = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        MPI_Comm_size(MPI_COMM_WORLD, &processes);
        {
            const Spectrum cluster = Spectrum::cluster(1e-10);
            const Spectrum pairs = Spectrum::pairs(1e-12);
            for (const PentaSolver::PentaEigensolver method :
                 {PentaSolver::PentaEigensolver::DivideAndConquer, PentaSolver::PentaEigensolver::BisectAndInvIter})
            {
                for (const Index n : {1, 2, 5, 37, 200, 1000})
                {
                    solveCase(n, nullptr, method, rank, processes);
                }
                solveCase(600, &cluster, method, rank, processes);
                solveCase(600, &pairs, method, rank, processes);
            }

            // The estimate needs no grid: it is the same for every process, and grows with n.
            PentaSolver::Options options;
            const PentaSolver::MemoryEstimate small = PentaSolver::memoryEstimate(10000, 1920, 2, options);
            const PentaSolver::MemoryEstimate large = PentaSolver::memoryEstimate(575000, 960, 2, options);
            Checks::check(small.peak() < large.peak(), "the estimate grows with n");
            Checks::check(PentaSolver::memoryEstimate(0, 4, 1, options).peak() == 0, "n = 0 takes nothing");
        }
        const int result = Checks::summarise("PentaSolver::memoryEstimate against the heap");
        MPI_Finalize();
        return result;
    }
};

}  // namespace EigenExa::Testing

// The replaced global allocation functions: all count in HeapCounter.

void *operator new(std::size_t size)
{
    return EigenExa::Testing::HeapCounter::allocateOrThrow(size, 0);
}

void *operator new[](std::size_t size)
{
    return EigenExa::Testing::HeapCounter::allocateOrThrow(size, 0);
}

void *operator new(std::size_t size, std::align_val_t alignment)
{
    return EigenExa::Testing::HeapCounter::allocateOrThrow(size, static_cast<std::size_t>(alignment));
}

void *operator new[](std::size_t size, std::align_val_t alignment)
{
    return EigenExa::Testing::HeapCounter::allocateOrThrow(size, static_cast<std::size_t>(alignment));
}

void *operator new(std::size_t size, const std::nothrow_t &) noexcept
{
    return EigenExa::Testing::HeapCounter::allocate(size, 0);
}

void *operator new[](std::size_t size, const std::nothrow_t &) noexcept
{
    return EigenExa::Testing::HeapCounter::allocate(size, 0);
}

void *operator new(std::size_t size, std::align_val_t alignment, const std::nothrow_t &) noexcept
{
    return EigenExa::Testing::HeapCounter::allocate(size, static_cast<std::size_t>(alignment));
}

void *operator new[](std::size_t size, std::align_val_t alignment, const std::nothrow_t &) noexcept
{
    return EigenExa::Testing::HeapCounter::allocate(size, static_cast<std::size_t>(alignment));
}

void operator delete(void *p) noexcept
{
    EigenExa::Testing::HeapCounter::release(p);
}

void operator delete[](void *p) noexcept
{
    EigenExa::Testing::HeapCounter::release(p);
}

void operator delete(void *p, std::size_t) noexcept
{
    EigenExa::Testing::HeapCounter::release(p);
}

void operator delete[](void *p, std::size_t) noexcept
{
    EigenExa::Testing::HeapCounter::release(p);
}

void operator delete(void *p, std::align_val_t) noexcept
{
    EigenExa::Testing::HeapCounter::release(p);
}

void operator delete[](void *p, std::align_val_t) noexcept
{
    EigenExa::Testing::HeapCounter::release(p);
}

void operator delete(void *p, std::size_t, std::align_val_t) noexcept
{
    EigenExa::Testing::HeapCounter::release(p);
}

void operator delete[](void *p, std::size_t, std::align_val_t) noexcept
{
    EigenExa::Testing::HeapCounter::release(p);
}

void operator delete(void *p, const std::nothrow_t &) noexcept
{
    EigenExa::Testing::HeapCounter::release(p);
}

void operator delete[](void *p, const std::nothrow_t &) noexcept
{
    EigenExa::Testing::HeapCounter::release(p);
}

void operator delete(void *p, std::align_val_t, const std::nothrow_t &) noexcept
{
    EigenExa::Testing::HeapCounter::release(p);
}

void operator delete[](void *p, std::align_val_t, const std::nothrow_t &) noexcept
{
    EigenExa::Testing::HeapCounter::release(p);
}

int main(int argc, char **argv)
{
    return EigenExa::Testing::MemoryEstimateTest::run(argc, argv);
}
