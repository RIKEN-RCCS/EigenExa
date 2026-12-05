/**
 * @file benchmark_reduction.cpp
 * @brief Compares MPI_Allreduce with the reference's hand-written sum
 *        reductions (doc/C++PORT.md, D16): time, accuracy and whether every
 *        process gets the same bits.
 *
 * Usage (under mpiexec):
 *   benchmark_reduction [--comm all|col|row] [--order C|R] [--sizes N,N,...]
 *                       [--repeat R] [--algorithms A,A,...] [--omp-region] [--cbwr] [--allocate]
 *
 *   --comm        communicator the reductions run over: all processes (the
 *                 reference's TRD_COMM_WORLD), or the processes of a grid
 *                 column (x_COMM_WORLD, used by the back-transformation) or
 *                 grid row (y_COMM_WORLD). The grid is the solver's: rows =
 *                 largest divisor of p not above sqrt(p). With col/row, all
 *                 columns/rows reduce at the same time, as in the solver.
 *                 Default all.
 *   --order       rank order in the grid (C: column-major, R: row-major); default C
 *   --sizes       vector lengths (doubles); default 1 .. 4194304 including
 *                 the back-transformation's 65542 + k * 128
 *   --repeat      timed calls per algorithm and size; default between 10
 *                 and 500, fewer for long vectors
 *   --algorithms  subset of the algorithms below; default all
 *   --omp-region  call the reductions as the reference does: from the
 *                 master thread of a parallel region, the other threads
 *                 waiting at the closing barrier
 *   --cbwr        set the info I_MPI_CBWR=2 on the communicators (what the
 *                 reference does on TRD_COMM_WORLD when built with classic
 *                 ifort, and ProcessGrid with Intel MPI; ignored by other MPIs)
 *   --allocate    the hand-written algorithms allocate their work arrays in
 *                 every call, as the reference's C++ versions do; by
 *                 default they reuse them, as its Fortran versions do
 *
 * Algorithms, each with the semantics of the reference's reduce(buf, wrk, n)
 * (src/comm/comm.hpp): on return both buf and wrk hold the sum.
 *   allreduce     MPI_Allreduce(buf -> wrk), copy wrk -> buf (the reference's path)
 *   inplace       MPI_Allreduce(MPI_IN_PLACE, buf) (the port's, D16)
 *   reduce_bcast  MPI_Reduce to rank 0 + MPI_Bcast: the hand-written
 *                 algorithms' structure, with the MPI library's collectives
 *   gather        ALLREDUCE_sum: rank 0 receives every vector (Irecv),
 *                 sums them in rank order, MPI_Bcast
 *   tree          ALLREDUCE_binary_sum: binary tree of point-to-point
 *                 messages towards rank 0, MPI_Bcast
 *   *_kahan       the same with Kahan compensation, as the reference
 *                 actually runs (`#define Kahan 0` + `#ifdef Kahan`)
 * The reference uses gather for n < max(p, 32), and tree for longer vectors
 * when built with classic ifort and I_MPI_ADJUST_(ALL)REDUCE selects a
 * non-reproducible algorithm; MPI_Allreduce otherwise.
 *
 * Measurement: before each call the input is restored (untimed) and all
 * processes meet at an MPI_Barrier on MPI_COMM_WORLD; the time of a call is
 * the maximum over the processes. Algorithms take turns call by call (in
 * rotating order) so that drift affects all of them alike. Reported: the
 * median and the minimum over the calls, in microseconds.
 *
 * Accuracy, from one extra call per algorithm and size: the error of every
 * element against the correctly rounded sum (computed by every process from
 * the generated inputs of all processes, in double-double arithmetic), in
 * units of eps * sum_r |x_r| (at most p - 1 for recursive summation; about
 * 1 already from the final rounding), and the share of elements that equal
 * the correctly rounded sum (where Kahan compensation shows). "identical":
 * all processes of a communicator got the same bits.
 *
 * Output: a table of medians per size, then one line per size and algorithm
 *   RESULT comm=col p=2 groups=2 n=65542 algo=tree median_us=... min_us=... error=0.9 rounded=0.98 identical=1
 * Exits with 1 if an error exceeds p (a wrong result) or if an algorithm
 * that broadcasts its result does not give identical results.
 */
#include "CommandLine.hpp"
#include "EigenExa/Log.hpp"
#include "ProcessGrid.hpp"
#include "TestMatrix.hpp"

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

namespace EigenExa::Benchmarks
{

using Testing::CommandLine;
using Testing::TestMatrix;

/**
 * Ports of the reference's hand-written sum reductions (src/comm/comm.hpp;
 * the Fortran versions in src/comm.F are the same algorithms), with the
 * Kahan compensation as a parameter. Kept as they are, including the waits
 * right after every Isend.
 *
 * Work arrays: by default preallocated and reused, which is what the Fortran
 * versions effectively do (automatic arrays on the stack; the gather
 * allocates its receive buffer without initialising it). With
 * setAllocatePerCall(true): new zero-initialised std::vectors in every call,
 * as the C++ versions do (for long vectors, fresh pages from the system
 * every time).
 */
class ReferenceReductions
{
private:
    static inline bool m_allocatePerCall = false;
    static inline std::vector<double> m_receive;
    static inline std::vector<double> m_send;
    static inline std::vector<double> m_compensation;

    /**
     * A work array of @p n doubles: a new zero-initialised vector kept in
     * @p local (allocation per call), or @p persistent, zeroed only if
     * @p zero (as the Fortran).
     */
    static double *workArray(std::vector<double> &persistent, std::vector<double> &local, std::size_t n, bool zero)
    {
        if (m_allocatePerCall)
        {
            local.assign(n, 0.0);
            return local.data();
        }
        if (persistent.size() < n)
        {
            persistent.resize(n);
        }
        if (zero)
        {
            std::fill(persistent.begin(), persistent.begin() + static_cast<std::ptrdiff_t>(n), 0.0);
        }
        return persistent.data();
    }

    /// floor(log2(n)) for n >= 1 (the reference's floor_log2).
    static int floorLog2(int n)
    {
        int power = 0;
        while ((2 << power) <= n)
        {
            ++power;
        }
        return power;
    }

    /// sum += received (Kahan-compensated if @p kahan); copy = sum if @p copy is not null.
    static void accumulate(std::int64_t n, const double *received, double *sum, double *compensation, bool kahan,
                           double *copy)
    {
        if (kahan)
        {
            for (std::int64_t i = 0; i < n; ++i)
            {
                const double yy = received[i] - compensation[i];
                const double tt = sum[i] + yy;
                compensation[i] = (tt - sum[i]) - yy;
                sum[i] = tt;
                if (copy != nullptr)
                {
                    copy[i] = sum[i];
                }
            }
        }
        else
        {
            for (std::int64_t i = 0; i < n; ++i)
            {
                sum[i] += received[i];
                if (copy != nullptr)
                {
                    copy[i] = sum[i];
                }
            }
        }
    }

public:
    ReferenceReductions() = delete;

    /// Whether the work arrays are allocated in every call (the C++ reference) or reused (the Fortran).
    static void setAllocatePerCall(bool allocate) { m_allocatePerCall = allocate; }

    /// ALLREDUCE_sum: gather to rank 0, sum in rank order, broadcast. buff is overwritten by the sum, buff0 gets it.
    static void gatherSum(MPI_Comm comm, std::int64_t n, double *buff, double *buff0, bool kahan)
    {
        int nprocess = 0, myrank = 0;
        MPI_Comm_size(comm, &nprocess);
        MPI_Comm_rank(comm, &myrank);
        const int count = static_cast<int>(n);
        const std::size_t length = static_cast<std::size_t>(n);
        std::vector<double> buffCLocal, rbuffLocal;
        double *buffC = kahan ? workArray(m_compensation, buffCLocal, length, true) : nullptr;
        if (nprocess > 1)
        {
            if (myrank == 0)
            {
                double *rbuff = workArray(m_receive, rbuffLocal, length * static_cast<std::size_t>(nprocess), false);
                std::vector<MPI_Request> reqRecv(static_cast<std::size_t>(nprocess));
                for (int irank = 1; irank < nprocess; ++irank)
                {
                    MPI_Irecv(&rbuff[static_cast<std::size_t>(irank) * length], count, MPI_DOUBLE, irank, irank, comm,
                              &reqRecv[static_cast<std::size_t>(irank)]);
                }
                for (int irank = 1; irank < nprocess; ++irank)
                {
                    MPI_Wait(&reqRecv[static_cast<std::size_t>(irank)], MPI_STATUS_IGNORE);
                }
                for (int irank = 1; irank < nprocess; ++irank)
                {
                    accumulate(n, &rbuff[static_cast<std::size_t>(irank) * length], buff, buffC, kahan, nullptr);
                }
            }
            else
            {
                MPI_Request reqSend;
                MPI_Isend(buff, count, MPI_DOUBLE, 0, myrank, comm, &reqSend);
                MPI_Wait(&reqSend, MPI_STATUS_IGNORE);
            }
            MPI_Bcast(buff, count, MPI_DOUBLE, 0, comm);
        }
        std::copy(buff, buff + n, buff0);
    }

    /// ALLREDUCE_binary_sum: binary tree towards rank 0, broadcast. R is overwritten by the sum, R0 gets it.
    static void binaryTreeSum(MPI_Comm comm, std::int64_t s, double *R, double *R0, bool kahan)
    {
        int nprocess = 0, irank = 0;
        MPI_Comm_size(comm, &nprocess);
        MPI_Comm_rank(comm, &irank);
        const int count = static_cast<int>(s);

        const std::size_t length = static_cast<std::size_t>(s);
        std::vector<double> rCLocal, sbuffLocal, rbuffLocal;
        double *rC = workArray(m_compensation, rCLocal, length, true);
        double *sbuff = nullptr;
        if (m_allocatePerCall)
        {
            sbuffLocal.assign(R, R + s);  // std::vector<T> sbuff(R, R + s)
            sbuff = sbuffLocal.data();
        }
        else
        {
            sbuff = workArray(m_send, sbuffLocal, length, false);
            std::copy(R, R + s, sbuff);
        }
        double *rbuff = workArray(m_receive, rbuffLocal, length, false);
        auto receiveAndAdd = [&](int source)
        {
            MPI_Request req;
            MPI_Irecv(rbuff, count, MPI_DOUBLE, source, irank, comm, &req);
            MPI_Wait(&req, MPI_STATUS_IGNORE);
            accumulate(s, rbuff, R, rC, kahan, sbuff);
        };
        auto sendTo = [&](int destination)
        {
            MPI_Request req;
            MPI_Isend(sbuff, count, MPI_DOUBLE, destination, destination, comm, &req);
            MPI_Wait(&req, MPI_STATUS_IGNORE);
        };

        int irank0 = 0, irank0Master = 0;
        int irankStage = irank;
        for (int i = floorLog2(nprocess); i >= 0; --i)
        {
            if (nprocess < irank0Master + (1 << i))
            {
                continue;
            }
            if (irankStage < (1 << i))
            {
                // Tree within the block of 2^i ranks starting at irank0Master.
                int stage = 1, j = 0;
                while (stage < (1 << i))
                {
                    ++j;
                    stage = 1 << j;
                    if (irank % stage == 0)
                    {
                        if (irank == nprocess - 1)
                        {
                            if (irank0Master != irank)
                            {
                                sendTo(irank0Master);
                            }
                            break;
                        }
                        const int nrk = irank + stage / 2;
                        if (nrk < nprocess)
                        {
                            receiveAndAdd(nrk);
                        }
                    }
                    else
                    {
                        sendTo(irank - stage / 2);
                        break;
                    }
                }
                // The block's root passes the block's sum one level up.
                if (irank0Master == irank && irank != 0)
                {
                    if (irank + (1 << i) < nprocess)
                    {
                        receiveAndAdd(irank + (1 << i));
                    }
                    sendTo(irank0Master - irank0);
                }
                if (irank == 0 && (1 << i) < nprocess)
                {
                    receiveAndAdd(irank + (1 << i));
                }
                break;
            }
            irank0 = 1 << i;
            irank0Master += irank0;
            irankStage %= (1 << i);
        }

        MPI_Bcast(R, count, MPI_DOUBLE, 0, comm);
        std::copy(R, R + s, R0);
    }
};

/// The reduction benchmark (static members only).
class ReductionBenchmark
{
private:
    /// Name in the messages about the command line.
    static inline const std::string kProgram = "benchmark_reduction";

    /// The algorithms compared; each leaves the sum in buf and wrk.
    enum class Algorithm
    {
        Allreduce,
        InPlace,
        ReduceBcast,
        Gather,
        GatherKahan,
        Tree,
        TreeKahan
    };

    /// Name of an algorithm on the command line and in the output.
    static const char *nameOf(Algorithm a)
    {
        switch (a)
        {
        case Algorithm::Allreduce:
            return "allreduce";
        case Algorithm::InPlace:
            return "inplace";
        case Algorithm::ReduceBcast:
            return "reduce_bcast";
        case Algorithm::Gather:
            return "gather";
        case Algorithm::GatherKahan:
            return "gather_kahan";
        case Algorithm::Tree:
            return "tree";
        case Algorithm::TreeKahan:
            return "tree_kahan";
        }
        return "?";
    }

    static inline const std::vector<Algorithm> kAllAlgorithms = {
        Algorithm::Allreduce,   Algorithm::InPlace, Algorithm::ReduceBcast, Algorithm::Gather,
        Algorithm::GatherKahan, Algorithm::Tree,    Algorithm::TreeKahan};

    /// Whether every process is guaranteed the same bits (the result is broadcast from rank 0).
    static bool broadcastsResult(Algorithm a) { return a != Algorithm::Allreduce && a != Algorithm::InPlace; }

    /// One reduction of @p n doubles over @p comm with algorithm @p a: buf and wrk both get the sum.
    static void reduce(Algorithm a, MPI_Comm comm, std::int64_t n, double *buf, double *wrk)
    {
        const int count = static_cast<int>(n);
        switch (a)
        {
        case Algorithm::Allreduce:
            MPI_Allreduce(buf, wrk, count, MPI_DOUBLE, MPI_SUM, comm);
            std::copy(wrk, wrk + n, buf);
            break;
        case Algorithm::InPlace:
            MPI_Allreduce(MPI_IN_PLACE, buf, count, MPI_DOUBLE, MPI_SUM, comm);
            break;
        case Algorithm::ReduceBcast:
        {
            int rank = 0;
            MPI_Comm_rank(comm, &rank);
            MPI_Reduce(rank == 0 ? MPI_IN_PLACE : buf, buf, count, MPI_DOUBLE, MPI_SUM, 0, comm);
            MPI_Bcast(buf, count, MPI_DOUBLE, 0, comm);
            std::copy(buf, buf + n, wrk);
            break;
        }
        case Algorithm::Gather:
        case Algorithm::GatherKahan:
            ReferenceReductions::gatherSum(comm, n, buf, wrk, a == Algorithm::GatherKahan);
            break;
        case Algorithm::Tree:
        case Algorithm::TreeKahan:
            ReferenceReductions::binaryTreeSum(comm, n, buf, wrk, a == Algorithm::TreeKahan);
            break;
        }
    }

    /**
     * Input element i of the process with rank r in its communicator: a
     * deterministic mix of signs and magnitudes 2^-20 .. 2^20, so that the
     * summation order matters.
     */
    static double inputValue(int r, std::int64_t i)
    {
        const std::uint64_t z =
            TestMatrix::splitMix64((static_cast<std::uint64_t>(r) << 40) ^ static_cast<std::uint64_t>(i));
        const double unit = static_cast<double>(z >> 11) * 0x1p-53 * 2.0 - 1.0;  // [-1, 1)
        const int exponent = static_cast<int>((z & 0x3f) % 41) - 20;
        return std::ldexp(unit, exponent);
    }

    /// Sum of the inputs of all @p p processes for element i, correctly rounded (double-double accumulation).
    static double exactSum(int p, std::int64_t i, double &absSum)
    {
        double hi = 0.0, lo = 0.0;
        absSum = 0.0;
        for (int r = 0; r < p; ++r)
        {
            const double x = inputValue(r, i);
            absSum += std::abs(x);
            const double s = hi + x;  // TwoSum
            const double bb = s - hi;
            const double err = (hi - (s - bb)) + (x - bb);
            hi = s;
            lo += err;
        }
        return hi + lo;
    }

    /// The command-line options (see the file comment).
    struct Options
    {
        std::string comm = "all";
        char order = 'C';
        std::vector<std::int64_t> sizes;
        int repeat = 0;  // 0: automatic
        std::vector<Algorithm> algorithms = kAllAlgorithms;
        bool ompRegion = false;
        bool cbwr = false;
        bool allocate = false;
    };

    /// The default vector lengths.
    static std::vector<std::int64_t> defaultSizes()
    {
        // Short vectors (the reduction's 3, 5, ..., the gather path below 32),
        // powers of two, and the back-transformation's block reductions
        // ns0 + localColumns * m = 65542 + k * 128 (e.g. k = 1250 for n = 10000
        // on 2 grid columns: 225542).
        return {1,    2,    3,    5,     8,     16,    31,     32,     64,     128,    256,     512,     1024,
                2048, 4096, 8192, 16384, 32768, 65542, 131072, 225542, 524288, 705542, 1048576, 2097152, 4194304};
    }

    /// The options from the command line; ends the job (Log::fail, error code 2) on a wrong one.
    static Options parse(int argc, char **argv)
    {
        Options o;
        o.sizes = defaultSizes();
        for (int i = 1; i < argc; ++i)
        {
            const std::string arg = argv[i];
            const bool hasValue = i + 1 < argc;
            if (arg == "--comm" && hasValue)
            {
                o.comm = argv[++i];
                if (o.comm != "all" && o.comm != "col" && o.comm != "row")
                {
                    Log::fail(kProgram + ": --comm must be all, col or row", MPI_COMM_WORLD, 2);
                }
            }
            else if (arg == "--order" && hasValue)
            {
                o.order = argv[++i][0];
                if (o.order != 'C' && o.order != 'R')
                {
                    Log::fail(kProgram + ": --order must be C or R", MPI_COMM_WORLD, 2);
                }
            }
            else if (arg == "--sizes" && hasValue)
            {
                o.sizes.clear();
                for (const std::string &item : CommandLine::splitList(argv[++i]))
                {
                    const long long n = std::strtoll(item.c_str(), nullptr, 10);
                    if (n < 1 || n > std::numeric_limits<int>::max())
                    {
                        Log::fail(kProgram + ": sizes must be in [1, 2^31)", MPI_COMM_WORLD, 2);
                    }
                    o.sizes.push_back(n);
                }
            }
            else if (arg == "--repeat" && hasValue)
            {
                o.repeat = std::max(1, std::atoi(argv[++i]));
            }
            else if (arg == "--algorithms" && hasValue)
            {
                o.algorithms.clear();
                for (const std::string &item : CommandLine::splitList(argv[++i]))
                {
                    const auto found = std::find_if(kAllAlgorithms.begin(), kAllAlgorithms.end(),
                                                    [&](Algorithm a) { return item == nameOf(a); });
                    if (found == kAllAlgorithms.end())
                    {
                        Log::fail(kProgram + ": unknown algorithm " + item, MPI_COMM_WORLD, 2);
                    }
                    o.algorithms.push_back(*found);
                }
            }
            else if (arg == "--omp-region")
            {
                o.ompRegion = true;
            }
            else if (arg == "--cbwr")
            {
                o.cbwr = true;
            }
            else if (arg == "--allocate")
            {
                o.allocate = true;
            }
            else
            {
                Log::fail(kProgram + ": unknown or incomplete option: " + arg, MPI_COMM_WORLD, 2);
            }
        }
        if (o.sizes.empty() || o.algorithms.empty())
        {
            Log::fail(kProgram + ": no sizes or no algorithms", MPI_COMM_WORLD, 2);
        }
        return o;
    }

    /**
     * The communicator to reduce over (a new one; the caller frees it) and the
     * number of such communicators. The grid is the solver's (ProcessGrid); the
     * communicators are split from MPI_COMM_WORLD here, so that --cbwr alone
     * decides about I_MPI_CBWR.
     */
    static MPI_Comm makeCommunicator(const Options &o, int &groups)
    {
        const ProcessGrid grid(MPI_COMM_WORLD, ProcessGrid::orderFromLetter(o.order));
        MPI_Comm comm = MPI_COMM_NULL;
        if (o.comm == "col")
        {
            MPI_Comm_split(MPI_COMM_WORLD, grid.myCol(), grid.myRow(), &comm);
            groups = grid.cols();
        }
        else if (o.comm == "row")
        {
            MPI_Comm_split(MPI_COMM_WORLD, grid.myRow(), grid.myCol(), &comm);
            groups = grid.rows();
        }
        else
        {
            MPI_Comm_dup(MPI_COMM_WORLD, &comm);
            groups = 1;
        }
        if (o.cbwr)
        {
            MPI_Info info;
            MPI_Info_create(&info);
            MPI_Info_set(info, "I_MPI_CBWR", "2");
            MPI_Comm_set_info(comm, info);
            MPI_Info_free(&info);
        }
        return comm;
    }

    /// Median of @p values.
    static double median(std::vector<double> values)
    {
        std::sort(values.begin(), values.end());
        const std::size_t m = values.size() / 2;
        return values.size() % 2 == 1 ? values[m] : 0.5 * (values[m - 1] + values[m]);
    }

    /// Result of one algorithm for one size.
    struct Measurement
    {
        double medianUs = 0.0;
        double minUs = 0.0;
        double error = 0.0;    // in eps * sum |x|
        double rounded = 0.0;  // fraction of elements equal to the correctly rounded sum
        bool identical = true;
    };

    /**
     * Error (in eps * sum |x|) of @p result, the fraction of its elements that
     * are correctly rounded, and whether it has the same bits on all processes
     * of @p comm.
     */
    static void checkResult(MPI_Comm comm, std::int64_t n, const double *result, Measurement &m)
    {
        int p = 0;
        MPI_Comm_size(comm, &p);
        double error = 0.0;
        double rounded = 0.0;
        for (std::int64_t i = 0; i < n; ++i)
        {
            double absSum = 0.0;
            const double exact = exactSum(p, i, absSum);
            rounded += result[i] == exact ? 1.0 : 0.0;
            if (absSum > 0.0)
            {
                error =
                    std::max(error, std::abs(result[i] - exact) / (absSum * std::numeric_limits<double>::epsilon()));
            }
        }
        std::vector<double> root(result, result + n);
        MPI_Bcast(root.data(), static_cast<int>(n), MPI_DOUBLE, 0, comm);
        int differs = std::memcmp(root.data(), result, static_cast<std::size_t>(n) * sizeof(double)) != 0;
        MPI_Allreduce(MPI_IN_PLACE, &differs, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE, &error, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE, &rounded, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        int worldSize = 0;
        MPI_Comm_size(MPI_COMM_WORLD, &worldSize);
        m.error = error;
        m.rounded = rounded / (static_cast<double>(n) * worldSize);
        m.identical = differs == 0;
    }

    /// One timed call: restore the input, barrier, reduce; returns the seconds this process spent.
    static double timedCall(const Options &o, Algorithm a, MPI_Comm comm, std::int64_t n,
                            const std::vector<double> &input, std::vector<double> &buf, std::vector<double> &wrk)
    {
        std::copy(input.begin(), input.end(), buf.begin());
        double seconds = 0.0;
        if (o.ompRegion)
        {
#pragma omp parallel
            {
                // The main thread, as `omp master` (deprecated since OpenMP 5.1)
                // or `omp masked` (5.1) would select it; `single` might pick
                // another thread, and with MPI_THREAD_FUNNELED only the main
                // thread may call MPI.
                if (omp_get_thread_num() == 0)
                {
                    MPI_Barrier(MPI_COMM_WORLD);
                    const double t0 = MPI_Wtime();
                    reduce(a, comm, n, buf.data(), wrk.data());
                    seconds = MPI_Wtime() - t0;
                }
#pragma omp barrier
            }
        }
        else
        {
            MPI_Barrier(MPI_COMM_WORLD);
            const double t0 = MPI_Wtime();
            reduce(a, comm, n, buf.data(), wrk.data());
            seconds = MPI_Wtime() - t0;
        }
        return seconds;
    }

    /// Accuracy check and timed calls of all algorithms for vectors of @p n doubles.
    static std::vector<Measurement> measure(const Options &o, MPI_Comm comm, std::int64_t n)
    {
        int rankInComm = 0;
        MPI_Comm_rank(comm, &rankInComm);
        std::vector<double> input(static_cast<std::size_t>(n));
        for (std::int64_t i = 0; i < n; ++i)
        {
            input[static_cast<std::size_t>(i)] = inputValue(rankInComm, i);
        }
        std::vector<double> buf(input.size()), wrk(input.size());

        const std::size_t count = o.algorithms.size();
        std::vector<Measurement> results(count);
        // Warm-up and check: one untimed call per algorithm.
        for (std::size_t k = 0; k < count; ++k)
        {
            timedCall(o, o.algorithms[k], comm, n, input, buf, wrk);
            checkResult(comm, n, buf.data(), results[k]);
            if (std::memcmp(buf.data(), wrk.data(), buf.size() * sizeof(double)) != 0)
            {
                results[k].error = std::numeric_limits<double>::infinity();  // buf and wrk must both hold the sum
            }
        }

        const int repeat = o.repeat > 0 ? o.repeat : static_cast<int>(std::clamp<std::int64_t>(20000000 / n, 10, 500));
        std::vector<double> seconds(count * static_cast<std::size_t>(repeat));
        for (int r = 0; r < repeat; ++r)
        {
            for (std::size_t j = 0; j < count; ++j)
            {
                const std::size_t k = (j + static_cast<std::size_t>(r)) % count;  // rotating order
                seconds[k * static_cast<std::size_t>(repeat) + static_cast<std::size_t>(r)] =
                    timedCall(o, o.algorithms[k], comm, n, input, buf, wrk);
            }
        }
        MPI_Allreduce(MPI_IN_PLACE, seconds.data(), static_cast<int>(seconds.size()), MPI_DOUBLE, MPI_MAX,
                      MPI_COMM_WORLD);
        for (std::size_t k = 0; k < count; ++k)
        {
            const std::vector<double> mine(seconds.begin() + static_cast<std::ptrdiff_t>(k * repeat),
                                           seconds.begin() + static_cast<std::ptrdiff_t>((k + 1) * repeat));
            results[k].medianUs = 1e6 * median(mine);
            results[k].minUs = 1e6 * *std::min_element(mine.begin(), mine.end());
        }
        return results;
    }

    /// The first line of the MPI library's version string.
    static std::string mpiLibrary()
    {
        char version[MPI_MAX_LIBRARY_VERSION_STRING] = {};
        int length = 0;
        MPI_Get_library_version(version, &length);
        std::string text(version, static_cast<std::size_t>(length));
        const std::size_t end = text.find_first_of("\n,");
        return end == std::string::npos ? text : text.substr(0, end);
    }

public:
    ReductionBenchmark() = delete;

    /// Runs the benchmark; returns the exit code (1 if a result was wrong).
    static int run(int argc, char **argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
        int worldSize = 0, rank = 0;
        MPI_Comm_size(MPI_COMM_WORLD, &worldSize);
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);

        const Options o = parse(argc, argv);
        ReferenceReductions::setAllocatePerCall(o.allocate);
        int groups = 1;
        MPI_Comm comm = makeCommunicator(o, groups);
        int p = 0;
        MPI_Comm_size(comm, &p);

        if (rank == 0)
        {
            std::printf("# reduction benchmark: %d processes, comm=%s (%d communicator(s) of %d), order %c, "
                        "%d thread(s), omp-region %s, cbwr %s, allocate %s\n",
                        worldSize, o.comm.c_str(), groups, p, o.order, omp_get_max_threads(),
                        o.ompRegion ? "yes" : "no", o.cbwr ? "yes" : "no", o.allocate ? "yes" : "no");
            std::printf("# MPI: %s\n", mpiLibrary().c_str());
            std::printf("# median time per call [us]\n%9s", "n");
            for (const Algorithm a : o.algorithms)
            {
                std::printf(" %13s", nameOf(a));
            }
            std::printf("\n");
            std::fflush(stdout);
        }

        std::vector<std::vector<Measurement>> all;
        for (const std::int64_t n : o.sizes)
        {
            all.push_back(measure(o, comm, n));
            if (rank == 0)
            {
                std::printf("%9lld", static_cast<long long>(n));
                for (const Measurement &m : all.back())
                {
                    std::printf(" %13.2f", m.medianUs);
                }
                std::printf("\n");
                std::fflush(stdout);
            }
        }

        bool failed = false;
        if (rank == 0)
        {
            std::printf("# accuracy over all sizes: largest error in eps * sum|x|, share of correctly rounded "
                        "elements, whether all processes got the same bits\n");
            for (std::size_t k = 0; k < o.algorithms.size(); ++k)
            {
                double error = 0.0, rounded = 0.0, elements = 0.0;
                bool identical = true;
                for (std::size_t s = 0; s < o.sizes.size(); ++s)
                {
                    const Measurement &m = all[s][k];
                    error = std::max(error, m.error);
                    rounded += m.rounded * static_cast<double>(o.sizes[s]);
                    elements += static_cast<double>(o.sizes[s]);
                    identical = identical && m.identical;
                }
                std::printf("# %13s  error %6.3f  correctly rounded %6.2f%%  identical %s\n", nameOf(o.algorithms[k]),
                            error, 100.0 * rounded / elements, identical ? "yes" : "no");
            }
            for (std::size_t s = 0; s < o.sizes.size(); ++s)
            {
                for (std::size_t k = 0; k < o.algorithms.size(); ++k)
                {
                    const Measurement &m = all[s][k];
                    const Algorithm a = o.algorithms[k];
                    std::printf("RESULT comm=%s p=%d groups=%d threads=%d omp_region=%d cbwr=%d allocate=%d n=%lld "
                                "algo=%s median_us=%.3f min_us=%.3f error=%.3f rounded=%.4f identical=%d\n",
                                o.comm.c_str(), p, groups, omp_get_max_threads(), o.ompRegion ? 1 : 0, o.cbwr ? 1 : 0,
                                o.allocate ? 1 : 0, static_cast<long long>(o.sizes[s]), nameOf(a), m.medianUs, m.minUs,
                                m.error, m.rounded, m.identical ? 1 : 0);
                    if (!(m.error <= p) || (broadcastsResult(a) && !m.identical))
                    {
                        std::printf("FAILED: %s, n = %lld: error %.3f, identical %d\n", nameOf(a),
                                    static_cast<long long>(o.sizes[s]), m.error, m.identical ? 1 : 0);
                        failed = true;
                    }
                }
            }
        }
        int status = failed ? 1 : 0;
        MPI_Bcast(&status, 1, MPI_INT, 0, MPI_COMM_WORLD);
        MPI_Comm_free(&comm);
        MPI_Finalize();
        return status;
    }
};

}  // namespace EigenExa::Benchmarks

int main(int argc, char **argv)
{
    return EigenExa::Benchmarks::ReductionBenchmark::run(argc, argv);
}
