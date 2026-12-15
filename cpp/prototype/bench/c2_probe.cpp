// C2 probe: three variants of the reduction's v := A u kernel on a model of
// one process's local triangle (column c has rows 0 .. c - 1), run by every
// MPI process at the same time so that they share the memory bus as in the
// solver. Not part of the library; for measurements only.
//
//   old       the kernel before C2 (INTEL variant): shares of 16 columns
//             round-robin over the threads, rows in chunks of 160, a private
//             row accumulator per thread, summed over the threads.
//   rows R    the C2 kernel: blocks of R rows, dynamic over the threads,
//             each block's U^T u summed in block order.
//   panel P   panels of P columns, dynamic over the threads; inside a panel
//             shares of 16 columns streamed down their whole length in
//             chunks of 160 rows into the panel's own row accumulator; the
//             accumulators summed in panel order.
//
// mpicxx -std=c++20 -O3 -march=native -fopenmp -o c2_probe c2_probe.cpp
// OMP_NUM_THREADS=2 mpiexec -n 4 ./c2_probe [--rows 5000] [--step 10]

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

using Index = long;

static constexpr Index kGroup = 4;
static constexpr Index kShare = 16;
static constexpr Index kChunk = 160;

struct Problem
{
    Index n = 0;    // local rows = local columns
    Index lda = 0;
    std::vector<double> a, u0, u1, y0, y1;
};

struct Result
{
    std::vector<double> v0, v1, w0, w1;  // U u (rows), U^T u (columns)
};

static void group4(const double *__restrict a, Index lda, const double *__restrict u0, const double *__restrict u1,
                   const double *y0, const double *y1, Index count, double *__restrict r0, double *__restrict r1,
                   double *w0, double *w1)
{
    const double *__restrict a0 = a;
    const double *__restrict a1 = &a[lda];
    const double *__restrict a2 = &a[2 * lda];
    const double *__restrict a3 = &a[3 * lda];
    const double e0 = y0[0], e1 = y0[1], e2 = y0[2], e3 = y0[3];
    const double f0 = y1[0], f1 = y1[1], f2 = y1[2], f3 = y1[3];
    double d00 = 0, d01 = 0, d02 = 0, d03 = 0, d10 = 0, d11 = 0, d12 = 0, d13 = 0;
#pragma omp simd reduction(+ : d00, d01, d02, d03, d10, d11, d12, d13)
    for (Index r = 0; r < count; ++r)
    {
        const double x0 = u0[r], x1 = u1[r];
        const double c0 = a0[r], c1 = a1[r], c2 = a2[r], c3 = a3[r];
        d00 += c0 * x0;
        d01 += c1 * x0;
        d02 += c2 * x0;
        d03 += c3 * x0;
        d10 += c0 * x1;
        d11 += c1 * x1;
        d12 += c2 * x1;
        d13 += c3 * x1;
        r0[r] += c0 * e0 + c1 * e1 + c2 * e2 + c3 * e3;
        r1[r] += c0 * f0 + c1 * f1 + c2 * f2 + c3 * f3;
    }
    w0[0] += d00;
    w0[1] += d01;
    w0[2] += d02;
    w0[3] += d03;
    w1[0] += d10;
    w1[1] += d11;
    w1[2] += d12;
    w1[3] += d13;
}

static void column1(const double *__restrict a, const double *__restrict u0, const double *__restrict u1, double y0,
                    double y1, Index count, double *__restrict r0, double *__restrict r1, double &w0, double &w1)
{
    double d0 = 0, d1 = 0;
#pragma omp simd reduction(+ : d0, d1)
    for (Index r = 0; r < count; ++r)
    {
        d0 += a[r] * u0[r];
        d1 += a[r] * u1[r];
        r0[r] += a[r] * y0;
        r1[r] += a[r] * y1;
    }
    w0 += d0;
    w1 += d1;
}

// Columns first .. last - 1 (last - first a multiple of kShare not required),
// streamed in shares of kShare down to their own rows, into r0, r1, w0, w1.
static void streamShares(const Problem &p, Index first, Index last, double *r0, double *r1, double *w0, double *w1)
{
    const double *a = p.a.data();
    Index c = first;
    for (; c + kShare <= last; c += kShare)
    {
        const Index common = c;  // rows of column c
        for (Index chunk = 0; chunk < common; chunk += kChunk)
        {
            const Index count = std::min(common, chunk + kChunk) - chunk;
            for (Index g = 0; g < kShare; g += kGroup)
            {
                group4(&a[(c + g) * p.lda + chunk], p.lda, &p.u0[chunk], &p.u1[chunk], &p.y0[c + g], &p.y1[c + g],
                       count, &r0[chunk], &r1[chunk], &w0[c + g], &w1[c + g]);
            }
        }
        for (Index k = 1; k < kShare; ++k)
        {
            column1(&a[(c + k) * p.lda + common], &p.u0[common], &p.u1[common], p.y0[c + k], p.y1[c + k], k,
                    &r0[common], &r1[common], w0[c + k], w1[c + k]);
        }
    }
    for (; c < last; ++c)
    {
        column1(&a[c * p.lda], p.u0.data(), p.u1.data(), p.y0[c], p.y1[c], c, r0, r1, w0[c], w1[c]);
    }
}

// ---- old: shares round-robin, private accumulators summed over threads ----
static void runOld(const Problem &p, Index C, Result &res, std::vector<double> &scratch)
{
    const int threads = omp_get_max_threads();
    const Index stride = 4 * p.lda;
    scratch.resize(static_cast<std::size_t>(stride * threads));
#pragma omp parallel
    {
        const int t = omp_get_thread_num();
        double *r0 = &scratch[static_cast<std::size_t>(stride * t)];
        double *r1 = &r0[p.lda];
        double *w0 = &r1[p.lda];
        double *w1 = &w0[p.lda];
        std::fill_n(r0, 4 * p.lda, 0.0);
        const Index firstShare = C % kShare;
        for (Index c = t; c < firstShare; c += threads)
        {
            column1(&p.a[static_cast<std::size_t>(c * p.lda)], p.u0.data(), p.u1.data(), p.y0[c], p.y1[c], c, r0, r1,
                    w0[c], w1[c]);
        }
        for (Index c = firstShare + kShare * t; c < C; c += kShare * threads)
        {
            streamShares(p, c, c + kShare, r0, r1, w0, w1);
        }
#pragma omp barrier
#pragma omp for schedule(static)
        for (Index r = 0; r < C; ++r)
        {
            double s0 = 0, s1 = 0, z0 = 0, z1 = 0;
            for (int k = 0; k < threads; ++k)
            {
                const double *q = &scratch[static_cast<std::size_t>(stride * k)];
                s0 += q[r];
                s1 += q[p.lda + r];
                z0 += q[2 * p.lda + r];
                z1 += q[3 * p.lda + r];
            }
            res.v0[r] = s0;
            res.v1[r] = s1;
            res.w0[r] = z0;
            res.w1[r] = z1;
        }
    }
}

// ---- rows R: the C2 kernel ----
static void runRows(const Problem &p, Index C, Index R, Result &res, std::vector<double> &scratch)
{
    const Index blocks = (C + R - 1) / R;
    scratch.resize(static_cast<std::size_t>(2 * p.lda * std::max<Index>(blocks, 1)));
    const double *a = p.a.data();
#pragma omp parallel
    {
#pragma omp for schedule(dynamic, 1)
        for (Index b = 0; b < blocks; ++b)
        {
            const Index first = b * R;
            const Index last = std::min(C, first + R);
            double *c0 = &scratch[static_cast<std::size_t>(2 * p.lda * b)];
            double *c1 = &c0[p.lda];
            double *r0 = res.v0.data();
            double *r1 = res.v1.data();
            std::fill(&r0[first], &r0[last], 0.0);
            std::fill(&r1[first], &r1[last], 0.0);
            const auto end = [&](Index c) { return std::min(last, c); };
            Index c = first + 1;
            for (; c + kGroup <= C; c += kGroup)
            {
                double w0[kGroup] = {}, w1[kGroup] = {};
                const Index common = end(c);
                group4(&a[c * p.lda + first], p.lda, &p.u0[first], &p.u1[first], &p.y0[c], &p.y1[c],
                       common - first, &r0[first], &r1[first], w0, w1);
                for (Index k = 1; k < kGroup; ++k)
                {
                    const Index own = end(c + k);
                    column1(&a[(c + k) * p.lda + common], &p.u0[common], &p.u1[common], p.y0[c + k], p.y1[c + k],
                            own - common, &r0[common], &r1[common], w0[k], w1[k]);
                }
                for (Index k = 0; k < kGroup; ++k)
                {
                    c0[c + k] = w0[k];
                    c1[c + k] = w1[k];
                }
            }
            for (; c < C; ++c)
            {
                double w0 = 0, w1 = 0;
                column1(&a[c * p.lda + first], &p.u0[first], &p.u1[first], p.y0[c], p.y1[c], end(c) - first,
                        &r0[first], &r1[first], w0, w1);
                c0[c] = w0;
                c1[c] = w1;
            }
        }
#pragma omp for schedule(static)
        for (Index c = 0; c < C; ++c)
        {
            double s0 = 0, s1 = 0;
            for (Index b = 0; b < blocks && b * R + 1 <= c; ++b)
            {
                s0 += scratch[static_cast<std::size_t>(2 * p.lda * b + c)];
                s1 += scratch[static_cast<std::size_t>(2 * p.lda * b + p.lda + c)];
            }
            res.w0[c] = s0;
            res.w1[c] = s1;
        }
    }
}

// ---- panel P: column panels, rows accumulated per panel ----
static void runPanels(const Problem &p, Index C, Index P, Result &res, std::vector<double> &scratch)
{
    const Index panels = (C + P - 1) / P;
    scratch.resize(static_cast<std::size_t>(2 * p.lda * std::max<Index>(panels, 1)));
#pragma omp parallel
    {
#pragma omp for schedule(dynamic, 1)
        for (Index q = panels - 1; q >= 0; --q)  // the largest (last) first
        {
            const Index first = q * P;
            const Index last = std::min(C, first + P);
            double *r0 = &scratch[static_cast<std::size_t>(2 * p.lda * q)];
            double *r1 = &r0[p.lda];
            std::fill_n(r0, last, 0.0);
            std::fill_n(r1, last, 0.0);
            std::fill(&res.w0[first], &res.w0[last], 0.0);
            std::fill(&res.w1[first], &res.w1[last], 0.0);
            streamShares(p, first, last, r0, r1, res.w0.data(), res.w1.data());
        }
#pragma omp for schedule(static)
        for (Index r = 0; r < C; ++r)
        {
            double s0 = 0, s1 = 0;
            for (Index q = r / P; q < panels; ++q)  // the panels with rows below r: last column > r
            {
                if (std::min(C, (q + 1) * P) > r)
                {
                    s0 += scratch[static_cast<std::size_t>(2 * p.lda * q + r)];
                    s1 += scratch[static_cast<std::size_t>(2 * p.lda * q + p.lda + r)];
                }
            }
            res.v0[r] = s0;
            res.v1[r] = s1;
        }
    }
}

struct Variant
{
    std::string name;
    int kind;  // 0 old, 1 rows, 2 panels
    Index size;
};

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0, size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    Index n = 5000;
    Index step = 10;
    for (int i = 1; i + 1 < argc; i += 2)
    {
        if (!std::strcmp(argv[i], "--rows")) n = std::atol(argv[i + 1]);
        else if (!std::strcmp(argv[i], "--step")) step = std::atol(argv[i + 1]);
    }

    Problem p;
    p.n = n;
    p.lda = n + 24;
    p.a.assign(static_cast<std::size_t>(p.lda * n), 0.0);
    std::mt19937_64 gen(42 + rank);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
#pragma omp parallel for schedule(static)
    for (Index c = 0; c < n; ++c)
    {
        std::mt19937_64 g(1000003 * c + rank);
        std::uniform_real_distribution<double> d(-1.0, 1.0);
        for (Index r = 0; r < c; ++r) p.a[static_cast<std::size_t>(c * p.lda + r)] = d(g);
    }
    for (auto *v : {&p.u0, &p.u1, &p.y0, &p.y1})
    {
        v->resize(static_cast<std::size_t>(p.lda));
        for (auto &x : *v) x = dist(gen);
    }

    const std::vector<Variant> variants = {
        {"old (INTEL)", 0, 0},  {"rows 512", 1, 512},  {"rows 1024", 1, 1024}, {"rows 2048", 1, 2048},
        {"panel 128", 2, 128},  {"panel 256", 2, 256}, {"panel 512", 2, 512},
    };
    Result ref, res;
    for (auto *r : {&ref, &res})
    {
        r->v0.assign(p.lda, 0.0);
        r->v1.assign(p.lda, 0.0);
        r->w0.assign(p.lda, 0.0);
        r->w1.assign(p.lda, 0.0);
    }
    std::vector<double> scratch;
    // Reference result for one size: old kernel at C = n.
    runOld(p, n, ref, scratch);

    double bytes = 0;
    for (Index C = n; C > 0; C -= step) bytes += 8.0 * double(C) * double(C - 1) / 2.0;
    bytes *= size;

    if (rank == 0)
    {
        std::printf("c2_probe: %d processes x %d threads, local triangle %ld (lda %ld), every %ld-th multiply\n",
                    size, omp_get_max_threads(), n, p.lda, step);
    }
    for (int rep = 0; rep < 2; ++rep)
    {
        for (const auto &v : variants)
        {
            MPI_Barrier(MPI_COMM_WORLD);
            const double t0 = MPI_Wtime();
            for (Index C = n; C > 0; C -= step)
            {
                if (v.kind == 0) runOld(p, C, res, scratch);
                else if (v.kind == 1) runRows(p, C, v.size, res, scratch);
                else runPanels(p, C, v.size, res, scratch);
            }
            double t = MPI_Wtime() - t0;
            double tmax = 0;
            MPI_Reduce(&t, &tmax, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
            // check at C = n
            if (v.kind == 0) runOld(p, n, res, scratch);
            else if (v.kind == 1) runRows(p, n, v.size, res, scratch);
            else runPanels(p, n, v.size, res, scratch);
            double diff = 0, scale = 0;
            for (Index i = 0; i < n; ++i)
            {
                for (auto pr : {std::make_pair(&ref.v0, &res.v0), std::make_pair(&ref.v1, &res.v1),
                                std::make_pair(&ref.w0, &res.w0), std::make_pair(&ref.w1, &res.w1)})
                {
                    diff = std::max(diff, std::fabs((*pr.first)[i] - (*pr.second)[i]));
                    scale = std::max(scale, std::fabs((*pr.first)[i]));
                }
            }
            if (rank == 0)
            {
                std::printf("  %-12s %7.3f s  %6.1f GB/s  (max rel. diff to old %.1e)%s\n", v.name.c_str(), tmax,
                            bytes / tmax * 1e-9, diff / scale, rep == 0 ? "  [warm-up]" : "");
            }
        }
    }
    MPI_Finalize();
    return 0;
}
