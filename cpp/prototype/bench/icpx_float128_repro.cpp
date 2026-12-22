// Reproducer: icpx miscompiles a loop over __float128 values at -O3.
//
// The loop computes, for a banded matrix T (diagonal d, first and second
// off-diagonals e and f) and vectors b, y, the residual
//     value[r] = b[r] - (d[r] - x) y[r] - e[r-1] y[r-1] - f[r-2] y[r-2]
//                     - e[r] y[r+1] - f[r] y[r+2]      (terms outside 0..n-1 left out)
// in __float128, and compares every row with the same expression evaluated
// by a separate (noinline) call per row. Both perform the same operations in
// the same order, so the results must agree bit for bit.
//
// Observed with icpx 2026.2.1 (Intel oneAPI DPC++/C++ Compiler 2026.2.1.20261118),
// x86-64, Linux:
//     icpx -O3 -xHost -fp-model=precise -ffp-contract=off  -> rows 3 .. n-1 wrong
//     icpx -O0 ...                                          -> all rows right
//     g++ 13/14, clang++                                    -> all rows right
// Cause, from the assembly: icpx implements __float128 by calls that take
// their operands by address (__mulq, __subq, __dtoq, __qtod). It peels the
// first rows and carries y[r] into the next iteration as y[r-1] in the form
// of the address of a stack slot; at the start of the next iteration it
// stores the new y[r] into that same slot, as an operand of the diagonal
// product, before the product e[r-1] y[r-1] reads it. So from row 3 on,
// e[r-1] y[r-1] is computed with y[r]: value[r] is off by exactly
// e[r-1] (y[r-1] - y[r]).
//
// Build and run:  icpx -O3 -xHost -fp-model=precise -ffp-contract=off icpx_float128_repro.cpp -o repro && ./repro
// Exit code 0 if all rows agree, 1 otherwise.

#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

using Quad = __float128;

/// The residual of row r, on its own (the reference).
__attribute__((noinline)) Quad oneRow(long r, long n, const double *d, const double *e, const double *f, Quad x,
                                      const Quad *b, const Quad *y)
{
    Quad value = b[r] - (Quad(d[r]) - x) * y[r];
    if (r >= 1) value = value - Quad(e[r - 1]) * y[r - 1];
    if (r >= 2) value = value - Quad(f[r - 2]) * y[r - 2];
    if (r + 1 < n) value = value - Quad(e[r]) * y[r + 1];
    if (r + 2 < n) value = value - Quad(f[r]) * y[r + 2];
    return value;
}

/// Variant 1: the loop as it stands, storing every row's value.
__attribute__((noinline)) void allRows(long n, const double *d, const double *e, const double *f, Quad x,
                                       const Quad *b, const Quad *y, Quad *values)
{
    for (long r = 0; r < n; ++r)
    {
        Quad value = b[r] - (Quad(d[r]) - x) * y[r];
        if (r >= 1) value = value - Quad(e[r - 1]) * y[r - 1];
        if (r >= 2) value = value - Quad(f[r - 2]) * y[r - 2];
        if (r + 1 < n) value = value - Quad(e[r]) * y[r + 1];
        if (r + 2 < n) value = value - Quad(f[r]) * y[r + 2];
        values[r] = value;
    }
}

/// Variant 2: the same loop with vectorisation switched off.
__attribute__((noinline)) void allRowsNotVectorised(long n, const double *d, const double *e, const double *f,
                                                    Quad x, const Quad *b, const Quad *y, Quad *values)
{
#if defined(__clang__)  // icpx too
#pragma clang loop vectorize(disable) interleave(disable)
#endif
    for (long r = 0; r < n; ++r)
    {
        Quad value = b[r] - (Quad(d[r]) - x) * y[r];
        if (r >= 1) value = value - Quad(e[r - 1]) * y[r - 1];
        if (r >= 2) value = value - Quad(f[r - 2]) * y[r - 2];
        if (r + 1 < n) value = value - Quad(e[r]) * y[r + 1];
        if (r + 2 < n) value = value - Quad(f[r]) * y[r + 2];
        values[r] = value;
    }
}

/// Variant 3: as found first, the largest |value| converted to double, no stores.
__attribute__((noinline)) double largest(long n, const double *d, const double *e, const double *f, Quad x,
                                         const Quad *b, const Quad *y)
{
    double worst = 0.0;
#if defined(__clang__)  // icpx too
#pragma clang loop vectorize(disable) interleave(disable)
#endif
    for (long r = 0; r < n; ++r)
    {
        Quad value = b[r] - (Quad(d[r]) - x) * y[r];
        if (r >= 1) value = value - Quad(e[r - 1]) * y[r - 1];
        if (r >= 2) value = value - Quad(f[r - 2]) * y[r - 2];
        if (r + 1 < n) value = value - Quad(e[r]) * y[r + 1];
        if (r + 2 < n) value = value - Quad(f[r]) * y[r + 2];
        worst = std::fmax(worst, std::fabs(static_cast<double>(value)));
    }
    return worst;
}

static bool sameBits(Quad a, Quad b)
{
    return std::memcmp(&a, &b, sizeof(Quad)) == 0;
}

int main()
{
    int failures = 0;
    for (const long n : {50L, 2000L})
    {
        std::vector<double> d(n), e(n), f(n);
        std::vector<Quad> b(n), y(n), reference(n), values(n);
        for (long i = 0; i < n; ++i)
        {
            d[i] = std::sin(1.0 + i);
            e[i] = i + 1 < n ? std::cos(2.0 + i) : 0.0;
            f[i] = i + 2 < n ? std::sin(3.0 + 2.0 * i) : 0.0;
            y[i] = Quad(std::sin(0.7 * i + 0.1)) / Quad(3.0);
            b[i] = Quad(std::cos(0.3 * i)) / Quad(7.0);
        }
        const Quad x = Quad(0.3);
        double worstReference = 0.0;
        for (long r = 0; r < n; ++r)
        {
            reference[r] = oneRow(r, n, d.data(), e.data(), f.data(), x, b.data(), y.data());
            worstReference = std::fmax(worstReference, std::fabs(static_cast<double>(reference[r])));
        }

        auto compare = [&](const char *name) {
            long wrong = 0, first = -1;
            for (long r = 0; r < n; ++r)
            {
                if (!sameBits(values[r], reference[r]))
                {
                    ++wrong;
                    if (first < 0) first = r;
                }
            }
            std::printf("n = %4ld, %-34s %s", n, name, wrong == 0 ? "ok" : "WRONG");
            if (wrong > 0)
            {
                const long r = first;
                const Quad expectedError = Quad(e[r - 1]) * (y[r - 1] - y[r]);  // y[r] used for y[r-1]
                std::printf(": %ld of %ld rows; first row %ld: %.10f instead of %.10f (difference %.10f; "
                            "e[r-1] (y[r-1] - y[r]) = %.10f)",
                            wrong, n, r, static_cast<double>(values[r]), static_cast<double>(reference[r]),
                            static_cast<double>(values[r] - reference[r]), static_cast<double>(expectedError));
            }
            std::printf("\n");
            failures += wrong > 0;
        };

        allRows(n, d.data(), e.data(), f.data(), x, b.data(), y.data(), values.data());
        compare("variant 1 (plain loop)");
        allRowsNotVectorised(n, d.data(), e.data(), f.data(), x, b.data(), y.data(), values.data());
        compare("variant 2 (vectorize(disable))");
        const double worst = largest(n, d.data(), e.data(), f.data(), x, b.data(), y.data());
        std::printf("n = %4ld, %-34s %s: largest |value| %.10f, reference %.10f\n", n,
                    "variant 3 (maximum, no stores)", worst == worstReference ? "ok" : "WRONG", worst,
                    worstReference);
        failures += worst != worstReference;
    }
    std::printf("%s\n", failures == 0 ? "all variants agree with the reference"
                                      : "MISCOMPILED: results differ from the reference");
    return failures == 0 ? 0 : 1;
}
