// Which part of test_double_double differs between compilers (step S1)?
// Prints three checksums (FNV-1a over the bits):
//   operands   the random operands (portable: see randomValue);
//   results    +, -, *, / and sqrt of DoubleDouble on them;
//   reference  the same operations in __float128 (where the compiler has it).
// Build with each compiler against the library's header, e.g.
//   g++  -std=c++17 -O2 -I../../../EigenExa/cpp/src dd_bits.cpp -o dd_bits_gcc
//   icpx -std=c++17 -O2 -fp-model=precise -I../../../EigenExa/cpp/src dd_bits.cpp -o dd_bits_icpx
#include "DoubleDouble.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <random>

using EigenExa::DoubleDouble;

struct Digest
{
    std::uint64_t h = 1469598103934665603ULL;
    void add(const void *data, std::size_t size)
    {
        const auto *bytes = static_cast<const unsigned char *>(data);
        for (std::size_t i = 0; i < size; ++i)
        {
            h = (h ^ bytes[i]) * 1099511628211ULL;
        }
    }
    void add(double x) { add(&x, sizeof(x)); }
    void add(const DoubleDouble &x) { add(x.hi); add(x.lo); }
};

// The operands from the raw 64-bit output of mt19937_64, which the C++
// standard fixes, so that they are the same for every compiler and standard
// library. (std::uniform_real_distribution and uniform_int_distribution are
// not specified bit for bit: g++ and icpx with different libstdc++ versions
// gave different operands in the first version of this program.)
static double unit(std::mt19937_64 &generator)  // in [0, 1), from the top 53 bits
{
    return static_cast<double>(generator() >> 11) * 0x1p-53;
}

static DoubleDouble randomValue(std::mt19937_64 &generator)
{
    const std::uint64_t bits = generator();
    const int exponent = static_cast<int>(bits % 61) - 30;  // -30 .. 30
    const double sign = (bits >> 32) & 1 ? -1.0 : 1.0;
    const double hi = sign * std::ldexp(1.0 + unit(generator), exponent);
    return DoubleDouble::normalised(hi, hi * (2.0 * unit(generator) - 1.0) * 0x1p-53);
}

int main()
{
    std::mt19937_64 generator(2);
    Digest operands, results, reference;
    for (int i = 0; i < 100000; ++i)
    {
        const DoubleDouble a = randomValue(generator), b = randomValue(generator);
        operands.add(a);
        operands.add(b);
        for (const DoubleDouble &r : {a + b, a - b, a * b, a / b, DoubleDouble::sqrt(DoubleDouble::abs(a))})
        {
            results.add(r);
        }
#if defined(__SIZEOF_FLOAT128__)
        const __float128 qa = static_cast<__float128>(a.hi) + a.lo, qb = static_cast<__float128>(b.hi) + b.lo;
        for (const __float128 q : {qa + qb, qa - qb, qa * qb, qa / qb})
        {
            reference.add(&q, sizeof(q));
        }
#endif
    }
    std::printf("operands  %016llx\nresults   %016llx\nreference %016llx%s\n",
                static_cast<unsigned long long>(operands.h), static_cast<unsigned long long>(results.h),
                static_cast<unsigned long long>(reference.h),
#if defined(__SIZEOF_FLOAT128__)
                ""
#else
                " (no __float128)"
#endif
    );
}
