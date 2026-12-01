/**
 * @file test_double_double.cpp
 * @brief Tests of DoubleDouble (src/DoubleDouble.hpp; optimisation.md, 6.4,
 *        step S1). No MPI.
 *
 * Everywhere:
 *  1. Known answers: arithmeticIntact(); (1 + 2^-80) - 1 = 2^-80;
 *     (1 + 2^-28)^2 = 1 + 2^-27 + 2^-56 exactly; 6 / 3 = 2 and sqrt(4) = 2
 *     exactly; 3 (1/3) - 1 and sqrt(2)^2 - 2 within a few u_dd = 2^-106;
 *     normalised(1, 1) = 2; comparisons of numbers that differ in lo only;
 *     abs; toDouble.
 *  2. The exact product does not depend on the path: twoProductFma and
 *     twoProductSplit give the same bits for random operands (so builds
 *     with and without a hardware FMA compute the same numbers).
 *  3. Error-free transformations, by their defining properties: fl(a + b)
 *     and fl(a b) as the leading parts, trailing parts within half an ulp.
 *  4. Every result of 5 is normalised: |lo| <= ulp(hi) / 2.
 * With a 113-bit reference type (__float128, or long double where it has a
 * 113-bit mantissa), which must pass a sanity check first (otherwise the
 * comparisons are skipped, with a message):
 *  5. For kOperands random double-doubles (full 106-bit values, magnitudes
 *     2^-30 .. 2^31, from the raw output of mt19937_64: the same operands with
 *     every compiler): the error-free transformations are exact; +, -, *, /
 *     of two double-doubles and of a double-double and a double, and sqrt,
 *     within these relative errors, in units of u_dd (prototype/dd.py
 *     measured 1.8, 3.5, 2.3 and 6.1 for sum, product, quotient and square
 *     root, B3.3):
 *         sum, difference 4;  product 8;  quotient 8;  square root 16;
 *     and a sum with cancellation of 40 bits within 4 u_dd.
 * Returns 0 if all checks pass.
 */
#include "Checks.hpp"
#include "DoubleDouble.hpp"

#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#if defined(__SIZEOF_FLOAT128__)
#define EIGENEXA_TEST_QUAD 1
using Quad = __float128;
#elif LDBL_MANT_DIG >= 113
#define EIGENEXA_TEST_QUAD 1
using Quad = long double;
#else
#define EIGENEXA_TEST_QUAD 0
#endif

namespace EigenExa::Testing
{

/// The tests of DoubleDouble (static members only).
class DoubleDoubleTest
{
private:
    static constexpr double kUnit = 0x1p-106;  ///< u_dd
    static constexpr int kOperands = 20000;

    static std::string format(const char *pattern, double value)
    {
        char text[96];
        std::snprintf(text, sizeof(text), pattern, value);
        return text;
    }

    /// ulp(x) for finite x != 0.
    static double ulp(double x)
    {
        const double a = std::abs(x);
        return std::nextafter(a, HUGE_VAL) - a;
    }

    /// Whether |lo| <= ulp(hi) / 2.
    static bool isNormalised(const DoubleDouble &x)
    {
        return x.hi == 0.0 ? x.lo == 0.0 : std::abs(x.lo) <= 0.5 * ulp(x.hi);
    }

    /// A number in [0, 1) from the top 53 bits of the generator's raw output.
    static double unit(std::mt19937_64 &generator) { return static_cast<double>(generator() >> 11) * 0x1p-53; }

    /**
     * A random double-double: a full 106-bit value, magnitude 2^-30 .. 2^31,
     * random sign. From the raw output of mt19937_64 only, which the C++
     * standard fixes, so the operands (and the printed worst values) are the
     * same with every compiler and standard library; the standard
     * distributions are not specified bit for bit (6.4.7, S1).
     */
    static DoubleDouble randomValue(std::mt19937_64 &generator)
    {
        const std::uint64_t bits = generator();
        const int exponent = static_cast<int>(bits % 61) - 30;  // -30 .. 30
        const double sign = ((bits >> 32) & 1) != 0 ? -1.0 : 1.0;
        const double hi = sign * std::ldexp(1.0 + unit(generator), exponent);
        return DoubleDouble::normalised(hi, hi * (2.0 * unit(generator) - 1.0) * 0x1p-53);
    }

    // ---- 1. Known answers -----------------------------------------------------------

    static void knownAnswers()
    {
        Checks::check(DoubleDouble::arithmeticIntact(), "arithmeticIntact() is false");

        volatile double oneV = 1.0, tinyV = 0x1p-80;
        const DoubleDouble one(oneV), tiny(tinyV);
        const DoubleDouble sum = one + tiny;
        Checks::check(sum.hi == 1.0 && sum.lo == 0x1p-80, "1 + 2^-80 not kept");
        Checks::check((sum - one).hi == 0x1p-80 && (sum - one).lo == 0.0, "(1 + 2^-80) - 1 is not 2^-80");

        volatile double aV = 0x1.0000001p0;  // 1 + 2^-28
        const DoubleDouble square = DoubleDouble(aV) * DoubleDouble(aV);
        Checks::check(square.hi == 0x1.0000002p0 && square.lo == 0x1p-56, "(1 + 2^-28)^2 not exact");

        volatile double sixV = 6.0, threeV = 3.0, fourV = 4.0, twoV = 2.0;
        const DoubleDouble quotient = DoubleDouble(sixV) / DoubleDouble(threeV);
        Checks::check(quotient.hi == 2.0 && quotient.lo == 0.0, "6 / 3 is not 2");
        const DoubleDouble root = DoubleDouble::sqrt(DoubleDouble(fourV));
        Checks::check(root.hi == 2.0 && root.lo == 0.0, "sqrt(4) is not 2");

        const DoubleDouble third = one / DoubleDouble(threeV);
        const double thirdError = std::abs((third * DoubleDouble(threeV) - one).toDouble());
        Checks::check(thirdError <= 4.0 * kUnit, format("3 (1/3) - 1 = %.2e", thirdError));
        const DoubleDouble rootTwo = DoubleDouble::sqrt(DoubleDouble(twoV));
        const double rootError = std::abs((rootTwo * rootTwo - DoubleDouble(twoV)).toDouble());
        Checks::check(rootError <= 16.0 * kUnit, format("sqrt(2)^2 - 2 = %.2e", rootError));
        Checks::check(std::abs(rootTwo.hi - std::sqrt(2.0)) <= ulp(1.4), "sqrt(2): wrong leading part");
        Checks::check(DoubleDouble::sqrt(DoubleDouble(0.0)) == DoubleDouble(0.0), "sqrt(0) is not 0");

        const DoubleDouble two = DoubleDouble::normalised(1.0, 1.0);
        Checks::check(two.hi == 2.0 && two.lo == 0.0, "normalised(1, 1) is not 2");

        // Comparisons where only lo differs.
        const DoubleDouble x(1.0, 0x1p-60), y(1.0, 0x1p-59), negative(-1.0, -0x1p-60);
        Checks::check(x < y && y > x && x <= y && y >= x && x != y && !(x == y), "comparisons in lo");
        Checks::check(!(x < x) && x <= x && x >= x && x == x, "comparisons of equal values");
        Checks::check(DoubleDouble::abs(negative) == x && DoubleDouble::abs(x) == x, "abs");
        Checks::check(DoubleDouble(1.0, 0x1p-53).toDouble() == 1.0 &&
                          DoubleDouble(1.0, 0x1.8p-53).toDouble() == 1.0 + 0x1p-52,
                      "toDouble does not round to nearest");
    }

    // ---- 2. and 3. Error-free transformations, by their properties -------------------

    static void errorFreeTransformations()
    {
        std::mt19937_64 generator(1);
        int pathDiffers = 0, sumWrong = 0, productWrong = 0;
        for (int i = 0; i < kOperands; ++i)
        {
            const double a = randomValue(generator).hi;
            const double b = randomValue(generator).hi;
            const DoubleDouble fma = DoubleDouble::twoProductFma(a, b);
            const DoubleDouble split = DoubleDouble::twoProductSplit(a, b);
            const DoubleDouble product = DoubleDouble::twoProduct(a, b);
            pathDiffers += !(fma.hi == split.hi && fma.lo == split.lo && product.hi == fma.hi && product.lo == fma.lo);
            productWrong += !(fma.hi == a * b && std::abs(fma.lo) <= 0.5 * ulp(fma.hi));

            const DoubleDouble s = DoubleDouble::twoSum(a, b);
            const DoubleDouble q = std::abs(a) >= std::abs(b) ? DoubleDouble::quickTwoSum(a, b)
                                                               : DoubleDouble::quickTwoSum(b, a);
            sumWrong += !(s.hi == a + b && q.hi == s.hi && q.lo == s.lo && isNormalised(s));
        }
        Checks::check(pathDiffers == 0, std::to_string(pathDiffers) + " products differ between FMA and splitting");
        Checks::check(productWrong == 0, std::to_string(productWrong) + " products with wrong parts");
        Checks::check(sumWrong == 0, std::to_string(sumWrong) + " two-sums with wrong parts");
        std::printf("exact product: %s\n",
#if defined(FP_FAST_FMA)
                    "std::fma (FP_FAST_FMA defined)"
#else
                    "Veltkamp's splitting (no FP_FAST_FMA)"
#endif
        );
    }

#if EIGENEXA_TEST_QUAD
    // ---- 5. Against the 113-bit reference ----------------------------------------------

    /**
     * hi + lo in the reference type: within a relative 2^-113, but not
     * always exact. A double-double can span more than 113 bits, when lo
     * lies far below the last bit of hi (results of cancellations do).
     */
    static Quad toQuad(const DoubleDouble &x) { return static_cast<Quad>(x.hi) + static_cast<Quad>(x.lo); }

    /**
     * The sum a + b in the reference type with one rounding, relative to the
     * result: (a.hi + b.hi) + (a.lo + b.lo), both pairs exact there (their
     * exponents differ by less than 60). toQuad(a) + toQuad(b) would round
     * twice relative to the operands, which after a cancellation is far
     * more than u_dd relative to the result.
     */
    static Quad exactSum(const DoubleDouble &a, const DoubleDouble &b)
    {
        const Quad high = static_cast<Quad>(a.hi) + static_cast<Quad>(b.hi);
        const Quad low = static_cast<Quad>(a.lo) + static_cast<Quad>(b.lo);
        return high + low;
    }

    /// |x - reference| / |reference| in units of u_dd (|x| if reference is 0).
    static double relativeError(const DoubleDouble &x, Quad reference)
    {
        const Quad difference = toQuad(x) - reference;
        const Quad scale = reference < 0 ? -reference : reference;
        const Quad error = scale > 0 ? difference / scale : difference;
        return std::abs(static_cast<double>(error)) / kUnit;
    }

    /// Whether the reference type has 113 bits as assumed.
    static bool quadUsable()
    {
        volatile double oneV = 1.0, threeV = 3.0;
        const Quad one = oneV, three = threeV;
        const Quad tiny = static_cast<Quad>(0x1p-56) * static_cast<Quad>(0x1p-56);  // 2^-112
        const Quad third = one / three;
        const Quad thirdError = third * three - one;
        return one + tiny != one && static_cast<double>(thirdError < 0 ? -thirdError : thirdError) <= 0x1p-110;
    }

    static void againstReference()
    {
        if (!quadUsable())
        {
            std::printf("113-bit reference type fails its sanity check: comparisons with it SKIPPED\n");
            return;
        }
        std::mt19937_64 generator(2);
        double worst[10] = {};
        const char *names[10] = {"two-sum exactness",  "two-product exactness", "sum", "difference", "product",
                                 "quotient", "sum with a double", "product with a double", "quotient by a double",
                                 "square root"};
        int notNormalised = 0;
        const auto record = [&](int k, const DoubleDouble &x, Quad reference) {
            worst[k] = std::max(worst[k], relativeError(x, reference));
            notNormalised += !isNormalised(x);
        };
        for (int i = 0; i < kOperands; ++i)
        {
            const DoubleDouble a = randomValue(generator), b = randomValue(generator);
            const double c = randomValue(generator).hi;
            const Quad qa = toQuad(a), qb = toQuad(b), qc = c;

            const DoubleDouble s = DoubleDouble::twoSum(a.hi, b.hi);
            worst[0] = std::max(worst[0], std::abs(static_cast<double>(toQuad(s) - (static_cast<Quad>(a.hi) + b.hi))));
            const DoubleDouble p = DoubleDouble::twoProduct(a.hi, b.hi);
            worst[1] = std::max(worst[1], std::abs(static_cast<double>(toQuad(p) - static_cast<Quad>(a.hi) * b.hi)));

            record(2, a + b, exactSum(a, b));
            record(3, a - b, exactSum(a, -b));
            record(4, a * b, qa * qb);
            record(5, a / b, qa / qb);
            record(6, a + c, exactSum(a, DoubleDouble(c)));
            record(7, a * c, qa * qc);
            record(8, a / c, qa / qc);
            const DoubleDouble root = DoubleDouble::sqrt(DoubleDouble::abs(a));
            // sqrt against squaring: |root^2 - |a|| / |a| = 2 (relative error of root), to first order.
            const Quad qr = toQuad(root);
            const Quad absA = qa < 0 ? -qa : qa;
            const Quad squareError = (qr * qr - absA) / absA;
            worst[9] = std::max(worst[9], 0.5 * std::abs(static_cast<double>(squareError)) / kUnit);
            notNormalised += !isNormalised(root);
        }
        Checks::check(worst[0] == 0.0, format("two-sum not exact (%.2e)", worst[0]));
        Checks::check(worst[1] == 0.0, format("two-product not exact (%.2e)", worst[1]));
        const double bounds[10] = {0, 0, 4, 4, 8, 8, 4, 8, 8, 16};
        for (int k = 2; k < 10; ++k)
        {
            Checks::check(worst[k] <= bounds[k], std::string(names[k]) + format(": %.2f u_dd", worst[k]) +
                                                     format(", bound %.0f", bounds[k]));
        }
        Checks::check(notNormalised == 0, std::to_string(notNormalised) + " results not normalised");

        // Cancellation of 40 bits.
        double cancellation = 0.0;
        for (int i = 0; i < kOperands; ++i)
        {
            const DoubleDouble a = randomValue(generator);
            const DoubleDouble c = -(a * DoubleDouble(1.0 + 0x1p-40));
            cancellation = std::max(cancellation, relativeError(a + c, exactSum(a, c)));
        }
        Checks::check(cancellation <= 4.0, format("sum with cancellation: %.2f u_dd", cancellation));

        std::printf("worst relative errors against the 113-bit reference, in u_dd = 2^-106:\n");
        for (int k = 2; k < 10; ++k)
        {
            std::printf("  %-22s %5.2f (bound %2.0f)\n", names[k], worst[k], bounds[k]);
        }
        std::printf("  %-22s %5.2f (bound  4)\n", "cancellation", cancellation);
    }
#endif

public:
    DoubleDoubleTest() = delete;

    static int run()
    {
        knownAnswers();
        errorFreeTransformations();
#if EIGENEXA_TEST_QUAD
        againstReference();
#else
        std::printf("no 113-bit reference type: comparisons with it SKIPPED\n");
#endif
        return Checks::summarise("DoubleDouble");
    }
};

}  // namespace EigenExa::Testing

int main()
{
    return EigenExa::Testing::DoubleDoubleTest::run();
}
