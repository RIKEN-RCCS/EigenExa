/**
 * @file test_quad_double.cpp
 * @brief Tests of QuadDouble (src/QuadDouble.hpp; optimisation.md, 6.4,
 *        step S7). No MPI.
 *
 * The reference is exact: Shewchuk's expansion arithmetic (J. R. Shewchuk,
 * "Adaptive precision floating-point arithmetic and fast robust geometric
 * predicates", 1997) represents sums and products of doubles exactly as
 * sums of non-overlapping doubles, with the same error-free transformations
 * as the type itself (DoubleDouble::twoSum, twoProduct). So the error of a
 * sum or product is computed exactly; that of a quotient q = a / b from the
 * exact remainder, |a - q b| / |a| = |a/b - q| / |a/b|; that of a square
 * root s from the exact a - s^2, |a - s^2| / (2 |a|) (to first order).
 * No reference type of more than 212 bits is needed, nor a table of values.
 *
 *  1. Known answers: arithmeticIntact(); (1 + 2^-150) - 1 = 2^-150;
 *     (1 + 2^-28)^4 exactly; 6 / 3 = 2 and sqrt(4) = 2 exactly;
 *     normalised(1, 1, 0, 0) = 2; comparisons of numbers that differ in
 *     x[3] only; abs; toDouble and toDoubleDouble.
 *  2. For kOperands random quad-doubles (full 212-bit values, magnitudes
 *     2^-30 .. 2^31, from the raw output of mt19937_64: the same operands
 *     with every compiler): +, -, * and / of two quad-doubles, + and * with
 *     a double, and sqrt, within these relative errors in units of 2^-209
 *     (QD's eps):
 *         sums, differences 0.5;  products 0.25;  quotient, square root 1;
 *     the bounds the QD documentation states (docs/qd.tex) with
 *     eps_qd = 2^-211: |delta| <= 2 eps_qd "or so" for the accurate
 *     addition, eps_qd for the products; for the quotient and the square
 *     root QD's eps, qd_real::_eps = 2^-209. Also sums with cancellation
 *     of 100 bits, relative to the result (not to the operands), within
 *     0.5. The measured errors are far
 *     below (about 0.03): random components of either sign carry more than
 *     212 bits. Two Newton steps instead of three in sqrt give 5.3, which
 *     the bound catches.
 *  3. Every result of 2 is normalised: |x[i+1]| <= ulp(x[i]) / 2.
 *  4. A checksum of the bits of all results of 2, printed: the same with
 *     contraction off and on, with and without an FMA instruction, and with
 *     every compiler (the operations are written for it; see the file
 *     comment of QuadDouble.hpp).
 * Returns 0 if all checks pass.
 */
#include "Checks.hpp"
#include "QuadDouble.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// The tests of QuadDouble (static members only).
class QuadDoubleTest
{
private:
    static constexpr double kUnit = 0x1p-209;  ///< QD's eps
    static constexpr int kOperands = 20000;

    /// An expansion: non-overlapping doubles in increasing magnitude, no zeros (Shewchuk); the value is their sum.
    using Expansion = std::vector<double>;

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

    /// Whether |x[i+1]| <= ulp(x[i]) / 2 (and zeros only at the end).
    static bool isNormalised(const QuadDouble &a)
    {
        for (int i = 0; i < 3; ++i)
        {
            if (a.x[i] == 0.0 ? a.x[i + 1] != 0.0 : std::abs(a.x[i + 1]) > 0.5 * ulp(a.x[i]))
            {
                return false;
            }
        }
        return true;
    }

    // ---- Expansion arithmetic (exact) -----------------------------------------------------

    /// e + b exactly (Shewchuk's grow-expansion, with zero elimination).
    static Expansion grow(const Expansion &e, double b)
    {
        Expansion h;
        double q = b;
        for (const double component : e)
        {
            const DoubleDouble s = DoubleDouble::twoSum(q, component);
            if (s.lo != 0.0)
            {
                h.push_back(s.lo);
            }
            q = s.hi;
        }
        if (q != 0.0 || h.empty())
        {
            h.push_back(q);
        }
        h.erase(std::remove(h.begin(), h.end(), 0.0), h.end());
        return h;
    }

    /// e + f exactly.
    static Expansion sum(Expansion e, const Expansion &f)
    {
        for (const double component : f)
        {
            e = grow(e, component);
        }
        return e;
    }

    /// e b exactly (each component's product is exact, and so is their sum).
    static Expansion scale(const Expansion &e, double b)
    {
        Expansion result;
        for (const double component : e)
        {
            const DoubleDouble p = DoubleDouble::twoProduct(component, b);
            result = grow(grow(result, p.lo), p.hi);
        }
        return result;
    }

    /// e f exactly.
    static Expansion product(const Expansion &e, const Expansion &f)
    {
        Expansion result;
        for (const double component : f)
        {
            result = sum(result, scale(e, component));
        }
        return result;
    }

    static Expansion negated(Expansion e)
    {
        for (double &component : e)
        {
            component = -component;
        }
        return e;
    }

    /// The expansion of a quad-double (its value exactly).
    static Expansion expansion(const QuadDouble &a)
    {
        Expansion e;
        for (int i = 3; i >= 0; --i)
        {
            e = grow(e, a.x[i]);
        }
        return e;
    }

    /// The value of an expansion to about double precision: its components summed from the smallest.
    static double approximate(const Expansion &e)
    {
        double value = 0.0;
        for (const double component : e)
        {
            value += component;
        }
        return value;
    }

    /// |computed - exact| / |exact| in units of 2^-209 (0 if both are 0; huge if only exact is 0).
    static double relativeError(const QuadDouble &computed, const Expansion &exact)
    {
        const double error = std::abs(approximate(sum(expansion(computed), negated(exact))));
        const double size = std::abs(approximate(exact));
        if (size == 0.0)
        {
            return error == 0.0 ? 0.0 : HUGE_VAL;
        }
        return error / size / kUnit;
    }

    // ---- Operands ----------------------------------------------------------------------------

    /// A double in [0, 1) from the raw output (not a standard distribution, whose bits differ between libraries).
    static double unit(std::mt19937_64 &generator) { return static_cast<double>(generator() >> 11) * 0x1p-53; }

    /// A random quad-double with 212 significant bits, magnitude 2^-30 .. 2^31, either sign.
    static QuadDouble randomValue(std::mt19937_64 &generator)
    {
        const std::uint64_t bits = generator();
        const int exponent = static_cast<int>(bits % 61) - 30;
        const double sign = (bits >> 32) & 1 ? -1.0 : 1.0;
        const double c0 = sign * std::ldexp(1.0 + unit(generator), exponent);
        const double c1 = std::ldexp(2.0 * unit(generator) - 1.0, exponent - 53);
        const double c2 = std::ldexp(2.0 * unit(generator) - 1.0, exponent - 106);
        const double c3 = std::ldexp(2.0 * unit(generator) - 1.0, exponent - 159);
        return QuadDouble::normalised(c0, c1, c2, c3);
    }

    // ---- 1. Known answers --------------------------------------------------------------------

    static void knownAnswers()
    {
        Checks::check(QuadDouble::arithmeticIntact(), "arithmeticIntact() is false: the floating-point model breaks "
                                                      "the error-free transformations (e.g. -ffast-math)");
        const QuadDouble one(1.0);
        const QuadDouble sum = one + QuadDouble(0x1p-150);
        Checks::check(sum.x[0] == 1.0 && sum.x[1] == 0x1p-150 && sum.x[2] == 0.0 && sum.x[3] == 0.0,
                      "1 + 2^-150 is not (1, 2^-150, 0, 0)");
        Checks::check((sum - one) == QuadDouble(0x1p-150), "(1 + 2^-150) - 1 is not 2^-150");
        const QuadDouble a(0x1.0000001p0);
        const QuadDouble square = a * a;
        Checks::check(square * square == QuadDouble::normalised(1.0 + 0x1p-26, 6.0 * 0x1p-56, 0x1p-82, 0x1p-112),
                      "(1 + 2^-28)^4 is not exact");
        Checks::check(QuadDouble(6.0) / QuadDouble(3.0) == QuadDouble(2.0), "6 / 3 is not 2");
        Checks::check(QuadDouble::sqrt(QuadDouble(4.0)) == QuadDouble(2.0), "sqrt(4) is not 2");
        Checks::check(QuadDouble::sqrt(QuadDouble(0.0)) == QuadDouble(0.0), "sqrt(0) is not 0");
        Checks::check(QuadDouble::normalised(1.0, 1.0, 0.0, 0.0) == QuadDouble(2.0), "normalised(1, 1, 0, 0) is not 2");
        const QuadDouble lower(1.0, 0x1p-60, 0x1p-120, 0x1p-180);
        const QuadDouble higher(1.0, 0x1p-60, 0x1p-120, 0x1p-179);
        Checks::check(lower < higher && higher > lower && lower <= higher && !(higher <= lower) && lower != higher &&
                          !(lower == higher) && lower >= lower,
                      "comparisons of numbers that differ in x[3]");
        Checks::check(QuadDouble::abs(-higher) == higher && QuadDouble::abs(higher) == higher, "abs");
        Checks::check(higher.toDouble() == 1.0 && QuadDouble(1.0, 0x1p-53, 0.0, 0.0).toDouble() == 1.0 &&
                          QuadDouble(1.0, 0x1p-53, 0x1p-120, 0.0).toDouble() == 1.0,
                      "toDouble");
        const DoubleDouble dd = higher.toDoubleDouble();
        Checks::check(dd.hi == 1.0 && dd.lo == 0x1p-60, "toDoubleDouble");
        const QuadDouble third = one / QuadDouble(3.0);
        Checks::check(std::abs((third * QuadDouble(3.0) - one).x[0]) <= 4.0 * kUnit, "3 (1/3) - 1 is not about 0");
        const QuadDouble two = QuadDouble::sqrt(QuadDouble(2.0));
        Checks::check(std::abs((two * two - QuadDouble(2.0)).x[0]) <= 8.0 * kUnit, "sqrt(2)^2 - 2 is not about 0");
    }

    // ---- 2. to 4. Random operands ------------------------------------------------------------

    /// Adds the bits of x to the checksum (FNV-1a over the four components).
    static void addToChecksum(std::uint64_t &checksum, const QuadDouble &x)
    {
        for (const double component : x.x)
        {
            std::uint64_t bits = 0;
            std::memcpy(&bits, &component, sizeof(bits));
            checksum = (checksum ^ bits) * 0x100000001B3ULL;
        }
    }

    static void randomOperands()
    {
        std::mt19937_64 generator(20261203);
        // sum, difference, product, quotient, sum with a double, product with a double, square root, cancellation
        static const char *const names[] = {"sum",          "difference",          "product",
                                            "quotient",     "sum with a double",   "product with a double",
                                            "square root",  "sum with cancellation"};
        static const double bounds[] = {0.5, 0.5, 0.25, 1.0, 0.5, 0.25, 1.0, 0.5};
        double worst[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int unnormalised = 0;
        std::uint64_t checksum = 0xCBF29CE484222325ULL;
        const auto record = [&](int k, double error, const QuadDouble &result) {
            worst[k] = std::max(worst[k], error);
            unnormalised += isNormalised(result) ? 0 : 1;
            addToChecksum(checksum, result);
        };
        for (int t = 0; t < kOperands; ++t)
        {
            const QuadDouble a = randomValue(generator);
            const QuadDouble b = randomValue(generator);
            const double c = randomValue(generator).x[0];
            const Expansion ea = expansion(a), eb = expansion(b);

            const QuadDouble s = a + b;
            record(0, relativeError(s, sum(ea, eb)), s);
            const QuadDouble d = a - b;
            record(1, relativeError(d, sum(ea, negated(eb))), d);
            const QuadDouble p = a * b;
            record(2, relativeError(p, product(ea, eb)), p);

            // Quotient: |a - q b| / |a| exactly.
            const QuadDouble q = a / b;
            const Expansion remainder = sum(ea, negated(product(expansion(q), eb)));
            record(3, std::abs(approximate(remainder)) / std::abs(approximate(ea)) / kUnit, q);

            const QuadDouble sc = a + c;
            record(4, relativeError(sc, grow(ea, c)), sc);
            const QuadDouble pc = a * c;
            record(5, relativeError(pc, scale(ea, c)), pc);

            // Square root of |a|: |a| - r^2 exactly; the relative error of r is that divided by 2 |a|.
            const QuadDouble absolute = QuadDouble::abs(a);
            const QuadDouble r = QuadDouble::sqrt(absolute);
            const Expansion root = expansion(r);
            const Expansion difference = sum(expansion(absolute), negated(product(root, root)));
            record(6, std::abs(approximate(difference)) / (2.0 * std::abs(absolute.x[0])) / kUnit, r);

            // Cancellation: b' = -a + a small quad-double 100 bits below a; the error relative to the result.
            QuadDouble small = randomValue(generator);
            small = small * std::ldexp(1.0, std::ilogb(a.x[0]) - std::ilogb(small.x[0]) - 100);
            const QuadDouble near = -a + small;
            const QuadDouble cancelled = a + near;
            record(7, relativeError(cancelled, sum(ea, expansion(near))), cancelled);
        }
        std::printf("worst relative errors against exact expansions, in units of 2^-209 (%d operand pairs):\n",
                    kOperands);
        for (int k = 0; k < 8; ++k)
        {
            std::printf("  %-22s %6.3f (bound %4.2f)\n", names[k], worst[k], bounds[k]);
            Checks::check(worst[k] <= bounds[k], std::string(names[k]) + format(": relative error %.3f", worst[k]) +
                                                     format(" in units of 2^-209 above the bound %.2f", bounds[k]));
        }
        Checks::check(unnormalised == 0, std::to_string(unnormalised) + " results not normalised");
        std::printf("results not normalised: %d\n", unnormalised);
        std::printf("checksum of the bits of all results: %016llx\n", static_cast<unsigned long long>(checksum));
    }

public:
    QuadDoubleTest() = delete;

    static int run()
    {
        knownAnswers();
        randomOperands();
        return Checks::summarise("quad-double");
    }
};

}  // namespace EigenExa::Testing

int main()
{
    return EigenExa::Testing::QuadDoubleTest::run();
}
