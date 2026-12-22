/**
 * @file DoubleDouble.hpp
 * @brief Double-double numbers: about 32 significant digits from two doubles
 *        (library-internal; optimisation.md, 6.4.2, L3; step S1).
 *
 * A DoubleDouble is the unevaluated sum hi + lo of two doubles with
 * |lo| <= ulp(hi) / 2, about 106 significant bits: unit roundoff
 * u_dd = 2^-106, i.e. relative errors of a few 1e-32 per operation (double:
 * u = 2^-53, about 1.1e-16). Route P's eigenvectors (BisectAndInvIter) use
 * it in the band solves, where double precision would cost orthogonality
 * (optimisation.md, 6.2.2 and 6.3, B3.4).
 *
 * The operations are built from error-free transformations: for doubles a,
 * b the sum a + b and the product a b are each exactly the sum of two
 * doubles, the rounded result and its error (Knuth's and Dekker's
 * two-sum, Dekker's two-product). They follow the "accurate" variants of
 * the QD library (Hida, Li, Bailey), as `prototype/dd.py`. Measured there
 * against 200-bit arithmetic, in units of u_dd: sum and difference up to
 * 1.8, product 3.5, quotient 2.3, square root 6.1 (B3.3; that table counts
 * in units of 2 u_dd).
 *
 * Floating-point model. The library is never compiled with reassociation
 * (doc/C++PORT.md, D18), which these transformations need: under
 * -ffast-math or icpx's default -fp-model=fast a compiler may simplify
 * (s - a) - b to 0 and destroy them. Contraction to FMA (D18, within one
 * expression) is harmless here: the two-sums contain no products, the exact
 * products are either std::fma or Veltkamp's split written in separate
 * statements, and the one inexact sum of products, the cross term of the
 * multiplication, is written in separate statements too. So every
 * operation gives the same bits with contraction off and on (the library's
 * two settings), with and without an FMA instruction, and with GCC and
 * icpx (checked: one checksum of 100000 random operations for g++ -O2,
 * g++ -O2 -march=native -ffp-contract=on and icpx -O2 -fp-model=precise;
 * optimisation.md, 6.4.7, S1). Not with -ffp-contract=fast, which GCC applies across
 * statements: the bits then differ, the accuracy does not (the test passes
 * there too). arithmeticIntact() checks a few results that a broken model
 * (-ffast-math) changes; the stage that uses the type checks it before it
 * starts.
 *
 * The exact product. With a hardware FMA (FP_FAST_FMA defined by <cmath>,
 * e.g. with -march=native) it is std::fma(a, b, -p). Otherwise std::fma
 * would be a slow library call, and Veltkamp's splitting is used: 17 flops,
 * the same result (the error of a product is unique), but it overflows for
 * |a| or |b| above about 2^996; route P's numbers are far below.
 *
 * Not handled: infinities and NaNs (they propagate, but not with defined
 * hi and lo), and division by zero. The operations are not constexpr on
 * purpose: a compiler must not evaluate them at compile time in another
 * floating-point model than the run-time one.
 */
#pragma once

#include <cmath>

namespace EigenExa
{

/// A double-double number hi + lo (see the file comment).
class DoubleDouble
{
public:
    double hi = 0.0;  ///< The leading part: hi + lo rounded to double.
    double lo = 0.0;  ///< The trailing part: |lo| <= ulp(hi) / 2.

    DoubleDouble() = default;

    /// The double @p value exactly.
    DoubleDouble(double value) noexcept : hi(value) {}  // NOLINT: implicit on purpose (mixed arithmetic)

    /// hi + lo as given; the caller guarantees |lo| <= ulp(hi) / 2 (see normalised()).
    DoubleDouble(double high, double low) noexcept : hi(high), lo(low) {}

    // ---- Error-free transformations of doubles ------------------------------

    /// s + e = a + b exactly, s = fl(a + b) (Knuth: no condition on a, b).
    static DoubleDouble twoSum(double a, double b) noexcept
    {
        const double s = a + b;
        const double bVirtual = s - a;
        const double aVirtual = s - bVirtual;
        const double bError = b - bVirtual;
        const double aError = a - aVirtual;
        return {s, aError + bError};
    }

    /// s + e = a + b exactly, s = fl(a + b), if |a| >= |b| or a = 0 (Dekker).
    static DoubleDouble quickTwoSum(double a, double b) noexcept
    {
        const double s = a + b;
        const double bVirtual = s - a;
        return {s, b - bVirtual};
    }

    /// p + e = a b exactly, p = fl(a b), with a fused multiply-add.
    static DoubleDouble twoProductFma(double a, double b) noexcept
    {
        const double p = a * b;
        return {p, std::fma(a, b, -p)};
    }

    /// p + e = a b exactly, p = fl(a b), by Veltkamp's splitting (Dekker); |a|, |b| below about 2^996.
    static DoubleDouble twoProductSplit(double a, double b) noexcept
    {
        const double p = a * b;
        double aHigh = 0.0, aLow = 0.0, bHigh = 0.0, bLow = 0.0;
        split(a, aHigh, aLow);
        split(b, bHigh, bLow);
        // Every partial product below is exact; separate statements, so that
        // no compiler contracts them (it would not change them either).
        const double highHigh = aHigh * bHigh;
        const double highLow = aHigh * bLow;
        const double lowHigh = aLow * bHigh;
        const double lowLow = aLow * bLow;
        double error = highHigh - p;
        error = error + highLow;
        error = error + lowHigh;
        error = error + lowLow;
        return {p, error};
    }

    /// p + e = a b exactly: twoProductFma with a hardware FMA, else twoProductSplit (the same bits).
    static DoubleDouble twoProduct(double a, double b) noexcept
    {
#if defined(FP_FAST_FMA)
        return twoProductFma(a, b);
#else
        return twoProductSplit(a, b);
#endif
    }

    /// The double-double of hi + lo for any two doubles (|lo| may be large).
    static DoubleDouble normalised(double high, double low) noexcept { return twoSum(high, low); }

    // ---- Arithmetic ---------------------------------------------------------------

    DoubleDouble operator-() const noexcept { return {-hi, -lo}; }

    friend DoubleDouble operator+(const DoubleDouble &a, const DoubleDouble &b) noexcept
    {
        DoubleDouble s = twoSum(a.hi, b.hi);
        const DoubleDouble t = twoSum(a.lo, b.lo);
        s = quickTwoSum(s.hi, s.lo + t.hi);
        return quickTwoSum(s.hi, s.lo + t.lo);
    }

    friend DoubleDouble operator-(const DoubleDouble &a, const DoubleDouble &b) noexcept { return a + (-b); }

    friend DoubleDouble operator*(const DoubleDouble &a, const DoubleDouble &b) noexcept
    {
        const DoubleDouble p = twoProduct(a.hi, b.hi);
        const double first = a.hi * b.lo;   // the cross term in separate statements (see the file comment)
        const double second = a.lo * b.hi;
        const double cross = first + second;
        return quickTwoSum(p.hi, p.lo + cross);
    }

    friend DoubleDouble operator/(const DoubleDouble &a, const DoubleDouble &b) noexcept
    {
        // Three quotient digits, each from the remainder of the previous ones.
        const double q1 = a.hi / b.hi;
        DoubleDouble r = a - b * DoubleDouble(q1);
        const double q2 = r.hi / b.hi;
        r = r - b * DoubleDouble(q2);
        const double q3 = r.hi / b.hi;
        return quickTwoSum(q1, q2) + DoubleDouble(q3);
    }

    DoubleDouble &operator+=(const DoubleDouble &b) noexcept { return *this = *this + b; }
    DoubleDouble &operator-=(const DoubleDouble &b) noexcept { return *this = *this - b; }
    DoubleDouble &operator*=(const DoubleDouble &b) noexcept { return *this = *this * b; }
    DoubleDouble &operator/=(const DoubleDouble &b) noexcept { return *this = *this / b; }

    /// The square root of @p a >= 0 (Karp and Markstein); 0 for a <= 0.
    static DoubleDouble sqrt(const DoubleDouble &a) noexcept
    {
        if (!(a.hi > 0.0))
        {
            return {0.0, 0.0};
        }
        const double x = 1.0 / std::sqrt(a.hi);
        const double ax = a.hi * x;
        const DoubleDouble axSquared = twoProduct(ax, ax);
        const double correction = (a - axSquared).hi * (x * 0.5);
        return twoSum(ax, correction);
    }

    /// |a|.
    static DoubleDouble abs(const DoubleDouble &a) noexcept { return a.hi < 0.0 ? -a : a; }

    /// hi + lo rounded to double.
    double toDouble() const noexcept { return hi + lo; }

    // ---- Comparisons (by value: hi first, then lo) --------------------------------

    friend bool operator<(const DoubleDouble &a, const DoubleDouble &b) noexcept
    {
        return a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo);
    }
    friend bool operator>(const DoubleDouble &a, const DoubleDouble &b) noexcept { return b < a; }
    friend bool operator<=(const DoubleDouble &a, const DoubleDouble &b) noexcept { return !(b < a); }
    friend bool operator>=(const DoubleDouble &a, const DoubleDouble &b) noexcept { return !(a < b); }
    friend bool operator==(const DoubleDouble &a, const DoubleDouble &b) noexcept
    {
        return a.hi == b.hi && a.lo == b.lo;
    }
    friend bool operator!=(const DoubleDouble &a, const DoubleDouble &b) noexcept { return !(a == b); }

    /**
     * @brief Whether the arithmetic works as the error-free transformations
     *        need (no reassociation, no flush of the trailing parts): a few
     *        results with exactly known values. The operands go through
     *        volatile variables, so that the compiler cannot evaluate them in
     *        another model at compile time.
     */
    static bool arithmeticIntact() noexcept
    {
        volatile double oneV = 1.0, tinyV = 0x1p-80, threeV = 3.0, aV = 0x1.0000001p0;
        const double one = oneV, tiny = tinyV, three = threeV, a = aV;
        // (1 + 2^-80) - 1 = 2^-80 exactly: lost in double, kept in lo.
        const DoubleDouble sum = DoubleDouble(one) + DoubleDouble(tiny);
        const bool sumOk = sum.hi == 1.0 && sum.lo == 0x1p-80 && (sum - DoubleDouble(one)).toDouble() == 0x1p-80;
        // The exact product (1 + 2^-28)^2 = 1 + 2^-27 + 2^-56.
        const DoubleDouble square = twoProduct(a, a);
        const bool productOk = square.hi == 0x1.0000002p0 && square.lo == 0x1p-56;
        // 3 (1/3) - 1 within a few u_dd of 0.
        const DoubleDouble third = DoubleDouble(one) / DoubleDouble(three);
        const bool quotientOk = std::abs((third * DoubleDouble(three) - DoubleDouble(one)).toDouble()) <= 0x1p-104;
        return sumOk && productOk && quotientOk;
    }

private:
    /// a = high + low exactly, each with at most 26 significant bits (Veltkamp); |a| below about 2^996.
    static void split(double a, double &high, double &low) noexcept
    {
        constexpr double kSplitter = 134217729.0;  // 2^27 + 1
        const double t = kSplitter * a;
        const double tMinusA = t - a;
        high = t - tMinusA;
        low = a - high;
    }
};

}  // namespace EigenExa
