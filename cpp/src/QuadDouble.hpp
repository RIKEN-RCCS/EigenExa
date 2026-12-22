/**
 * @file QuadDouble.hpp
 * @brief Quad-double numbers: about 64 significant digits from four doubles
 *        (library-internal; optimisation.md, 6.4.2, L14; step S7).
 *
 * A QuadDouble is the unevaluated sum x[0] + x[1] + x[2] + x[3] of four
 * doubles, each at most half an ulp of the one before (|x[i+1]| <=
 * ulp(x[i]) / 2): 4 x 53 = 212 significant bits. The accurate operations
 * below are correct to a few 2^-209 relative (the QD library's eps,
 * qd_real::_eps = 2^-209). Route P computes the vectors of clustered
 * eigenvalues with it (BisectAndInvIter's 212-bit path, L15; optimisation.md,
 * 6.3, B3.7), where double-double cannot separate them.
 *
 * The operations are transcribed from the QD library by Y. Hida, X. S. Li
 * and D. H. Bailey (version 2.3.12, files qd_inline.h and qd_real.cpp):
 * ieee_add (QD's accurate addition), accurate_mul, the product with a
 * double, accurate_div, sqrt, and the renormalisations they use. QD's
 * default addition ("sloppy_add") is not used: it has no error bound under
 * cancellation, on which the counts and the solves depend. Exact products
 * by DoubleDouble::twoProduct (a hardware FMA or Veltkamp's splitting).
 * Changes against QD: the sum of the O(eps^4) terms of the multiplication
 * is written as separate statements (see below); the square root uses the
 * accurate multiplication for r^2 instead of QD's sqr(); conversions to
 * double round x[0] + x[1] (QD returns x[0]).
 *
 *   Copyright (c) 2003-2009, The Regents of the University of California,
 *   through Lawrence Berkeley National Laboratory (subject to receipt of
 *   any required approvals from U.S. Dept. of Energy). All rights reserved.
 *   QD is distributed under the modified BSD licence of LBNL
 *   (BSD-LBNL-License.doc in QD's sources); this transcription keeps its
 *   notice. (Whether the upstream EigenExa accepts it: optimisation.md,
 *   6.4.6, point 9.)
 *
 * Floating-point model: as DoubleDouble (see there). No reassociation; and
 * no product inside an expression with a sum, so that contraction to FMA
 * cannot change a result: the bits are the same with contraction off and
 * on, with and without an FMA instruction.
 *
 * Not handled: infinities and NaNs (they propagate, but not with defined
 * components), division by zero, magnitudes near the overflow threshold
 * (Veltkamp's splitting overflows above about 2^996). The operations are
 * not constexpr, for the reason given in DoubleDouble.hpp.
 */
#pragma once

#include "DoubleDouble.hpp"

#include <cmath>

namespace EigenExa
{

/// A quad-double number x[0] + x[1] + x[2] + x[3] (see the file comment).
class QuadDouble
{
public:
    double x[4] = {0.0, 0.0, 0.0, 0.0};  ///< The components, each at most half an ulp of the one before.

    QuadDouble() = default;

    /// The double @p value exactly.
    QuadDouble(double value) noexcept : x{value, 0.0, 0.0, 0.0} {}  // NOLINT: implicit on purpose (mixed arithmetic)

    /// The double-double @p value exactly.
    explicit QuadDouble(const DoubleDouble &value) noexcept : x{value.hi, value.lo, 0.0, 0.0} {}

    /// The components as given; the caller guarantees that they are normalised (see normalised()).
    QuadDouble(double x0, double x1, double x2, double x3) noexcept : x{x0, x1, x2, x3} {}

    /// The quad-double of c0 + c1 + c2 + c3 for doubles in decreasing order of magnitude (QD's renorm).
    static QuadDouble normalised(double c0, double c1, double c2, double c3) noexcept
    {
        renorm(c0, c1, c2, c3);
        return {c0, c1, c2, c3};
    }

    // ---- Arithmetic ---------------------------------------------------------------

    QuadDouble operator-() const noexcept { return {-x[0], -x[1], -x[2], -x[3]}; }

    /// QD's ieee_add: the components of both, by decreasing magnitude, into a double-length accumulator.
    friend QuadDouble operator+(const QuadDouble &a, const QuadDouble &b) noexcept
    {
        int i = 0, j = 0, k = 0;
        double s = 0.0, t = 0.0, u = 0.0, v = 0.0;
        double r[4] = {0.0, 0.0, 0.0, 0.0};
        if (std::abs(a.x[i]) > std::abs(b.x[j]))
        {
            u = a.x[i++];
        }
        else
        {
            u = b.x[j++];
        }
        if (std::abs(a.x[i]) > std::abs(b.x[j]))
        {
            v = a.x[i++];
        }
        else
        {
            v = b.x[j++];
        }
        u = quickTwoSum(u, v, v);
        while (k < 4)
        {
            if (i >= 4 && j >= 4)
            {
                r[k] = u;
                if (k < 3)
                {
                    r[++k] = v;
                }
                break;
            }
            if (i >= 4)
            {
                t = b.x[j++];
            }
            else if (j >= 4)
            {
                t = a.x[i++];
            }
            else if (std::abs(a.x[i]) > std::abs(b.x[j]))
            {
                t = a.x[i++];
            }
            else
            {
                t = b.x[j++];
            }
            s = quickThreeAccumulate(u, v, t);
            if (s != 0.0)
            {
                r[k++] = s;
            }
        }
        // The rest.
        for (k = i; k < 4; k++)
        {
            r[3] += a.x[k];
        }
        for (k = j; k < 4; k++)
        {
            r[3] += b.x[k];
        }
        renorm(r[0], r[1], r[2], r[3]);
        return {r[0], r[1], r[2], r[3]};
    }

    friend QuadDouble operator-(const QuadDouble &a, const QuadDouble &b) noexcept { return a + (-b); }

    /// QD's quad-double times double.
    friend QuadDouble operator*(const QuadDouble &a, double b) noexcept
    {
        double q0 = 0.0, q1 = 0.0, q2 = 0.0, s2 = 0.0;
        const double p0 = twoProduct(a.x[0], b, q0);
        const double p1 = twoProduct(a.x[1], b, q1);
        double p2 = twoProduct(a.x[2], b, q2);
        double p3 = a.x[3] * b;
        double s0 = p0;
        double s1 = twoSum(q0, p1, s2);
        threeSum(s2, q1, p2);
        threeSum2(q1, q2, p3);
        double s3 = q1;
        double s4 = q2 + p2;
        renorm(s0, s1, s2, s3, s4);
        return {s0, s1, s2, s3};
    }

    /// QD's accurate_mul.
    friend QuadDouble operator*(const QuadDouble &a, const QuadDouble &b) noexcept
    {
        double q0 = 0.0, q1 = 0.0, q2 = 0.0, q3 = 0.0, q4 = 0.0, q5 = 0.0;
        double q6 = 0.0, q7 = 0.0, q8 = 0.0, q9 = 0.0;
        double r1 = 0.0, t0 = 0.0, t1 = 0.0;
        double p0 = twoProduct(a.x[0], b.x[0], q0);
        double p1 = twoProduct(a.x[0], b.x[1], q1);
        double p2 = twoProduct(a.x[1], b.x[0], q2);
        double p3 = twoProduct(a.x[0], b.x[2], q3);
        double p4 = twoProduct(a.x[1], b.x[1], q4);
        double p5 = twoProduct(a.x[2], b.x[0], q5);

        // Start accumulation.
        threeSum(p1, p2, q0);

        // Six-three sum of p2, q1, q2, p3, p4, p5.
        threeSum(p2, q1, q2);
        threeSum(p3, p4, p5);
        // (s0, s1, s2) = (p2, q1, q2) + (p3, p4, p5).
        double s0 = twoSum(p2, p3, t0);
        double s1 = twoSum(q1, p4, t1);
        double s2 = q2 + p5;
        s1 = twoSum(s1, t0, t0);
        s2 += (t0 + t1);

        // O(eps^3) terms.
        double p6 = twoProduct(a.x[0], b.x[3], q6);
        double p7 = twoProduct(a.x[1], b.x[2], q7);
        double p8 = twoProduct(a.x[2], b.x[1], q8);
        double p9 = twoProduct(a.x[3], b.x[0], q9);

        // Nine-two sum of q0, s1, q3, q4, q5, p6, p7, p8, p9.
        q0 = twoSum(q0, q3, q3);
        q4 = twoSum(q4, q5, q5);
        p6 = twoSum(p6, p7, p7);
        p8 = twoSum(p8, p9, p9);
        // (t0, t1) = (q0, q3) + (q4, q5).
        t0 = twoSum(q0, q4, t1);
        t1 += (q3 + q5);
        // (r0, r1) = (p6, p7) + (p8, p9).
        const double r0 = twoSum(p6, p8, r1);
        r1 += (p7 + p9);
        // (q3, q4) = (t0, t1) + (r0, r1).
        q3 = twoSum(t0, r0, q4);
        q4 += (t1 + r1);
        // (t0, t1) = (q3, q4) + s1.
        t0 = twoSum(q3, s1, t1);
        t1 += q4;

        // O(eps^4) terms, nine-one sum; QD writes it as one expression, here the products stand alone (contraction).
        const double a1b3 = a.x[1] * b.x[3];
        const double a2b2 = a.x[2] * b.x[2];
        const double a3b1 = a.x[3] * b.x[1];
        double tail = a1b3 + a2b2;
        tail = tail + a3b1;
        tail = tail + q6;
        tail = tail + q7;
        tail = tail + q8;
        tail = tail + q9;
        tail = tail + s2;
        t1 += tail;

        renorm(p0, p1, s0, t0, t1);
        return {p0, p1, s0, t0};
    }

    /// QD's accurate_div: five quotient digits, each from the remainder of the previous ones.
    friend QuadDouble operator/(const QuadDouble &a, const QuadDouble &b) noexcept
    {
        double q0 = a.x[0] / b.x[0];
        QuadDouble r = a - b * q0;
        double q1 = r.x[0] / b.x[0];
        r = r - b * q1;
        double q2 = r.x[0] / b.x[0];
        r = r - b * q2;
        double q3 = r.x[0] / b.x[0];
        r = r - b * q3;
        double q4 = r.x[0] / b.x[0];
        renorm(q0, q1, q2, q3, q4);
        return {q0, q1, q2, q3};
    }

    QuadDouble &operator+=(const QuadDouble &b) noexcept { return *this = *this + b; }
    QuadDouble &operator-=(const QuadDouble &b) noexcept { return *this = *this - b; }
    QuadDouble &operator*=(const QuadDouble &b) noexcept { return *this = *this * b; }
    QuadDouble &operator/=(const QuadDouble &b) noexcept { return *this = *this / b; }

    /**
     * @brief The square root of @p a >= 0; 0 for a <= 0. QD's sqrt: three
     *        Newton steps r := r + (1/2 - (a/2) r^2) r for 1/sqrt(a) from
     *        the double precision value, then sqrt(a) = a r.
     */
    static QuadDouble sqrt(const QuadDouble &a) noexcept
    {
        if (!(a.x[0] > 0.0))
        {
            return QuadDouble(0.0);
        }
        QuadDouble r(1.0 / std::sqrt(a.x[0]));
        const QuadDouble half(a.x[0] * 0.5, a.x[1] * 0.5, a.x[2] * 0.5, a.x[3] * 0.5);  // exact
        for (int step = 0; step < 3; ++step)
        {
            r += (QuadDouble(0.5) - half * (r * r)) * r;
        }
        return r * a;
    }

    /// |a|.
    static QuadDouble abs(const QuadDouble &a) noexcept { return a.x[0] < 0.0 ? -a : a; }

    /// The value rounded to double: x[0] + x[1] (x[2], x[3] cannot change it but in ties).
    double toDouble() const noexcept { return x[0] + x[1]; }

    /// The value as a double-double: x[0] + (x[1] + x[2]).
    DoubleDouble toDoubleDouble() const noexcept { return DoubleDouble::quickTwoSum(x[0], x[1] + x[2]); }

    // ---- Comparisons (by value: component by component) ------------------------------

    friend bool operator<(const QuadDouble &a, const QuadDouble &b) noexcept
    {
        return a.x[0] < b.x[0] ||
               (a.x[0] == b.x[0] &&
                (a.x[1] < b.x[1] || (a.x[1] == b.x[1] && (a.x[2] < b.x[2] || (a.x[2] == b.x[2] && a.x[3] < b.x[3])))));
    }
    friend bool operator>(const QuadDouble &a, const QuadDouble &b) noexcept { return b < a; }
    friend bool operator<=(const QuadDouble &a, const QuadDouble &b) noexcept { return !(b < a); }
    friend bool operator>=(const QuadDouble &a, const QuadDouble &b) noexcept { return !(a < b); }
    friend bool operator==(const QuadDouble &a, const QuadDouble &b) noexcept
    {
        return a.x[0] == b.x[0] && a.x[1] == b.x[1] && a.x[2] == b.x[2] && a.x[3] == b.x[3];
    }
    friend bool operator!=(const QuadDouble &a, const QuadDouble &b) noexcept { return !(a == b); }

    /**
     * @brief Whether the arithmetic works as the error-free transformations
     *        need: a few results with exactly known values, the operands
     *        through volatile variables (as DoubleDouble::arithmeticIntact).
     */
    static bool arithmeticIntact() noexcept
    {
        volatile double oneV = 1.0, tinyV = 0x1p-150, threeV = 3.0, aV = 0x1.0000001p0;
        const double one = oneV, tiny = tinyV, three = threeV, a = aV;
        // (1 + 2^-150) - 1 = 2^-150 exactly: lost in double-double, kept in a quad-double.
        const QuadDouble sum = QuadDouble(one) + QuadDouble(tiny);
        const bool sumOk = sum.x[0] == 1.0 && sum.x[1] == 0x1p-150 && (sum - QuadDouble(one)).x[0] == 0x1p-150;
        // (1 + 2^-28)^4 = 1 + 2^-26 + 6 2^-56 + 2^-82 + 2^-112 exactly.
        const QuadDouble square = QuadDouble(a) * QuadDouble(a);
        const QuadDouble fourth = square * square;
        const QuadDouble exact = normalised(1.0 + 0x1p-26, 6.0 * 0x1p-56, 0x1p-82, 0x1p-112);
        const bool productOk = fourth == exact;
        // 3 (1/3) - 1 within a few 2^-212 of 0.
        const QuadDouble third = QuadDouble(one) / QuadDouble(three);
        const bool quotientOk = std::abs((third * QuadDouble(three) - QuadDouble(one)).x[0]) <= 0x1p-208;
        return DoubleDouble::arithmeticIntact() && sumOk && productOk && quotientOk;
    }

private:
    // ---- QD's building blocks (inline.h, qd_inline.h) --------------------------------

    /// s = fl(a + b), error = a + b - s, for |a| >= |b| (QD's quick_two_sum).
    static double quickTwoSum(double a, double b, double &error) noexcept
    {
        const DoubleDouble s = DoubleDouble::quickTwoSum(a, b);
        error = s.lo;
        return s.hi;
    }

    /// s = fl(a + b), error = a + b - s (QD's two_sum).
    static double twoSum(double a, double b, double &error) noexcept
    {
        const DoubleDouble s = DoubleDouble::twoSum(a, b);
        error = s.lo;
        return s.hi;
    }

    /// p = fl(a b), error = a b - p (QD's two_prod).
    static double twoProduct(double a, double b, double &error) noexcept
    {
        const DoubleDouble p = DoubleDouble::twoProduct(a, b);
        error = p.lo;
        return p.hi;
    }

    /// QD's three_sum: a + b + c into (a, b, c), a the leading part.
    static void threeSum(double &a, double &b, double &c) noexcept
    {
        double t2 = 0.0, t3 = 0.0;
        const double t1 = twoSum(a, b, t2);
        a = twoSum(c, t1, t3);
        b = twoSum(t2, t3, c);
    }

    /// QD's three_sum2: as threeSum, without the third part.
    static void threeSum2(double &a, double &b, double &c) noexcept
    {
        double t2 = 0.0, t3 = 0.0;
        const double t1 = twoSum(a, b, t2);
        a = twoSum(c, t1, t3);
        b = t2 + t3;
    }

    /// QD's quick_three_accum: adds c to the pair (a, b); returns what does not fit in two doubles (else 0).
    static double quickThreeAccumulate(double &a, double &b, double c) noexcept
    {
        double s = twoSum(b, c, b);
        s = twoSum(a, s, a);
        const bool aNonzero = (a != 0.0);
        const bool bNonzero = (b != 0.0);
        if (aNonzero && bNonzero)
        {
            return s;
        }
        if (!bNonzero)
        {
            b = a;
            a = s;
        }
        else
        {
            a = s;
        }
        return 0.0;
    }

    /// QD's renorm of four components.
    static void renorm(double &c0, double &c1, double &c2, double &c3) noexcept
    {
        double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
        if (std::isinf(c0))
        {
            return;
        }
        s0 = quickTwoSum(c2, c3, c3);
        s0 = quickTwoSum(c1, s0, c2);
        c0 = quickTwoSum(c0, s0, c1);
        s0 = c0;
        s1 = c1;
        if (s1 != 0.0)
        {
            s1 = quickTwoSum(s1, c2, s2);
            if (s2 != 0.0)
            {
                s2 = quickTwoSum(s2, c3, s3);
            }
            else
            {
                s1 = quickTwoSum(s1, c3, s2);
            }
        }
        else
        {
            s0 = quickTwoSum(s0, c2, s1);
            if (s1 != 0.0)
            {
                s1 = quickTwoSum(s1, c3, s2);
            }
            else
            {
                s0 = quickTwoSum(s0, c3, s1);
            }
        }
        c0 = s0;
        c1 = s1;
        c2 = s2;
        c3 = s3;
    }

    /// QD's renorm of five components into the first four.
    static void renorm(double &c0, double &c1, double &c2, double &c3, double &c4) noexcept
    {
        double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
        if (std::isinf(c0))
        {
            return;
        }
        s0 = quickTwoSum(c3, c4, c4);
        s0 = quickTwoSum(c2, s0, c3);
        s0 = quickTwoSum(c1, s0, c2);
        c0 = quickTwoSum(c0, s0, c1);
        s0 = quickTwoSum(c0, c1, s1);
        if (s1 != 0.0)
        {
            s1 = quickTwoSum(s1, c2, s2);
            if (s2 != 0.0)
            {
                s2 = quickTwoSum(s2, c3, s3);
                if (s3 != 0.0)
                {
                    s3 += c4;
                }
                else
                {
                    s2 += c4;
                }
            }
            else
            {
                s1 = quickTwoSum(s1, c3, s2);
                if (s2 != 0.0)
                {
                    s2 = quickTwoSum(s2, c4, s3);
                }
                else
                {
                    s1 = quickTwoSum(s1, c4, s2);
                }
            }
        }
        else
        {
            s0 = quickTwoSum(s0, c2, s1);
            if (s1 != 0.0)
            {
                s1 = quickTwoSum(s1, c3, s2);
                if (s2 != 0.0)
                {
                    s2 = quickTwoSum(s2, c4, s3);
                }
                else
                {
                    s1 = quickTwoSum(s1, c4, s2);
                }
            }
            else
            {
                s0 = quickTwoSum(s0, c3, s1);
                if (s1 != 0.0)
                {
                    s1 = quickTwoSum(s1, c4, s2);
                }
                else
                {
                    s0 = quickTwoSum(s0, c4, s1);
                }
            }
        }
        c0 = s0;
        c1 = s1;
        c2 = s2;
        c3 = s3;
    }
};

}  // namespace EigenExa
