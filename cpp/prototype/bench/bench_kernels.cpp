// Step B3.6 (optimisation.md, 6.2.6, E4): the cost of route P's kernels.
//
// The kernels of prototype/penta.py, written once over a number type Real
// and timed for Real = double, double-double (with std::fma), quad-double
// (step B3.7, 1a) and __float128, one shift at a time; the count also for
// 16 shifts at once in double precision (countBatch):
//
//   count      eliminate T - x I, counting the eigenvalues below x
//   factorise  the same, keeping the factors
//   solve      (T - x I) y = b with the factors
//   rayleigh   T z, z^T T z and z^T z
//
// and (step B3.7, 1d) one step of residual inverse iteration: the solve in
// double-double, everything else in quad-double (refinementA/B/C).
//
// Output: nanoseconds per row of T for each kernel and type, for a small n
// (everything in cache) and a large n (the factors of one shift do not fit
// into the cache), and from these the estimated time of the stage.
//
// Build: see Makefile. The double-double type needs IEEE arithmetic as
// written: no -ffast-math, no icpx default (-fp-model=fast); the program
// checks this at start.

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

using Index = std::int64_t;

// --------------------------------------------------------------------------
// Double-double numbers (as prototype/dd.py; products with std::fma)
// --------------------------------------------------------------------------

struct DoubleDouble
{
    double hi = 0.0;
    double lo = 0.0;

    DoubleDouble() = default;
    DoubleDouble(double value) : hi(value) {}
    DoubleDouble(double high, double low) : hi(high), lo(low) {}

    static DoubleDouble twoSum(double a, double b)
    {
        const double s = a + b;
        const double v = s - a;
        return {s, (a - (s - v)) + (b - v)};
    }

    static DoubleDouble quickTwoSum(double a, double b)
    {
        const double s = a + b;
        return {s, b - (s - a)};
    }

    static DoubleDouble twoProd(double a, double b)
    {
        const double p = a * b;
        return {p, std::fma(a, b, -p)};
    }

    DoubleDouble operator-() const { return {-hi, -lo}; }

    friend DoubleDouble operator+(const DoubleDouble &a, const DoubleDouble &b)
    {
        DoubleDouble s = twoSum(a.hi, b.hi);
        const DoubleDouble t = twoSum(a.lo, b.lo);
        s = quickTwoSum(s.hi, s.lo + t.hi);
        return quickTwoSum(s.hi, s.lo + t.lo);
    }

    friend DoubleDouble operator-(const DoubleDouble &a, const DoubleDouble &b) { return a + (-b); }

    friend DoubleDouble operator*(const DoubleDouble &a, const DoubleDouble &b)
    {
        const DoubleDouble p = twoProd(a.hi, b.hi);
        return quickTwoSum(p.hi, p.lo + (a.hi * b.lo + a.lo * b.hi));
    }

    friend DoubleDouble operator/(const DoubleDouble &a, const DoubleDouble &b)
    {
        const double q1 = a.hi / b.hi;
        DoubleDouble r = a - b * DoubleDouble(q1);
        const double q2 = r.hi / b.hi;
        r = r - b * DoubleDouble(q2);
        const double q3 = r.hi / b.hi;
        const DoubleDouble q = quickTwoSum(q1, q2);
        return q + DoubleDouble(q3);
    }

    friend bool operator<(const DoubleDouble &a, const DoubleDouble &b)
    {
        return a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo);
    }
    friend bool operator>(const DoubleDouble &a, const DoubleDouble &b) { return b < a; }
    friend bool operator==(const DoubleDouble &a, const DoubleDouble &b) { return a.hi == b.hi && a.lo == b.lo; }
};

inline double toDouble(double x) { return x; }
inline double toDouble(const DoubleDouble &x) { return x.hi + x.lo; }

// --------------------------------------------------------------------------
// Quad-double numbers (step B3.7, 1a): the accurate operations of the QD
// library by Y. Hida, X. S. Li and D. H. Bailey (QD 2.3, qd_inline.h and
// qd_real.cpp; modified BSD licence of LBNL), transcribed: ieee_add,
// accurate_mul, accurate_div and the renormalisations. QD's default
// addition ("sloppy_add") is not used: it has no error bound under
// cancellation, on which the count and the solve depend. Products with
// std::fma, as the double-double type.
// --------------------------------------------------------------------------

namespace qd
{
inline double quickTwoSum(double a, double b, double &error)
{
    const double s = a + b;
    error = b - (s - a);
    return s;
}

inline double twoSum(double a, double b, double &error)
{
    const double s = a + b;
    const double bb = s - a;
    error = (a - (s - bb)) + (b - bb);
    return s;
}

inline double twoProd(double a, double b, double &error)
{
    const double p = a * b;
    error = std::fma(a, b, -p);
    return p;
}

inline void threeSum(double &a, double &b, double &c)
{
    double t1, t2, t3;
    t1 = twoSum(a, b, t2);
    a = twoSum(c, t1, t3);
    b = twoSum(t2, t3, c);
}

inline void threeSum2(double &a, double &b, double &c)
{
    double t1, t2, t3;
    t1 = twoSum(a, b, t2);
    a = twoSum(c, t1, t3);
    b = t2 + t3;
}

inline void renorm(double &c0, double &c1, double &c2, double &c3)
{
    double s0, s1, s2 = 0.0, s3 = 0.0;
    if (std::isinf(c0)) return;
    s0 = quickTwoSum(c2, c3, c3);
    s0 = quickTwoSum(c1, s0, c2);
    c0 = quickTwoSum(c0, s0, c1);
    s0 = c0;
    s1 = c1;
    if (s1 != 0.0)
    {
        s1 = quickTwoSum(s1, c2, s2);
        if (s2 != 0.0)
            s2 = quickTwoSum(s2, c3, s3);
        else
            s1 = quickTwoSum(s1, c3, s2);
    }
    else
    {
        s0 = quickTwoSum(s0, c2, s1);
        if (s1 != 0.0)
            s1 = quickTwoSum(s1, c3, s2);
        else
            s0 = quickTwoSum(s0, c3, s1);
    }
    c0 = s0;
    c1 = s1;
    c2 = s2;
    c3 = s3;
}

inline void renorm(double &c0, double &c1, double &c2, double &c3, double &c4)
{
    double s0, s1, s2 = 0.0, s3 = 0.0;
    if (std::isinf(c0)) return;
    s0 = quickTwoSum(c3, c4, c4);
    s0 = quickTwoSum(c2, s0, c3);
    s0 = quickTwoSum(c1, s0, c2);
    c0 = quickTwoSum(c0, s0, c1);
    s0 = c0;
    s1 = c1;
    s0 = quickTwoSum(c0, c1, s1);
    if (s1 != 0.0)
    {
        s1 = quickTwoSum(s1, c2, s2);
        if (s2 != 0.0)
        {
            s2 = quickTwoSum(s2, c3, s3);
            if (s3 != 0.0)
                s3 += c4;
            else
                s2 += c4;
        }
        else
        {
            s1 = quickTwoSum(s1, c3, s2);
            if (s2 != 0.0)
                s2 = quickTwoSum(s2, c4, s3);
            else
                s1 = quickTwoSum(s1, c4, s2);
        }
    }
    else
    {
        s0 = quickTwoSum(s0, c2, s1);
        if (s1 != 0.0)
        {
            s1 = quickTwoSum(s1, c3, s2);
            if (s2 != 0.0)
                s2 = quickTwoSum(s2, c4, s3);
            else
                s1 = quickTwoSum(s1, c4, s2);
        }
        else
        {
            s0 = quickTwoSum(s0, c3, s1);
            if (s1 != 0.0)
                s1 = quickTwoSum(s1, c4, s2);
            else
                s0 = quickTwoSum(s0, c4, s1);
        }
    }
    c0 = s0;
    c1 = s1;
    c2 = s2;
    c3 = s3;
}

/// Adds c to the double-double (a, b); returns what does not fit (QD's quick_three_accum).
inline double quickThreeAccum(double &a, double &b, double c)
{
    double s = twoSum(b, c, b);
    s = twoSum(a, s, a);
    const bool za = (a != 0.0);
    const bool zb = (b != 0.0);
    if (za && zb) return s;
    if (!zb)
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
}  // namespace qd

struct QuadDouble
{
    double x[4] = {0.0, 0.0, 0.0, 0.0};

    QuadDouble() = default;
    QuadDouble(double value) : x{value, 0.0, 0.0, 0.0} {}
    QuadDouble(double x0, double x1, double x2, double x3) : x{x0, x1, x2, x3} {}

    QuadDouble operator-() const { return {-x[0], -x[1], -x[2], -x[3]}; }

    /// QD's ieee_add.
    friend QuadDouble operator+(const QuadDouble &a, const QuadDouble &b)
    {
        int i = 0, j = 0, k = 0;
        double s, t, u, v;
        double r[4] = {0.0, 0.0, 0.0, 0.0};
        if (std::abs(a.x[i]) > std::abs(b.x[j]))
            u = a.x[i++];
        else
            u = b.x[j++];
        if (std::abs(a.x[i]) > std::abs(b.x[j]))
            v = a.x[i++];
        else
            v = b.x[j++];
        u = qd::quickTwoSum(u, v, v);
        while (k < 4)
        {
            if (i >= 4 && j >= 4)
            {
                r[k] = u;
                if (k < 3) r[++k] = v;
                break;
            }
            if (i >= 4)
                t = b.x[j++];
            else if (j >= 4)
                t = a.x[i++];
            else if (std::abs(a.x[i]) > std::abs(b.x[j]))
                t = a.x[i++];
            else
                t = b.x[j++];
            s = qd::quickThreeAccum(u, v, t);
            if (s != 0.0) r[k++] = s;
        }
        for (k = i; k < 4; k++) r[3] += a.x[k];
        for (k = j; k < 4; k++) r[3] += b.x[k];
        qd::renorm(r[0], r[1], r[2], r[3]);
        return {r[0], r[1], r[2], r[3]};
    }

    friend QuadDouble operator-(const QuadDouble &a, const QuadDouble &b) { return a + (-b); }

    /// QD's quad-double times double.
    friend QuadDouble operator*(const QuadDouble &a, double b)
    {
        double p0, p1, p2, p3, q0, q1, q2, s0, s1, s2, s3, s4;
        p0 = qd::twoProd(a.x[0], b, q0);
        p1 = qd::twoProd(a.x[1], b, q1);
        p2 = qd::twoProd(a.x[2], b, q2);
        p3 = a.x[3] * b;
        s0 = p0;
        s1 = qd::twoSum(q0, p1, s2);
        qd::threeSum(s2, q1, p2);
        qd::threeSum2(q1, q2, p3);
        s3 = q1;
        s4 = q2 + p2;
        qd::renorm(s0, s1, s2, s3, s4);
        return {s0, s1, s2, s3};
    }

    /// QD's accurate_mul.
    friend QuadDouble operator*(const QuadDouble &a, const QuadDouble &b)
    {
        double p0, p1, p2, p3, p4, p5, q0, q1, q2, q3, q4, q5;
        double p6, p7, p8, p9, q6, q7, q8, q9, r0, r1, t0, t1, s0, s1, s2;
        p0 = qd::twoProd(a.x[0], b.x[0], q0);
        p1 = qd::twoProd(a.x[0], b.x[1], q1);
        p2 = qd::twoProd(a.x[1], b.x[0], q2);
        p3 = qd::twoProd(a.x[0], b.x[2], q3);
        p4 = qd::twoProd(a.x[1], b.x[1], q4);
        p5 = qd::twoProd(a.x[2], b.x[0], q5);
        qd::threeSum(p1, p2, q0);
        qd::threeSum(p2, q1, q2);
        qd::threeSum(p3, p4, p5);
        s0 = qd::twoSum(p2, p3, t0);
        s1 = qd::twoSum(q1, p4, t1);
        s2 = q2 + p5;
        s1 = qd::twoSum(s1, t0, t0);
        s2 += (t0 + t1);
        p6 = qd::twoProd(a.x[0], b.x[3], q6);
        p7 = qd::twoProd(a.x[1], b.x[2], q7);
        p8 = qd::twoProd(a.x[2], b.x[1], q8);
        p9 = qd::twoProd(a.x[3], b.x[0], q9);
        q0 = qd::twoSum(q0, q3, q3);
        q4 = qd::twoSum(q4, q5, q5);
        p6 = qd::twoSum(p6, p7, p7);
        p8 = qd::twoSum(p8, p9, p9);
        t0 = qd::twoSum(q0, q4, t1);
        t1 += (q3 + q5);
        r0 = qd::twoSum(p6, p8, r1);
        r1 += (p7 + p9);
        q3 = qd::twoSum(t0, r0, q4);
        q4 += (t1 + r1);
        t0 = qd::twoSum(q3, s1, t1);
        t1 += q4;
        t1 += a.x[1] * b.x[3] + a.x[2] * b.x[2] + a.x[3] * b.x[1] + q6 + q7 + q8 + q9 + s2;
        qd::renorm(p0, p1, s0, t0, t1);
        return {p0, p1, s0, t0};
    }

    /// QD's accurate_div.
    friend QuadDouble operator/(const QuadDouble &a, const QuadDouble &b)
    {
        const double q0 = a.x[0] / b.x[0];
        QuadDouble r = a - b * q0;
        const double q1 = r.x[0] / b.x[0];
        r = r - b * q1;
        const double q2 = r.x[0] / b.x[0];
        r = r - b * q2;
        const double q3 = r.x[0] / b.x[0];
        r = r - b * q3;
        double q4 = r.x[0] / b.x[0];
        double c0 = q0, c1 = q1, c2 = q2, c3 = q3;
        qd::renorm(c0, c1, c2, c3, q4);
        return {c0, c1, c2, c3};
    }

    friend bool operator<(const QuadDouble &a, const QuadDouble &b)
    {
        return a.x[0] < b.x[0] ||
               (a.x[0] == b.x[0] &&
                (a.x[1] < b.x[1] || (a.x[1] == b.x[1] && (a.x[2] < b.x[2] || (a.x[2] == b.x[2] && a.x[3] < b.x[3])))));
    }
    friend bool operator>(const QuadDouble &a, const QuadDouble &b) { return b < a; }
    friend bool operator==(const QuadDouble &a, const QuadDouble &b)
    {
        return a.x[0] == b.x[0] && a.x[1] == b.x[1] && a.x[2] == b.x[2] && a.x[3] == b.x[3];
    }
};

inline double toDouble(const QuadDouble &x) { return x.x[0] + x.x[1]; }
#ifdef __SIZEOF_FLOAT128__
using Quad = __float128;
inline double toDouble(Quad x) { return static_cast<double>(x); }
#endif

template <class Real>
inline Real absolute(const Real &x)
{
    return x < Real(0.0) ? -x : x;
}

// --------------------------------------------------------------------------
// The kernels (prototype/penta.py: eliminate, solve, apply)
// --------------------------------------------------------------------------

/// The symmetric pentadiagonal T: d[i] = T(i,i), e[i] = T(i,i+1), f[i] = T(i,i+2).
struct Penta
{
    std::vector<double> d, e, f;
    Index size() const { return static_cast<Index>(d.size()); }
};

/// The elimination of T - x I, kept for solve(): see penta.py, class Factors.
template <class Real>
struct Factors
{
    std::vector<Real> upper;            ///< 5 per row: the pivotal row r, columns r .. r+4
    std::vector<Real> multiplier;       ///< 2 per row: against the pivotal rows r-2, r-1
    std::vector<std::uint8_t> swapped;  ///< 2 per row

    explicit Factors(Index n)
        : upper(static_cast<std::size_t>(5 * n)), multiplier(static_cast<std::size_t>(2 * n)),
          swapped(static_cast<std::size_t>(2 * n))
    {
    }
};

/**
 * Gaussian elimination of T - x I with row interchanges (Martin and
 * Wilkinson's arrangement; penta.py, eliminate). Returns the number of
 * eigenvalues of T below x; keeps the factors if @p factors is not null.
 */
template <class Real>
Index eliminate(const Penta &t, const Real &x, const Real &pivmin, Factors<Real> *factors)
{
    const Index n = t.size();
    const Real zero(0.0);
    Real pivotal[3][5];  // the pivotal rows r-2, r-1 (and r), by row index mod 3
    for (auto &row : pivotal)
    {
        for (Real &value : row)
        {
            value = zero;
        }
    }
    Index below = 0;
    for (Index r = 0; r < n; ++r)
    {
        Real row[7] = {Real(r >= 2 ? t.f[r - 2] : 0.0), Real(r >= 1 ? t.e[r - 1] : 0.0), Real(t.d[r]) - x,
                       Real(t.e[r]), Real(t.f[r]), zero, zero};
        Real *p2 = pivotal[(r + 1) % 3];  // row r-2
        Real *p1 = pivotal[(r + 2) % 3];  // row r-1
        bool ratioNegative = (p1[0] < zero) != (p2[0] < zero);
        for (int k = 0; k < 2; ++k)
        {
            if (r < 2 - k)
            {
                continue;
            }
            Real *pivot = k == 0 ? p2 : p1;
            const bool swap = absolute(row[k]) > absolute(pivot[0]);
            // Written without a branch: which row is larger is unpredictable.
            for (int c = 0; c < 5; ++c)
            {
                const Real larger = swap ? row[k + c] : pivot[c];
                row[k + c] = swap ? pivot[c] : row[k + c];
                pivot[c] = larger;
            }
            ratioNegative = ratioNegative != swap;
            Real m = zero;
            if (!(pivot[0] == zero))
            {
                m = row[k] / pivot[0];
                for (int c = 1; c < 5; ++c)
                {
                    row[k + c] = row[k + c] - m * pivot[c];
                }
            }
            if (factors)
            {
                factors->swapped[2 * r + k] = swap;
                factors->multiplier[2 * r + k] = m;
            }
        }
        if (row[2] == zero)
        {
            row[2] = pivmin;
        }
        ratioNegative = (ratioNegative != ((p1[0] < zero) != (p2[0] < zero))) != (row[2] < zero);
        below += ratioNegative;

        if (factors && r >= 2)  // row r-2 is final now
        {
            for (int c = 0; c < 5; ++c)
            {
                factors->upper[5 * (r - 2) + c] = p2[c];
            }
        }
        Real *current = pivotal[r % 3];
        for (int c = 0; c < 5; ++c)
        {
            current[c] = row[2 + c];
        }
    }
    if (factors)
    {
        for (Index r = std::max<Index>(n - 2, 0); r < n; ++r)
        {
            for (int c = 0; c < 5; ++c)
            {
                factors->upper[5 * r + c] = pivotal[r % 3][c];
            }
        }
    }
    return below;
}

/**
 * The count for kBatch shifts at once, in double precision: the same
 * arithmetic as eliminate(), every statement a loop over the shifts, so
 * that the compiler can use SIMD registers (as penta.py does with arrays).
 * The elimination of one shift is a chain of dependent operations with two
 * divisions per row; several shifts side by side fill the time in which
 * one alone would wait for its divisions.
 */
constexpr int kBatch = 16;

void countBatch(const Penta &t, const double *x, double pivmin, Index *below)
{
    const Index n = t.size();
    double pivotal[3][5][kBatch] = {};
    double row[7][kBatch];
    bool ratioNegative[kBatch];
    for (int s = 0; s < kBatch; ++s)
    {
        below[s] = 0;
    }
    for (Index r = 0; r < n; ++r)
    {
        double(*p2)[kBatch] = pivotal[(r + 1) % 3];
        double(*p1)[kBatch] = pivotal[(r + 2) % 3];
        const double f2 = r >= 2 ? t.f[r - 2] : 0.0, e1 = r >= 1 ? t.e[r - 1] : 0.0;
        for (int s = 0; s < kBatch; ++s)
        {
            row[0][s] = f2;
            row[1][s] = e1;
            row[2][s] = t.d[r] - x[s];
            row[3][s] = t.e[r];
            row[4][s] = t.f[r];
            row[5][s] = 0.0;
            row[6][s] = 0.0;
            ratioNegative[s] = (p1[0][s] < 0.0) != (p2[0][s] < 0.0);
        }
        for (int k = 0; k < 2; ++k)
        {
            if (r < 2 - k)
            {
                continue;
            }
            double(*pivot)[kBatch] = k == 0 ? p2 : p1;
            for (int s = 0; s < kBatch; ++s)
            {
                const bool swap = std::fabs(row[k][s]) > std::fabs(pivot[0][s]);
                for (int c = 0; c < 5; ++c)
                {
                    const double larger = swap ? row[k + c][s] : pivot[c][s];
                    row[k + c][s] = swap ? pivot[c][s] : row[k + c][s];
                    pivot[c][s] = larger;
                }
                ratioNegative[s] = ratioNegative[s] != swap;
                const bool singular = pivot[0][s] == 0.0;
                const double m = singular ? 0.0 : row[k][s] / (singular ? 1.0 : pivot[0][s]);
                for (int c = 1; c < 5; ++c)
                {
                    row[k + c][s] -= m * pivot[c][s];
                }
            }
        }
        double(*current)[kBatch] = pivotal[r % 3];
        for (int s = 0; s < kBatch; ++s)
        {
            const double pivotValue = row[2][s] == 0.0 ? pivmin : row[2][s];
            const bool negative = (ratioNegative[s] != ((p1[0][s] < 0.0) != (p2[0][s] < 0.0))) != (pivotValue < 0.0);
            below[s] += negative;
            current[0][s] = pivotValue;
            for (int c = 1; c < 5; ++c)
            {
                current[c][s] = row[2 + c][s];
            }
        }
    }
}

/// Solves (T - x I) y = b in place in b (penta.py, solve).
template <class Real>
void solve(const Factors<Real> &factors, std::vector<Real> &b)
{
    const Index n = static_cast<Index>(b.size());
    for (Index r = 0; r < n; ++r)
    {
        for (int k = 0; k < 2; ++k)
        {
            const Index j = r - 2 + k;
            if (j < 0)
            {
                continue;
            }
            if (factors.swapped[2 * r + k])
            {
                std::swap(b[r], b[j]);
            }
            b[r] = b[r] - factors.multiplier[2 * r + k] * b[j];
        }
    }
    for (Index r = n - 1; r >= 0; --r)
    {
        Real value = b[r];
        for (Index c = 1; c < 5 && r + c < n; ++c)
        {
            value = value - factors.upper[5 * r + c] * b[r + c];
        }
        b[r] = value / factors.upper[5 * r];
    }
}

/// z^T T z and z^T z, with T z formed on the way (penta.py: apply, column_dot).
template <class Real>
void rayleigh(const Penta &t, const std::vector<Real> &z, Real &zTz, Real &zz)
{
    const Index n = t.size();
    zTz = Real(0.0);
    zz = Real(0.0);
    for (Index r = 0; r < n; ++r)
    {
        Real y = Real(t.d[r]) * z[r];
        if (r >= 1) y = y + Real(t.e[r - 1]) * z[r - 1];
        if (r >= 2) y = y + Real(t.f[r - 2]) * z[r - 2];
        if (r + 1 < n) y = y + Real(t.e[r]) * z[r + 1];
        if (r + 2 < n) y = y + Real(t.f[r]) * z[r + 2];
        zTz = zTz + z[r] * y;
        zz = zz + z[r] * z[r];
    }
}

// --------------------------------------------------------------------------
// Step B3.7, 1d: residual inverse iteration (prototype/layers.py,
// refined_vector)
//     x := x - M^-1 (T x - rho x),   M = T - sigma I,
// with M factorised and solved in double-double and the rest in
// quad-double. One step is three passes over x around the solve:
//   refinementA  x := c x (the scaling left by the previous step),
//                y = T x, x^T y and x^T x
//   refinementB  r = y - rho x with rho = x^T y / x^T x; b = r rounded to
//                double-double (the solve's right-hand side); ||r||^2 in double
//   refinementC  x := x - delta (delta: the solve's result); ||x||^2 in double,
//                from which the next step's c = 1 / ||x||
// T's entries are doubles, so T x takes quad-double times double (the
// rayleigh kernel above converts them to quad-double instead).
// --------------------------------------------------------------------------

struct Refinement
{
    std::vector<QuadDouble> x, y;
    std::vector<DoubleDouble> b;  ///< r, then delta (the solve works in place)
    QuadDouble xy, xx, rho;
    double scale = 1.0;           ///< c of refinementA
    double rr = 0.0;              ///< ||r||^2 of refinementB

    explicit Refinement(Index n)
        : x(static_cast<std::size_t>(n)), y(static_cast<std::size_t>(n)), b(static_cast<std::size_t>(n))
    {
    }
};

inline void refinementA(const Penta &t, Refinement &state)
{
    const Index n = t.size();
    std::vector<QuadDouble> &x = state.x;
    for (Index r = 0; r < n; ++r)
    {
        x[r] = x[r] * state.scale;
    }
    QuadDouble xy(0.0), xx(0.0);
    for (Index r = 0; r < n; ++r)
    {
        QuadDouble y = x[r] * t.d[r];
        if (r >= 1) y = y + x[r - 1] * t.e[r - 1];
        if (r >= 2) y = y + x[r - 2] * t.f[r - 2];
        if (r + 1 < n) y = y + x[r + 1] * t.e[r];
        if (r + 2 < n) y = y + x[r + 2] * t.f[r];
        state.y[r] = y;
        xy = xy + x[r] * y;
        xx = xx + x[r] * x[r];
    }
    state.xy = xy;
    state.xx = xx;
}

inline void refinementB(Refinement &state)
{
    const Index n = static_cast<Index>(state.x.size());
    state.rho = state.xy / state.xx;
    double rr = 0.0;
    for (Index r = 0; r < n; ++r)
    {
        const QuadDouble value = state.y[r] - state.rho * state.x[r];
        state.b[r] = DoubleDouble(value.x[0], value.x[1]);
        rr += value.x[0] * value.x[0];
    }
    state.rr = rr;
}

inline void refinementC(Refinement &state)
{
    const Index n = static_cast<Index>(state.x.size());
    double xx = 0.0;
    for (Index r = 0; r < n; ++r)
    {
        state.x[r] = state.x[r] - QuadDouble(state.b[r].hi, state.b[r].lo, 0.0, 0.0);
        xx += state.x[r].x[0] * state.x[r].x[0];
    }
    state.scale = 1.0 / std::sqrt(xx);
}

// --------------------------------------------------------------------------
// Checks and timing
// --------------------------------------------------------------------------

static Penta randomPenta(Index n, unsigned seed)
{
    std::mt19937_64 generator(seed);
    std::uniform_real_distribution<double> uniform(-1.0, 1.0);
    Penta t;
    t.d.resize(static_cast<std::size_t>(n));
    t.e.resize(static_cast<std::size_t>(n));
    t.f.resize(static_cast<std::size_t>(n));
    for (Index i = 0; i < n; ++i)
    {
        t.d[i] = uniform(generator);
        t.e[i] = i + 1 < n ? uniform(generator) : 0.0;
        t.f[i] = i + 2 < n ? uniform(generator) : 0.0;
    }
    return t;
}

static double now()
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

struct Times
{
    double count = 0.0, factorise = 0.0, solve = 0.0, rayleigh = 0.0;  // ns per row
    double residual = 0.0;                                            // of the solves, relative
    Index checksum = 0;
};

/// Times the kernels for one type on one matrix; shifts spread over the spectrum.
template <class Real>
Times measure(const Penta &t, double seconds)
{
    const Index n = t.size();
    const Real pivmin(1e-300);
    std::mt19937_64 generator(7);
    std::uniform_real_distribution<double> shift(-3.0, 3.0);
    Times times;
    Factors<Real> factors(n);
    std::vector<Real> b(static_cast<std::size_t>(n)), y;

    auto run = [&](auto &&kernel) {
        Index calls = 0;
        const double start = now();
        double elapsed = 0.0;
        do
        {
            kernel();
            ++calls;
            elapsed = now() - start;
        } while (elapsed < seconds);
        return 1e9 * elapsed / (static_cast<double>(calls) * static_cast<double>(n));
    };

    times.count = run([&] { times.checksum += eliminate<Real>(t, Real(shift(generator)), pivmin, nullptr); });
    times.factorise = run([&] { times.checksum += eliminate<Real>(t, Real(shift(generator)), pivmin, &factors); });

    // One more factorisation with a known shift, for the solve and its residual.
    const Real x(0.3);
    eliminate<Real>(t, x, pivmin, &factors);
    for (Index i = 0; i < n; ++i)
    {
        b[i] = Real(std::sin(0.7 * static_cast<double>(i) + 0.1));
    }
    y = b;
    solve(factors, y);
    double worst = 0.0, scale = 0.0;
    for (Index r = 0; r < n; ++r)  // residual b - (T - x I) y, in Real
    {
        Real value = b[r] - (Real(t.d[r]) - x) * y[r];
        if (r >= 1) value = value - Real(t.e[r - 1]) * y[r - 1];
        if (r >= 2) value = value - Real(t.f[r - 2]) * y[r - 2];
        if (r + 1 < n) value = value - Real(t.e[r]) * y[r + 1];
        if (r + 2 < n) value = value - Real(t.f[r]) * y[r + 2];
        worst = std::max(worst, std::fabs(toDouble(value)));
        scale = std::max(scale, std::fabs(toDouble(y[r])));
    }
    times.residual = worst / (4.0 * scale);

    std::vector<Real> work = b;
    times.solve = run([&] {
        work = b;
        solve(factors, work);
    });
    Real zTz, zz;
    double sink = 0.0;
    times.rayleigh = run([&] {
        rayleigh(t, y, zTz, zz);
        sink += toDouble(zTz);
    });
    times.checksum += static_cast<Index>(sink != sink);
    return times;
}

/// Aborts if the compiler has broken the error-free transformations.
static void checkArithmetic()
{
    volatile double one = 1.0, tiny = 1e-20, three = 3.0;
    const DoubleDouble sum = DoubleDouble(one) + DoubleDouble(tiny);
    const DoubleDouble back = sum - DoubleDouble(one);
    const DoubleDouble third = DoubleDouble(one) / DoubleDouble(three);
    const DoubleDouble error = third * DoubleDouble(three) - DoubleDouble(one);
    volatile double tinier = 0x1p-200;
    const QuadDouble sumQ = QuadDouble(one) + QuadDouble(tinier);
    const QuadDouble backQ = sumQ - QuadDouble(one);
    const QuadDouble thirdQ = QuadDouble(one) / QuadDouble(three);
    const QuadDouble errorQ = thirdQ * QuadDouble(three) - QuadDouble(one);
    if (toDouble(back) != tiny || std::fabs(toDouble(error)) > 1e-31 || toDouble(backQ) != tinier ||
        std::fabs(toDouble(errorQ)) > 1e-62)
    {
        std::printf("FAILED: double-double or quad-double arithmetic is broken; build without -ffast-math, "
                    "and with -fp-model=precise for icpx\n");
        std::exit(1);
    }
}

/// The counts of the three types must agree on shifts away from eigenvalues.
static bool checkCounts(const Penta &t)
{
    std::mt19937_64 generator(3);
    std::uniform_real_distribution<double> shift(-3.0, 3.0);
    bool ok = true;
    for (int i = 0; i < 200; ++i)
    {
        const double x = shift(generator);
        const Index a = eliminate<double>(t, x, 1e-300, nullptr);
        const Index b = eliminate<DoubleDouble>(t, DoubleDouble(x), DoubleDouble(1e-300), nullptr);
        const Index c = eliminate<QuadDouble>(t, QuadDouble(x), QuadDouble(1e-300), nullptr);
        ok = ok && a == b && a == c;
#ifdef __SIZEOF_FLOAT128__
        ok = ok && a == eliminate<Quad>(t, Quad(x), Quad(1e-300), nullptr);
#endif
    }
    for (int i = 0; i < 20; ++i)  // the batched count against the plain one
    {
        double x[kBatch];
        Index below[kBatch];
        for (double &value : x)
        {
            value = shift(generator);
        }
        countBatch(t, x, 1e-300, below);
        for (int s = 0; s < kBatch; ++s)
        {
            ok = ok && below[s] == eliminate<double>(t, x[s], 1e-300, nullptr);
        }
    }
    return ok;
}

/// Nanoseconds per row and shift of countBatch().
static double measureBatch(const Penta &t, double seconds)
{
    std::mt19937_64 generator(7);
    std::uniform_real_distribution<double> shift(-3.0, 3.0);
    double x[kBatch];
    Index below[kBatch];
    Index calls = 0, sum = 0;
    const double start = now();
    double elapsed = 0.0;
    do
    {
        for (double &value : x)
        {
            value = shift(generator);
        }
        countBatch(t, x, 1e-300, below);
        sum += below[0];
        ++calls;
        elapsed = now() - start;
    } while (elapsed < seconds);
    volatile Index sink = sum;
    (void)sink;
    return 1e9 * elapsed / (static_cast<double>(calls) * static_cast<double>(t.size()) * kBatch);
}

struct RefinementTimes
{
    double a = 0.0, b = 0.0, c = 0.0;  // ns per row
    std::vector<double> residuals;      // ||T x - rho x|| / ||T||_1 after each step (check)
};

/**
 * Step B3.7, 1d: the middle eigenvalue of T to about 2^-95 ||T|| by bisection
 * with counts in double-double, M = T - sigma I factorised in double-double
 * at its midpoint, then steps of residual inverse iteration from a random
 * start; the residuals must fall to quad-double level within a few steps.
 * Then the three passes are timed.
 */
static RefinementTimes measureRefinement(const Penta &t, double seconds)
{
    const Index n = t.size();
    double norm = 0.0;
    for (Index r = 0; r < n; ++r)
    {
        double row = std::fabs(t.d[r]);
        if (r >= 1) row += std::fabs(t.e[r - 1]);
        if (r >= 2) row += std::fabs(t.f[r - 2]);
        if (r + 1 < n) row += std::fabs(t.e[r]);
        if (r + 2 < n) row += std::fabs(t.f[r]);
        norm = std::max(norm, row);
    }
    const DoubleDouble pivmin(norm * 1e-200);
    DoubleDouble low(-norm), high(norm);
    const Index index = n / 2;
    while (toDouble(high - low) > norm * std::ldexp(1.0, -95))
    {
        const DoubleDouble mid = low + (high - low) * DoubleDouble(0.5);
        if (eliminate<DoubleDouble>(t, mid, pivmin, nullptr) > index)
            high = mid;
        else
            low = mid;
    }
    Factors<DoubleDouble> factors(n);
    eliminate<DoubleDouble>(t, low + (high - low) * DoubleDouble(0.5), pivmin, &factors);

    Refinement state(n);
    std::mt19937_64 generator(11);
    std::uniform_real_distribution<double> uniform(-1.0, 1.0);
    for (QuadDouble &value : state.x)
    {
        value = QuadDouble(uniform(generator));
    }
    RefinementTimes times;
    for (int step = 0; step < 6; ++step)
    {
        refinementA(t, state);
        refinementB(state);
        times.residuals.push_back(std::sqrt(state.rr / toDouble(state.xx)) / norm);
        solve(factors, state.b);
        refinementC(state);
    }

    // Timing: the passes on a fixed state (x is restored after refinementC).
    auto run = [&](auto &&kernel) {
        Index calls = 0;
        const double start = now();
        double elapsed = 0.0;
        do
        {
            kernel();
            ++calls;
            elapsed = now() - start;
        } while (elapsed < seconds);
        return 1e9 * elapsed / (static_cast<double>(calls) * static_cast<double>(n));
    };
    state.scale = 1.0;
    times.a = run([&] { refinementA(t, state); });
    times.b = run([&] { refinementB(state); });
    const std::vector<QuadDouble> x = state.x;
    const std::vector<DoubleDouble> delta = state.b;
    times.c = run([&] {
        refinementC(state);
        state.x = x;
    });
    // refinementC's copy-back is part of its time above: subtract a copy alone.
    const double copy = run([&] { state.x = x; });
    times.c -= copy;
    state.b = delta;
    return times;
}

static void print(const char *type, const Times &small, const Times &large)
{
    std::printf("%-14s %8.1f %8.1f | %8.1f %8.1f | %8.1f %8.1f | %8.1f %8.1f | %9.1e\n", type, small.count,
                large.count, small.factorise, large.factorise, small.solve, large.solve, small.rayleigh,
                large.rayleigh, std::max(small.residual, large.residual));
}

#ifndef BENCH_KERNELS_NO_MAIN  // float128_diag.cpp includes this file for its kernels
int main(int argc, char **argv)
{
    const Index nSmall = argc > 1 ? std::atoll(argv[1]) : 2000;
    const Index nLarge = argc > 2 ? std::atoll(argv[2]) : 500000;
    const double seconds = argc > 3 ? std::atof(argv[3]) : 0.5;

    checkArithmetic();
    const Penta small = randomPenta(nSmall, 1);
    const Penta large = randomPenta(nLarge, 2);
    const bool countsAgree = checkCounts(small) && checkCounts(randomPenta(300, 5));
    std::printf("counts of double, double-double, quad-double%s agree: %s\n",
#ifdef __SIZEOF_FLOAT128__
                ", __float128",
#else
                "",
#endif
                countsAgree ? "yes" : "NO (FAILED)");

    std::printf("\nnanoseconds per row of T; n = %lld (small) and n = %lld (large); one thread\n",
                static_cast<long long>(nSmall), static_cast<long long>(nLarge));
    std::printf("%-14s %17s | %17s | %17s | %17s | %9s\n", "type", "count", "factorise", "solve", "rayleigh",
                "residual");
    std::printf("%-14s %8s %8s | %8s %8s | %8s %8s | %8s %8s | %9s\n", "", "small", "large", "small", "large",
                "small", "large", "small", "large", "of solve");
    const Times d1 = measure<double>(small, seconds), d2 = measure<double>(large, seconds);
    print("double", d1, d2);
    const Times dd1 = measure<DoubleDouble>(small, seconds), dd2 = measure<DoubleDouble>(large, seconds);
    print("double-double", dd1, dd2);
    const Times qd1 = measure<QuadDouble>(small, seconds), qd2 = measure<QuadDouble>(large, seconds);
    print("quad-double", qd1, qd2);
#ifdef __SIZEOF_FLOAT128__
    const Times q1 = measure<Quad>(small, seconds), q2 = measure<Quad>(large, seconds);
    print("__float128", q1, q2);
#endif

    const double batchSmall = measureBatch(small, seconds), batchLarge = measureBatch(large, seconds);
    std::printf("%-14s %8.1f %8.1f   (count of %d shifts at once, per shift)\n", "double, batch", batchSmall,
                batchLarge, kBatch);

    const RefinementTimes r1 = measureRefinement(small, seconds), r2 = measureRefinement(large, seconds);
    std::printf("\nresidual inverse iteration (B3.7, 1d), ns per row:     small    large\n");
    std::printf("  A: x := c x, T x, x^T T x, x^T x (quad-double)   %8.1f %8.1f\n", r1.a, r2.a);
    std::printf("  B: r = T x - rho x (quad-double), to double-double %6.1f %8.1f\n", r1.b, r2.b);
    std::printf("  C: x := x - delta (quad-double)                  %8.1f %8.1f\n", r1.c, r2.c);
    std::printf("  A + B + C (the solve in double-double above: %.1f)  %6.1f %8.1f\n", dd2.solve,
                r1.a + r1.b + r1.c, r2.a + r2.b + r2.c);
    bool converged = true;
    for (const RefinementTimes *r : {&r1, &r2})
    {
        std::printf("  check, ||T x - rho x|| / ||T|| per step, n = %lld:",
                    static_cast<long long>(r == &r1 ? nSmall : nLarge));
        for (const double value : r->residuals)
        {
            std::printf(" %8.1e", value);
        }
        std::printf("\n");
        converged = converged && r->residuals.back() < 1e-55;
    }
    std::printf("  converged to quad-double level: %s\n", converged ? "yes" : "NO (FAILED)");

    // The model of optimisation.md, 6.2.5, with the measured kernels (large n):
    // per eigenvector and row
    //   40 counts in double                      (bisection)
    //   1 factorisation + 2 solves in double     (starting vector)
    //   2 x (factorisation + solve + 2 rayleigh) in Real (Rayleigh quotient iteration)
    auto report = [&](const char *type, double count, const Times &real) {
        const double ns = 40.0 * count + d2.factorise + 2.0 * d2.solve +
                          2.0 * (real.factorise + real.solve + 2.0 * real.rayleigh);
        std::printf("%-30s %6.0f ns per (row x vector), bisection %2.0f %%;  n = 10000, 8 cores: %5.1f s;"
                    "  n = 575000, 1920 cores: %4.0f s\n",
                    type, ns, 100.0 * 40.0 * count / ns, ns * 1e-9 * 1e8 / 8.0,
                    ns * 1e-9 * 575000.0 * 575000.0 / 1920.0);
    };
    std::printf("\nestimated time of the stage (all cores as fast as this one, no groups):\n");
    report("double-double", d2.count, dd2);
    report("double-double, batched counts", batchLarge, dd2);
#ifdef __SIZEOF_FLOAT128__
    report("__float128, batched counts", batchLarge, q2);
#endif

    // Step B3.7, 1a: the worst inputs, where every eigenvalue has neighbours
    // closer than 64 eps ||T|| (reduced identity, degenerate, deflating) and
    // its vector is computed in quad-double: per eigenvector and row, the
    // double-double model's bisection and starting vector, plus 4 counts in
    // quad-double to isolate it (prototype/gaps.py: 1.2 to 2.3 per clustered
    // eigenvalue when neighbours share the bisection tree; 4 leaves room for
    // placing the shift safely), and the Rayleigh quotient iteration in
    // quad-double instead of double-double. Against it the D&C without deflation: 4 n^3 flops at
    // 20 to 40 GFLOP/s per core (the workstation's pdgemm reaches 38).
    {
        const double ns = 40.0 * batchLarge + d2.factorise + 2.0 * d2.solve + 4.0 * qd2.count +
                          2.0 * (qd2.factorise + qd2.solve + 2.0 * qd2.rayleigh);
        std::printf("%-30s %6.0f ns per (row x vector);  n = 10000, 8 cores: %5.1f s;"
                    "  n = 575000, 1920 cores: %4.0f s\n",
                    "every vector in quad-double", ns, ns * 1e-9 * 1e8 / 8.0,
                    ns * 1e-9 * 575000.0 * 575000.0 / 1920.0);
        const double n1 = 1e4, n2 = 575000.0;
        std::printf("%-30s %6s                       n = 10000, 8 cores: %3.0f .. %3.0f s;"
                    "  n = 575000, 1920 cores: %4.0f .. %4.0f s (measured at n = 10000: 14.6 s)\n",
                    "D&C without deflation, 4 n^3", "", 4.0 * n1 * n1 * n1 / (8.0 * 40e9),
                    4.0 * n1 * n1 * n1 / (8.0 * 20e9), 4.0 * n2 * n2 * n2 / (1920.0 * 40e9),
                    4.0 * n2 * n2 * n2 / (1920.0 * 20e9));
    }
    // Step B3.7, 1d: the 212-bit path per vector as measured by the
    // prototype (test_b37.py, all four switches): 22.5 counts, one
    // factorisation and 3 solves in double-double, 4 passes A + B and 3
    // passes C (the last step only checks the residual). As test_b37.py's
    // ns column: without the bisection in double precision.
    {
        const double ns = 22.5 * dd2.count + dd2.factorise + 3.0 * dd2.solve + 4.0 * (r2.a + r2.b) + 3.0 * r2.c;
        std::printf("%-30s %6.0f ns per (row x vector);  n = 10000, 8 cores: %5.1f s;"
                    "  n = 575000, 1920 cores: %4.0f s\n",
                    "212-bit path of 1d", ns, ns * 1e-9 * 1e8 / 8.0, ns * 1e-9 * 575000.0 * 575000.0 / 1920.0);
    }
    return countsAgree && converged ? 0 : 1;
}
#endif  // BENCH_KERNELS_NO_MAIN
