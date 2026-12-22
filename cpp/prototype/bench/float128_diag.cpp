// Where does __float128 go wrong with icpx? (optimisation.md, 6.4.6, open
// point 4; B3.6 and B3.7 1a: the solve's residual is 0.3 with icpx, while the
// counts agree with the other types.)
//
// The kernels of bench_kernels.cpp, run in __float128 and in quad-double
// (212 bits, correct with icpx: residual 1.9e-66) on the same data, compared
// step by step. Every __float128 is decoded from its bits into a quad-double,
// exactly, so the comparison does not use icpx's __float128 support at all.
//
//   1. conversions double -> __float128 -> double
//   2. + - * / on random operands, against quad-double (in units of 2^-113)
//   3. the branch-free select of the row interchanges (must move bits exactly)
//   4. eliminate with factors: interchanges, multipliers, pivotal rows
//   5. solve: the solution, and its residual recomputed exactly in quad-double
//   6. the benchmark's own measure(), which prints the residual of 0.3
//   7. the two loops of measure() that a compiler can vectorise, each in a
//      function of its own: filling b with Real(sin(...)), and the residual
//      (a max-reduction over Real operations); the residual also with
//      vectorisation switched off (clang and icpx)
//   8. copies of 7c that also return the two maxima separately, and the
//      values of the rows: which rows, and which of their terms, go wrong
//      (any change to the loop may hide the fault, hence two variants)
// Steps 4 to 6 on the benchmark's two matrices: n = 2000 (seed 1) and
// n = 500000 (seed 2); the benchmark's residual column is the worse of both.
//
// Build: make float128_diag (the benchmark's flags) and make float128_diag_O0
// (no optimisation); run both: ./float128_diag [n_small n_large]

#define BENCH_KERNELS_NO_MAIN
#include "bench_kernels.cpp"

#include <cstring>

#ifndef __SIZEOF_FLOAT128__
int main()
{
    std::printf("this compiler has no __float128\n");
    return 0;
}
#else

static int failures = 0;

static void verdict(const char *what, bool ok, const char *detail)
{
    std::printf("%-44s %s  %s\n", what, ok ? "ok    " : "WRONG ", detail);
    failures += ok ? 0 : 1;
}

/// The exact value of q, from its bits (IEEE binary128, little-endian), as a quad-double.
static QuadDouble exact(Quad q)
{
    std::uint64_t word[2];
    static_assert(sizeof(Quad) == 16, "binary128 expected");
    std::memcpy(word, &q, 16);
    const std::uint64_t low = word[0], high = word[1];
    const bool negative = (high >> 63) != 0;
    const int biased = static_cast<int>((high >> 48) & 0x7fff);
    const std::uint64_t fractionHigh = high & 0xffffffffffffULL;  // 48 bits
    if (biased == 0 && fractionHigh == 0 && low == 0)
    {
        return QuadDouble(negative ? -0.0 : 0.0);
    }
    if (biased == 0x7fff || biased == 0)  // Inf, NaN, subnormal: not expected here
    {
        return QuadDouble(std::nan(""));
    }
    // Significand 1.f with 112 fraction bits: an integer of 113 bits, split
    // into 53 + 53 + 7 bits, each exact as a double.
    const std::uint64_t top = (std::uint64_t{1} << 52) | (fractionHigh << 4) | (low >> 60);  // 53 bits
    const std::uint64_t middle = (low >> 7) & ((std::uint64_t{1} << 53) - 1);                // 53 bits
    const std::uint64_t bottom = low & 0x7f;                                                 // 7 bits
    const int e = biased - 16383 - 112;
    QuadDouble value = QuadDouble(std::ldexp(static_cast<double>(top), e + 60)) +
                       QuadDouble(std::ldexp(static_cast<double>(middle), e + 7)) +
                       QuadDouble(std::ldexp(static_cast<double>(bottom), e));
    return negative ? -value : value;
}

static double magnitude(const QuadDouble &a)
{
    return std::fabs(a.x[0]);
}

/// |a - b| / scale, in double.
static double difference(const QuadDouble &a, const QuadDouble &b, double scale)
{
    return magnitude(a - b) / scale;
}

static bool sameBits(Quad a, Quad b)
{
    return std::memcmp(&a, &b, 16) == 0;
}

static const double unit = std::ldexp(1.0, -113);

// ---- Step 7: the loops of measure(), verbatim, one function each -------------
// ---- Step 8: copies of 7c's loop that tell more ---------------------------------

/// 7c's loop, returning max |value| and max |y| separately.
template <class Real>
__attribute__((noinline)) void residualMaxima(const Penta &t, const Real &x, const std::vector<Real> &b,
                                              const std::vector<Real> &y, double &worstOut, double &scaleOut)
{
    const Index n = t.size();
    double worst = 0.0, scale = 0.0;
#if defined(__clang__)
#pragma clang loop vectorize(disable) interleave(disable)
#endif
    for (Index r = 0; r < n; ++r)
    {
        Real value = b[r] - (Real(t.d[r]) - x) * y[r];
        if (r >= 1) value = value - Real(t.e[r - 1]) * y[r - 1];
        if (r >= 2) value = value - Real(t.f[r - 2]) * y[r - 2];
        if (r + 1 < n) value = value - Real(t.e[r]) * y[r + 1];
        if (r + 2 < n) value = value - Real(t.f[r]) * y[r + 2];
        worst = std::max(worst, std::fabs(toDouble(value)));
        scale = std::max(scale, std::fabs(toDouble(y[r])));
    }
    worstOut = worst;
    scaleOut = scale;
}

/// 7c's loop, also storing the value of every row.
template <class Real>
__attribute__((noinline)) double residualRows(const Penta &t, const Real &x, const std::vector<Real> &b,
                                              const std::vector<Real> &y, std::vector<Real> &values)
{
    const Index n = t.size();
    double worst = 0.0, scale = 0.0;
#if defined(__clang__)
#pragma clang loop vectorize(disable) interleave(disable)
#endif
    for (Index r = 0; r < n; ++r)
    {
        Real value = b[r] - (Real(t.d[r]) - x) * y[r];
        if (r >= 1) value = value - Real(t.e[r - 1]) * y[r - 1];
        if (r >= 2) value = value - Real(t.f[r - 2]) * y[r - 2];
        if (r + 1 < n) value = value - Real(t.e[r]) * y[r + 1];
        if (r + 2 < n) value = value - Real(t.f[r]) * y[r + 2];
        values[r] = value;
        worst = std::max(worst, std::fabs(toDouble(value)));
        scale = std::max(scale, std::fabs(toDouble(y[r])));
    }
    return worst / (4.0 * scale);
}

/// measure()'s filling of b (bench_kernels.cpp, the loop with b[i] = Real(std::sin(...))).
template <class Real>
__attribute__((noinline)) void fillLikeMeasure(std::vector<Real> &b)
{
    const Index n = static_cast<Index>(b.size());
    for (Index i = 0; i < n; ++i)
    {
        b[i] = Real(std::sin(0.7 * static_cast<double>(i) + 0.1));
    }
}

/// measure()'s residual loop, verbatim.
template <class Real>
__attribute__((noinline)) double residualLikeMeasure(const Penta &t, const Real &x, const std::vector<Real> &b,
                                                     const std::vector<Real> &y)
{
    const Index n = t.size();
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
    return worst / (4.0 * scale);
}

/// The same, with vectorisation of the loop switched off.
template <class Real>
__attribute__((noinline)) double residualNotVectorised(const Penta &t, const Real &x, const std::vector<Real> &b,
                                                       const std::vector<Real> &y)
{
    const Index n = t.size();
    double worst = 0.0, scale = 0.0;
#if defined(__clang__)
#pragma clang loop vectorize(disable) interleave(disable)
#endif
    for (Index r = 0; r < n; ++r)
    {
        Real value = b[r] - (Real(t.d[r]) - x) * y[r];
        if (r >= 1) value = value - Real(t.e[r - 1]) * y[r - 1];
        if (r >= 2) value = value - Real(t.f[r - 2]) * y[r - 2];
        if (r + 1 < n) value = value - Real(t.e[r]) * y[r + 1];
        if (r + 2 < n) value = value - Real(t.f[r]) * y[r + 2];
        worst = std::max(worst, std::fabs(toDouble(value)));
        scale = std::max(scale, std::fabs(toDouble(y[r])));
    }
    return worst / (4.0 * scale);
}

static void eliminateAndSolve(Index n, unsigned seed);

int main(int argc, char **argv)
{
    const Index nSmall = argc > 1 ? std::atoll(argv[1]) : 2000;
    const Index nLarge = argc > 2 ? std::atoll(argv[2]) : 500000;
    std::printf("compiler: %s\n\n", __VERSION__);
    std::mt19937_64 generator(11);
    char detail[200];

    // 1. Conversions.
    {
        int wrong = 0;
        double worst = 0.0;
        for (int i = 0; i < 100000; ++i)
        {
            const double v = std::ldexp(static_cast<double>(generator() >> 11) * 0x1p-53 - 0.5,
                                        static_cast<int>(generator() % 200) - 100);
            const Quad q = Quad(v);
            const double back = static_cast<double>(q);
            wrong += (back != v) || !(exact(q).x[0] == v && exact(q).x[1] == 0.0);
            // A __float128 that is not a double: its conversion must be the nearest double.
            const Quad third = q / Quad(3.0);
            const double rounded = static_cast<double>(third);
            const QuadDouble reference = exact(third);
            if (rounded != reference.x[0])
            {
                ++wrong;
                worst = std::max(worst, std::fabs(rounded - reference.x[0]) / std::fabs(reference.x[0]));
            }
        }
        std::snprintf(detail, sizeof(detail), "%d of 200000 wrong (worst relative %.1e)", wrong, worst);
        verdict("1. conversions double <-> __float128", wrong == 0, detail);
    }

    // 2. Arithmetic, against quad-double on the exact operands.
    {
        double worst[4] = {0.0, 0.0, 0.0, 0.0};
        for (int i = 0; i < 100000; ++i)
        {
            const Quad a = Quad(static_cast<double>(generator() >> 11) * 0x1p-53 + 0.25) / Quad(3.0);
            const Quad b = Quad(static_cast<double>(generator() >> 11) * 0x1p-53 - 0.5) / Quad(7.0);
            const QuadDouble ea = exact(a), eb = exact(b);
            const Quad results[4] = {a + b, a - b, a * b, a / b};
            const QuadDouble references[4] = {ea + eb, ea - eb, ea * eb, ea / eb};
            for (int k = 0; k < 4; ++k)
            {
                const double scale = magnitude(references[k]) * unit;
                worst[k] = std::max(worst[k], difference(exact(results[k]), references[k], scale));
            }
        }
        std::snprintf(detail, sizeof(detail), "worst errors + %.2f, - %.2f, * %.2f, / %.2f (units of 2^-113)",
                      worst[0], worst[1], worst[2], worst[3]);
        verdict("2. + - * / on random operands", worst[0] <= 1 && worst[1] <= 1 && worst[2] <= 1 && worst[3] <= 1,
                detail);
    }

    // 3. The branch-free select of eliminate(), on random rows.
    {
        int wrong = 0;
        for (int i = 0; i < 100000; ++i)
        {
            Quad row[7], pivot[5], rowBefore[7], pivotBefore[5];
            for (Quad &value : row)
            {
                value = Quad(static_cast<double>(generator() >> 11)) / Quad(3.0);
            }
            for (Quad &value : pivot)
            {
                value = Quad(static_cast<double>(generator() >> 11)) / Quad(7.0);
            }
            std::memcpy(rowBefore, row, sizeof(row));
            std::memcpy(pivotBefore, pivot, sizeof(pivot));
            const int k = static_cast<int>(generator() % 2);
            const bool swap = absolute(row[k]) > absolute(pivot[0]);
            for (int c = 0; c < 5; ++c)
            {
                const Quad larger = swap ? row[k + c] : pivot[c];
                row[k + c] = swap ? pivot[c] : row[k + c];
                pivot[c] = larger;
            }
            for (int c = 0; c < 5; ++c)
            {
                wrong += !sameBits(row[k + c], swap ? pivotBefore[c] : rowBefore[k + c]);
                wrong += !sameBits(pivot[c], swap ? rowBefore[k + c] : pivotBefore[c]);
            }
            // The swap decision itself, against the exact values.
            wrong += swap != (magnitude(exact(rowBefore[k])) > magnitude(exact(pivotBefore[0])));
        }
        std::snprintf(detail, sizeof(detail), "%d wrong moves or decisions", wrong);
        verdict("3. select of the row interchanges", wrong == 0, detail);
    }

    eliminateAndSolve(nSmall, 1);
    eliminateAndSolve(nLarge, 2);
    std::printf("\n%s\n", failures == 0 ? "__float128: all checks passed" : "__float128: see WRONG above");
    return failures == 0 ? 0 : 1;
}

/// Steps 4 to 6 for the benchmark's random T of size n (seed 1 small, 2 large).
static void eliminateAndSolve(Index n, unsigned seed)
{
    char detail[200];
    std::printf("\nn = %lld, seed %u:\n", static_cast<long long>(n), seed);
    // 4. eliminate() with factors, as in the benchmark (x = 0.3).
    const Penta t = randomPenta(n, seed);
    Factors<Quad> fq(n);
    Factors<QuadDouble> fd(n);
    const Index belowQ = eliminate<Quad>(t, Quad(0.3), Quad(1e-300), &fq);
    const Index belowD = eliminate<QuadDouble>(t, QuadDouble(0.3), QuadDouble(1e-300), &fd);
    {
        std::snprintf(detail, sizeof(detail), "%lld and %lld", static_cast<long long>(belowQ),
                      static_cast<long long>(belowD));
        verdict("4a. count with factors kept", belowQ == belowD, detail);
        Index firstSwap = -1, firstMultiplier = -1, firstUpper = -1;
        double worstMultiplier = 0.0, worstUpper = 0.0;
        for (Index i = 0; i < 2 * n; ++i)
        {
            if (fq.swapped[i] != fd.swapped[i] && firstSwap < 0) firstSwap = i;
            const double scale = std::max(magnitude(fd.multiplier[i]), 1.0) * unit;
            const double error = difference(exact(fq.multiplier[i]), fd.multiplier[i], scale);
            if (error > 1e6 && firstMultiplier < 0) firstMultiplier = i;
            if (firstSwap < 0) worstMultiplier = std::max(worstMultiplier, error);
        }
        for (Index i = 0; i < 5 * n; ++i)
        {
            const double scale = std::max(magnitude(fd.upper[i]), 1.0) * unit;
            const double error = difference(exact(fq.upper[i]), fd.upper[i], scale);
            if (error > 1e6 && firstUpper < 0) firstUpper = i;
            if (firstSwap < 0) worstUpper = std::max(worstUpper, error);
        }
        std::snprintf(detail, sizeof(detail), "first differing: row %lld", static_cast<long long>(firstSwap / 2));
        verdict("4b. row interchanges kept", firstSwap < 0, firstSwap < 0 ? "" : detail);
        std::snprintf(detail, sizeof(detail), "first off by > 1e6 units: row %lld; worst before it %.1e units",
                      static_cast<long long>(firstMultiplier / 2), worstMultiplier);
        verdict("4c. multipliers kept", firstMultiplier < 0, firstMultiplier < 0 ? "" : detail);
        std::snprintf(detail, sizeof(detail), "first off by > 1e6 units: row %lld; worst before it %.1e units",
                      static_cast<long long>(firstUpper / 5), worstUpper);
        verdict("4d. pivotal rows kept", firstUpper < 0, firstUpper < 0 ? "" : detail);
        // The first differences in detail, for whoever reads on.
        if (firstMultiplier >= 0 || firstUpper >= 0)
        {
            const Index i = firstUpper >= 0 ? firstUpper : firstMultiplier;
            const bool upper = firstUpper >= 0;
            const Quad q = upper ? fq.upper[i] : fq.multiplier[i];
            const QuadDouble d = upper ? fd.upper[i] : fd.multiplier[i];
            std::printf("    %s[%lld]: __float128 %.17g (as double), quad-double %.17g\n",
                        upper ? "upper" : "multiplier", static_cast<long long>(i), exact(q).x[0], d.x[0]);
        }
    }

    // 5. solve(): the solution, and the residual of the __float128 solution
    //    computed exactly (decoded, in quad-double) and as the benchmark does.
    {
        std::vector<Quad> bq(static_cast<std::size_t>(n));
        std::vector<QuadDouble> bd(static_cast<std::size_t>(n));
        for (Index i = 0; i < n; ++i)
        {
            const double v = std::sin(0.7 * static_cast<double>(i) + 0.1);
            bq[i] = Quad(v);
            bd[i] = QuadDouble(v);
        }
        std::vector<Quad> yq = bq;
        std::vector<QuadDouble> yd = bd;
        solve(fq, yq);
        solve(fd, yd);
        double worstY = 0.0, scaleY = 0.0;
        Index firstY = -1;
        for (Index i = 0; i < n; ++i)
        {
            scaleY = std::max(scaleY, magnitude(yd[i]));
        }
        for (Index i = 0; i < n; ++i)
        {
            const double error = difference(exact(yq[i]), yd[i], scaleY * unit);
            if (error > 1e6 && firstY < 0) firstY = i;
            worstY = std::max(worstY, error);
        }
        if (firstY < 0)
            std::snprintf(detail, sizeof(detail), "worst %.1e units of 2^-113 x max|y|", worstY);
        else
            std::snprintf(detail, sizeof(detail), "first off by > 1e6 units of 2^-113 x max|y|: y[%lld]",
                          static_cast<long long>(firstY));
        verdict("5a. solution of the solve", firstY < 0, detail);

        // Residual b - (T - x I) y of the __float128 y: exactly, and in __float128.
        const QuadDouble x(0.3);
        const Quad xq(0.3);
        double exactResidual = 0.0, quadResidual = 0.0, scale = 0.0;
        for (Index r = 0; r < n; ++r)
        {
            QuadDouble value = QuadDouble(std::sin(0.7 * static_cast<double>(r) + 0.1)) -
                               (QuadDouble(t.d[r]) - x) * exact(yq[r]);
            Quad valueQ = bq[r] - (Quad(t.d[r]) - xq) * yq[r];
            if (r >= 1) value = value - QuadDouble(t.e[r - 1]) * exact(yq[r - 1]), valueQ = valueQ - Quad(t.e[r - 1]) * yq[r - 1];
            if (r >= 2) value = value - QuadDouble(t.f[r - 2]) * exact(yq[r - 2]), valueQ = valueQ - Quad(t.f[r - 2]) * yq[r - 2];
            if (r + 1 < n) value = value - QuadDouble(t.e[r]) * exact(yq[r + 1]), valueQ = valueQ - Quad(t.e[r]) * yq[r + 1];
            if (r + 2 < n) value = value - QuadDouble(t.f[r]) * exact(yq[r + 2]), valueQ = valueQ - Quad(t.f[r]) * yq[r + 2];
            exactResidual = std::max(exactResidual, magnitude(value));
            quadResidual = std::max(quadResidual, std::fabs(static_cast<double>(valueQ)));
            scale = std::max(scale, magnitude(exact(yq[r])));
        }
        std::snprintf(detail, sizeof(detail), "exactly %.1e, in __float128 %.1e (relative to 4 max|y|)",
                      exactResidual / (4.0 * scale), quadResidual / (4.0 * scale));
        verdict("5b. residual of the __float128 solution", exactResidual / (4.0 * scale) < 1e-30, detail);

        // 7. measure()'s loops on the same data.
        std::vector<Quad> filled(static_cast<std::size_t>(n));
        fillLikeMeasure(filled);
        Index firstFill = -1, wrongFill = 0;
        for (Index i = 0; i < n; ++i)
        {
            if (!sameBits(filled[i], bq[i]))
            {
                ++wrongFill;
                if (firstFill < 0) firstFill = i;
            }
        }
        if (firstFill < 0)
            std::snprintf(detail, sizeof(detail), "all %lld entries the same bits as step 5's b",
                          static_cast<long long>(n));
        else
            std::snprintf(detail, sizeof(detail), "%lld entries differ; b[%lld] = %.17g, should be %.17g",
                          static_cast<long long>(wrongFill), static_cast<long long>(firstFill),
                          exact(filled[firstFill]).x[0], exact(bq[firstFill]).x[0]);
        verdict("7a. b filled as in measure()", firstFill < 0, detail);
        const double exactRelative = exactResidual / (4.0 * scale);
        const double vectorised = residualLikeMeasure(t, xq, bq, yq);
        const double notVectorised = residualNotVectorised(t, xq, bq, yq);
        std::snprintf(detail, sizeof(detail), "%.1e (exactly %.1e)", vectorised, exactRelative);
        verdict("7b. residual loop as in measure()", vectorised < 1e-30, detail);
        std::snprintf(detail, sizeof(detail), "%.1e", notVectorised);
        verdict("7c. the same, vectorisation switched off", notVectorised < 1e-30, detail);

        // 8a. The two maxima separately, against the exact ones.
        double worstQ = 0.0, scaleQ = 0.0;
        residualMaxima(t, xq, bq, yq, worstQ, scaleQ);
        std::snprintf(detail, sizeof(detail), "max |residual| %.3e (exactly %.3e), max |y| %.6e (exactly %.6e)",
                      worstQ, exactResidual, scaleQ, scale);
        verdict("8a. 7c's maxima separately", worstQ < 1e-30 * scale && scaleQ == scale, detail);

        // 8b. Every row's value, against the exact residual of that row.
        std::vector<Quad> values(static_cast<std::size_t>(n));
        const double rowsResult = residualRows(t, xq, bq, yq, values);
        Index wrongRows = 0;
        std::printf("%-44s %s  %.1e\n", "8b. 7c's loop storing every row", rowsResult < 1e-30 ? "ok    " : "WRONG ",
                    rowsResult);
        failures += rowsResult < 1e-30 ? 0 : 1;
        for (Index r = 0; r < n; ++r)
        {
            QuadDouble ex = QuadDouble(std::sin(0.7 * static_cast<double>(r) + 0.1)) -
                            (QuadDouble(t.d[r]) - x) * exact(yq[r]);
            QuadDouble terms[4] = {QuadDouble(0.0), QuadDouble(0.0), QuadDouble(0.0), QuadDouble(0.0)};
            if (r >= 1) terms[0] = QuadDouble(t.e[r - 1]) * exact(yq[r - 1]);
            if (r >= 2) terms[1] = QuadDouble(t.f[r - 2]) * exact(yq[r - 2]);
            if (r + 1 < n) terms[2] = QuadDouble(t.e[r]) * exact(yq[r + 1]);
            if (r + 2 < n) terms[3] = QuadDouble(t.f[r]) * exact(yq[r + 2]);
            for (const QuadDouble &term : terms) ex = ex - term;
            const QuadDouble error = exact(values[r]) - ex;
            if (magnitude(error) > 1e-30 * scale)
            {
                ++wrongRows;
                if (wrongRows <= 5)
                {
                    // Which term explains the error: error = +term (term left out) or -term (counted twice)?
                    static const char *names[4] = {"e[r-1] y[r-1]", "f[r-2] y[r-2]", "e[r] y[r+1]", "f[r] y[r+2]"};
                    std::string explanation = "no single term";
                    for (int k = 0; k < 4; ++k)
                    {
                        if (magnitude(terms[k]) == 0.0) continue;
                        if (magnitude(error - terms[k]) <= 1e-25 * magnitude(terms[k]))
                            explanation = std::string("left out: ") + names[k];
                        if (magnitude(error + terms[k]) <= 1e-25 * magnitude(terms[k]))
                            explanation = std::string("counted twice: ") + names[k];
                    }
                    std::printf("    row %lld of %lld: value %.6e, exactly %.6e; %s\n", static_cast<long long>(r),
                                static_cast<long long>(n), exact(values[r]).x[0], ex.x[0], explanation.c_str());
                }
            }
        }
        std::printf("    %lld rows wrong\n", static_cast<long long>(wrongRows));
    }

    // 6. The benchmark's measure() itself (shortest timings), as it prints the residual.
    {
        const Times q = measure<Quad>(t, 0.001);
        const Times d = measure<QuadDouble>(t, 0.001);
        std::snprintf(detail, sizeof(detail), "__float128 %.1e, quad-double %.1e", q.residual, d.residual);
        verdict("6. residual as measure() reports it", q.residual < 1e-30, detail);
    }
}
#endif
