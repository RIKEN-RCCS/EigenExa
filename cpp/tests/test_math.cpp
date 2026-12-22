/**
 * @file test_math.cpp
 * @brief Tests of the integer helpers (src/Math.hpp; no MPI, no reference).
 *
 * Against counting by brute force, for a = 0 .. 300 and b = 1 .. 20:
 *  - ceilDiv(a, b) is the smallest q with q b >= a;
 *  - roundUp(a, b) is the smallest multiple of b that is >= a;
 *  - cyclicCount(n, period, first) is the number of g in [0, n) with
 *    g mod period = first (first < period), also for first >= n;
 * and the helpers stay exact beyond 32 bits (a around 2^40).
 * Returns 0 if all checks pass.
 */
#include "Checks.hpp"
#include "Math.hpp"

#include <string>

namespace EigenExa::Testing
{

/// The tests of Math (static members only).
class MathTest
{
private:
    /// The three helpers against brute force for small arguments.
    static void checkSmall()
    {
        for (Index b = 1; b <= 20; ++b)
        {
            for (Index a = 0; a <= 300; ++a)
            {
                const std::string where = "(" + std::to_string(a) + ", " + std::to_string(b) + ")";
                Index q = 0;
                while (q * b < a)
                {
                    ++q;
                }
                Checks::check(Math::ceilDiv(a, b) == q, "ceilDiv" + where);
                Checks::check(Math::roundUp(a, b) == q * b, "roundUp" + where);

                for (Index first = 0; first < b; ++first)
                {
                    Index count = 0;
                    for (Index g = 0; g < a; ++g)
                    {
                        count += g % b == first ? 1 : 0;
                    }
                    Checks::check(Math::cyclicCount(a, b, first) == count, "cyclicCount(" + std::to_string(a) + ", " +
                                                                               std::to_string(b) + ", " +
                                                                               std::to_string(first) + ")");
                }
            }
        }
    }

    /// Arguments beyond 32 bits.
    static void checkLarge()
    {
        const Index big = Index{1} << 40;
        Checks::check(Math::ceilDiv(big + 1, 2) == (Index{1} << 39) + 1, "ceilDiv beyond 32 bits");
        Checks::check(Math::roundUp(big + 1, 4) == big + 4, "roundUp beyond 32 bits");
        Checks::check(Math::cyclicCount(big, 3, 1) == (big - 1 + 2) / 3, "cyclicCount beyond 32 bits");
    }

public:
    MathTest() = delete;

    /// Runs all checks; returns the exit code.
    static int run()
    {
        checkSmall();
        checkLarge();
        return Checks::summarise("Math");
    }
};

}  // namespace EigenExa::Testing

int main()
{
    return EigenExa::Testing::MathTest::run();
}
