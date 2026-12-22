/**
 * @file test_integer_width.cpp
 * @brief Tests of IntegerWidth (src/IntegerWidth.hpp; D32, step 7.2): the
 *        probes of the linked LAPACK, BLACS and ScaLAPACK report the width
 *        of Lapack::Int (4 bytes in LP64 builds, 8 in ILP64 builds), so the
 *        checks pass in a correctly linked build. (A wrongly linked build is
 *        what the checks stop; it cannot be linked here on purpose.)
 * Returns 0 on every rank if all checks pass.
 */
#include "Checks.hpp"
#include "IntegerWidth.hpp"
#include "ProcessGrid.hpp"

#include <mpi.h>

#include <string>

namespace EigenExa::Testing
{

/// The tests of IntegerWidth; derives from it for its probes.
class IntegerWidthTest : public IntegerWidth
{
public:
    IntegerWidthTest() = delete;

    /// Runs all checks; returns the exit code.
    static int run(int argc, char **argv)
    {
        MPI_Init(&argc, &argv);
        {
            const int expected = static_cast<int>(sizeof(Lapack::Int));
            const ProcessGrid grid(MPI_COMM_WORLD, GridOrder::ColumnMajor);  // runs the checks
            const int lapack = lapackBytes();
            const int blacs = blacsBytes();
            const int scalapack = scalapackBytes(grid.blacsContext());
            Checks::check(lapack == expected, "LAPACK: " + std::to_string(lapack) + " bytes");
            Checks::check(blacs == expected, "BLACS: " + std::to_string(blacs) + " bytes");
            Checks::check(scalapack == expected, "ScaLAPACK: " + std::to_string(scalapack) + " bytes");
        }
        const int result = Checks::summarise("IntegerWidth: " + std::to_string(sizeof(Lapack::Int)) +
                                             "-byte integers in LAPACK, BLACS and ScaLAPACK");
        MPI_Finalize();
        return result;
    }
};

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::IntegerWidthTest::run(argc, argv);
}
