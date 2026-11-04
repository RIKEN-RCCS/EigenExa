/**
 * @file test_tree_reduction.cpp
 * @brief Tests of TreeReduction (src/TreeReduction.hpp; roadmap steps 5.3
 *        and 5.5) against the reference's own binary-tree sum and product.
 *
 * On MPI_COMM_WORLD, for vector lengths 0, 1, 7 and 1000: TreeReduction::sum
 * and the reference's comm_allreduce_binary_sum_dbl (ALLREDUCE_binary_sum,
 * with its Kahan compensation), TreeReduction::product and
 * comm_allreduce_binary_prod_dbl (ALLREDUCE_binary_prod), on the same
 * inputs give the same bits, and every process gets rank 0's bits. Inputs:
 *  - every process contributes a value of similar magnitude;
 *  - two processes contribute values of similar magnitude, the others the
 *    neutral element (the case of the divide-and-conquer's z: the sums of
 *    a plain order differ from the tree's in a few percent of the entries);
 *  - magnitudes spread over many orders (2^-60 .. 2^60 for the sum, less
 *    for the product so that it stays finite), signed zeros in the sum.
 * Each entry also records whether the tree's result differs from the
 * plainly rounded result of rank order (informative only, printed).
 *
 * Needs the reference. Returns 0 on every rank if all checks pass.
 */
#include "Checks.hpp"
#include "Reference.hpp"
#include "TestMatrix.hpp"
#include "TreeReduction.hpp"

#include <mpi.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// The tests of TreeReduction (static members only).
class TreeReductionTest
{
private:
    /// Pattern of the inputs.
    enum class Pattern
    {
        All,    ///< every process contributes
        Two,    ///< two of the ranks contribute (which, entry by entry), the others the neutral element
        Spread  ///< magnitudes over many orders, some signed zeros (sum only)
    };

    /// The reduction under test.
    enum class Operation
    {
        Sum,
        Product
    };

    /// Process @p rank's contribution to entry @p k.
    static double contribution(Operation operation, Pattern pattern, int rank, int size, Index k)
    {
        const bool sum = operation == Operation::Sum;
        const double value = sum ? TestMatrix::element(17, rank, k) : 1.0 + 0.5 * TestMatrix::element(17, rank, k);
        switch (pattern)
        {
        case Pattern::All:
            return value;
        case Pattern::Two:
        {
            const int first = static_cast<int>(k % size);
            const int second = static_cast<int>((k / size + first + 1) % size);
            return rank == first || rank == second ? value : (sum ? 0.0 : 1.0);
        }
        case Pattern::Spread:
        {
            const double range = sum ? 60.0 : 1000.0 / size;
            const int exponent = static_cast<int>(std::floor(TestMatrix::element(19, rank, k) * range));
            return sum && k % 11 == 3 ? -0.0 : std::ldexp(value, exponent);
        }
        }
        return 0.0;
    }

public:
    TreeReductionTest() = delete;

    /// Runs all checks; returns the exit code.
    static int run(int argc, char **argv)
    {
        MPI_Init(&argc, &argv);
        int rank = 0, size = 1;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        MPI_Comm_size(MPI_COMM_WORLD, &size);
        MPI_Fint fcomm = MPI_Comm_c2f(MPI_COMM_WORLD);

        for (const Operation operation : {Operation::Sum, Operation::Product})
        {
            const bool sum = operation == Operation::Sum;
            const std::string name = sum ? "sum" : "product";
            Index entries = 0, differFromPlain = 0;
            for (const Pattern pattern : {Pattern::All, Pattern::Two, Pattern::Spread})
            {
                for (const Index n : {0, 1, 7, 1000})
                {
                    const std::string where = name + ", pattern " + std::to_string(static_cast<int>(pattern)) +
                                              ", n = " + std::to_string(n);
                    std::vector<double> mine(static_cast<std::size_t>(n) + 1), input(mine.size()),
                        reference(mine.size(), -1.0);
                    for (Index k = 0; k < n; ++k)
                    {
                        input[static_cast<std::size_t>(k)] = contribution(operation, pattern, rank, size, k);
                    }
                    mine = input;
                    int count = static_cast<int>(n);
                    std::vector<double> scratch = input;
                    if (sum)
                    {
                        TreeReduction::sum(mine.data(), n, MPI_COMM_WORLD);
                        comm_allreduce_binary_sum_dbl(&fcomm, &count, scratch.data(), reference.data());
                    }
                    else
                    {
                        TreeReduction::product(mine.data(), n, MPI_COMM_WORLD);
                        comm_allreduce_binary_prod_dbl(&fcomm, &count, scratch.data(), reference.data());
                    }
                    Checks::check(Checks::sameBits(mine.data(), reference.data(), n),
                                  where + ": differs from the reference");

                    // The same bits on every process: rank 0's, broadcast.
                    std::vector<double> rootCopy = mine;
                    MPI_Bcast(rootCopy.data(), count, MPI_DOUBLE, 0, MPI_COMM_WORLD);
                    Checks::check(Checks::sameBits(mine.data(), rootCopy.data(), n),
                                  where + ": differs from rank 0's");

                    // Informative: entries where the tree differs from the rank-order result.
                    for (Index k = 0; k < n; ++k)
                    {
                        double plain = contribution(operation, pattern, 0, size, k);
                        for (int p = 1; p < size; ++p)
                        {
                            const double term = contribution(operation, pattern, p, size, k);
                            plain = sum ? plain + term : plain * term;
                        }
                        ++entries;
                        differFromPlain += Checks::sameBits(plain, mine[static_cast<std::size_t>(k)]) ? 0 : 1;
                    }
                }
            }
            if (rank == 0)
            {
                std::printf("%lld of %lld %ss differ from the rank-order %s (informative)\n",
                            static_cast<long long>(differFromPlain), static_cast<long long>(entries), name.c_str(),
                            name.c_str());
            }
        }
        const int result = Checks::summarise("TreeReduction on " + std::to_string(size) + " processes");
        MPI_Finalize();
        return result;
    }
};

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::TreeReductionTest::run(argc, argv);
}
