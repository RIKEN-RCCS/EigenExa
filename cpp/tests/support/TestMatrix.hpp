/**
 * @file TestMatrix.hpp
 * @brief Deterministic symmetric test matrices.
 *
 * The test matrix of size n and seed s has the elements
 * @f[
 *   A_{ij} = \mathrm{value}(s, \min(i,j), \max(i,j)), \qquad i, j = 0, \dots, n-1,
 * @f]
 * where
 * @f[
 *   h = \mathrm{sm}(\mathrm{sm}(\mathrm{sm}(s) \oplus lo) \oplus hi), \qquad
 *   \mathrm{value} = \left(\lfloor h / 2^{11} \rfloor - 2^{52}\right) \cdot 2^{-52}
 *   \in [-1, 1),
 * @f]
 * sm is the SplitMix64 finaliser and @f$\oplus@f$ is bitwise XOR. All steps are
 * exact (integer arithmetic modulo @f$2^{64}@f$, then a 53-bit integer scaled by
 * a power of two), so the matrix is bit-identical on every platform and to its
 * Python twin, tests/python/eigenexa_test_matrix.py.
 *
 * Any element can be computed independently, so every process can fill its
 * own part of a distributed matrix without communication.
 *
 * The entries are i.i.d. uniform in [-1, 1), so for large n the spectrum
 * follows Wigner's semicircle on @f$[-2\sqrt{n/3},\, 2\sqrt{n/3}]@f$.
 *
 * See doc/C++PORT.md, section 3.
 */
#pragma once

#include "EigenExa/LocalLayout.hpp"
#include "EigenExa/Types.hpp"

#include <cstdint>
#include <vector>

namespace EigenExa::Testing
{

/// Deterministic symmetric test matrices (stateless: static members only).
class TestMatrix
{
public:
    TestMatrix() = delete;

    /**
     * @brief SplitMix64 finaliser (S. Vigna): a bijective 64-bit integer hash.
     * @param x Input value.
     * @return Hashed value; all arithmetic is modulo @f$2^{64}@f$.
     */
    static std::uint64_t splitMix64(std::uint64_t x);

    /**
     * @brief The hash value of the file comment, not symmetric in a, b.
     * @return value(seed, a, b), in [-1, 1).
     */
    static double value(std::uint64_t seed, std::uint64_t a, std::uint64_t b);

    /**
     * @brief One element of the test matrix.
     * @param seed Seed selecting the matrix.
     * @param i    Global row index (0-based).
     * @param j    Global column index (0-based).
     * @return @f$A_{ij} = A_{ji}@f$, a value in [-1, 1).
     */
    static double element(std::uint64_t seed, Index i, Index j);

    /**
     * @brief Fills one process's part of the test matrix, element-cyclic layout.
     *
     * This is EigenExa's 2D distribution: global row i belongs to grid row
     * i mod gridRows (local row i div gridRows), global column j to grid column
     * j mod gridCols (local column j div gridCols). The local part is stored
     * column-major with leading dimension @p ld, each element multiplied by
     * @p magnitude. Padding (local rows beyond the owned ones, up to @p ld)
     * is not touched.
     *
     * @param n         Global matrix size.
     * @param seed      Seed selecting the matrix.
     * @param gridRows  Number of process grid rows.
     * @param gridCols  Number of process grid columns.
     * @param myGridRow This process's grid row, 0 <= myGridRow < gridRows.
     * @param myGridCol This process's grid column, 0 <= myGridCol < gridCols.
     * @param local     Local array, at least ld * (number of local columns) elements.
     * @param ld        Leading dimension, at least the number of local rows.
     * @param magnitude Factor applied to the elements.
     */
    static void fillLocal(Index n, std::uint64_t seed,
                          Index gridRows, Index gridCols,
                          Index myGridRow, Index myGridCol,
                          double *local, Index ld, double magnitude = 1.0);

    /**
     * @brief This process's part of @p magnitude times the test matrix, in a
     *        new array of ld * layout.colCapacity() doubles, leading dimension
     *        @p ld; all other entries (padding rows and columns) are
     *        @p padding.
     * @param n         Global matrix size.
     * @param seed      Seed selecting the matrix.
     * @param layout    This process's layout of the n x n matrix.
     * @param ld        Leading dimension, at least layout.localRows().
     * @param magnitude Factor applied to the matrix elements.
     * @param padding   Value of the entries outside the local part.
     */
    static std::vector<double> local(Index n, std::uint64_t seed, const LocalLayout &layout, Index ld,
                                     double magnitude = 1.0, double padding = 0.0);

    /// @brief The full n x n test matrix, column-major (leading dimension n).
    static std::vector<double> full(Index n, std::uint64_t seed);
};

}  // namespace EigenExa::Testing
