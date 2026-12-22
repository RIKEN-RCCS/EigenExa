/**
 * @file KnownSpectrum.hpp
 * @brief Symmetric test matrices with known eigenvalues (optimisation.md,
 *        section 5.1, P2, generator (c); step A0.1b).
 *
 * KnownSpectrumMatrix: for prescribed eigenvalues lambda_0 <= ... <= lambda_{n-1},
 * @f[
 *   A = Q \,\mathrm{diag}(\lambda)\, Q^T, \qquad Q = S H_1 H_2 H_3,
 * @f]
 * with S the orthogonal sine transform and H_r = I - 2 u_r u_r^T three
 * Householder reflectors whose vectors come from a hash of the seed:
 * @f[
 *   S_{ik} = \sqrt{\tfrac{2}{n+1}} \, \sin\frac{\pi (i+1)(k+1)}{n+1}, \qquad i, k = 0, \dots, n-1.
 * @f]
 * S alone has eigenvectors of a very special kind (pure sines); the
 * reflectors break that structure, and S makes the eigenvectors dense
 * (Q = H_1 H_2 H_3 alone differs from I by a matrix of rank 3: every
 * eigenvector would be close to a unit vector, a weak test).
 *
 * Accuracy. The argument (i+1)(k+1) is reduced modulo 2(n+1) in integers
 * before the sine is taken, so that every S_ik is correct to a few eps and
 * Q is orthogonal to about 1e-15 for any n (without the reduction: 1.9e-13
 * at n = 5000). The eigenvalues of the computed A then differ from lambda by
 * a few n eps max|lambda| at most (D8's tolerance), from the rounding errors
 * of Q and of the product.
 *
 * Symmetry. A is symmetric up to these rounding errors, not bit for bit:
 * the element (i, j) and the element (j, i) are formed by `dgemm` on
 * different processes, or at different places of one product. The solver
 * reads only the upper triangle. For the same reason the last bits of an
 * element depend on the process grid; the eigenvalues do not, beyond the
 * rounding errors. (TestMatrix, whose elements are bit for bit the same on
 * every grid, remains the matrix for comparisons of bits across grids.)
 *
 * Cost. The constructor forms the n x 3 matrix S P (P from the compact WY
 * form of the reflectors) on every process: O(n^2) sines and flops, the
 * limit of the generator (n up to a few tens of thousands). Then every
 * element of Q costs O(1), and fillLocal() forms a process's part of A as
 * a sum of local products by `dgemm` over blocks of the inner index: 2 n^3 / p
 * flops, O(kBlock n) memory, no communication.
 *
 * Spectrum: the families of eigenvalues of optimisation.md, 5.1, P2, and two
 * from the prototype of route P (6.3): exact double eigenvalues and gaps at
 * all scales.
 *
 * MinMatrix: A_ij = min(i, j) + 1 (0-based), with the eigenvalues
 * 1 / (4 sin^2((2k - 1) pi / (4n + 2))), k = 1 .. n: entries exact, eigenvalues
 * in closed form, no generator involved.
 */
#pragma once

#include "EigenExa/LocalLayout.hpp"
#include "EigenExa/Types.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// A family of prescribed eigenvalues.
class Spectrum
{
public:
    /// The families.
    enum class Kind
    {
        Uniform,     ///< equally spaced in [-1, 1]
        Geometric,   ///< (-1)^i kappa^(-i / (n-1)): magnitudes from 1 down to 1 / kappa (parameter kappa)
        Cluster,     ///< max(n/10, 2) values within delta of 1, the others equally spaced in [-1, 0.5] (parameter delta)
        Pairs,       ///< floor(n/2) values equally spaced in [-1, 1], each also shifted by gap (parameter gap)
        Double,      ///< floor(n/2) values equally spaced in [-1, 1], each twice
        Degenerate,  ///< -1, 0, 1, about n/3 times each
        Identity,    ///< all 1
        LowRank,     ///< r values equally spaced in [1, 2], the others 0 (parameter r)
        AllScales    ///< ascending, neighbours 10^-u apart with u uniform in [0, 18], scaled to [0, 1]
    };

private:
    Kind m_kind;
    double m_parameter;

    Spectrum(Kind kind, double parameter) : m_kind(kind), m_parameter(parameter) {}

    /// Value i of count values equally spaced in [a, b] (the midpoint for count = 1).
    static double equallySpaced(Index i, Index count, double a, double b);

public:
    static Spectrum uniform() { return {Kind::Uniform, 0.0}; }
    static Spectrum geometric(double kappa) { return {Kind::Geometric, kappa}; }
    static Spectrum cluster(double delta) { return {Kind::Cluster, delta}; }
    static Spectrum pairs(double gap) { return {Kind::Pairs, gap}; }
    static Spectrum doubled() { return {Kind::Double, 0.0}; }
    static Spectrum degenerate() { return {Kind::Degenerate, 0.0}; }
    static Spectrum identity() { return {Kind::Identity, 1.0}; }
    static Spectrum lowRank(Index rank) { return {Kind::LowRank, static_cast<double>(rank)}; }
    static Spectrum allScales() { return {Kind::AllScales, 0.0}; }

    /// The families the tests run: all kinds, with the parameters of optimisation.md, 5.1, P2.
    static std::vector<Spectrum> families();

    Kind kind() const { return m_kind; }
    double parameter() const { return m_parameter; }

    /// Short name with the parameter, e.g. "cluster 1e-10", for messages.
    std::string name() const;

    /// The n eigenvalues, ascending.
    std::vector<double> values(Index n) const;
};

/// A = Q diag(lambda) Q^T with Q = S H_1 H_2 H_3 (see the file comment).
class KnownSpectrumMatrix
{
public:
    /// Number of Householder reflectors in Q.
    static constexpr Index kReflectors = 3;

    /// Columns of Q per local product in fillLocal().
    static constexpr Index kBlock = 256;

private:
    Index m_n = 0;
    std::vector<double> m_lambda;

    /// The reflectors' vectors u_r, unit length, column r at r * n.
    std::vector<double> m_u;

    /// W = S P, with H_1 H_2 H_3 = I - P U^T (compact WY form), column r at r * n.
    std::vector<double> m_w;

    /// Rows @p rows of Q (global indices), columns k0 .. k0 + count - 1, each
    /// column scaled by @p scale[k] if not null; into @p out (leading dimension ldOut).
    void rowsOfQ(const std::vector<Index> &rows, Index k0, Index count, const double *scale, double *out,
                 Index ldOut) const;

public:
    /**
     * @brief The matrix with the eigenvalues @p lambda.
     * @param lambda The n prescribed eigenvalues, ascending (Spectrum::values).
     * @param seed   Seed of the reflectors' vectors.
     */
    explicit KnownSpectrumMatrix(std::vector<double> lambda, std::uint64_t seed = 1);

    /// Matrix size n.
    Index size() const { return m_n; }

    /// The prescribed eigenvalues, ascending.
    const std::vector<double> &eigenvalues() const { return m_lambda; }

    /// The vector u_r of reflector @p r (unit length, n elements), for tests.
    const double *reflector(Index r) const { return &m_u[static_cast<std::size_t>(r * m_n)]; }

    /// S_ik of the sine transform of size n, the argument reduced in integers.
    static double sine(Index n, Index i, Index k);

    /// Q_ik.
    double q(Index i, Index k) const;

    /// Q, column-major, leading dimension n.
    std::vector<double> qFull() const;

    /**
     * @brief Fills one process's part of A in EigenExa's element-cyclic
     *        layout (as TestMatrix::fillLocal): local column-major array,
     *        leading dimension @p ld; padding rows are not touched.
     */
    void fillLocal(Index gridRows, Index gridCols, Index myGridRow, Index myGridCol, double *local,
                   Index ld) const;

    /// This process's part of A in a new array of ld * layout.colCapacity() doubles; other entries @p padding.
    std::vector<double> local(const LocalLayout &layout, Index ld, double padding = 0.0) const;

    /// The full A, column-major, leading dimension n.
    std::vector<double> full() const;
};

/// A_ij = min(i, j) + 1 with its eigenvalues in closed form (stateless: static members only).
class MinMatrix
{
public:
    MinMatrix() = delete;

    /// A_ij = min(i, j) + 1 (0-based), exact.
    static double element(Index i, Index j);

    /// The n eigenvalues 1 / (4 sin^2((2k - 1) pi / (4n + 2))), k = 1 .. n, ascending.
    static std::vector<double> eigenvalues(Index n);

    /// One process's part, as TestMatrix::fillLocal.
    static void fillLocal(Index n, Index gridRows, Index gridCols, Index myGridRow, Index myGridCol,
                          double *local, Index ld);

    /// The full matrix, column-major, leading dimension n.
    static std::vector<double> full(Index n);
};

}  // namespace EigenExa::Testing
