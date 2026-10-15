/**
 * @file test_pentadiagonal_reduction.cpp
 * @brief Lockstep tests of the pentadiagonal reduction
 *        (src/PentadiagonalReduction.hpp; roadmap phase 4) against the
 *        reference's eigen_prd.
 *
 * The test drives the reference through the whole stage with a copy of
 * eigen_prd_body (src/eigen_prd.F), its parts called through the test shim
 * in the same order. The driver runs on the main thread; the parts that
 * eigen_prd_body calls from all threads of its parallel region (compute_u,
 * au, compute_v, common_2update) run on all threads of a parallel region of
 * their own, those it calls from the master thread on the main thread
 * (eigen_prd_init in a parallel region too, since it sizes its per-thread
 * buffers by the team). The port's parts are called from the main thread
 * (they open their own parallel regions). Before each part that is already
 * ported, the port's part runs on copies of the reference's current inputs;
 * afterwards both outputs must be bit for bit equal. So every ported part
 * is checked on every state the stage passes through. Bit for bit means:
 * equal bits, except that any two NaNs count as equal (Checks::sameValues;
 * the reference itself produces NaNs for the all-ones matrix, see the
 * cases). The checks so far (steps 4.2 to 4.5):
 *  - the panels: count, first column and width of each, in processing
 *    order, as the reference's loop over i_block;
 *  - the workspace: the leading dimension of the vector buffers is the
 *    reference's nv;
 *  - initialise (eigen_prd_init): A (the whole local array, padding
 *    included), d and e;
 *  - loadPanel (eigen_prd_panel_load): A, the panel buffer, the diagonal
 *    buffer and the four vector buffers;
 *  - computeReflectors (eigen_prd_compute_u), for every pair of columns
 *    (before it, the pair's panel columns on every process of the grid row):
 *    the panel buffer, the four vector buffers, the diagonal buffer, e and
 *    the 2 x 2 scalars c; where the reference turns finite inputs into NaN
 *    (the all-ones matrix), the port's results must be the reference's with
 *    D23 applied (the second reflector dropped) and finite; where the
 *    reference sums the Gram matrices over 3 or more processes by hand
 *    (grids with 3 or more grid rows, icpx builds; referenceSumsByHand), the
 *    pair's reflectors (in the panel buffer, u_x, u_y), e and c are compared
 *    with a tolerance instead (D16);
 *  - multiplyMatrix (eigen_prd_au), for every pair: A (the zeroing below
 *    the diagonal), the result v in v_x (the local rows of
 *    the global rows < L), and all other buffers unchanged. Below the result
 *    the port has zeros up to ceil(L / rows) and leaves v_x alone beyond;
 *    the reference's values there are dead (its compute_v zeroes them), and
 *    on grids where rows does not divide cols its diagonal step can write
 *    there (counted, see doc/C++PORT.md, step 4.4). Where the reference
 *    sums v over 3 or more processes by hand (referenceSumsByHand; icpx
 *    builds), v is compared with a tolerance instead (D16). The time of each
 *    call is summed for the port and the reference (each call including the
 *    start of its parallel region);
 *  - computeUpdateVectors (eigen_prd_compute_v), for every pair, run with
 *    the reference's c: all buffers; where the reference sums the products
 *    over 3 or more processes by hand, the pair's v_x and v_y with a
 *    tolerance instead (D16);
 *  - updatePanel (eigen_prd_local_2update), for every pair: all buffers;
 *  - storePanel (eigen_prd_panel_store): A;
 *  - finalise (eigen_prd_final): A, d, and e (entries 0 .. n - 1 of both
 *    parts).
 * The driver itself is checked too: its A, d and e equal those of eigen_prd
 * called as a whole (through FortranStages::reduction).
 *
 * Cases: block sizes 2, 4, 16, 48 for n = 1 .. 100, block sizes 48 and 64
 * for some larger n; both grid orders. A starts as a symmetric test matrix
 * with markers in its padding rows and columns; d and e start with markers.
 * Also matrices that make the pairs of columns rank-deficient, so that
 * computeReflectors takes its other branches: zero, banded (nothing to
 * reduce) and all ones (equal columns), for some n with block sizes 4, 16.
 * CTest runs it on 1, 2, 3, 4, 5, 6, 8, 10, 12 and 20 processes (grids
 * 1 x 1, 1 x 2, 1 x 3, 2 x 2, 1 x 5, 2 x 3, 2 x 4, 2 x 5, 3 x 4, 4 x 5), each
 * with 1, 2 and 3 OpenMP threads.
 *
 * With "--n N --block-size M", only the random matrix of size N with block
 * size M runs, grid order 'C': for timing v := A u at sizes where it
 * matters (the summary line gives the times, maximum over the processes).
 *
 * multiplyMatrix is bit for bit equal only if the port's kernel variant is
 * the one the reference was compiled with (EIGENEXA_REDUCTION_KERNEL: AUTO
 * takes care of that; doc/C++PORT.md, D20); the summary line names the
 * port's variant.
 *
 * The test class derives from PentadiagonalReduction: the port's parts and
 * buffers are its protected members.
 *
 * Needs the Fortran stages (builds with the reference). Returns 0 on every
 * rank if all checks pass.
 */
#include "Checks.hpp"
#include "EigenExa/Config.hpp"
#include "EigenExa/LocalLayout.hpp"
#include "EigenExa/Log.hpp"
#include "FortranStages.hpp"
#include "Math.hpp"
#include "PentadiagonalReduction.hpp"
#include "ProcessGrid.hpp"
#include "Reference.hpp"
#include "TestMatrix.hpp"

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <initializer_list>
#include <iomanip>
#include <numeric>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace EigenExa::Testing
{

/**
 * One run of the stage in lockstep: the port (this object) and the
 * reference's state (A, d, e and the workspace of eigen_prd_stub, with its
 * sizes).
 */
class PentadiagonalReductionTest : public PentadiagonalReduction
{
private:
    /// Marker for entries whose value only has to stay the same.
    static constexpr double kMarker = -7.25;

    /// Whether all entries of @p values are finite (the markers are).
    static bool allFinite(const std::vector<double>& values)
    {
        return std::all_of(values.begin(), values.end(), [](double x) { return std::isfinite(x); });
    }

    /// A copy of from[0 .. size - 1] with the entries offset .. offset + count - 1 := 0.
    static std::vector<double> withZeros(const double* from, std::size_t size, Index offset, Index count)
    {
        std::vector<double> values(from, from + size);
        std::fill_n(values.begin() + offset, count, 0.0);
        return values;
    }

    /// Whether the inputs of the current computeReflectors were finite.
    bool m_finiteInputs = true;

    /// Pairs where D23 changed the result (the reference got NaN from finite inputs).
    Index m_d23Applied = 0;

    /// Pairs where the reference's v_x differs from the port's below the result (dead entries).
    Index m_referenceBeyond = 0;

    /// Calls of multiplyMatrix, and the time of the port's and the reference's calls.
    Index m_products = 0;
    double m_portSeconds = 0.0;
    double m_referenceSeconds = 0.0;

    /// The port's v_x before multiplyMatrix.
    std::vector<double> m_vxInput;

    /// Tolerance where the reference sums by hand (relative to a scale of the values compared).
    static constexpr double kTolerance = 1e-13;

    /// Pairs whose v, or whose reflectors, were compared with kTolerance; the largest relative difference there.
    Index m_toleranceProducts = 0;
    Index m_toleranceReflectors = 0;
    Index m_toleranceUpdates = 0;
    double m_largestDifference = 0.0;

    const std::string m_where;
    const int m_n32;    // n for the reference
    const int m_mOrig;  // the reduction block size as given (the reference's m_orig)
    const int m_nm;     // leading dimension of A and the panel buffer
    const int m_lde;
    int m_nv = 0;

    std::vector<double> m_a, m_d, m_e;
    std::vector<double> m_w, m_uT, m_vT, m_dT, m_uxvx, m_uyvy;
    double m_cReference[4] = {0.0, 0.0, 0.0, 0.0};

    std::vector<std::pair<Index, Index>> m_panels;  // (base, width) in the reference's order

    // Inputs of the current part, saved for the port.
    std::vector<double> m_aPort, m_dPort, m_ePort;

    double* ux() { return m_uxvx.data(); }
    double* vx() { return m_uxvx.data() + static_cast<std::size_t>(Index{m_nv} * m_mOrig); }
    double* uy() { return m_uyvy.data(); }
    double* vy() { return m_uyvy.data() + static_cast<std::size_t>(Index{m_nv} * m_mOrig); }

    std::string at(const std::string& part) const { return m_where + ", " + part; }

    void saveInputs()
    {
        m_aPort = m_a;
        m_dPort = m_d;
        m_ePort = m_e;
    }

    /// The port's buffers := the reference's (which have m_mOrig >= the port's columns).
    void copyBuffersToPort()
    {
        const auto copy = [](const double* from, std::vector<double>& to)
        {
            std::copy(from, from + to.size(), to.begin());
        };
        copy(m_w.data(), m_panel);
        copy(ux(), m_ux);
        copy(uy(), m_uy);
        copy(vx(), m_vx);
        copy(vy(), m_vy);
        copy(m_dT.data(), m_diagonal);
    }

    void compareBuffers(const std::string& part) { compareBuffers(part, m_w.data(), ux(), uy(), vx(), vy()); }

    /// The port's buffers against the reference's, with expected values of w, u_x, u_y, v_x and v_y given separately.
    void compareBuffers(const std::string& part, const double* wExpected, const double* uxExpected,
                        const double* uyExpected, const double* vxExpected, const double* vyExpected)
    {
        const auto equal = [](const double* reference, const std::vector<double>& port)
        {
            return Checks::sameValues(reference, port.data(), static_cast<Index>(port.size()));
        };
        Checks::check(equal(wExpected, m_panel), at(part + ": panel buffer w"));
        Checks::check(equal(uxExpected, m_ux), at(part + ": u_x"));
        Checks::check(equal(uyExpected, m_uy), at(part + ": u_y"));
        Checks::check(equal(vxExpected, m_vx), at(part + ": v_x"));
        Checks::check(equal(vyExpected, m_vy), at(part + ": v_y"));
        Checks::check(equal(m_dT.data(), m_diagonal), at(part + ": diagonal buffer d_t"));
    }

    void compareMatrix(const std::string& part) { Checks::check(Checks::sameValues(m_a, m_aPort), at(part + ": A")); }

    // ---- The reference's parts with the port's checks (master thread) ----

    void checkInitialise()
    {
        saveInputs();
        initialise(m_aPort.data(), m_nm, m_dPort.data(), m_ePort.data(), m_lde);
        // In a parallel region, on the master thread (as in eigen_prd_body):
        // eigen_prd_init allocates the per-thread buffers of eigen_prd_au for
        // the team.
#pragma omp parallel
        {
            if (omp_get_thread_num() == 0)
            {
                eigenexa_reference_prd_init(m_a.data(), m_nm, m_n32, m_d.data(), m_e.data(), m_lde, m_uT.data(),
                                            m_vT.data(), m_nv);
            }
        }
        compareMatrix("initialise");
        Checks::check(Checks::sameValues(m_d, m_dPort), at("initialise: d"));
        Checks::check(Checks::sameValues(m_e, m_ePort), at("initialise: e"));
    }

    void checkLoadPanel(int m0, int iBase, int iBlock)
    {
        m_panels.emplace_back(iBase, m0);
        saveInputs();
        copyBuffersToPort();
        loadPanel(m_aPort.data(), m_nm, iBase, m0);
        eigenexa_reference_prd_panel_load(m_a.data(), m_w.data(), m_nm, m_dT.data(), ux(), uy(), vx(), vy(), m_nv, m0,
                                          iBase, iBlock);
        const std::string part = "loadPanel(base " + std::to_string(iBase) + ")";
        compareMatrix(part);
        compareBuffers(part);
    }

    /// Before the reference's compute_u: the port's computeReflectors on copies of its inputs.
    void runComputeReflectors(int iBase, int i)
    {
        saveInputs();
        copyBuffersToPort();
        m_finiteInputs = allFinite(m_aPort) && allFinite(m_ePort) && allFinite(m_panel) && allFinite(m_ux);
        computeReflectors(iBase, Index{i} - 1, m_ePort.data(), m_lde);
    }

    /**
     * After the reference's compute_u: its outputs against the port's (the
     * pair's first column in panel slot @p slot). Where the reference turns
     * finite inputs into NaN (the sqrt of a negative s22), the port must have
     * applied D23 instead: its outputs must be the reference's with the
     * second reflector dropped as for s22 = 0, i.e. u_0 := 0 above row L
     * (in w, u_x and u_y), e(lde + column - 1) = sigma_0 := 0 and
     * c(0) = 1 / beta_0 := 1. Everything else, the first reflector u_1,
     * sigma_1, beta_1 and the other entries of e, is not touched by D23 and
     * must equal the reference's (which is finite there), and the port's e
     * and c must be finite.
     */
    void compareReflectors(int i, Index slot)
    {
        const Index column = Index{i} - 1;
        const std::string part = "computeReflectors(column " + std::to_string(column) + ")";
        const bool referenceNaN = !allFinite(m_e) || !std::isfinite(m_cReference[0]) || !std::isfinite(m_cReference[3]);
        if (!(m_finiteInputs && referenceNaN))
        {
            // Where the reference sums the Gram matrices (8 and 5 values,
            // over the grid column) by hand, the pair's columns of w, u_x and
            // u_y and its entries of e within kTolerance relative to the
            // largest of these entries of e (sigma_0, sigma_1, sigma_1 r12,
            // A(L, column), the same on every process; the entries of a
            // Householder vector are at most 2 |sigma|), and c relative to
            // itself.
            std::vector<double> w(m_w.begin(), m_w.end());
            std::vector<double> u0x(ux(), ux() + m_ux.size());
            std::vector<double> u0y(uy(), uy() + m_uy.size());
            std::vector<double> e = m_e;
            double c[4] = {m_cReference[0], m_cReference[1], m_cReference[2], m_cReference[3]};
            if (referenceSumsByHand(8, m_layout.gridRows()))
            {
                ++m_toleranceReflectors;
                const double scale = std::max(largestMagnitude(m_e.data() + column - 1, 2),
                                              largestMagnitude(m_e.data() + m_lde + column - 1, 2));
                for (Index k = slot; k <= slot + 1; ++k)
                {
                    compareWithTolerance(m_w.data() + k * m_nm, m_panel.data() + k * m_nm, m_nm, w.data() + k * m_nm,
                                         scale, part + ": panel buffer w");
                    compareWithTolerance(ux() + k * m_nv, m_ux.data() + k * m_nv, m_nv, u0x.data() + k * m_nv, scale,
                                         part + ": u_x");
                    compareWithTolerance(uy() + k * m_nv, m_uy.data() + k * m_nv, m_nv, u0y.data() + k * m_nv, scale,
                                         part + ": u_y");
                }
                for (const Index first : {column - 1, m_lde + column - 1})
                {
                    const auto offset = static_cast<std::size_t>(first);
                    compareWithTolerance(m_e.data() + offset, m_ePort.data() + offset, 2, e.data() + offset, scale,
                                         part + ": e");
                }
                for (const int k : {0, 3})
                {
                    compareWithTolerance(m_cReference + k, m_c + k, 1, c + k, std::abs(m_cReference[k]),
                                         part + ": c");
                }
            }
            compareBuffers(part, w.data(), u0x.data(), u0y.data(), vx(), vy());
            Checks::check(Checks::sameValues(e, m_ePort), at(part + ": e"));
            Checks::check(Checks::sameValues(c, m_c, 4), at(part + ": c"));
            return;
        }

        ++m_d23Applied;
        const std::string d23Part = part + " with D23";
        const Index L = column - 1;
        const Index rowsAbove = m_layout.localRowCount(L);
        const auto w = withZeros(m_w.data(), m_panel.size(), slot * m_nm, rowsAbove);
        const auto u0x = withZeros(ux(), m_ux.size(), slot * m_nv, rowsAbove);
        const auto u0y = withZeros(uy(), m_uy.size(), slot * m_nv, m_layout.localColCount(L));
        compareBuffers(d23Part, w.data(), u0x.data(), u0y.data(), vx(), vy());

        std::vector<double> e = m_e;
        e[static_cast<std::size_t>(m_lde + column - 1)] = 0.0;
        const double c[4] = {1.0, m_cReference[1], m_cReference[2], m_cReference[3]};
        Checks::check(allFinite(m_ePort) && std::isfinite(m_c[0]) && std::isfinite(m_c[3]),
                      at(d23Part + ": the port's e or c is not finite"));
        Checks::check(Checks::sameValues(e, m_ePort), at(d23Part + ": e"));
        Checks::check(Checks::sameValues(c, m_c, 4), at(d23Part + ": c"));
    }

    /// Before the reference's au: the port's multiplyMatrix on copies of its inputs.
    void runMultiplyMatrix(int iBase, int m0, int i)
    {
        saveInputs();
        copyBuffersToPort();
        m_vxInput = m_vx;
        const double start = MPI_Wtime();
        multiplyMatrix(m_aPort.data(), m_nm, iBase, m0, Index{i} - 1);
        m_portSeconds += MPI_Wtime() - start;
        ++m_products;
    }

    /**
     * After the reference's au: A, v and the other buffers against the
     * port's. v must be equal in the local rows of the global rows < L (the
     * result). Below them, the port has zeros up to the common local length
     * ceil(L / rows) and v_x unchanged beyond; the reference's entries there
     * are not compared (they are dead: its compute_v zeroes them up to
     * ceil(L / rows) and nothing reads the rest), only counted where they
     * differ from the port's.
     */
    void compareMultiplyMatrix(int i, Index slot)
    {
        const Index column = Index{i} - 1;
        const Index L = column - 1;
        const std::string part = "multiplyMatrix(column " + std::to_string(column) + ")";
        compareMatrix(part);

        std::vector<double> vxExpected(vx(), vx() + m_vx.size());
        const Index resultRows = m_layout.localRowCount(L);
        const Index rowLength = Math::ceilDiv(L, m_layout.gridRows());
        bool differs = false;
        for (Index k = slot; k <= slot + 1; ++k)
        {
            for (Index r = resultRows; r < m_nv; ++r)
            {
                const auto index = static_cast<std::size_t>(k * m_nv + r);
                const double port = r < rowLength ? 0.0 : m_vxInput[index];
                differs = differs || !Checks::sameBits(vxExpected[index], port);
                vxExpected[index] = port;
            }
        }
        if (differs)
        {
            ++m_referenceBeyond;
        }

        // Where the reference sums v by hand, the result within kTolerance,
        // relative to the largest |v| of the column on all processes (a
        // process may hold only a few, small entries of a short v). The
        // condition is the same on every process, so the reduction is safe.
        const Index rows = m_layout.gridRows();
        const Index cols = m_layout.gridCols();
        if (referenceSumsByHand(2 * Math::ceilDiv(column + 1, cols), rows) ||
            referenceSumsByHand(2 * Math::ceilDiv(column - 1, rows), cols))
        {
            ++m_toleranceProducts;
            for (Index k = slot; k <= slot + 1; ++k)
            {
                const double* reference = vx() + k * m_nv;
                double scale = largestMagnitude(reference, resultRows);
                MPI_Allreduce(MPI_IN_PLACE, &scale, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
                compareWithTolerance(reference, m_vx.data() + k * m_nv, resultRows, vxExpected.data() + k * m_nv, scale,
                                     part + ": v_x");
            }
        }
        compareBuffers(part, m_w.data(), ux(), uy(), vxExpected.data(), vy());
    }

    /**
     * Whether the reference sums a vector of @p length elements over
     * @p processes processes with its own algorithm, so that the port's
     * MPI_Allreduce (D16) can round differently. The reference's C++ reduce
     * (src/comm/comm.hpp, which its parts call through reduce_dbl_C) does so
     * for vectors of fewer than max(processes, 32) elements when it is
     * compiled by icpx (__INTEL_LLVM_COMPILER: a gather to rank 0, summed in
     * rank order with Kahan's compensation); otherwise, and for longer
     * vectors, it calls MPI_Allreduce as the port. Assumes that the
     * reference's C++ was compiled by the same compiler as this test, and
     * that no I_MPI_ADJUST_* variable makes it choose its binary tree for the
     * long vectors. With 1 or 2 processes every algorithm gives the same sum.
     */
    static bool referenceSumsByHand(Index length, Index processes)
    {
#if defined(__INTEL_LLVM_COMPILER)
        return processes >= 3 && length < std::max<Index>(processes, 32);
#else
        (void)length;
        (void)processes;
        return false;
#endif
    }

    /// The largest |value| of the @p count values at @p values (0 for none).
    static double largestMagnitude(const double* values, Index count)
    {
        double largest = 0.0;
        for (Index r = 0; r < count; ++r)
        {
            largest = std::max(largest, std::abs(values[r]));
        }
        return largest;
    }

    /**
     * The @p count values of the port at @p port within kTolerance x
     * @p scale of the reference's at @p reference (any two NaNs count as
     * equal); records the largest difference relative to @p scale, and
     * copies the port's values to @p expected, so that the bitwise
     * comparison of the whole buffer that follows passes there.
     */
    void compareWithTolerance(const double* reference, const double* port, Index count, double* expected,
                              double scale, const std::string& what)
    {
        for (Index r = 0; r < count; ++r)
        {
            const double difference = std::abs(port[r] - reference[r]);
            const double relative = scale > 0.0 ? difference / scale : difference;
            if (std::isfinite(relative))
            {
                m_largestDifference = std::max(m_largestDifference, relative);
            }
            if (!(relative <= kTolerance || Checks::sameValues(port + r, reference + r, 1)))
            {
                std::ostringstream message;
                message << what << " beyond the tolerance: entry " << r << ", port " << port[r] << ", reference "
                        << reference[r] << ", relative difference " << std::scientific << std::setprecision(1)
                        << relative;
                Checks::check(false, at(message.str()));
            }
            expected[r] = port[r];
        }
    }

    /// Before the reference's compute_v: the port's computeUpdateVectors on copies of its inputs (with its c).
    void runComputeUpdateVectors(int iBase, int m0, int i)
    {
        saveInputs();
        copyBuffersToPort();
        std::copy(m_cReference, m_cReference + 4, m_c);
        computeUpdateVectors(iBase, m0, Index{i} - 1);
    }

    /**
     * After the reference's compute_v: all buffers against the port's, bit
     * for bit; where the reference sums the products over the grid column by
     * hand (referenceSumsByHand), the pair's columns of v_x (rows < L) and
     * v_y (columns < L) within kTolerance relative to the largest |v| of the
     * pair on all processes.
     */
    void compareUpdateVectors(int m0, int i, Index slot)
    {
        const Index column = Index{i} - 1;
        const Index L = column - 1;
        const Index previous = Index{m0} - slot - 2;
        const std::string part = "computeUpdateVectors(column " + std::to_string(column) + ")";
        std::vector<double> vxExpected(vx(), vx() + m_vx.size());
        std::vector<double> vyExpected(vy(), vy() + m_vy.size());
        if (referenceSumsByHand(previous > 0 ? 4 * (previous + 2) : 5, m_layout.gridRows()))
        {
            ++m_toleranceUpdates;
            const Index rows = m_layout.localRowCount(L);
            const Index cols = m_layout.localColCount(L);
            double scale = std::max(largestMagnitude(vx() + slot * m_nv, rows),
                                    largestMagnitude(vx() + (slot + 1) * m_nv, rows));
            MPI_Allreduce(MPI_IN_PLACE, &scale, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
            for (Index k = slot; k <= slot + 1; ++k)
            {
                compareWithTolerance(vx() + k * m_nv, m_vx.data() + k * m_nv, rows, vxExpected.data() + k * m_nv,
                                     scale, part + ": v_x");
                compareWithTolerance(vy() + k * m_nv, m_vy.data() + k * m_nv, cols, vyExpected.data() + k * m_nv,
                                     scale, part + ": v_y");
            }
        }
        compareBuffers(part, m_w.data(), ux(), uy(), vxExpected.data(), vyExpected.data());
    }

    /// Before the reference's local_2update: the port's updatePanel on copies of its inputs.
    void runUpdatePanel(int iBase, int i)
    {
        copyBuffersToPort();
        updatePanel(iBase, Index{i} - 1);
    }

    void checkStorePanel(int m0, int iBase)
    {
        saveInputs();
        copyBuffersToPort();
        storePanel(m_aPort.data(), m_nm, iBase, m0);
        eigenexa_reference_prd_panel_store(m_a.data(), m_w.data(), m_nm, m_dT.data(), m0, iBase);
        compareMatrix("storePanel(base " + std::to_string(iBase) + ")");
    }

    void checkFinalise()
    {
        saveInputs();
        finalise(m_aPort.data(), m_nm, m_dPort.data(), m_ePort.data(), m_lde);
        eigenexa_reference_prd_final(m_a.data(), m_nm, m_n32, m_d.data(), m_e.data(), m_lde, m_uT.data());
        compareMatrix("finalise");
        Checks::check(Checks::sameValues(m_d, m_dPort), at("finalise: d"));
        Checks::check(Checks::sameValues(m_e.data(), m_ePort.data(), m_n) &&
                          Checks::sameValues(m_e.data() + m_lde, m_ePort.data() + m_lde, m_n),
                      at("finalise: e"));
    }

    /// Runs @p part on all threads of a parallel region of its own.
    template <typename Part>
    static void onAllThreads(Part part)
    {
#pragma omp parallel
        {
            part();
        }
    }

    /// The stage, as eigen_prd_body (see the file comment for the threads).
    void runLockstep()
    {
        const int n = m_n32;
        const int m = std::min(m_mOrig, n);
        const int nm = m_nm;
        const int nv = m_nv;

        checkInitialise();

        // The reference's loop bounds, verbatim (doc/C++PORT.md, coding style).
        const int mm = ((n - (2 + n % 2)) - 1) / m + 1 + 1;
        for (int iBlock = mm; iBlock >= 2; --iBlock)
        {
            const int iBase = (iBlock - 2) * m + (2 + n % 2);
            const int m0 = std::min(m, n - iBase);
            if (m0 < 1)
            {
                continue;
            }

            checkLoadPanel(m0, iBase, iBlock);

            const int k3 = std::max(1, 3 * (2 - iBlock));
            for (int k1 = m0; k1 >= k3; k1 -= 2)
            {
                const int k4 = k1 - 1;
                const Index slot = Index{k4} - 1;  // panel slot of the pair's first column
                const int i = iBase + k1;

                runComputeReflectors(iBase, i);
                onAllThreads([&]
                {
                    eigenexa_reference_prd_compute_u(m_w.data() + slot * nm, nm, ux() + slot * nv, uy() + slot * nv,
                                                     nv, m_uT.data(), m_vT.data(), i, m_cReference, m_e.data(),
                                                     m_lde);
                });
                compareReflectors(i, slot);

                runMultiplyMatrix(iBase, m0, i);
                const double start = MPI_Wtime();
                onAllThreads([&]
                {
                    eigenexa_reference_prd_au(m_a.data(), nm, ux() + slot * nv, uy() + slot * nv, vx() + slot * nv,
                                              nv, m_uT.data(), m_vT.data(), m_dT.data(), i, iBase, m0);
                });
                m_referenceSeconds += MPI_Wtime() - start;
                compareMultiplyMatrix(i, slot);

                runComputeUpdateVectors(iBase, m0, i);
                onAllThreads([&]
                {
                    eigenexa_reference_prd_compute_v(ux(), vx(), vy(), nv, m_uT.data(), m_vT.data(), m_cReference,
                                                     i, iBase, m0);
                });
                compareUpdateVectors(m0, i, slot);

                runUpdatePanel(iBase, i);
                eigenexa_reference_prd_local_2update(m_w.data(), nm, ux(), uy(), vx(), vy(), nv, iBase, i);
                compareBuffers("updatePanel(column " + std::to_string(i - 1) + ")");
            }

            checkStorePanel(m0, iBase);

            onAllThreads([&]
            {
                eigenexa_reference_common_2update(m_a.data(), nm, ux(), uy(), vx(), vy(), nv, m0, iBase);
            });
        }

        checkFinalise();

        // The panels, as the port enumerates them (processed from the last to the first).
        const Index count = panelCount();
        std::vector<std::pair<Index, Index>> portPanels;
        for (Index panel = count - 1; panel >= 0; --panel)
        {
            portPanels.emplace_back(panelBase(panel), panelWidth(panel));
        }
        Checks::check(portPanels == m_panels, at("panels: " + std::to_string(count) + ", reference " +
                                                 std::to_string(m_panels.size()) + " (or different columns)"));
    }

    /// The driver against eigen_prd as a whole, run on @p a, @p d, @p e: copies of the initial A, d and e.
    void compareWithWholeStage(std::vector<double> a, std::vector<double> d, std::vector<double> e)
    {
        FortranStages::reduction(m_n, a.data(), m_nm, d.data(), e.data(), m_lde, m_mOrig);
        Checks::check(Checks::sameBits(a, m_a), at("driver: A differs from eigen_prd's"));
        Checks::check(Checks::sameBits(d, m_d), at("driver: d differs from eigen_prd's"));
        Checks::check(Checks::sameBits(e, m_e), at("driver: e differs from eigen_prd's"));
    }

public:
    /// The matrices: the test matrix, or one that makes the pairs of columns rank-deficient.
    enum class Matrix
    {
        Random,  ///< the test matrix (seed 5)
        Zero,    ///< all zero: both reflectors of every pair vanish
        Banded,  ///< the test matrix with the elements outside the band set to 0: nothing to reduce
        Ones     ///< all elements 1: the columns of every pair are equal, the second reflector vanishes
    };

    static const char* nameOf(Matrix matrix)
    {
        switch (matrix)
        {
        case Matrix::Random:
            return "random";
        case Matrix::Zero:
            return "zero";
        case Matrix::Banded:
            return "banded";
        case Matrix::Ones:
            return "ones";
        }
        return "?";
    }

    PentadiagonalReductionTest(const ProcessGrid& grid, char order, Index n, Index blockSize, Matrix matrix)
        : PentadiagonalReduction(grid, n, blockSize),
          m_where("order " + std::string(1, order) + ", n = " + std::to_string(n) + ", block size " +
                  std::to_string(blockSize) + ", " + nameOf(matrix) + " matrix"),
          m_n32(static_cast<int>(n)),
          m_mOrig(static_cast<int>(blockSize)),
          m_nm(static_cast<int>(m_layout.ld())),
          m_lde(static_cast<int>(Math::roundUp(n, 4)))
    {
        // A: a symmetric test matrix, markers in the padding; d and e: markers. The
        // local array as PentaSolver::layout(n) has it (back-transformation block size 128).
        const LocalLayout layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), 128);
        m_a = TestMatrix::local(n, 5, layout, layout.ld(), 1.0, kMarker);
        for (Index j = 0; j < layout.localCols(); ++j)
        {
            for (Index i = 0; i < layout.localRows(); ++i)
            {
                double& element = m_a[static_cast<std::size_t>(i + j * layout.ld())];
                const Index distance = layout.globalCol(j) - layout.globalRow(i);
                if (matrix == Matrix::Zero || (matrix == Matrix::Banded && (distance > 2 || distance < -2)))
                {
                    element = 0.0;
                }
                else if (matrix == Matrix::Ones)
                {
                    element = 1.0;
                }
            }
        }
        m_d.assign(static_cast<std::size_t>(n), kMarker);
        m_e.assign(static_cast<std::size_t>(2 * m_lde), kMarker);

        // The workspace of eigen_prd_stub (src/eigen_prd.F), zeroed as there.
        const int rows = grid.rows();
        const int cols = grid.cols();
        const int nx = static_cast<int>(Math::ceilDiv(m_n32, rows));
        CSTAB_get_optdim_c(nx + 2, 6, 64, 96, &m_nv);
        const int kx = cols / std::gcd(rows, cols);
        const int nz = static_cast<int>(Math::ceilDiv(nx, kx));
        const int ny = nz * std::max(rows, cols);
        const int mm = std::max(m_mOrig, 2);
        const Index l1 = std::max(Index{mm} * ny, Index{nx} + 4 * m_mOrig + 6);
        const Index l2 = std::max(Index{mm} * nz, Index{nx} + 4 * m_mOrig + 6);
        constexpr Index slack = 1024;
        m_w.assign(static_cast<std::size_t>(Index{m_nm} * m_mOrig + slack), 0.0);
        m_uT.assign(static_cast<std::size_t>(l1 + slack), 0.0);
        m_vT.assign(static_cast<std::size_t>(l2 + slack), 0.0);
        m_dT.assign(static_cast<std::size_t>(Index{m_nv} + slack), 0.0);
        m_uxvx.assign(static_cast<std::size_t>(Index{m_nv} * 2 * m_mOrig + slack), 0.0);
        m_uyvy.assign(static_cast<std::size_t>(Index{m_nv} * 2 * m_mOrig + slack), 0.0);

        Checks::check(m_ldv == m_nv, at("leading dimension of the vector buffers " + std::to_string(m_ldv) +
                                        ", reference nv " + std::to_string(m_nv)));
        Checks::check(m_ldPanel == m_nm, at("leading dimension of the panel buffer"));
    }

    /// What a run of the stage counted (summed over the cases in run()).
    struct Summary
    {
        Index panels = 0;           ///< panels in lockstep
        Index d23Applied = 0;       ///< pairs where D23 changed the result
        Index referenceBeyond = 0;  ///< pairs where the reference's v_x differs below the result (dead entries)
        Index products = 0;         ///< calls of multiplyMatrix
        Index toleranceProducts = 0;     ///< pairs whose v was compared with kTolerance
        Index toleranceReflectors = 0;   ///< pairs whose reflectors were compared with kTolerance
        Index toleranceUpdates = 0;      ///< pairs whose update vectors were compared with kTolerance
        double largestDifference = 0.0;  ///< the largest relative difference there
        double portSeconds = 0.0;       ///< time of the port's multiplyMatrix
        double referenceSeconds = 0.0;  ///< time of the reference's eigen_prd_au

        void add(const Summary& other)
        {
            panels += other.panels;
            d23Applied += other.d23Applied;
            referenceBeyond += other.referenceBeyond;
            products += other.products;
            toleranceProducts += other.toleranceProducts;
            toleranceReflectors += other.toleranceReflectors;
            toleranceUpdates += other.toleranceUpdates;
            largestDifference = std::max(largestDifference, other.largestDifference);
            portSeconds += other.portSeconds;
            referenceSeconds += other.referenceSeconds;
        }
    };

    /// The stage in lockstep with the reference, then the driver against eigen_prd.
    Summary check()
    {
        const std::vector<double> a = m_a;
        const std::vector<double> d = m_d;
        const std::vector<double> e = m_e;
        runLockstep();
        compareWithWholeStage(a, d, e);
        Summary summary;
        summary.panels = static_cast<Index>(m_panels.size());
        summary.d23Applied = m_d23Applied;
        summary.referenceBeyond = m_referenceBeyond;
        summary.products = m_products;
        summary.toleranceProducts = m_toleranceProducts;
        summary.toleranceReflectors = m_toleranceReflectors;
        summary.toleranceUpdates = m_toleranceUpdates;
        summary.largestDifference = m_largestDifference;
        summary.portSeconds = m_portSeconds;
        summary.referenceSeconds = m_referenceSeconds;
        return summary;
    }

    /// A case: the matrix and its size, the block size.
    struct Case
    {
        Index n;
        Index blockSize;
        Matrix matrix;
    };

    /**
     * The cases: all (see the file comment), or with "--n N --block-size M"
     * only the random matrix of that size and block size. Sets @p orders to
     * the grid orders to run ("CR", or "C" for a single case).
     */
    static std::vector<Case> casesFrom(int argc, char** argv, std::string& orders)
    {
        Index singleN = 0;
        Index singleBlockSize = 0;
        for (int k = 1; k < argc; ++k)
        {
            const std::string arg = argv[k];
            if ((arg == "--n" || arg == "--block-size") && k + 1 < argc)
            {
                (arg == "--n" ? singleN : singleBlockSize) = std::strtoll(argv[++k], nullptr, 10);
            }
            else
            {
                Log::fail("usage: test_pentadiagonal_reduction [--n N --block-size M]", MPI_COMM_WORLD, 1);
            }
        }
        if (singleN != 0 || singleBlockSize != 0)
        {
            if (singleN < 1 || singleBlockSize < 2 || singleBlockSize % 2 != 0)
            {
                Log::fail("--n must be positive, --block-size even and positive", MPI_COMM_WORLD, 1);
            }
            orders = "C";
            return {{singleN, singleBlockSize, Matrix::Random}};
        }

        orders = "CR";
        std::vector<Case> cases;
        for (const Index blockSize : {2, 4, 16, 48})
        {
            for (Index n = 1; n <= 100; ++n)
            {
                cases.push_back({n, blockSize, Matrix::Random});
            }
        }
        for (const Index n : {127, 128, 200, 301})
        {
            cases.push_back({n, 48, Matrix::Random});
            cases.push_back({n, 64, Matrix::Random});
        }
        for (const Matrix matrix : {Matrix::Zero, Matrix::Banded, Matrix::Ones})
        {
            for (const Index n : {1, 2, 3, 4, 5, 6, 7, 10, 17, 40})
            {
                cases.push_back({n, 4, matrix});
            }
            cases.push_back({100, 16, matrix});
        }
        return cases;
    }

    /// Runs all cases; returns the exit code.
    static int run(int argc, char** argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);

        std::string orders;
        const std::vector<Case> cases = casesFrom(argc, argv, orders);

        int rows = 0, cols = 0;
        Summary summary;
        for (const char order : orders)
        {
            const GridOrder gridOrder = ProcessGrid::orderFromLetter(order);
            FortranStages::init(MPI_COMM_WORLD, gridOrder);
            {
                const ProcessGrid grid(MPI_COMM_WORLD, gridOrder);
                rows = grid.rows();
                cols = grid.cols();
                for (const Case& c : cases)
                {
                    summary.add(PentadiagonalReductionTest(grid, order, c.n, c.blockSize, c.matrix).check());
                }
            }
            FortranStages::free();
        }

        double seconds[2] = {summary.portSeconds, summary.referenceSeconds};
        MPI_Allreduce(MPI_IN_PLACE, seconds, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        Index counts[4] = {summary.referenceBeyond, summary.toleranceProducts, summary.toleranceReflectors,
                           summary.toleranceUpdates};
        MPI_Allreduce(MPI_IN_PLACE, counts, 4, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
        const Index referenceBeyond = counts[0];
        double largestDifference = summary.largestDifference;
        MPI_Allreduce(MPI_IN_PLACE, &largestDifference, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        std::ostringstream tolerance;
        if (counts[1] > 0 || counts[2] > 0 || counts[3] > 0)
        {
            tolerance << "; where the reference sums by hand, compared with a tolerance: v in " << counts[1]
                      << ", the reflectors in " << counts[2] << ", the update vectors in " << counts[3]
                      << " pair(s) on all processes together, largest relative difference " << std::scientific
                      << std::setprecision(1) << largestDifference;
        }
        std::ostringstream times;
        times << std::fixed << std::setprecision(3) << seconds[0] << " s, reference " << seconds[1] << " s";

        const int result = Checks::summarise(
            "PentadiagonalReduction on a " + std::to_string(rows) + " x " + std::to_string(cols) + " grid, " +
            std::to_string(omp_get_max_threads()) + " thread(s), " + (EIGENEXA_REDUCTION_KERNEL_INTEL ? "Intel" : "generic") +
            " kernel: " + std::to_string(orders.size() * cases.size()) +
            " stages, " + std::to_string(summary.panels) + " panels in lockstep with the reference (D23 applied in " +
            std::to_string(summary.d23Applied) + " pair(s) on this process; the reference's v_x differs below the "
            "result in " + std::to_string(referenceBeyond) + " pair(s) on all processes together" + tolerance.str() +
            "); v := A u (" +
            std::to_string(summary.products) + " calls): port " + times.str() + " (maximum over the processes)");
        MPI_Finalize();
        return result;
    }
};

}  // namespace EigenExa::Testing

int main(int argc, char** argv)
{
    return EigenExa::Testing::PentadiagonalReductionTest::run(argc, argv);
}
