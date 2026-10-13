/**
 * @file test_pentadiagonal_reduction.cpp
 * @brief Lockstep tests of the pentadiagonal reduction
 *        (src/PentadiagonalReduction.hpp; roadmap phase 4) against the
 *        reference's eigen_prd.
 *
 * The test drives the reference through the whole stage with a copy of
 * eigen_prd_body (src/eigen_prd.F): the same OpenMP parallel region, the
 * same barriers, the reference's parts called through the test shim. Before
 * each part that is already ported, the port's part runs on copies of the
 * reference's current inputs; afterwards both outputs must be bit for bit
 * equal. So every ported part is checked on every state the stage passes
 * through. The checks so far (step 4.2):
 *  - the panels: count, first column and width of each, in processing
 *    order, as the reference's loop over i_block;
 *  - the workspace: the leading dimension of the vector buffers is the
 *    reference's nv;
 *  - initialise (eigen_prd_init): A (the whole local array, padding
 *    included), d and e;
 *  - loadPanel (eigen_prd_panel_load): A, the panel buffer, the diagonal
 *    buffer and the four vector buffers;
 *  - storePanel (eigen_prd_panel_store): A;
 *  - finalise (eigen_prd_final): A, d, and e (entries 0 .. n - 1 of both
 *    parts).
 * The driver itself is checked too: its A, d and e equal those of eigen_prd
 * called as a whole (through FortranStages::reduction).
 *
 * Cases: block sizes 2, 4, 16, 48 for n = 1 .. 100, block sizes 48 and 64
 * for some larger n; both grid orders. A starts as a symmetric test matrix
 * with markers in its padding rows and columns; d and e start with markers.
 * CTest runs it on 1, 2, 4 and 6 processes, with 1 and 2 OpenMP threads.
 *
 * The test class derives from PentadiagonalReduction: the port's parts and
 * buffers are its protected members.
 *
 * Needs the Fortran stages (builds with the reference). Returns 0 on every
 * rank if all checks pass.
 */
#include "Checks.hpp"
#include "EigenExa/LocalLayout.hpp"
#include "FortranStages.hpp"
#include "Math.hpp"
#include "PentadiagonalReduction.hpp"
#include "ProcessGrid.hpp"
#include "Reference.hpp"
#include "TestMatrix.hpp"

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cstddef>
#include <initializer_list>
#include <numeric>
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

    const std::string m_where;
    const int m_n32;    // n for the reference
    const int m_mOrig;  // the reduction block size as given (the reference's m_orig)
    const int m_nm;     // leading dimension of A and the panel buffer
    const int m_lde;
    int m_nv = 0;

    std::vector<double> m_a, m_d, m_e;
    std::vector<double> m_w, m_uT, m_vT, m_dT, m_uxvx, m_uyvy;
    double m_c[4] = {0.0, 0.0, 0.0, 0.0};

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

    void compareBuffers(const std::string& part)
    {
        const auto equal = [](const double* reference, const std::vector<double>& port)
        {
            return Checks::sameBits(reference, port.data(), static_cast<Index>(port.size()));
        };
        Checks::check(equal(m_w.data(), m_panel), at(part + ": panel buffer w"));
        Checks::check(equal(ux(), m_ux), at(part + ": u_x"));
        Checks::check(equal(uy(), m_uy), at(part + ": u_y"));
        Checks::check(equal(vx(), m_vx), at(part + ": v_x"));
        Checks::check(equal(vy(), m_vy), at(part + ": v_y"));
        Checks::check(equal(m_dT.data(), m_diagonal), at(part + ": diagonal buffer d_t"));
    }

    void compareMatrix(const std::string& part) { Checks::check(Checks::sameBits(m_a, m_aPort), at(part + ": A")); }

    // ---- The reference's parts with the port's checks (master thread) ----

    void checkInitialise()
    {
        saveInputs();
        initialise(m_aPort.data(), m_nm, m_dPort.data(), m_ePort.data(), m_lde);
        eigenexa_reference_prd_init(m_a.data(), m_nm, m_n32, m_d.data(), m_e.data(), m_lde, m_uT.data(), m_vT.data(),
                                    m_nv);
        compareMatrix("initialise");
        Checks::check(Checks::sameBits(m_d, m_dPort), at("initialise: d"));
        Checks::check(Checks::sameBits(m_e, m_ePort), at("initialise: e"));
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
        Checks::check(Checks::sameBits(m_d, m_dPort), at("finalise: d"));
        Checks::check(Checks::sameBits(m_e.data(), m_ePort.data(), m_n) &&
                          Checks::sameBits(m_e.data() + m_lde, m_ePort.data() + m_lde, m_n),
                      at("finalise: e"));
    }

    /// The stage, as eigen_prd_body: all threads of one parallel region.
    void runLockstep()
    {
        const int n = m_n32;
        const int m = std::min(m_mOrig, n);
        const int nm = m_nm;
        const int nv = m_nv;

#pragma omp parallel
        {
            const bool master = omp_get_thread_num() == 0;
            if (master)
            {
                checkInitialise();
            }

            // The reference's loop bounds, verbatim (doc/C++PORT.md, coding style).
            const int mm = ((n - (2 + n % 2)) - 1) / m + 1 + 1;

#pragma omp barrier

            for (int iBlock = mm; iBlock >= 2; --iBlock)
            {
#pragma omp barrier
                const int iBase = (iBlock - 2) * m + (2 + n % 2);
                const int m0 = std::min(m, n - iBase);
                if (m0 < 1)
                {
                    continue;
                }

                if (master)
                {
                    checkLoadPanel(m0, iBase, iBlock);
                }

                const int k3 = std::max(1, 3 * (2 - iBlock));

#pragma omp barrier

                for (int k1 = m0; k1 >= k3; k1 -= 2)
                {
                    const int k4 = k1 - 1;
                    const Index column = Index{k4} - 1;

#pragma omp barrier

                    const int i = iBase + k1;
                    eigenexa_reference_prd_compute_u(m_w.data() + column * nm, nm, ux() + column * nv,
                                                     uy() + column * nv, nv, m_uT.data(), m_vT.data(), i, m_c,
                                                     m_e.data(), m_lde);
#pragma omp barrier
                    eigenexa_reference_prd_au(m_a.data(), nm, ux() + column * nv, uy() + column * nv,
                                              vx() + column * nv, nv, m_uT.data(), m_vT.data(), m_dT.data(), i, iBase,
                                              m0);
#pragma omp barrier
                    eigenexa_reference_prd_compute_v(ux(), vx(), vy(), nv, m_uT.data(), m_vT.data(), m_c, i, iBase, m0);
#pragma omp barrier
                    if (master)
                    {
                        eigenexa_reference_prd_local_2update(m_w.data(), nm, ux(), uy(), vx(), vy(), nv, iBase, i);
                    }
                }

#pragma omp barrier

                if (master)
                {
                    checkStorePanel(m0, iBase);
                }

#pragma omp barrier

                eigenexa_reference_common_2update(m_a.data(), nm, ux(), uy(), vx(), vy(), nv, m0, iBase);

#pragma omp barrier
#pragma omp barrier
            }

#pragma omp barrier

            if (master)
            {
                checkFinalise();
            }
        }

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
    PentadiagonalReductionTest(const ProcessGrid& grid, char order, Index n, Index blockSize)
        : PentadiagonalReduction(grid, n, blockSize),
          m_where("order " + std::string(1, order) + ", n = " + std::to_string(n) + ", block size " +
                  std::to_string(blockSize)),
          m_n32(static_cast<int>(n)),
          m_mOrig(static_cast<int>(blockSize)),
          m_nm(static_cast<int>(m_layout.ld())),
          m_lde(static_cast<int>(Math::roundUp(n, 4)))
    {
        // A: a symmetric test matrix, markers in the padding; d and e: markers. The
        // local array as PentaSolver::layout(n) has it (back-transformation block size 128).
        const LocalLayout layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), 128);
        m_a = TestMatrix::local(n, 5, layout, layout.ld(), 1.0, kMarker);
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

    /// The stage in lockstep with the reference, then the driver against eigen_prd; returns the number of panels.
    Index check()
    {
        const std::vector<double> a = m_a;
        const std::vector<double> d = m_d;
        const std::vector<double> e = m_e;
        runLockstep();
        compareWithWholeStage(a, d, e);
        return static_cast<Index>(m_panels.size());
    }

    /// Runs all cases; returns the exit code.
    static int run(int argc, char** argv)
    {
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);

        std::vector<std::pair<Index, Index>> cases;  // (n, block size)
        for (const Index blockSize : {2, 4, 16, 48})
        {
            for (Index n = 1; n <= 100; ++n)
            {
                cases.emplace_back(n, blockSize);
            }
        }
        for (const Index n : {127, 128, 200, 301})
        {
            cases.emplace_back(n, 48);
            cases.emplace_back(n, 64);
        }

        int rows = 0, cols = 0;
        Index panels = 0;
        for (const char order : {'C', 'R'})
        {
            const GridOrder gridOrder = ProcessGrid::orderFromLetter(order);
            FortranStages::init(MPI_COMM_WORLD, gridOrder);
            {
                const ProcessGrid grid(MPI_COMM_WORLD, gridOrder);
                rows = grid.rows();
                cols = grid.cols();
                for (const auto& [n, blockSize] : cases)
                {
                    panels += PentadiagonalReductionTest(grid, order, n, blockSize).check();
                }
            }
            FortranStages::free();
        }

        const int result = Checks::summarise("PentadiagonalReduction on a " + std::to_string(rows) + " x " +
                                             std::to_string(cols) + " grid, " + std::to_string(omp_get_max_threads()) +
                                             " thread(s): " + std::to_string(2 * cases.size()) + " stages, " +
                                             std::to_string(panels) + " panels in lockstep with the reference");
        MPI_Finalize();
        return result;
    }
};

}  // namespace EigenExa::Testing

int main(int argc, char** argv)
{
    return EigenExa::Testing::PentadiagonalReductionTest::run(argc, argv);
}
