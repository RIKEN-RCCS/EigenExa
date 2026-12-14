/**
 * @file test_divide_and_conquer.cpp
 * @brief Lockstep tests of the divide-and-conquer (roadmap phase 5) against
 *        the reference's eigen_dcx.
 *
 * The test drives the reference through the whole stage with a copy of
 * eigen_dcx (src/dcx.F), my_pdsxedc, my_pdlaed0 and my_pdlaed1 in C++: the
 * reference's own arithmetic in these routines (the scaling, the tearing of
 * T with its 2 x 2 SVDs, the normalisation of z, the pdgemm calls) is
 * repeated here with the same library calls, and its parts (my_pdlaedz,
 * my_pdlaed2, my_pdlaed3, lapack_eigen2, my_pdlasrt, dc_redist1,
 * dc_redist2) are called through the test shim, on the threads the
 * reference uses: my_pdlaedz and my_pdlaed3 on all threads of a parallel
 * region of their own (in the reference: regions in my_pdlaed0 and
 * my_pdlaed1), the others on the main thread. The port's parts run before
 * the reference's on copies of their inputs and are compared bit for bit
 * (doc/C++PORT.md, phase 5).
 *
 * Checks (steps 5.0 to 5.9, 6.3):
 *  - the driver's eigenvalues, its Z (the local part; until
 *    optimisation.md C9b the whole local array, padding included) and its
 *    info equal those of eigen_dcx called as a whole
 *    (eigenexa_reference_dcx), bit for bit;
 *  - the port's layout of Q (block size, local rows and columns, leading
 *    dimension, storage columns), its descriptor (but its BLACS context)
 *    and its workspace sizes equal the reference's (but the term ldz nx of
 *    lwork, step 6.3); since C9b the driver runs on the port's padded
 *    leading dimension of Q, at least the reference's lddz, so the rest of
 *    Z's array (where Q was) differs from eigen_dcx's;
 *  - scaleT (my_pdsxedc's scaling): the norm, d and e;
 *  - the subproblem tree (my_pdlaed0's IWORK after its prefix sums);
 *  - tear (my_pdlaed0's tearing): d and e;
 *  - solveLeaves (lapack_eigen2 on the owners, the sum of the leaves'
 *    eigenvalues): d and Q (the whole local array of Z);
 *  - for every merge: mergeVectors (the vectors of its rank-one updates);
 *    for each update formZ (my_pdlaedz): z; normaliseZ: rho and z;
 *    deflate (my_pdlaed2): k, rho, z, d, Q (the whole local array), and if
 *    k > 0 dlamda, w, Q2 (the subproblem's local rows), the index tables
 *    and the update's column ranges; if k > 0 solveSecular (my_pdlaed3):
 *    info, d, dlamda, Loewner's z and U (the subproblem's local rows);
 *    rankOneUpdate (my_pdlaed1 as a whole): info, d and Q;
 *  - mergeSubproblems (my_pdlaed0's merges as a whole): info, d and Q;
 *  - sortEigenpairs (my_pdlasrt): d and Q;
 *  - solveBlockCyclic (my_pdsxedc as a whole): d, e, Q, and its info
 *    against the merges' info (D29: the reference overwrites it);
 *  - redistribute (eigen_dcx's redistribution): Z's local part, and the
 *    rest of Z's local array unchanged (D31: the reference also writes
 *    some padding there);
 *  - solve (the port as a whole) against eigen_dcx: the eigenvalues, e,
 *    Z's local part and its info against the merges' (D29).
 *
 * The test class derives from DivideAndConquer: the port's parts and
 * buffers are its protected members.
 *
 * Cases: pentadiagonal T generated directly (no reduction), in the input
 * format of eigen_dcx (e(i) = T(i, i + 1), e(lde + i) = T(i, i + 2), 0-based,
 * the rest zero): random entries; tridiagonal (second subdiagonal zero);
 * split (the couplings between the leaves of 64 rows zero, so that the rank-one
 * updates of the merges vanish, rho = 0); deflating (a constant diagonal with
 * tiny off-diagonal entries); clustered (diagonal entries -1, 0 or 1, small
 * off-diagonal entries); identity; and reduced: T from the reference's
 * reduction of the test matrix with seed 1, the T the solver's D&C sees (a
 * random banded T deflates far more: its eigenvectors are localised). Sizes 1 .. 10 and around the leaf size 64
 * up to 300; both grid orders. CTest runs it on 1, 2, 3, 4, 5, 6, 8, 10, 12 and
 * 20 processes, each with 1, 2 and 3 OpenMP threads (the reference's result
 * depends on the number of threads, D27).
 *
 * With "--n N [--kind K]", only that case runs (reduced by default, grid
 * order 'C'), and the summary line gives the time of each part of the
 * driver, of eigen_dcx as a whole, of the port's redistribution and of the
 * port's solve as a whole (maximum over the processes): the baseline of
 * step 5.0 and the port's times.
 *
 * Built only with the reference (EIGENEXA_WITH_REFERENCE). Returns 0 on
 * every rank if all checks pass.
 */
#include "Checks.hpp"
#include "EigenExa/LocalLayout.hpp"
#include "EigenExa/Log.hpp"
#include "DivideAndConquer.hpp"
#include "Lapack.hpp"
#include "Math.hpp"
#include "ProcessGrid.hpp"
#include "Reference.hpp"
#include "TestMatrix.hpp"

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

namespace EigenExa::Testing
{

/// One run of the stage: the reference's eigen_dcx as a whole and the lockstep driver.
class DivideAndConquerTest : public DivideAndConquer
{
public:
    /// The kinds of T (see the file comment).
    enum class Kind
    {
        Random,
        Tridiagonal,
        Split,
        Deflating,
        Clustered,
        Identity,
        Reduced
    };

    /// Times of the parts in the driver (seconds; this process).
    struct Times
    {
        double scaling = 0.0;      ///< my_pdsxedc's scaling and unscaling
        double tearing = 0.0;      ///< my_pdlaed0: the SVDs of the couplings and the corrections
        double leaves = 0.0;       ///< lapack_eigen2 of the own leaves
        double leafSum = 0.0;      ///< the sum of the leaves' eigenvalues
        double vectorZ = 0.0;      ///< my_pdlaedz and the normalisation
        double deflation = 0.0;    ///< my_pdlaed2
        double identity = 0.0;     ///< pdlaset of U
        double secular = 0.0;      ///< my_pdlaed3
        double update = 0.0;       ///< pdgemm Q := Q2 U
        double copies = 0.0;       ///< the deflated columns copied
        double sort = 0.0;         ///< my_pdlasrt
        double redistribution = 0.0;  ///< dc_redist1, dc_redist2 (or the copy on one process)
        double broadcast = 0.0;    ///< the broadcast of the eigenvalues
        double total = 0.0;        ///< the whole driver
        double reference = 0.0;    ///< eigen_dcx as a whole (the reference's own time, for comparison)
        double portRedistribution = 0.0;  ///< DivideAndConquer::redistribute (the port's, step 5.8)
        double port = 0.0;                ///< DivideAndConquer::solve as a whole (the port's)

        static constexpr int kCount = 17;

        /// The times as an array (in the order of the members).
        void toArray(double (&values)[kCount]) const
        {
            const double all[kCount] = {scaling,  tearing, leaves, leafSum,        vectorZ,   deflation,
                                        identity, secular, update, copies,         sort,      redistribution,
                                        broadcast, total,  reference, portRedistribution, port};
            std::copy(all, all + kCount, values);
        }
    };

private:
    /// Half-bandwidth of T (the reference's HBW).
    static constexpr int kHbw = 2;

    /// The reference's eigen_NB: the block size of Q and the leaf size.
    static constexpr int kLeafSize = 64;

    const std::string m_where;
    const int m_n32;             ///< n for the reference
    const int m_lde;
    const LocalLayout m_layout;  ///< the element-cyclic layout of Z (back-transformation block size 128)
    const int m_ldz32;           ///< ldz for the reference
    const int m_context;         ///< the reference's BLACS context
    int m_nprow = 1, m_npcol = 1, m_myrow = 0, m_mycol = 0;
    int m_rank = 0;
    int m_processes = 1;

    std::vector<double> m_d;  ///< diagonal of T (n)
    std::vector<double> m_e;  ///< subdiagonals of T (2 lde), the input format of eigen_dcx

    Times m_times;

    /// The driver's info after the merges, before my_pdlasrt overwrites it (D29).
    int m_mergeInfo = 0;

    std::string at(const std::string &what) const { return m_where + ": " + what; }

    /// Runs @p part on all threads of a parallel region of its own.
    template <typename Part>
    static void onAllThreads(Part part)
    {
#pragma omp parallel
        {
            part();
        }
    }

    /// Adds the time since @p start to @p total and returns the current time.
    static double lap(double start, double &total)
    {
        const double now = MPI_Wtime();
        total += now - start;
        return now;
    }

    /**
     * T from the reference's reduction (eigen_prd, block size 48) of the test
     * matrix with seed @p seed, in the input format of eigen_dcx as
     * PentaSolver::solve prepares it: the T that the solver's D&C sees (for
     * seed 1 that of benchmark_solver).
     */
    void reduceTestMatrix(std::uint64_t seed)
    {
        std::vector<double> a = TestMatrix::local(m_n32, seed, m_layout, m_layout.ld());
        std::vector<double> e(static_cast<std::size_t>(2 * m_lde));
        m_d.assign(static_cast<std::size_t>(m_n32), 0.0);
        eigenexa_reference_prd(m_n32, a.data(), m_ldz32, m_d.data(), e.data(), m_lde, 48);
        m_e.assign(static_cast<std::size_t>(2 * m_lde), 0.0);
        for (int i = 0; i + 1 < m_n32; ++i)
        {
            m_e[static_cast<std::size_t>(i)] = e[static_cast<std::size_t>(i + 1)];
        }
        for (int i = 0; i + 2 < m_n32; ++i)
        {
            m_e[static_cast<std::size_t>(m_lde + i)] = e[static_cast<std::size_t>(m_lde + i + 2)];
        }
    }

    /// T of kind @p kind and seed @p seed into m_d, m_e.
    void generate(Kind kind, std::uint64_t seed)
    {
        if (kind == Kind::Reduced)
        {
            reduceTestMatrix(1);
            return;
        }
        const auto element = [seed](Index i, Index j) { return TestMatrix::element(seed, i, j); };
        m_d.assign(static_cast<std::size_t>(m_n32), 0.0);
        m_e.assign(static_cast<std::size_t>(2 * m_lde), 0.0);
        for (Index i = 0; i < m_n32; ++i)
        {
            const auto k = static_cast<std::size_t>(i);
            double d = element(i, i);
            double first = i + 1 < m_n32 ? element(i, i + 1) : 0.0;
            double second = i + 2 < m_n32 ? element(i, i + 2) : 0.0;
            switch (kind)
            {
            case Kind::Random:
                break;
            case Kind::Tridiagonal:
                second = 0.0;
                break;
            case Kind::Split:
                // The couplings of the leaves' boundaries (rows g, g + 1 with
                // g + 1 a multiple of 64): e(g), e(lde + g - 1), e(lde + g).
                if ((i + 1) % kLeafSize == 0)
                {
                    first = 0.0;
                    second = 0.0;
                }
                if ((i + 2) % kLeafSize == 0)
                {
                    second = 0.0;
                }
                break;
            case Kind::Deflating:
                d = 1.0;
                first *= 1e-15;
                second *= 1e-15;
                break;
            case Kind::Clustered:
                d = std::floor(1.5 * d + 0.5);  // -1, 0 or 1
                first *= 1e-10;
                second *= 1e-10;
                break;
            case Kind::Identity:
                d = 1.0;
                first = 0.0;
                second = 0.0;
                break;
            case Kind::Reduced:
                break;
            }
            m_d[k] = d;
            if (i + 1 < m_n32)
            {
                m_e[k] = first;
            }
            if (i + 2 < m_n32)
            {
                m_e[static_cast<std::size_t>(m_lde) + k] = second;
            }
        }
    }

    // ---- The lockstep driver: eigen_dcx, my_pdsxedc, my_pdlaed0, my_pdlaed1 ----
    // Written with the reference's 1-based indices; Fortran arrays are
    // accessed through the lambdas named as in the reference.

    /**
     * @p padding with Z's local part (its local rows of its local columns,
     * leading dimension m_layout.ld()) taken from @p local: what the port's
     * redistribution leaves in Z's local array (D31).
     */
    std::vector<double> withLocalPart(const double *local, const std::vector<double> &padding) const
    {
        std::vector<double> result = padding;
        const Index ld = m_layout.ld();
        for (Index j = 0; j < m_layout.localCols(); ++j)
        {
            std::copy_n(&local[j * ld], m_layout.localRows(), result.begin() + j * ld);
        }
        return result;
    }

    /**
     * The port's layout of Q, its descriptor and workspace sizes (step 5.1)
     * against the reference's (eigen_dcx): the descriptor without its
     * context (the port's is the ProcessGrid's BLACS context, the
     * reference's its own, on the same grid); @p lwork without the
     * reference's term ldz nx (step 6.3).
     */
    void compareWorkspace(int nb, int np, int nq, int lddz, int lddw, const int *descz, int lwork, int liwork)
    {
        Checks::check(m_blockSize == nb && m_localRows == np && m_localCols == nq,
                      at("block size, local rows or columns of Q"));
        Checks::check(m_ldq == lddz && m_qColumns == lddw && qSize() == Index{lddz} * lddw,
                      at("Q's leading dimension or storage columns"));
        bool same = true;
        for (int k = 0; k < Lapack::kDescriptorLength; ++k)
        {
            same = same && (k == 1 || m_descQ[k] == descz[k]);
        }
        Checks::check(same, at("Q's descriptor"));
        Checks::check(m_workSize == lwork && static_cast<Index>(m_iwork.size()) == liwork,
                      at("workspace sizes"));
    }

    /// my_pdlaed1 (src/my_pdlaed1.F): one rank-one update of a merge.
    void pdlaed1(int n, int n1, double *d, int id, double *q, int iq, int jq, const int *descq, double rho,
                 double *work, int *iwork, double *z, int istage, int &info)
    {
        constexpr int ctxt = 1, mb = 4, nbIndex = 5, lld = 8;  // 0-based descriptor entries
        info = 0;
        if (n == 0)
        {
            return;
        }
        const int ictxt = descq[ctxt];
        const int nb = descq[nbIndex];
        const int ldq = descq[lld];
        int iiq = 0, jjq = 0, iqrow = 0, iqcol = 0;
        const int gr = iq - 1 + id, gc = jq - 1 + id;
        infog2l_(&gr, &gc, descq, &m_nprow, &m_npcol, &m_myrow, &m_mycol, &iiq, &jjq, &iqrow, &iqcol);
        const int np = numroc_(&n, &descq[mb], &m_myrow, &iqrow, &m_nprow);
        const int nq = numroc_(&n, &descq[nbIndex], &m_mycol, &iqcol, &m_npcol);
        const int ldq2 = std::max(np, 1);
        const int ldu = ldq2;
        const int iz = 1;
        const int idlmda = iz + n;
        const int iw = idlmda + n;
        const int ipq2 = iw + n;
        const int ipu = ipq2 + ldq2 * nq;
        const int ibuf = ipu + ldu * nq;
        const int ictot = 1;
        const int ipsm = ictot + m_npcol * 4;
        const int indx = ipsm + m_npcol * 4;
        const int indxc = indx + n;
        const int indxp = indxc + n;
        const int indcol = indxp + n;
        const int coltyp = indcol + n;
        const int indrow = coltyp + n;
        const int indxr = indrow + n;
        int descq2[9], descu[9];
        descinit_(descq2, &n, &n, &nb, &nb, &iqrow, &iqcol, &ictxt, &ldq2, &info);
        descinit_(descu, &n, &n, &nb, &nb, &iqrow, &iqcol, &ictxt, &ldu, &info);
        const auto WORK = [work](int i) { return &work[i - 1]; };
        const auto IWORK = [iwork](int i) { return &iwork[i - 1]; };

        for (int i = 1; i <= n; ++i)
        {
            *WORK(iz + i - 1) = z[i - 1];
        }
        const int ipq = iiq + (jjq - 1) * ldq;

        // The port's whole update on copies of the inputs, compared when
        // the reference's is complete (on either return).
        const std::size_t qSize = static_cast<std::size_t>(m_layout.ld() * m_layout.colCapacity());
        std::vector<double> dUpdate(d, d + n), qUpdate(q, q + qSize), zUpdate(z, z + n);
        const Index infoUpdate = rankOneUpdate(istage, id - 1, n, n1, dUpdate.data(), qUpdate.data(), rho,
                                               zUpdate.data());
        const auto compareUpdate = [&](int referenceInfo, const std::string &update)
        {
            Checks::check(infoUpdate == referenceInfo && Checks::sameValues(dUpdate.data(), d, n) &&
                              Checks::sameValues(qUpdate.data(), q, static_cast<Index>(qSize)),
                          at("rankOneUpdate, " + update + ": info, d or Q"));
        };

        // The port's deflation on copies of the inputs.
        std::vector<double> dPort(d, d + n), qPort(q, q + qSize), zPort(WORK(iz), WORK(iz) + n);
        std::vector<double> dlamdaPort(static_cast<std::size_t>(n)), wPort(static_cast<std::size_t>(n));
        std::vector<double> q2Port(static_cast<std::size_t>(ldq2) * std::max(nq, 1));
        double rhoPort = rho;
        deflate(id - 1, n, n1, dPort.data(), qPort.data(), rhoPort, zPort.data(), dlamdaPort.data(), wPort.data(),
                q2Port.data(), ldq2);

        double t = MPI_Wtime();
        int k = 0, nn = 0, nn1 = 0, nn2 = 0, iq1 = 0, iq2 = 0;
        eigenexa_reference_pdlaed2(ictxt, &k, n, n1, nb, d, iqrow, iqcol, &q[ipq - 1], ldq, &rho, WORK(iz),
                                   WORK(iw), WORK(idlmda), WORK(ipq2), ldq2, WORK(ibuf), IWORK(ictot), IWORK(ipsm),
                                   m_npcol, IWORK(indx), IWORK(indxc), IWORK(indxp), IWORK(indcol), IWORK(coltyp),
                                   &nn, &nn1, &nn2, &iq1, &iq2);
        t = lap(t, m_times.deflation);

        const std::string update = "merge of " + std::to_string(n) + " at " + std::to_string(id - 1) + ", stage " +
                                   std::to_string(istage);
        Checks::check(m_deflation.k == k, at("deflate, " + update + ": k " + std::to_string(m_deflation.k) +
                                             ", reference " + std::to_string(k)));
        Checks::check(Checks::sameBits(rhoPort, rho) && Checks::sameValues(zPort.data(), WORK(iz), n) &&
                          Checks::sameValues(dPort.data(), d, n) &&
                          Checks::sameValues(qPort.data(), q, static_cast<Index>(qSize)),
                      at("deflate, " + update + ": rho, z, d or Q"));
        if (k > 0 && m_deflation.k == k)
        {
            bool sameQ2 = true;
            for (int c = 0; c < nq; ++c)
            {
                sameQ2 = sameQ2 && Checks::sameValues(&q2Port[static_cast<std::size_t>(c) * ldq2],
                                                      WORK(ipq2 + c * ldq2), np);
            }
            Checks::check(Checks::sameValues(dlamdaPort.data(), WORK(idlmda), k) &&
                              Checks::sameValues(wPort.data(), WORK(iw), k) && sameQ2,
                          at("deflate, " + update + ": dlamda, w or Q2"));
            const auto sameTable = [](const auto &port, const int *reference, int length, int offset)
            {
                bool same = true;
                for (int i = 0; i < length; ++i)
                {
                    same = same && port[static_cast<std::size_t>(i)] + offset == reference[i];
                }
                return same;
            };
            const Deflation &out = m_deflation;
            Checks::check(sameTable(out.placed, IWORK(indx), n, 1) && sameTable(out.grouped, IWORK(indxc), n, 1) &&
                              sameTable(out.order, IWORK(indxp), n, 1) && sameTable(out.owners, IWORK(indcol), n, 0) &&
                              sameTable(out.types, IWORK(coltyp), n, 1) &&
                              sameTable(out.counts, IWORK(ictot), 4 * m_npcol, 0) &&
                              sameTable(out.positions, IWORK(ipsm), 4 * m_npcol, 1),
                          at("deflate, " + update + ": the index tables"));
            Checks::check(out.nn == nn && out.nn1 == nn1 && out.nn2 == nn2 && out.ib1 + 1 == iq1 && out.ib2 + 1 == iq2,
                          at("deflate, " + update + ": the update's ranges"));
        }
        if (k == 0)
        {
            compareUpdate(0, update);
            return;
        }

        const double zero = 0.0, one = 1.0;
        const int ione = 1;
        pdlaset_("A", &n, &n, &zero, &one, WORK(ipu), &ione, &ione, descu, 1);
        t = lap(t, m_times.identity);

        // The port's secular equation on copies of the inputs.
        std::copy(d, d + n, dPort.begin());
        std::copy(WORK(idlmda), WORK(idlmda) + k, dlamdaPort.begin());
        std::vector<double> zSecular(static_cast<std::size_t>(k));
        std::vector<double> uPort(WORK(ipu), WORK(ipu) + static_cast<std::size_t>(ldu) * nq);
        const Index infoPort = solveSecular(id - 1, n, dPort.data(), rho, dlamdaPort.data(), WORK(iw),
                                            zSecular.data(), uPort.data(), ldu);
        t = MPI_Wtime();

        // In a parallel region with REDUCTION(MAX: INFO).
        std::vector<int> threadInfo(static_cast<std::size_t>(omp_get_max_threads()), 0);
        onAllThreads([&]
        {
            int threadValue = 0;
            eigenexa_reference_pdlaed3(ictxt, k, n, nb, d, iqrow, iqcol, rho, WORK(idlmda), WORK(iw), WORK(iz),
                                       WORK(ipu), ldq2, WORK(ibuf), IWORK(indx), IWORK(indcol), IWORK(indrow),
                                       IWORK(indxr), IWORK(indxc), IWORK(ictot), m_npcol, &threadValue);
            threadInfo[static_cast<std::size_t>(omp_get_thread_num())] = threadValue;
        });
        for (int j = 0; j < omp_get_max_threads(); ++j)
        {
            info = std::max(info, threadInfo[static_cast<std::size_t>(j)]);
        }
        t = lap(t, m_times.secular);

        Checks::check(infoPort == info, at("solveSecular, " + update + ": info"));
        bool sameU = true;
        for (int c = 0; c < nq; ++c)
        {
            sameU = sameU &&
                    Checks::sameValues(&uPort[static_cast<std::size_t>(c) * ldu], WORK(ipu + c * ldu), np);
        }
        Checks::check(Checks::sameValues(dPort.data(), d, n) && Checks::sameValues(dlamdaPort.data(), WORK(idlmda), k),
                      at("solveSecular, " + update + ": d or dlamda"));
        Checks::check(Checks::sameValues(zSecular.data(), WORK(iz), k), at("solveSecular, " + update + ": z"));
        Checks::check(sameU, at("solveSecular, " + update + ": U"));
        t = MPI_Wtime();

        if (istage == 1)
        {
            const int iqq = std::min(iq1, iq2);
            if (nn1 > 0)
            {
                const int inq = iq - 1 + id;
                const int jnq = jq - 1 + id + iqq - 1;
                pdgemm_("N", "N", &n1, &nn, &nn1, &one, WORK(ipq2), &ione, &iq1, descq2, WORK(ipu), &iq1, &iqq, descu,
                        &zero, q, &inq, &jnq, descq, 1, 1);
            }
            if (nn2 > 0)
            {
                const int inq = iq - 1 + id + n1;
                const int jnq = jq - 1 + id + iqq - 1;
                const int rows = n - n1;
                const int firstRow = n1 + 1;
                pdgemm_("N", "N", &rows, &nn, &nn2, &one, WORK(ipq2), &firstRow, &iq2, descq2, WORK(ipu), &iq2, &iqq,
                        descu, &zero, q, &inq, &jnq, descq, 1, 1);
            }
        }
        else if (nn > 0)
        {
            const int iqq = std::min(iq1, iq2);
            const int inq = iq - 1 + id;
            const int jnq = jq - 1 + id + iqq - 1;
            pdgemm_("N", "N", &n, &nn, &nn, &one, WORK(ipq2), &ione, &iqq, descq2, WORK(ipu), &iqq, &iqq, descu, &zero,
                    q, &inq, &jnq, descq, 1, 1);
        }
        t = lap(t, m_times.update);

        for (int j = k + 1; j <= n; ++j)
        {
            const int jc = *IWORK(indx + j - 1);
            int jjc = 0, jj2c = 0, col = 0;
            const int gjc = jq - 1 + jc;
            infog1l_(&gjc, &nb, &m_npcol, &m_mycol, &iqcol, &jjc, &col);
            infog1l_(&jc, &nb, &m_npcol, &m_mycol, &iqcol, &jj2c, &col);
            if (m_mycol == col)
            {
                const int from = ipq2 + (jj2c - 1) * ldq2;
                const int to = ipq + (jjc - 1) * ldq;
                dcopy_(&np, WORK(from), &ione, &q[to - 1], &ione);
            }
        }
        lap(t, m_times.copies);
        compareUpdate(info, update);
    }

    /**
     * The coupling block of T at the boundary after row im1 (1-based): its SVD
     * C = U S V^T, with U := U sqrt(S) and VT := sqrt(S) VT (my_pdlaed0).
     */
    static void splitCoupling(const double *e, int lde, int n, int im1, double *work, double (&u)[kHbw * kHbw],
                              double (&vt)[kHbw * kHbw], int &iinfo)
    {
        const auto E = [e, lde](int i, int j) { return e[(i - 1) + (j - 1) * lde]; };
        double c[kHbw * kHbw] = {0.0, 0.0, 0.0, 0.0};
        double s[kHbw];
        for (int j = 1; j <= kHbw; ++j)
        {
            for (int k = 1; k <= std::min(j, n - im1); ++k)
            {
                c[(kHbw + k - j - 1) + (k - 1) * kHbw] = E(im1 - j + k, j);
            }
        }
        const int hbw = kHbw;
        const int lwork = 7 * kHbw;
        dgesvd_("A", "A", &hbw, &hbw, c, &hbw, s, u, &hbw, vt, &hbw, work, &lwork, &iinfo, 1, 1);
        for (int j = 0; j < kHbw; ++j)
        {
            s[j] = std::sqrt(s[j]);
        }
        for (int j = 0; j < kHbw; ++j)
        {
            for (int k = 0; k < kHbw; ++k)
            {
                u[k + j * kHbw] = u[k + j * kHbw] * s[j];
                vt[k + j * kHbw] = vt[k + j * kHbw] * s[k];
            }
        }
    }

    /// my_pdlaed0 (src/my_pdlaed0.F): tearing, leaves, merges.
    void pdlaed0(int n, double *d, double *e, int lde, double *q, int iq, int jq, const int *descq, double *work,
                 int *iwork, int &info)
    {
        constexpr int nbIndex = 5, lld = 8;
        info = 0;
        if (descq[nbIndex] > n || n < 2)
        {
            info = -1;
            return;
        }
        std::vector<double> w(static_cast<std::size_t>(n));
        const int nb = descq[nbIndex];
        const int ldq = descq[lld];
        const auto D = [d](int i) { return &d[i - 1]; };
        const auto E = [e, lde](int i, int j) { return &e[(i - 1) + (j - 1) * lde]; };
        const auto WORK = [work](int i) { return &work[i - 1]; };
        const auto IWORK = [iwork](int i) -> int& { return iwork[i - 1]; };
        const double one = 1.0, zero = 0.0;
        const int hbw = kHbw, ione = 1;

        // The subproblem tree (as pdlaed0).
        const int tsubpbs = (n - 1) / nb + 1;
        IWORK(1) = tsubpbs;
        int subpbs = 1;
        while (IWORK(subpbs) > 1)
        {
            for (int j = subpbs; j >= 1; --j)
            {
                IWORK(2 * j) = (IWORK(j) + 1) / 2;
                IWORK(2 * j - 1) = IWORK(j) / 2;
            }
            subpbs = 2 * subpbs;
        }
        for (int j = 2; j <= subpbs; ++j)
        {
            IWORK(j) = IWORK(j) + IWORK(j - 1);
        }
        bool sameTree = static_cast<int>(m_subproblemEnds.size()) == subpbs;
        for (int j = 1; sameTree && j <= subpbs; ++j)
        {
            sameTree = m_subproblemEnds[static_cast<std::size_t>(j - 1)] == IWORK(j);
        }
        Checks::check(sameTree, at("the subproblem tree"));

        // Tearing: the rank-HBW corrections of the diagonal blocks.
        std::vector<double> dPort(d, d + n), ePort(e, e + 2 * lde);
        tear(dPort.data(), ePort.data(), lde);
        double t = MPI_Wtime();
        int iinfo = 0;
        double u[kHbw * kHbw], vt[kHbw * kHbw], uut[kHbw * kHbw], vvt[kHbw * kHbw];
        for (int i = nb + 1; i <= n; i += nb)
        {
            const int im1 = i - 1;
            splitCoupling(e, lde, n, im1, work, u, vt, iinfo);
            dgemm_("N", "T", &hbw, &hbw, &hbw, &one, u, &hbw, u, &hbw, &zero, uut, &hbw, 1, 1);
            dgemm_("T", "N", &hbw, &hbw, &hbw, &one, vt, &hbw, vt, &hbw, &zero, vvt, &hbw, 1, 1);
            const auto UUT = [&uut](int r, int c) { return uut[(r - 1) + (c - 1) * kHbw]; };
            const auto VVT = [&vvt](int r, int c) { return vvt[(r - 1) + (c - 1) * kHbw]; };
            for (int j = 1; j <= kHbw; ++j)
            {
                *D(im1 - kHbw + j) = *D(im1 - kHbw + j) - UUT(j, j);
                if (im1 + j <= n)
                {
                    *D(im1 + j) = *D(im1 + j) - VVT(j, j);
                }
            }
            for (int j = 1; j <= kHbw - 1; ++j)
            {
                for (int k = kHbw - j; k >= 1; --k)
                {
                    *E(im1 - k - j + 1, j) = *E(im1 - k - j + 1, j) - UUT(kHbw - k + 1, 1 - k + kHbw - j);
                    if (im1 + kHbw - k + 1 <= n)
                    {
                        *E(im1 + kHbw - k - j + 1, j) =
                            *E(im1 + kHbw - k - j + 1, j) - VVT(kHbw - k + 1, 1 - k + kHbw - j);
                    }
                }
            }
        }
        t = lap(t, m_times.tearing);
        Checks::check(Checks::sameValues(dPort.data(), d, n) && Checks::sameValues(ePort.data(), e, 2 * lde),
                      at("tear: d or e"));

        // Leaves: the owner of each diagonal block solves it; the
        // eigenvalues summed over all processes (only the owners contribute).
        const std::size_t qSize = static_cast<std::size_t>(m_layout.ld() * m_layout.colCapacity());
        std::copy(d, d + n, dPort.begin());
        std::vector<double> qPort(q, q + qSize);
        solveLeaves(dPort.data(), e, lde, qPort.data());
        t = MPI_Wtime();
        for (int id = 1; id <= n; id += nb)
        {
            int iid = 0, jjd = 0, idrow = 0, idcol = 0;
            const int gr = iq - 1 + id, gc = jq - 1 + id;
            infog2l_(&gr, &gc, descq, &m_nprow, &m_npcol, &m_myrow, &m_mycol, &iid, &jjd, &idrow, &idcol);
            const int matsiz = std::min(nb, n - id + 1);
            if (m_myrow == idrow && m_mycol == idcol)
            {
                const int ipq = iid + (jjd - 1) * ldq;
                eigenexa_reference_lapack_eigen2(n, matsiz, kHbw, id, D(id), E(id, 1), lde, &q[ipq - 1], ldq);
                std::copy(D(id), D(id) + matsiz, WORK(id));
            }
            else
            {
                std::fill(WORK(id), WORK(id) + matsiz, 0.0);
            }
        }
        t = lap(t, m_times.leaves);
        int length = n, colId = 1;
        MPI_Fint fcomm = MPI_Comm_c2f(MPI_COMM_WORLD);
        comm_reduce_dbl(work, d, &length, &colId, &fcomm);
        std::copy(work, work + n, d);
        t = lap(t, m_times.leafSum);
        Checks::check(Checks::sameValues(dPort.data(), d, n), at("solveLeaves: d"));
        Checks::check(Checks::sameValues(qPort.data(), q, static_cast<Index>(qSize)), at("solveLeaves: Q"));
        t = MPI_Wtime();

        // Merges, bottom-up; the port's merges on copies of the inputs,
        // compared after the reference's.
        std::copy(d, d + n, dPort.begin());
        std::copy(q, q + qSize, qPort.begin());
        const Index infoMerges = mergeSubproblems(dPort.data(), e, lde, qPort.data());
        t = MPI_Wtime();
        while (subpbs > 1)
        {
            const int im2 = subpbs - 2;
            for (int i = 0; i <= im2; i += 2)
            {
                int nbl = 0, nbl1 = 0, id = 0, matsiz = 0, n1 = 0;
                if (i == 0)
                {
                    nbl = IWORK(2);
                    nbl1 = IWORK(1);
                    id = 1;
                    matsiz = std::min(n, nbl * nb);
                    n1 = nbl1 * nb;
                }
                else
                {
                    nbl = IWORK(i + 2) - IWORK(i);
                    nbl1 = nbl / 2;
                    id = IWORK(i) * nb + 1;
                    matsiz = std::min(nb * nbl, n - id + 1);
                    n1 = nbl1 * nb;
                }
                if (nbl1 != 0)
                {
                    const int im1 = id + n1 - 1;
                    t = MPI_Wtime();
                    splitCoupling(e, lde, n, im1, work, u, vt, iinfo);
                    double v[2 * kHbw * kHbw];  // V(HBW + HBW, HBW)
                    for (int k = 0; k < kHbw; ++k)
                    {
                        for (int j = 0; j < kHbw; ++j)
                        {
                            v[j + k * 2 * kHbw] = u[j + k * kHbw];
                            v[kHbw + j + k * 2 * kHbw] = vt[k + j * kHbw];
                        }
                    }
                    t = lap(t, m_times.tearing);
                    double vPort[2 * kHbw * kHbw];
                    mergeVectors(e, lde, id - 1 + n1, vPort);
                    Checks::check(Checks::sameValues(vPort, v, 2 * kHbw * kHbw), at("mergeVectors"));
                    for (int k = 1; k <= kHbw; ++k)
                    {
                        const int istage = std::min(k, 2);
                        std::vector<double> zPort(static_cast<std::size_t>(matsiz));
                        formZ(istage, id - 1, matsiz, n1, q, &v[(k - 1) * 2 * kHbw], zPort.data());
                        t = MPI_Wtime();
                        onAllThreads([&]
                        {
                            eigenexa_reference_pdlaedz(istage, kHbw, matsiz, n1, id, q, iq, jq, ldq, descq, w.data(),
                                                       WORK(1 + n), &v[(k - 1) * 2 * kHbw]);
                        });
                        t = lap(t, m_times.vectorZ);
                        const std::string merge = "merge at " + std::to_string(id - 1 + n1) + ", update " +
                                                  std::to_string(k);
                        Checks::check(Checks::sameValues(zPort.data(), w.data(), matsiz), at("formZ, " + merge));
                        const double rhoPort = normaliseZ(matsiz, zPort.data());
                        t = MPI_Wtime();
                        double rho = dnrm2_(&matsiz, w.data(), &ione);
                        if (rho == 0.0)
                        {
                            lap(t, m_times.vectorZ);
                            Checks::check(rhoPort == 0.0, at("normaliseZ, " + merge + ": rho"));
                            continue;
                        }
                        const double scale = 1.0 / rho;
                        dscal_(&matsiz, &scale, w.data(), &ione);
                        rho = rho * rho;
                        lap(t, m_times.vectorZ);
                        Checks::check(Checks::sameBits(rhoPort, rho) &&
                                          Checks::sameValues(zPort.data(), w.data(), matsiz),
                                      at("normaliseZ, " + merge + ": rho or z"));
                        pdlaed1(matsiz, n1, D(id), id, q, iq, jq, descq, rho, work, &IWORK(subpbs + 1), w.data(),
                                istage, iinfo);
                    }
                    if (iinfo != 0)
                    {
                        info = iinfo * (n + 1) + id;
                    }
                }
                IWORK(i / 2 + 1) = IWORK(i + 2);
            }
            subpbs = subpbs / 2;
        }
        Checks::check(infoMerges == info && Checks::sameValues(dPort.data(), d, n) &&
                          Checks::sameValues(qPort.data(), q, static_cast<Index>(qSize)),
                      at("mergeSubproblems: info, d or Q"));
    }

    /// my_pdsxedc (src/my_pdsxedc.F): scaling, my_pdlaed0, my_pdlasrt, unscaling.
    void pdsxedc(int n, double *d, double *e, int lde, double *q, const int *descq, double *work, int lwork,
                 int *iwork, int liwork, int &info)
    {
        info = 0;
        if (n == 0)
        {
            return;
        }
        // The port's whole stage in Q on copies of the inputs, compared
        // when the reference's is complete (on either return).
        const std::size_t qSize = static_cast<std::size_t>(m_layout.ld() * m_layout.colCapacity());
        std::vector<double> dWhole(d, d + n), eWhole(e, e + 2 * lde), qWhole(q, q + qSize);
        const Index infoWhole = solveBlockCyclic(dWhole.data(), eWhole.data(), lde, qWhole.data());
        int mergeInfo = 0;  // the merges' info, which my_pdlasrt overwrites (D29)
        const auto compareWhole = [&]()
        {
            Checks::check(infoWhole == mergeInfo && Checks::sameValues(dWhole.data(), d, n) &&
                              Checks::sameValues(eWhole.data(), e, 2 * lde) &&
                              Checks::sameValues(qWhole.data(), q, static_cast<Index>(qSize)),
                          at("solveBlockCyclic: info, d, e or Q"));
        };

        int iiq = 0, jjq = 0, iqrow = 0, iqcol = 0;
        const int ione = 1;
        infog2l_(&ione, &ione, descq, &m_nprow, &m_npcol, &m_myrow, &m_mycol, &iiq, &jjq, &iqrow, &iqcol);
        if (n == 1)
        {
            if (m_myrow == iqrow && m_mycol == iqcol)
            {
                q[0] = 1.0;
            }
            compareWhole();
            return;
        }
        std::vector<double> dPort(d, d + n), ePort(e, e + 2 * lde);
        const double portNorm = scaleT(dPort.data(), ePort.data(), lde);
        double t = MPI_Wtime();
        double orgnrm = dlanst_("M", &n, d, e, 1);
        if (std::isnan(orgnrm))
        {
            orgnrm = 0.0;
        }
        const double one = 1.0;
        const int izero = 0;
        if (orgnrm != 0.0)
        {
            dlascl_("G", &izero, &izero, &orgnrm, &one, &n, &ione, d, &n, &info, 1);
            for (int i = 1; i <= kHbw; ++i)
            {
                const int length = n - i;
                dlascl_("G", &izero, &izero, &orgnrm, &one, &length, &ione, &e[(i - 1) * lde], &length, &info, 1);
            }
        }
        lap(t, m_times.scaling);
        Checks::check(Checks::sameBits(portNorm, orgnrm) && Checks::sameValues(dPort.data(), d, n) &&
                          Checks::sameValues(ePort.data(), e, 2 * lde),
                      at("scaleT: the norm, d or e"));
        pdlaed0(n, d, e, lde, q, 1, 1, descq, work, iwork, info);
        mergeInfo = info;
        m_mergeInfo = info;
        std::copy(d, d + n, dPort.begin());
        std::vector<double> qSort(q, q + qSize);
        sortEigenpairs(dPort.data(), qSort.data());
        t = MPI_Wtime();
        eigenexa_reference_pdlasrt(n, d, q, 1, 1, descq, work, lwork, iwork, liwork, &info);
        t = lap(t, m_times.sort);
        Checks::check(Checks::sameValues(dPort.data(), d, n) &&
                          Checks::sameValues(qSort.data(), q, static_cast<Index>(qSize)),
                      at("sortEigenpairs: d or Q"));
        if (orgnrm != 0.0)
        {
            dlascl_("G", &izero, &izero, &one, &orgnrm, &n, &ione, d, &n, &info, 1);
        }
        lap(t, m_times.scaling);
        compareWhole();
    }

    /// eigen_dcx (src/dcx.F) with nvec = n: d := the eigenvalues, z := the eigenvectors of T.
    int dcx(double *d, double *e, double *z)
    {
        const double start = MPI_Wtime();
        const int n = m_n32;
        const int nvec = n;
        const int ldz = m_ldz32;
        const int zero = 0;
        const int nb = std::min(kLeafSize, n);
        const int np = numroc_(&n, &nb, &m_myrow, &zero, &m_nprow);
        const int nq = numroc_(&n, &nb, &m_mycol, &zero, &m_npcol);
        // The reference's lddz, and the port's padded one (QLayout, optimisation.md
        // C9b), on which the reference's parts run here too (they take any lld).
        int lddzReference = (n - 1) / m_nprow + 1;
        lddzReference = ((lddzReference - 1) / nb + 1) * nb;
        Checks::check(m_ldq >= lddzReference, at("Q's leading dimension below the reference's"));
        const int lddz = static_cast<int>(m_ldq);
        int lddw = (n - 1) / m_npcol + 1;
        lddw = ((lddw - 1) / nb + 1) * nb;
        const int nx = (n - 1) / m_npcol + 1;
        const int nxv = (nvec - 1) / m_npcol + 1;
        int descz[9];
        int info = 0;
        descinit_(descz, &n, &n, &nb, &nb, &zero, &zero, &m_context, &lddz, &info);
        const int portLwork = std::max(1 + 6 * n + 2 * np * (nq + std::max(nq, nb)), lddz * lddw);
        const int lwork = std::max(portLwork, ldz * nx);
        const int liwork = 2 + 7 * n + 8 * m_npcol;
        compareWorkspace(nb, np, nq, lddz, lddw, descz, portLwork, liwork);
        std::vector<double> work(static_cast<std::size_t>(lwork));
        std::vector<int> iwork(static_cast<std::size_t>(liwork));
        std::fill(z, z + static_cast<std::size_t>(lddz) * lddw, 0.0);

        pdsxedc(n, d, e, m_lde, z, descz, work.data(), lwork, iwork.data(), liwork, info);

        // The port's redistribution on a copy of Q (in Z's memory).
        const std::size_t zSize = static_cast<std::size_t>(m_layout.ld() * m_layout.colCapacity());
        std::vector<double> zRedistributed(z, z + zSize);
        const std::vector<double> zInput = zRedistributed;
        double t = MPI_Wtime();
        redistribute(zRedistributed.data());
        t = lap(t, m_times.portRedistribution);
        if (nb == 1 || m_processes == 1)
        {
            if (lddz != ldz)
            {
                const int k = std::min(lddz, ldz);
                std::copy(z, z + static_cast<std::size_t>(lddz) * lddw, work.begin());
                for (int i = 1; i <= nxv; ++i)
                {
                    const std::size_t j = static_cast<std::size_t>(i - 1) * lddz;
                    std::copy(work.begin() + j, work.begin() + j + k, &z[static_cast<std::size_t>(i - 1) * ldz]);
                }
                if (lddz < ldz)
                {
                    for (int i = 1; i <= nxv; ++i)
                    {
                        double *column = &z[static_cast<std::size_t>(i - 1) * ldz];
                        std::fill(column + lddz, column + ldz, 0.0);
                    }
                }
            }
            t = lap(t, m_times.redistribution);
        }
        else
        {
            MPI_Barrier(MPI_COMM_WORLD);
            // The integer work array serves as the redistribution's double
            // work array of liwork / 2 elements, as in the reference.
            double *wk = reinterpret_cast<double *>(iwork.data());
            eigenexa_reference_dc_redist1(n, nvec, nb, z, work.data(), lddz, wk, liwork / 2);
            eigenexa_reference_dc_redist2(n, nvec, nb, work.data(), lddz, z, ldz, wk, liwork / 2);
            t = lap(t, m_times.redistribution);
        }
        MPI_Bcast(d, n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        lap(t, m_times.broadcast);
        m_times.total += MPI_Wtime() - start;
        Checks::check(Checks::sameValues(withLocalPart(z, zInput), zRedistributed),
                      at("redistribute: Z's local part differs from the reference's, or its padding was written"));
        return info;
    }

public:
    static const char *nameOf(Kind kind)
    {
        switch (kind)
        {
        case Kind::Random:
            return "random";
        case Kind::Tridiagonal:
            return "tridiagonal";
        case Kind::Split:
            return "split";
        case Kind::Deflating:
            return "deflating";
        case Kind::Clustered:
            return "clustered";
        case Kind::Identity:
            return "identity";
        case Kind::Reduced:
            return "reduced";
        }
        return "?";
    }

    DivideAndConquerTest(const ProcessGrid &grid, char order, int n, Kind kind) :
        DivideAndConquer(grid, n, LocalLayout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), 128).ld(),
                         false),
        m_where("order " + std::string(1, order) + ", n = " + std::to_string(n) + ", " + nameOf(kind)),
        m_n32(n),
        m_lde(static_cast<int>(Math::roundUp(n, 4))),
        m_layout(n, grid.rows(), grid.cols(), grid.myRow(), grid.myCol(), 128),
        m_ldz32(static_cast<int>(m_layout.ld())),
        m_context(eigenexa_reference_blacs_context())
    {
        blacs_gridinfo_(&m_context, &m_nprow, &m_npcol, &m_myrow, &m_mycol);
        MPI_Comm_rank(MPI_COMM_WORLD, &m_rank);
        MPI_Comm_size(MPI_COMM_WORLD, &m_processes);
        Checks::check(m_nprow == grid.rows() && m_npcol == grid.cols() && m_myrow == grid.myRow() &&
                          m_mycol == grid.myCol(),
                      at("the reference's BLACS grid differs from ProcessGrid"));
        generate(kind, 7 + static_cast<std::uint64_t>(n));
    }

    /// The driver against eigen_dcx as a whole.
    Times check()
    {
        const std::size_t zSize = static_cast<std::size_t>(m_layout.ld() * m_layout.colCapacity());
        constexpr double kMarker = -7.25;

        std::vector<double> wReference = m_d, eReference = m_e, zReference(zSize, kMarker);
        const double start = MPI_Wtime();
        int infoReference = 0;
        eigenexa_reference_dcx(m_n32, m_n32, wReference.data(), eReference.data(), m_lde, zReference.data(), m_ldz32,
                               &infoReference);
        m_times.reference += MPI_Wtime() - start;

        std::vector<double> w = m_d, e = m_e, z(zSize, kMarker);
        const int info = dcx(w.data(), e.data(), z.data());

        // The port as a whole (DivideAndConquer::solve) against eigen_dcx.
        std::vector<double> wPort = m_d, ePort = m_e, zPort(zSize, kMarker);
        const double portStart = MPI_Wtime();
        const Index infoPort = solve(wPort.data(), ePort.data(), m_lde, zPort.data());
        m_times.port += MPI_Wtime() - portStart;
        Checks::check(infoPort == m_mergeInfo, at("solve: info " + std::to_string(infoPort) + ", the merges' " +
                                                  std::to_string(m_mergeInfo)));
        Checks::check(Checks::sameValues(wPort, wReference) && Checks::sameValues(ePort, eReference),
                      at("solve: eigenvalues or e differ from eigen_dcx's"));
        Checks::check(Checks::sameValues(withLocalPart(zReference.data(), zPort), zPort),
                      at("solve: Z's local part differs from eigen_dcx's"));

        Checks::check(info == infoReference, at("info " + std::to_string(info) + ", eigen_dcx " +
                                                std::to_string(infoReference)));
        Checks::check(Checks::sameValues(w, wReference), at("driver: eigenvalues differ from eigen_dcx's"));
        Checks::check(Checks::sameValues(withLocalPart(zReference.data(), z), z),
                      at("driver: Z's local part differs from eigen_dcx's"));
        return m_times;
    }

    /// A case: the size and kind of T.
    struct Case
    {
        int n;
        Kind kind;
    };

    /// The cases (all, or with "--n N [--kind K]" one, grid order 'C' only).
    static std::vector<Case> casesFrom(int argc, char **argv, std::string &orders, bool &single)
    {
        const Kind kinds[] = {Kind::Random,    Kind::Tridiagonal, Kind::Split,   Kind::Deflating,
                              Kind::Clustered, Kind::Identity,    Kind::Reduced};
        int singleN = 0;
        Kind singleKind = Kind::Reduced;
        for (int k = 1; k < argc; ++k)
        {
            const std::string arg = argv[k];
            if (arg == "--n" && k + 1 < argc)
            {
                singleN = std::atoi(argv[++k]);
            }
            else if (arg == "--kind" && k + 1 < argc)
            {
                const std::string name = argv[++k];
                bool found = false;
                for (const Kind kind : kinds)
                {
                    if (name == nameOf(kind))
                    {
                        singleKind = kind;
                        found = true;
                    }
                }
                if (!found)
                {
                    Log::fail("unknown --kind " + name, MPI_COMM_WORLD, 1);
                }
            }
            else
            {
                Log::fail("usage: test_divide_and_conquer [--n N [--kind K]]", MPI_COMM_WORLD, 1);
            }
        }
        single = singleN > 0;
        if (single)
        {
            orders = "C";
            return {{singleN, singleKind}};
        }

        orders = "CR";
        std::vector<Case> cases;
        for (const Kind kind : kinds)
        {
            for (const int n : {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 20, 63, 64, 65, 100, 127, 128, 129, 191, 192, 193, 256,
                                257, 300})
            {
                cases.push_back({n, kind});
            }
        }
        return cases;
    }

    /// Runs all cases; returns the exit code.
    static int run(int argc, char **argv)
    {
        static_assert(sizeof(Lapack::Int) == sizeof(int), "the reference's integers are 32-bit");
        int provided = MPI_THREAD_SINGLE;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);

        std::string orders;
        bool single = false;
        const std::vector<Case> cases = casesFrom(argc, argv, orders, single);

        int rows = 0, cols = 0;
        double times[Times::kCount] = {};
        for (const char order : orders)
        {
            const GridOrder gridOrder = ProcessGrid::orderFromLetter(order);
            eigenexa_reference_init(static_cast<int>(MPI_Comm_c2f(MPI_COMM_WORLD)), order);
            {
                const ProcessGrid grid(MPI_COMM_WORLD, gridOrder);
                rows = grid.rows();
                cols = grid.cols();
                for (const Case &c : cases)
                {
                    double caseTimes[Times::kCount];
                    DivideAndConquerTest(grid, order, c.n, c.kind).check().toArray(caseTimes);
                    for (int k = 0; k < Times::kCount; ++k)
                    {
                        times[k] += caseTimes[k];
                    }
                }
            }
            eigenexa_reference_free();
        }

        MPI_Allreduce(MPI_IN_PLACE, times, Times::kCount, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        std::ostringstream summary;
        summary << "DivideAndConquer on a " << rows << " x " << cols << " grid, " << omp_get_max_threads()
                << " thread(s): " << orders.size() * cases.size() << " stages, the lockstep driver equal to eigen_dcx";
        if (single)
        {
            const char *names[Times::kCount] = {"scaling", "tearing", "leaves", "leaf sum", "z", "deflation",
                                                "pdlaset", "secular", "pdgemm", "copies", "sort", "redistribution",
                                                "broadcast", "total", "eigen_dcx", "port redistribution",
                                                "port solve"};
            summary << "; driver times [s] (maximum over the processes):" << std::fixed << std::setprecision(3);
            for (int k = 0; k < Times::kCount; ++k)
            {
                summary << " " << names[k] << " " << times[k] << (k + 1 < Times::kCount ? "," : "");
            }
        }
        const int result = Checks::summarise(summary.str());
        MPI_Finalize();
        return result;
    }
};

}  // namespace EigenExa::Testing

int main(int argc, char **argv)
{
    return EigenExa::Testing::DivideAndConquerTest::run(argc, argv);
}
