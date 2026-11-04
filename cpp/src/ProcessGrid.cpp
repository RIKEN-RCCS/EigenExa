/**
 * @file ProcessGrid.cpp
 * @brief The 2D process grid of the solver (see ProcessGrid.hpp).
 */
#include "ProcessGrid.hpp"

#include "EigenExa/Log.hpp"
#include "IntegerWidth.hpp"

#include <string>

namespace EigenExa
{

int ProcessGrid::rowsFor(int nProcs)
{
    int rows = 1;
    for (Index r = 1; r * r <= static_cast<Index>(nProcs); ++r)
    {
        if (nProcs % r == 0)
        {
            rows = static_cast<int>(r);
        }
    }
    return rows;
}

int ProcessGrid::rankOf(int row, int col) const
{
    return m_order == GridOrder::RowMajor ? row * m_cols + col : row + col * m_rows;
}

ProcessGrid::ProcessGrid(MPI_Comm comm, GridOrder order) :
    m_order(order)
{
    if (comm == MPI_COMM_NULL)
    {
        Log::fail("ProcessGrid: the communicator is MPI_COMM_NULL", MPI_COMM_WORLD, 1);
    }
    int isInter = 0;
    MPI_Comm_test_inter(comm, &isInter);
    if (isInter)
    {
        Log::fail("ProcessGrid: intercommunicators are not supported", comm, 1);
    }

    MPI_Comm_dup(comm, &m_comm);
#if defined(I_MPI_VERSION)
    // As the reference (eigen_init_comm_setup): reproducible collectives in Intel MPI.
    MPI_Info info;
    MPI_Info_create(&info);
    MPI_Info_set(info, "I_MPI_CBWR", "2");
    MPI_Comm_set_info(m_comm, info);
    MPI_Info_free(&info);
#endif
    MPI_Comm_size(m_comm, &m_size);
    MPI_Comm_rank(m_comm, &m_rank);

    m_rows = rowsFor(m_size);
    m_cols = m_size / m_rows;
    if (m_order == GridOrder::RowMajor)
    {
        m_myRow = m_rank / m_cols;
        m_myCol = m_rank % m_cols;
    }
    else
    {
        m_myRow = m_rank % m_rows;
        m_myCol = m_rank / m_rows;
    }

    // Column communicator: same grid column, ordered by grid row (x_COMM_WORLD).
    MPI_Comm_split(m_comm, m_myCol, m_myRow, &m_colComm);
    // Row communicator: same grid row, ordered by grid column (y_COMM_WORLD).
    MPI_Comm_split(m_comm, m_myRow, m_myCol, &m_rowComm);

    // BLACS grid on m_comm. With MPI BLACS, the Fortran handle of a
    // communicator serves as system context, so the grid lives on m_comm
    // itself: only its processes take part, and BLACS ranks are ranks in
    // m_comm (unlike the reference, which maps ranks of MPI_COMM_WORLD).
    // BLACS fills the grid in the same order as rankOf().
    // First the integer width of the linked LAPACK and BLACS (D32).
    IntegerWidth::checkLapackAndBlacs(m_comm);
    m_blacsContext = static_cast<Lapack::Int>(MPI_Comm_c2f(m_comm));
    const Lapack::Int nprow = m_rows;
    const Lapack::Int npcol = m_cols;
    const char blacsOrder = orderLetter(m_order);
    blacs_gridinit_(&m_blacsContext, &blacsOrder, &nprow, &npcol, 1);

    Lapack::Int r = 0, c = 0, pr = 0, pc = 0;
    blacs_gridinfo_(&m_blacsContext, &r, &c, &pr, &pc);
    if (r != m_rows || c != m_cols || pr != m_myRow || pc != m_myCol)
    {
        Log::fail("ProcessGrid: BLACS placed this process at (" + std::to_string(pr) + ", " +
                      std::to_string(pc) + ") of a " + std::to_string(r) + " x " +
                      std::to_string(c) + " grid, expected (" + std::to_string(m_myRow) + ", " +
                      std::to_string(m_myCol) + ") of " + std::to_string(m_rows) + " x " +
                      std::to_string(m_cols),
                  m_comm, 1);
    }
    IntegerWidth::checkScalapack(m_blacsContext, m_comm);
}

ProcessGrid::~ProcessGrid()
{
    blacs_gridexit_(&m_blacsContext);
    MPI_Comm_free(&m_rowComm);
    MPI_Comm_free(&m_colComm);
    MPI_Comm_free(&m_comm);
}

}  // namespace EigenExa
