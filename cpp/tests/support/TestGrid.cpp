/**
 * @file TestGrid.cpp
 * @brief A 2D process grid with a BLACS context, for tests (see TestGrid.hpp).
 */
#include "TestGrid.hpp"

#include <cstdio>

namespace EigenExa::Testing {

int TestGrid::rowsFor(int nProcs)
{
    int rows = 1;
    for (int r = 1; r * r <= nProcs; ++r) {
        if (nProcs % r == 0) {
            rows = r;
        }
    }
    return rows;
}

TestGrid::TestGrid(MPI_Comm comm, char order) : comm_(comm)
{
    int rank = 0;
    int size = 0;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    rows_ = rowsFor(size);
    cols_ = size / rows_;
    if (order == 'R') {
        myRow_ = rank / cols_;
        myCol_ = rank % cols_;
    } else {
        myRow_ = rank % rows_;
        myCol_ = rank / rows_;
    }

    // As in the reference (src/eigen_blacs.F): with MPI BLACS, the Fortran
    // handle of a communicator serves as the system context.
    context_ = static_cast<LapackInt>(MPI_Comm_c2f(comm));
    const LapackInt nprow = rows_;
    const LapackInt npcol = cols_;
    const char blacsOrder = (order == 'R') ? 'R' : 'C';
    blacs_gridinit_(&context_, &blacsOrder, &nprow, &npcol, 1);

    LapackInt r = 0, c = 0, pr = 0, pc = 0;
    blacs_gridinfo_(&context_, &r, &c, &pr, &pc);
    if (r != rows_ || c != cols_ || pr != myRow_ || pc != myCol_) {
        std::fprintf(stderr,
                     "TestGrid: BLACS grid (%lld x %lld, me %lld,%lld) differs from the "
                     "expected (%d x %d, me %d,%d)\n",
                     static_cast<long long>(r), static_cast<long long>(c),
                     static_cast<long long>(pr), static_cast<long long>(pc), rows_, cols_, myRow_,
                     myCol_);
        MPI_Abort(comm, 1);
    }
}

TestGrid::~TestGrid()
{
    blacs_gridexit_(&context_);
}

}  // namespace EigenExa::Testing
