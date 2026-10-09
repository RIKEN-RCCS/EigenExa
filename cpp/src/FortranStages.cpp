/**
 * @file FortranStages.cpp
 * @brief The Fortran stages of the solver (see FortranStages.hpp).
 */
#include "FortranStages.hpp"

#include "EigenExa/Log.hpp"

#include <string>

namespace EigenExa
{

// The wrappers in fortran/FortranStages.f90 and the reference's C++
// back-transformation (C linkage; the libraries' interface, D11).
extern "C"
{
void eigenexa_fortran_init(int comm, char order);
void eigenexa_fortran_free();
void eigenexa_fortran_scaling(int n, double* a, int lda, double* sigma);
void eigenexa_fortran_reduction(int n, double* a, int lda, double* d, double* e, int lde, int blockSize);
void eigenexa_fortran_divide_conquer(int n, int nvec, double* d, double* e, int lde, double* z, int ldz,
                                     int* info);
void eigen_common_trbakwy_dbl(int n, int nvec, const double* a, int nma0, double* z, int nmz0, double* beta,
                              int m0, int iblk);
}

int FortranStages::toInt(Index value, const char* what)
{
    if (value < 0 || value > kMaxInt)
    {
        Log::fail(std::string("FortranStages: ") + what + " = " + std::to_string(value) +
                      " does not fit into a 32-bit Fortran integer",
                  MPI_COMM_WORLD, 1);
    }
    return static_cast<int>(value);
}

void FortranStages::init(MPI_Comm comm, GridOrder order)
{
    eigenexa_fortran_init(static_cast<int>(MPI_Comm_c2f(comm)), order == GridOrder::RowMajor ? 'R' : 'C');
}

void FortranStages::free()
{
    eigenexa_fortran_free();
}

double FortranStages::scaling(Index n, double* a, Index lda)
{
    double sigma = 1.0;
    eigenexa_fortran_scaling(toInt(n, "n"), a, toInt(lda, "lda"), &sigma);
    return sigma;
}

void FortranStages::reduction(Index n, double* a, Index lda, double* d, double* e, Index lde, Index blockSize)
{
    eigenexa_fortran_reduction(toInt(n, "n"), a, toInt(lda, "lda"), d, e, toInt(lde, "lde"),
                               toInt(blockSize, "reduction block size"));
}

int FortranStages::divideAndConquer(Index n, double* d, double* e, Index lde, double* z, Index ldz)
{
    int info = 0;
    eigenexa_fortran_divide_conquer(toInt(n, "n"), toInt(n, "n"), d, e, toInt(lde, "lde"), z, toInt(ldz, "ldz"),
                                    &info);
    return info;
}

void FortranStages::backTransformation(Index n, const double* a, Index lda, double* z, Index ldz, double* beta,
                                       Index blockSize, Index halfBandwidth)
{
    eigen_common_trbakwy_dbl(toInt(n, "n"), toInt(n, "n"), a, toInt(lda, "lda"), z, toInt(ldz, "ldz"), beta,
                             toInt(blockSize, "back-transformation block size"),
                             toInt(halfBandwidth, "half-bandwidth"));
}

}  // namespace EigenExa
