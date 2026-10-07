
#ifndef __SCALAPACKIFACE_H__
#define __SCALAPACKIFACE_H__

#include <mpi.h>

extern "C"
{
    void Cblacs_pinfo(int *mypnum,
                      int *nprocs);

    void Cblacs_get(const int icontxt,
                    const int what,
                    int *val);

    void Cblacs_gridinit(int *icontxt,
                         const char *order,
                         const int nprow,
                         const int npcol);

    void Cblacs_gridinfo(const int icontxt,
                         int *nprow,
                         int *npcol,
                         int *myprow,
                         int *mypcol);

    void Cblacs_gridexit(const int icontxt);

    void Cblacs_exit(const int doneflag);

    void cblas_dscal(const int n,
                     const double alpha,
                     double *x,
                     const int incx);

    int Csys2blacs_handle(MPI_Comm sysCtxt);

    #define pdsyrk pdsyrk_
    void pdsyrk(const char *uplo,
                const char *trans,
                const int &n,
                const int &k,
                const double &alpha,
                double *a,
                const int &ia,
                const int &ja,
                const int *desca,
                const double &beta,
                double *c,
                const int &ic,
                const int &jc,
                const int *descc);

    #define pdgemv pdgemv_
    void pdgemv(const char *trans,
                const int &m,
                const int &n,
                const double &alpha,
                double *a,
                const int &ia,
                const int &ja,
                const int *desca,
                double *x,
                const int &ix,
                const int &jx,
                const int *descx,
                const int &incx,
                const double &beta,
                double *y,
                const int &iy,
                const int &jy,
                const int *descy,
                const int &incy);

    #define pdsymv pdsymv_
    void pdsymv(const char *uplo,
                const int &n,
                const double &alpha,
                double *a,
                const int &ia,
                const int &ja,
                const int *desca,
                double *x,
                const int &ix,
                const int &jx,
                const int *descx,
                const int &incx,
                const double &beta,
                double *y,
                const int &iy,
                const int &jy,
                const int *descy,
                const int &incy);

    #define pdsyevr pdsyevr_
    void pdsyevr(const char *jobz,
                 const char *range,
                 const char *uplo,
                 const int &n,
                 double *a,
                 const int &ia,
                 const int &ja,
                 int *desca,
                 const double &vl,
                 const double &vu,
                 const int &il,
                 const int &iu,
                 int *m,
                 int *nz,
                 double *w,
                 double *z,
                 const int &iz,
                 const int &jz,
                 int *descz,
                 double *work,
                 const int &lwork,
                 int *iwork,
                 const int &liwork,
                 int *info);

    #define pdsyevd pdsyevd_
    void pdsyevd(const char *jobz,
                 const char *uplo,
                 const int &n,
                 double *a,
                 const int &ia,
                 const int &ja,
                 int *desca,
                 double *w,
                 double *z,
                 const int &iz,
                 const int &jz,
                 int *descz,
                 double *work,
                 const int &lwork,
                 int *iwork,
                 const int &liwork,
                 int *info);

    #define numroc numroc_
    int numroc(const int &n,
               const int &nb,
               const int &iproc,
               const int &isproc,
               const int &nprocs);

    #define descinit descinit_
    void descinit(int *desc,
                  const int &m,
                  const int &n,
                  const int &mb,
                  const int &nb,
                  const int &irsrc,
                  const int &icsrc,
                  const int &ictxt,
                  const int &lld,
                  int *info);
}

#endif // __SCALAPACKIFACE_H__
