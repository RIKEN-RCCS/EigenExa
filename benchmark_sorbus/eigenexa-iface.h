
#ifndef __EIGENEXAIFACE_H__
#define __EIGENEXAIFACE_H__

extern "C"
{
    #ifdef EIGENEXA_WITH_MKL
        #define eigen_init eigen_libs_mod_mp_eigen_init_
    #else
        #define eigen_init __eigen_libs_mod_MOD_eigen_init
    #endif // !EIGENEXA_WITH_MKL
    void eigen_init(const int &comm,
                    const char *order);

    #ifdef EIGENEXA_WITH_MKL
        #define eigen_free eigen_libs_mod_mp_eigen_free_
    #else
        #define eigen_free __eigen_libs_mod_MOD_eigen_free
    #endif // !EIGENEXA_WITH_MKL
    void eigen_free(const int &flag);

    #ifdef EIGENEXA_WITH_MKL
        #define eigen_get_matdims eigen_libs_mod_mp_eigen_get_matdims_
    #else
        #define eigen_get_matdims __eigen_libs_mod_MOD_eigen_get_matdims
    #endif // !EIGENEXA_WITH_MKL
    void eigen_get_matdims(const int &n,
                           int *nx,
                           int *ny,
                           const int &forward,
                           const int &backward,
                           const char &mode);

    #define eigen_sx eigen_sx_
    void eigen_sx(const int &n,
                  const int &nvec,
                  double *a,
                  const int &lda,
                  double *w,
                  double *z,
                  const int &ldz,
                  const int &forward,
                  const int &backward,
                  const char &mode);
}

#endif // __EIGENEXAIFACE_H__
