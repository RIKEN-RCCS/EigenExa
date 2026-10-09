!> @file ReferenceLapackAliases.f90
!> @brief C-named aliases for two LAPACK routines the Fortran reference calls.
!>
!> The reference's C++ part (src/blas.hpp) calls the Fortran LAPACK routines
!> DLANST and SLANST by the C names `dlanst` / `slanst`, without the trailing
!> underscore of the Fortran symbols (`dlanst_`). MKL exports both spellings,
!> OpenBLAS only the Fortran one. When CMake detects that the linked LAPACK
!> lacks `dlanst`, this file is built into a small library linked right after
!> the reference (cmake/EigenExaReference.cmake); it forwards the C names to
!> the Fortran routines.
!>
!> C prototypes expected by the reference:
!>   double dlanst(char* norm, int* n, const double* d, const double* e);
!>   float  slanst(char* norm, int* n, const float*  d, const float*  e);
module eigenexa_reference_lapack_aliases
    use, intrinsic :: iso_c_binding, only : c_char, c_int, c_double, c_float
    implicit none
    private

contains

    !> Forwards the C symbol `dlanst` to LAPACK's DLANST (norm of a
    !> symmetric tridiagonal matrix with diagonal d and off-diagonal e).
    function dlanst_alias(norm, n, d, e) result(value) bind(C, name="dlanst")
        character(kind=c_char), intent(in) :: norm
        integer(c_int), intent(in) :: n
        real(c_double), intent(in) :: d(*)
        real(c_double), intent(in) :: e(*)
        real(c_double) :: value
        double precision, external :: dlanst
        value = dlanst(norm, int(n), d, e)
    end function dlanst_alias

    !> Forwards the C symbol `slanst` to LAPACK's SLANST (single precision).
    function slanst_alias(norm, n, d, e) result(value) bind(C, name="slanst")
        character(kind=c_char), intent(in) :: norm
        integer(c_int), intent(in) :: n
        real(c_float), intent(in) :: d(*)
        real(c_float), intent(in) :: e(*)
        real(c_float) :: value
        real, external :: slanst
        value = slanst(norm, int(n), d, e)
    end function slanst_alias

end module eigenexa_reference_lapack_aliases
