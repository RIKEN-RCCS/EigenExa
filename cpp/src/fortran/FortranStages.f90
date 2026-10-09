!> @file FortranStages.f90
!> @brief C-callable wrappers around the stages of the Fortran reference that
!>        are not ported yet (doc/C++PORT.md, D14).
!>
!> PentaSolver::solve drives the solution in C++ (the former body of
!> eigen_sx, src/eigen_sx.F) and calls the stages through these wrappers.
!> Each stage is replaced by C++ in a later step of the roadmap; the wrapper
!> then disappears. The reference keeps its state (communicators, grid) in
!> module variables set by eigen_init, so eigen_init / eigen_free are wrapped
!> as well.
!>
!> The module procedures have compiler-specific symbol names; bind(C) gives
!> them fixed C names. Declarations for C++ and the conversion of the
!> arguments: FortranStages.hpp / FortranStages.cpp. All integers are default
!> Fortran integers (32-bit), as in the reference.
module eigenexa_fortran_stages
    use, intrinsic :: iso_c_binding, only : c_int, c_char, c_double
    use eigen_libs_mod, only : eigen_init, eigen_free
    use eigen_libs0_mod, only : eigen_free0
    use eigen_blacs_mod, only : eigen_blacs_exit
    use eigen_scaling_mod, only : eigen_scaling
    use eigen_prd_mod, only : eigen_prd
    use dcx_mod, only : eigen_dcx
    implicit none
    private

contains

    !> eigen_init(comm, order): sets up the reference's global state.
    !> @param comm   Fortran handle of the communicator (MPI_Comm_c2f).
    !> @param order  Process grid order: 'C' (column-major) or 'R' (row-major).
    subroutine fortran_init(comm, order) bind(C, name="eigenexa_fortran_init")
        integer(c_int), value, intent(in) :: comm
        character(kind=c_char), value, intent(in) :: order
        call eigen_init(int(comm), order)
    end subroutine fortran_init

    !> Releases the reference's global state completely. eigen_free() alone
    !> does not (reference bugs): it releases only the part of the C++
    !> initialisation (FS_free); the Fortran state is checked against a
    !> separate C++ copy of the "initialised" flag and stays, so the next
    !> eigen_init prints a CAUTION and frees it itself; and the BLACS grid of
    !> eigen_init is never released (call Eigen_BLACS_Exit commented out in
    !> eigen_free0), one leaked grid with its communicators per eigen_init.
    subroutine fortran_free() bind(C, name="eigenexa_fortran_free")
        call eigen_free()
        call eigen_blacs_exit()
        call eigen_free0()
    end subroutine fortran_free

    !> eigen_scaling(n, a, lda, sigma) (src/eigen_scaling.F): scales A so that
    !> its largest element lies in a safe range; sigma is multiplied by the
    !> factor applied (NaN if A contains NaN).
    subroutine fortran_scaling(n, a, lda, sigma) bind(C, name="eigenexa_fortran_scaling")
        integer(c_int), value, intent(in) :: n, lda
        real(c_double), intent(inout) :: a(lda, *)
        real(c_double), intent(inout) :: sigma
        call eigen_scaling(int(n), a, int(lda), sigma)
    end subroutine fortran_scaling

    !> eigen_prd(n, a, lda, d, e, lde, block_size) (src/eigen_prd.F): reduction
    !> of A to pentadiagonal form. On exit, a holds the Householder
    !> reflectors, d the diagonal, e(1:n) the first and e(lde+1:lde+n) the
    !> second subdiagonal.
    subroutine fortran_reduction(n, a, lda, d, e, lde, block_size) &
            bind(C, name="eigenexa_fortran_reduction")
        integer(c_int), value, intent(in) :: n, lda, lde, block_size
        real(c_double), intent(inout) :: a(*)
        real(c_double), intent(out) :: d(*)
        real(c_double), intent(out) :: e(*)
        call eigen_prd(int(n), a, int(lda), d, e, int(lde), int(block_size))
    end subroutine fortran_reduction

    !> eigen_dcx(n, nvec, d, e, lde, z, ldz, info, flops) (src/dcx.F):
    !> divide-and-conquer for the pentadiagonal matrix. On exit, d holds the
    !> eigenvalues (ascending) and z the eigenvectors of the pentadiagonal
    !> matrix; info = 0 on success.
    subroutine fortran_divide_conquer(n, nvec, d, e, lde, z, ldz, info) &
            bind(C, name="eigenexa_fortran_divide_conquer")
        integer(c_int), value, intent(in) :: n, nvec, lde, ldz
        real(c_double), intent(inout) :: d(n)
        real(c_double), intent(inout) :: e(2 * lde)
        real(c_double), intent(out) :: z(ldz, *)
        integer(c_int), intent(out) :: info
        integer :: info_
        real(c_double) :: flops
        call eigen_dcx(int(n), int(nvec), d, e, int(lde), z, int(ldz), info_, flops)
        info = int(info_, c_int)
    end subroutine fortran_divide_conquer

end module eigenexa_fortran_stages
