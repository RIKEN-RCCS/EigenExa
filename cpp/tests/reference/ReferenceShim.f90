!> @file ReferenceShim.f90
!> @brief C-callable wrappers around the Fortran reference EigenExa.
!>
!> The reference's Fortran module procedures have compiler-specific symbol
!> names (gfortran: __eigen_libs_mod_MOD_eigen_init, ifx:
!> eigen_libs_mod_mp_eigen_init_). These wrappers give them fixed C names via
!> bind(C), so the C++ tests do not depend on the Fortran compiler.
!> Declarations for C++: Reference.hpp.
!>
!> Later steps add wrappers for eigen_sx and for the individual stages.
module eigenexa_reference_shim
    use, intrinsic :: iso_c_binding, only : c_int, c_char
    use eigen_libs_mod, only : eigen_init, eigen_free, eigen_get_matdims
    implicit none
    private

contains

    !> Calls eigen_init(comm, order).
    !> @param comm   Fortran handle of the communicator (MPI_Comm_c2f).
    !> @param order  Process grid order: 'C' (column-major) or 'R' (row-major).
    subroutine reference_init(comm, order) bind(C, name="eigenexa_reference_init")
        integer(c_int), value, intent(in) :: comm
        character(kind=c_char), value, intent(in) :: order
        call eigen_init(int(comm), order)
    end subroutine reference_init

    !> Calls eigen_get_matdims(n, nx, ny, m_forward, m_backward, mode).
    !> @param n           Matrix size.
    !> @param nx          Leading dimension of the local arrays (output).
    !> @param ny          Column capacity of the local arrays (output).
    !> @param m_forward   Block size of the reduction (default in eigen_sx: 48).
    !> @param m_backward  Block size of the back-transformation (default: 128).
    !> @param mode        Padding mode ('O', 'M' or 'L').
    subroutine reference_get_matdims(n, nx, ny, m_forward, m_backward, mode) &
            bind(C, name="eigenexa_reference_get_matdims")
        integer(c_int), value, intent(in) :: n
        integer(c_int), intent(out) :: nx
        integer(c_int), intent(out) :: ny
        integer(c_int), value, intent(in) :: m_forward
        integer(c_int), value, intent(in) :: m_backward
        character(kind=c_char), value, intent(in) :: mode
        integer :: nx_, ny_
        call eigen_get_matdims(int(n), nx_, ny_, int(m_forward), int(m_backward), mode)
        nx = int(nx_, c_int)
        ny = int(ny_, c_int)
    end subroutine reference_get_matdims

    !> Calls eigen_free().
    subroutine reference_free() bind(C, name="eigenexa_reference_free")
        call eigen_free()
    end subroutine reference_free

end module eigenexa_reference_shim
