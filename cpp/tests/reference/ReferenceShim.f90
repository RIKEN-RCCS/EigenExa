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
    use, intrinsic :: iso_c_binding, only : c_int, c_char, c_double
    use eigen_libs_mod, only : eigen_init, eigen_free, eigen_get_matdims, eigen_sx
    use eigen_libs0_mod, only : eigen_get_procs, eigen_get_id, eigen_get_matdims0, eigen_free0, &
                                eigen_diag_loop_info, eigen_vector_zeropad_x, eigen_vector_zeropad_y
    use eigen_blacs_mod, only : eigen_blacs_exit
    use eigen_scaling_mod, only : eigen_scaling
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

    !> Calls eigen_get_matdims0(n, nx, ny, m_forward, m_backward, 'O'): the
    !> local array dimensions that eigen_sx itself requires (without the
    !> maximum with the FS solver's requirement that eigen_get_matdims adds).
    !> nx = ny = -1 if the reference refuses n (32-bit size limit).
    subroutine reference_get_matdims0(n, nx, ny, m_forward, m_backward) &
            bind(C, name="eigenexa_reference_get_matdims0")
        integer(c_int), value, intent(in) :: n, m_forward, m_backward
        integer(c_int), intent(out) :: nx, ny
        integer :: nx_, ny_
        call eigen_get_matdims0(int(n), nx_, ny_, int(m_forward), int(m_backward), 'O')
        nx = int(nx_, c_int)
        ny = int(ny_, c_int)
    end subroutine reference_get_matdims0

    !> Process grid of the reference (eigen_get_procs, eigen_get_id),
    !> with 0-based coordinates.
    !> @param rows   Number of grid rows (x_nnod).
    !> @param cols   Number of grid columns (y_nnod).
    !> @param my_row This process's grid row (x_inod - 1).
    !> @param my_col This process's grid column (y_inod - 1).
    subroutine reference_get_grid(rows, cols, my_row, my_col) &
            bind(C, name="eigenexa_reference_get_grid")
        integer(c_int), intent(out) :: rows, cols, my_row, my_col
        integer(c_int) :: procs, id
        call eigen_get_procs(procs, rows, cols)
        call eigen_get_id(id, my_row, my_col)
        my_row = my_row - 1
        my_col = my_col - 1
    end subroutine reference_get_grid

    !> Calls eigen_sx(n, n, a, lda, w, z, ldz, m_forward, m_backward, 'A'):
    !> all eigenvalues and eigenvectors (doc/C++PORT.md, D1).
    !> @param n           Matrix size.
    !> @param a           Local part of A (input; destroyed on output).
    !> @param lda         Leading dimension of a (nx from eigen_get_matdims).
    !> @param w           All n eigenvalues, ascending (output, on every process).
    !> @param z           Local part of the eigenvectors (output).
    !> @param ldz         Leading dimension of z.
    !> @param m_forward   Block size of the reduction (default 48).
    !> @param m_backward  Block size of the back-transformation (default 128).
    subroutine reference_sx(n, a, lda, w, z, ldz, m_forward, m_backward) &
            bind(C, name="eigenexa_reference_sx")
        integer(c_int), value, intent(in) :: n, lda, ldz, m_forward, m_backward
        real(c_double), intent(inout) :: a(lda, *)
        real(c_double), intent(out) :: w(n)
        real(c_double), intent(out) :: z(ldz, *)
        call eigen_sx(int(n), int(n), a, int(lda), w, z, int(ldz), &
                      int(m_forward), int(m_backward), 'A')
    end subroutine reference_sx

    !> Calls eigen_scaling(n, a, lda, sigma) (src/eigen_scaling.F), the
    !> reference's scaling stage (after eigenexa_reference_init).
    !> @param n     Matrix size.
    !> @param a     Local part of A; the upper triangle is scaled in place.
    !> @param lda   Leading dimension of a.
    !> @param sigma Output: the factor applied (1 if none; NaN if the upper
    !>              triangle contains a NaN or an infinite element).
    subroutine reference_scaling(n, a, lda, sigma) bind(C, name="eigenexa_reference_scaling")
        integer(c_int), value, intent(in) :: n, lda
        real(c_double), intent(inout) :: a(lda, *)
        real(c_double), intent(out) :: sigma
        sigma = 1.0d0
        call eigen_scaling(int(n), a, int(lda), sigma)
    end subroutine reference_scaling

    !> Calls eigen_free(), then releases what it leaves behind (reference
    !> bugs, see src/fortran/FortranStages.f90): the BLACS grid and the
    !> Fortran state.
    subroutine reference_free() bind(C, name="eigenexa_reference_free")
        call eigen_free()
        call eigen_blacs_exit()
        call eigen_free0()
    end subroutine reference_free

    !> Calls eigen_diag_loop_info(lstart, lend, ...) (src/eigen_libs0.F):
    !> this process's diagonal elements (g, g), lstart <= g <= lend (1-based),
    !> are at local column i = istart + k * istep and local row
    !> j = jstart + k * jstep (1-based) for k = kstart .. kend (none if
    !> kend < kstart). The reference calls it with lstart = 1 only.
    subroutine reference_diag_loop_info(lstart, lend, kstart, kend, istart, istep, jstart, jstep) &
            bind(C, name="eigenexa_reference_diag_loop_info")
        integer(c_int), value, intent(in) :: lstart, lend
        integer(c_int), intent(out) :: kstart, kend, istart, istep, jstart, jstep
        integer :: kstart_, kend_, istart_, istep_, jstart_, jstep_
        call eigen_diag_loop_info(int(lstart), int(lend), kstart_, kend_, istart_, istep_, jstart_, jstep_)
        kstart = int(kstart_, c_int)
        kend = int(kend_, c_int)
        istart = int(istart_, c_int)
        istep = int(istep_, c_int)
        jstart = int(jstart_, c_int)
        jstep = int(jstep_, c_int)
    end subroutine reference_diag_loop_info

    !> Calls eigen_vector_zeropad_x(v, length): zeroes the padding of a
    !> row-distributed vector (local entries eigen_loop_end(length, 'X') + 1
    !> .. eigen_translate_g2l(length, 'X')).
    subroutine reference_zeropad_x(v, length) bind(C, name="eigenexa_reference_zeropad_x")
        real(c_double), intent(inout) :: v(*)
        integer(c_int), value, intent(in) :: length
        call eigen_vector_zeropad_x(v, int(length))
    end subroutine reference_zeropad_x

    !> Calls eigen_vector_zeropad_y(v, length): as reference_zeropad_x for a
    !> column-distributed vector.
    subroutine reference_zeropad_y(v, length) bind(C, name="eigenexa_reference_zeropad_y")
        real(c_double), intent(inout) :: v(*)
        integer(c_int), value, intent(in) :: length
        call eigen_vector_zeropad_y(v, int(length))
    end subroutine reference_zeropad_y

end module eigenexa_reference_shim
