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
    use eigen_prd_mod, only : eigen_prd
    use eigen_prd_t8_mod, only : eigen_prd_init, eigen_prd_final
    use eigen_prd_t7_mod, only : eigen_prd_panel_load, eigen_prd_panel_store
    use eigen_prd_t4x_mod, only : eigen_prd_compute_u
    use eigen_prd_t2_mod, only : eigen_prd_au
    use eigen_prd_t6_3_mod, only : eigen_prd_compute_v
    use eigen_prd_t5_mod, only : eigen_prd_local_2update
    use eigen_t1_mod, only : eigen_common_2update
    use eigen_blacs_mod, only : eigen_get_blacs_context
    use my_pdlaedz_mod, only : my_pdlaedz
    use my_pdlaed2_mod, only : my_pdlaed2
    use my_pdlaed3_mod, only : my_pdlaed3
    use my_pdlasrt_mod, only : my_pdlasrt
    use lapack_eigen_mod, only : lapack_eigen2
    use dcx_mod, only : eigen_dcx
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
    !> bugs): eigen_free() releases only the part of the C++ initialisation
    !> (FS_free); the Fortran state is checked against a separate C++ copy
    !> of the "initialised" flag and stays, so the next eigen_init prints a
    !> CAUTION and frees it itself; and the BLACS grid of eigen_init is
    !> never released (call Eigen_BLACS_Exit commented out in eigen_free0),
    !> one leaked grid with its communicators per eigen_init. (This note was
    !> in the library's Fortran bridge, removed in step 5.9.)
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

    !> eigen_prd(n, a, lda, d, e, lde, block_size) (src/eigen_prd.F): the
    !> reduction of A to pentadiagonal form as a whole. On exit, a holds the
    !> Householder reflectors, d the diagonal, e(1:n) the first and
    !> e(lde+1:lde+n) the second subdiagonal.
    subroutine reference_prd(n, a, lda, d, e, lde, block_size) bind(C, name="eigenexa_reference_prd")
        integer(c_int), value, intent(in) :: n, lda, lde, block_size
        real(c_double), intent(inout) :: a(*)
        real(c_double), intent(out) :: d(*)
        real(c_double), intent(out) :: e(*)
        call eigen_prd(int(n), a, int(lda), d, e, int(lde), int(block_size))
    end subroutine reference_prd

    ! ---- The parts of the pentadiagonal reduction (eigen_prd_body, src/eigen_prd.F) ----
    ! For a driver that mirrors eigen_prd_body (tests/test_pentadiagonal_reduction.cpp).
    ! Arguments as in the reference (1-based i, i_base); arrays are passed by
    ! their first element, so a column k of w is passed as the address of w(1, k).
    ! compute_u, au, compute_v and common_2update must be called by all
    ! threads of the parallel region, the others by one.

    !> eigen_prd_init(a, nm, n, d, e, ne, u_t, v_t, nv).
    subroutine reference_prd_init(a, nm, n, d, e, ne, u_t, v_t, nv) bind(C, name="eigenexa_reference_prd_init")
        integer(c_int), value, intent(in) :: nm, n, ne, nv
        real(c_double), intent(inout) :: a(nm, *), d(*), e(ne, *), u_t(*), v_t(*)
        call eigen_prd_init(a, int(nm), int(n), d, e, int(ne), u_t, v_t, int(nv))
    end subroutine reference_prd_init

    !> eigen_prd_panel_load(a, w, nm, d_t, u_x, u_y, v_x, v_y, nv, m, i_base, i_block).
    subroutine reference_prd_panel_load(a, w, nm, d_t, u_x, u_y, v_x, v_y, nv, m, i_base, i_block) &
            bind(C, name="eigenexa_reference_prd_panel_load")
        integer(c_int), value, intent(in) :: nm, nv, m, i_base, i_block
        real(c_double), intent(inout) :: a(nm, *), w(nm, *), d_t(*)
        real(c_double), intent(inout) :: u_x(nv, *), u_y(nv, *), v_x(nv, *), v_y(nv, *)
        call eigen_prd_panel_load(a, w, int(nm), d_t, u_x, u_y, v_x, v_y, int(nv), int(m), int(i_base), int(i_block))
    end subroutine reference_prd_panel_load

    !> eigen_prd_compute_u(w(1, k), nm, u_x(1, k), u_y(1, k), nv, u_t, v_t, i, c, e, ne).
    subroutine reference_prd_compute_u(w, nm, u_x, u_y, nv, u_t, v_t, i, c, e, ne) &
            bind(C, name="eigenexa_reference_prd_compute_u")
        integer(c_int), value, intent(in) :: nm, nv, i, ne
        real(c_double), intent(inout) :: w(nm, *), u_x(nv, *), u_y(nv, *), u_t(*), v_t(*), c(2, 2), e(ne, *)
        call eigen_prd_compute_u(w, int(nm), u_x, u_y, int(nv), u_t, v_t, int(i), c, e, int(ne))
    end subroutine reference_prd_compute_u

    !> eigen_prd_au(a, nm, u_x(1, k), u_y(1, k), v_x(1, k), nv, u_t, v_t, d_t, i, i_base, m).
    subroutine reference_prd_au(a, nm, u_x, u_y, v_x, nv, u_t, v_t, d_t, i, i_base, m) &
            bind(C, name="eigenexa_reference_prd_au")
        integer(c_int), value, intent(in) :: nm, nv, i, i_base, m
        real(c_double), intent(inout) :: a(nm, *), u_x(nv, *), u_y(nv, *), v_x(nv, *), u_t(*), v_t(nv, *), d_t(*)
        call eigen_prd_au(a, int(nm), u_x, u_y, v_x, int(nv), u_t, v_t, d_t, int(i), int(i_base), int(m))
    end subroutine reference_prd_au

    !> eigen_prd_compute_v(u_x, v_x, v_y, nv, u_t, v_t, c, i, i_base, m).
    subroutine reference_prd_compute_v(u_x, v_x, v_y, nv, u_t, v_t, c, i, i_base, m) &
            bind(C, name="eigenexa_reference_prd_compute_v")
        integer(c_int), value, intent(in) :: nv, i, i_base, m
        real(c_double), intent(inout) :: u_x(nv, *), v_x(nv, *), v_y(nv, *), u_t(4, *), v_t(*), c(2, 2)
        call eigen_prd_compute_v(u_x, v_x, v_y, int(nv), u_t, v_t, c, int(i), int(i_base), int(m))
    end subroutine reference_prd_compute_v

    !> eigen_prd_local_2update(w, nm, u_x, u_y, v_x, v_y, nv, i_base, i).
    subroutine reference_prd_local_2update(w, nm, u_x, u_y, v_x, v_y, nv, i_base, i) &
            bind(C, name="eigenexa_reference_prd_local_2update")
        integer(c_int), value, intent(in) :: nm, nv, i_base, i
        real(c_double), intent(inout) :: w(nm, *), u_x(nv, *), u_y(nv, *), v_x(nv, *), v_y(nv, *)
        call eigen_prd_local_2update(w, int(nm), u_x, u_y, v_x, v_y, int(nv), int(i_base), int(i))
    end subroutine reference_prd_local_2update

    !> eigen_prd_panel_store(a, w, nm, d_t, m, i_base).
    subroutine reference_prd_panel_store(a, w, nm, d_t, m, i_base) bind(C, name="eigenexa_reference_prd_panel_store")
        integer(c_int), value, intent(in) :: nm, m, i_base
        real(c_double), intent(inout) :: a(nm, *), w(nm, *), d_t(*)
        call eigen_prd_panel_store(a, w, int(nm), d_t, int(m), int(i_base))
    end subroutine reference_prd_panel_store

    !> eigen_common_2update(a, nm, u_x, u_y, v_x, v_y, nv, m, i_base).
    subroutine reference_common_2update(a, nm, u_x, u_y, v_x, v_y, nv, m, i_base) &
            bind(C, name="eigenexa_reference_common_2update")
        integer(c_int), value, intent(in) :: nm, nv, m, i_base
        real(c_double), intent(inout) :: a(nm, *), u_x(nv, *), u_y(nv, *), v_x(nv, *), v_y(nv, *)
        call eigen_common_2update(a, int(nm), u_x, u_y, v_x, v_y, int(nv), int(m), int(i_base))
    end subroutine reference_common_2update

    !> eigen_prd_final(a, nm, n, d, e, ne, u_t).
    subroutine reference_prd_final(a, nm, n, d, e, ne, u_t) bind(C, name="eigenexa_reference_prd_final")
        integer(c_int), value, intent(in) :: nm, n, ne
        real(c_double), intent(inout) :: a(nm, *), d(*), e(ne, *), u_t(*)
        call eigen_prd_final(a, int(nm), int(n), d, e, int(ne), u_t)
    end subroutine reference_prd_final

    ! ---- The parts of the divide-and-conquer (eigen_dcx, src/dcx.F and the files it calls) ----
    ! For a driver that mirrors eigen_dcx, my_pdsxedc, my_pdlaed0 and my_pdlaed1
    ! (tests/test_divide_and_conquer.cpp). Arguments as in the reference
    ! (1-based global indices, ScaLAPACK descriptors); arrays are passed by
    ! their first element. my_pdlaedz and my_pdlaed3 must be called by all
    ! threads of an OpenMP parallel region (as in my_pdlaed0 and my_pdlaed1),
    ! the others by one thread outside parallel regions.

    !> eigen_get_blacs_context(): the BLACS context of the reference's grid.
    function reference_blacs_context() bind(C, name="eigenexa_reference_blacs_context") result(context)
        integer(c_int) :: context
        context = int(eigen_get_blacs_context(), c_int)
    end function reference_blacs_context

    !> my_pdlaedz(istage, hbw, n, n1, id, q, iq, jq, ldq, descq, z, work, v).
    subroutine reference_pdlaedz(istage, hbw, n, n1, id, q, iq, jq, ldq, descq, z, work, v) &
            bind(C, name="eigenexa_reference_pdlaedz")
        integer(c_int), value, intent(in) :: istage, hbw, n, n1, id, iq, jq, ldq
        integer(c_int), intent(in) :: descq(9)
        real(c_double), intent(inout) :: q(ldq, *), z(*), work(*), v(*)
        integer :: descq_(9)
        descq_ = int(descq)
        call my_pdlaedz(int(istage), int(hbw), int(n), int(n1), int(id), q, int(iq), int(jq), int(ldq), descq_, &
                        z, work, v)
    end subroutine reference_pdlaedz

    !> my_pdlaed2(ictxt, k, n, n1, nb, d, drow, dcol, q, ldq, rho, z, w, dlamda, q2, ldq2, qbuf, ctot, psm,
    !> npcol, indx, indxc, indxp, indcol, coltyp, nn, nn1, nn2, ib1, ib2): k, rho, nn, nn1, nn2, ib1, ib2
    !> by reference (k, nn, nn1, nn2, ib1, ib2 are outputs, rho is changed).
    subroutine reference_pdlaed2(ictxt, k, n, n1, nb, d, drow, dcol, q, ldq, rho, z, w, dlamda, q2, ldq2, &
                                 qbuf, ctot, psm, npcol, indx, indxc, indxp, indcol, coltyp, nn, nn1, nn2, ib1, ib2) &
            bind(C, name="eigenexa_reference_pdlaed2")
        integer(c_int), value, intent(in) :: ictxt, n, n1, nb, drow, dcol, ldq, ldq2, npcol
        integer(c_int), intent(out) :: k, nn, nn1, nn2, ib1, ib2
        real(c_double), intent(inout) :: rho
        real(c_double), intent(inout) :: d(*), q(ldq, *), z(*), w(*), dlamda(*), q2(ldq2, *), qbuf(*)
        integer(c_int), intent(inout) :: ctot(0:npcol - 1, 4), psm(0:npcol - 1, 4), indx(*), indxc(*), indxp(*), &
                                         indcol(*), coltyp(*)
        integer :: k_, nn_, nn1_, nn2_, ib1_, ib2_
        call my_pdlaed2(int(ictxt), k_, int(n), int(n1), int(nb), d, int(drow), int(dcol), q, int(ldq), rho, z, &
                        w, dlamda, q2, int(ldq2), qbuf, ctot, psm, int(npcol), indx, indxc, indxp, indcol, coltyp, &
                        nn_, nn1_, nn2_, ib1_, ib2_)
        k = int(k_, c_int)
        nn = int(nn_, c_int)
        nn1 = int(nn1_, c_int)
        nn2 = int(nn2_, c_int)
        ib1 = int(ib1_, c_int)
        ib2 = int(ib2_, c_int)
    end subroutine reference_pdlaed2

    !> my_pdlaed3(ictxt, k, n, nb, d, drow, dcol, rho, dlamda, w, z, u, ldu, buf, indx, indcol, indrow,
    !> indxr, indxc, ctot, npcol, info); info by reference (this thread's value).
    subroutine reference_pdlaed3(ictxt, k, n, nb, d, drow, dcol, rho, dlamda, w, z, u, ldu, buf, indx, indcol, &
                                 indrow, indxr, indxc, ctot, npcol, info) bind(C, name="eigenexa_reference_pdlaed3")
        integer(c_int), value, intent(in) :: ictxt, k, n, nb, drow, dcol, ldu, npcol
        real(c_double), value, intent(in) :: rho
        real(c_double), intent(inout) :: d(*), dlamda(*), w(*), z(*), u(ldu, *), buf(*)
        integer(c_int), intent(inout) :: indx(*), indcol(*), indrow(*), indxr(*), indxc(*), ctot(0:npcol - 1, 4)
        integer(c_int), intent(out) :: info
        integer :: info_
        call my_pdlaed3(int(ictxt), int(k), int(n), int(nb), d, int(drow), int(dcol), rho, dlamda, w, z, u, &
                        int(ldu), buf, indx, indcol, indrow, indxr, indxc, ctot, int(npcol), info_)
        info = int(info_, c_int)
    end subroutine reference_pdlaed3

    !> lapack_eigen2(n_global, n, hbw, id, d, e, lde, q, ldq): one leaf.
    subroutine reference_lapack_eigen2(n_global, n, hbw, id, d, e, lde, q, ldq) &
            bind(C, name="eigenexa_reference_lapack_eigen2")
        integer(c_int), value, intent(in) :: n_global, n, hbw, id, lde, ldq
        real(c_double), intent(inout) :: d(*), e(lde, *), q(ldq, *)
        call lapack_eigen2(int(n_global), int(n), int(hbw), int(id), d, e, int(lde), q, int(ldq))
    end subroutine reference_lapack_eigen2

    !> my_pdlasrt('I', n, d, q, iq, jq, descq, work, lwork, iwork, liwork, info).
    subroutine reference_pdlasrt(n, d, q, iq, jq, descq, work, lwork, iwork, liwork, info) &
            bind(C, name="eigenexa_reference_pdlasrt")
        integer(c_int), value, intent(in) :: n, iq, jq, lwork, liwork
        integer(c_int), intent(in) :: descq(9)
        real(c_double), intent(inout) :: d(*), q(*), work(*)
        integer(c_int), intent(inout) :: iwork(*)
        integer(c_int), intent(out) :: info
        integer :: descq_(9), info_
        descq_ = int(descq)
        call my_pdlasrt('I', int(n), d, q, int(iq), int(jq), descq_, work, int(lwork), iwork, int(liwork), info_)
        info = int(info_, c_int)
    end subroutine reference_pdlasrt

    !> dc_redist1(n, nvec, nb, a, b, ldm, wk, lwk): block-cyclic -> intermediate, along the grid rows.
    subroutine reference_dc_redist1(n, nvec, nb, a, b, ldm, wk, lwk) bind(C, name="eigenexa_reference_dc_redist1")
        integer(c_int), value, intent(in) :: n, nvec, nb, ldm, lwk
        real(c_double), intent(inout) :: a(ldm, *), b(ldm, *), wk(*)
        external :: dc_redist1
        call dc_redist1(int(n), int(nvec), int(nb), a, b, int(ldm), wk, int(lwk))
    end subroutine reference_dc_redist1

    !> dc_redist2(n, nvec, nb, a, lda, b, ldb, wk, lwk): intermediate -> element-cyclic, along the grid columns.
    subroutine reference_dc_redist2(n, nvec, nb, a, lda, b, ldb, wk, lwk) bind(C, name="eigenexa_reference_dc_redist2")
        integer(c_int), value, intent(in) :: n, nvec, nb, lda, ldb, lwk
        real(c_double), intent(inout) :: a(lda, *), b(ldb, *), wk(*)
        external :: dc_redist2
        call dc_redist2(int(n), int(nvec), int(nb), a, int(lda), b, int(ldb), wk, int(lwk))
    end subroutine reference_dc_redist2

    !> eigen_dcx(n, nvec, d, e, lde, z, ldz, info, flops) (src/dcx.F): the
    !> divide-and-conquer for the pentadiagonal T as a whole; d := the
    !> eigenvalues (ascending), z := the eigenvectors (element-cyclic). Moved
    !> here from the library's former Fortran bridge (step 5.9).
    subroutine reference_dcx(n, nvec, d, e, lde, z, ldz, info) bind(C, name="eigenexa_reference_dcx")
        integer(c_int), value, intent(in) :: n, nvec, lde, ldz
        real(c_double), intent(inout) :: d(n)
        real(c_double), intent(inout) :: e(2 * lde)
        real(c_double), intent(out) :: z(ldz, *)
        integer(c_int), intent(out) :: info
        integer :: info_
        real(c_double) :: flops
        call eigen_dcx(int(n), int(nvec), d, e, int(lde), z, int(ldz), info_, flops)
        info = int(info_, c_int)
    end subroutine reference_dcx

end module eigenexa_reference_shim
