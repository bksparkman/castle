!======================================================================
! check_viscflux3d: Phase 3 Session 3, step 5 acceptance check.
!
! Prescribes a combined Couette-shear + linear-thermal-conduction state
! (u = u0 + shear*y, T = T0 + dTdy*y, v=w=0, rho uniform, p = rho*Rgas*T)
! on a uniform square_grid, extruded one-cell-thick in k, and compares
! the 3D viscous flux (viscFlux3d: Green-Gauss cell gradients + deferred
! face-normal correction + 9 M-matrices) against the existing 2D
! baseline (viscflux.f90's viscFlux: WLSQ gradients) on the same i,j
! faces.
!
! Both u(y) and T(y) are EXACTLY linear, so both gradient schemes should
! recover the true gradient exactly on INTERIOR faces (the compact
! two-point difference the deferred correction substitutes is exact for
! a linear field regardless of the averaged-gradient scheme feeding it).
! Faces adjacent to a domain boundary are reported separately: the wall
! ghost states (built for a slip/adiabatic wall) imply zero wall-normal
! gradient, which is inconsistent with this synthetic profile's genuine
! nonzero gradient reaching the wall -- WLSQ ignores ghost info entirely
! for boundary cells (one-sided interior fit), while Green-Gauss folds
! the (here, physically-inconsistent) ghost value into the cell average,
! so the two schemes are EXPECTED to disagree there. This mirrors the
! already-documented "O(dx) viscous boundary error" limitation of the 2D
! WLSQ scheme itself (see memory) -- not a new bug, a property of
! comparing two different consistent-but-not-identical gradient schemes
! against a boundary-inconsistent synthetic field.
!======================================================================
program check_viscflux3d
    use grid_io
    use flux_inviscid
    use flux_inviscid_3d
    use flux_viscous
    use flux_viscous_3d
    use grad_lsq
    implicit none

    ! --- 2D baseline pipeline ---
    type(GridType)     :: grid2d
    type(grid_t)        :: ugrid2d
    type(face_t)         :: face2d
    type(cell_conn_t)    :: cconn2d
    type(face_conn_t)    :: fconn2d
    type(grad_work_t)    :: lsq2d
    integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)
    real(8), allocatable :: BigU2d(:,:), BigU_ghost2d(:,:), fluxv2d(:,:)

    ! --- 3D one-cell-thick extrusion ---
    type(Grid3DType)    :: grid3d
    type(grid_t)         :: ugrid3d
    type(face_t)          :: face3d
    type(cell_conn_t)     :: cconn3d
    type(face_conn_t)     :: fconn3d
    integer, allocatable :: ftype_i3(:,:,:), ftype_j3(:,:,:), ftype_k3(:,:,:)
    integer, allocatable :: zn_i3(:,:,:), zn_j3(:,:,:), zn_k3(:,:,:)
    real(8), allocatable :: BigU3d(:,:), BigU_ghost3d(:,:), fluxv3d(:,:)

    integer :: Nx, Ny, i, nfail
    real(8), parameter :: gamma = 1.4d0
    real(8), parameter :: M_unused = 0.0d0
    real(8), parameter :: rho0 = 1.0d0, u0 = 10.0d0, shear = 5.0d0
    real(8), parameter :: T0 = 300.0d0, dTdy = 50.0d0
    integer, parameter :: visc_law = 0, imode = 2   ! constant mu, full NS
    real(8), parameter :: mu0 = 1.8d-5, Pr = 0.72d0
    real(8) :: yc, Tloc, ploc

    nfail = 0
    Nx = 6;  Ny = 4

    !==================================================================
    ! 2D baseline: square_grid -> viscFlux (existing WLSQ pipeline)
    !==================================================================
    call square_grid(grid2d, Nx, Ny, 3.0d0, 2.0d0, ftype_i, ftype_j, zn_i, zn_j)
    call unwrapgrid(grid2d, ugrid2d)
    call faceinfo(grid2d, ugrid2d, face2d, zn_i, zn_j, ftype_i, ftype_j)
    call gridconn(grid2d, ugrid2d, face2d, cconn2d)
    call faceconncart(grid2d, ugrid2d, face2d, fconn2d)
    call cell2cell(ugrid2d, face2d, cconn2d, fconn2d)
    call lsq_grad_setup(ugrid2d, face2d, fconn2d, lsq2d)

    allocate(BigU2d(ne, ugrid2d%nel), BigU_ghost2d(ne, ugrid2d%nff))
    allocate(fluxv2d(ne, ugrid2d%nff))

    do i = 1, ugrid2d%nel
        yc   = ugrid2d%xce(2,i)
        Tloc = T0 + dTdy*yc
        ploc = rho0 * Rgas * Tloc
        BigU2d(1,i) = rho0
        BigU2d(2,i) = rho0*(u0 + shear*yc)
        BigU2d(3,i) = 0.0d0
        BigU2d(4,i) = ploc/(gamma-1.0d0) + 0.5d0*rho0*(u0+shear*yc)**2
    end do

    call set_bc_ghost(ugrid2d, face2d, fconn2d, BigU2d, gamma, BigU_ghost2d, M_unused, rho0, rho0*Rgas*T0, T0)
    call viscFlux(ugrid2d, face2d, fconn2d, lsq2d, BigU2d, BigU_ghost2d, gamma, visc_law, mu0, Pr, imode, fluxv2d)

    print '(A)', '===== check_viscflux3d: 2D viscFlux (WLSQ) baseline computed ====='
    print '(A,I0,A,I0)', '  2D: nel=', ugrid2d%nel, '  nff=', ugrid2d%nff

    !==================================================================
    ! 3D: one-cell-thick extrusion -> viscFlux3d (Green-Gauss pipeline)
    !==================================================================
    call extrude_3d(grid2d, 1, 1.0d0, ftype_i, ftype_j, zn_i, zn_j, &
                     grid3d, ftype_i3, ftype_j3, ftype_k3, zn_i3, zn_j3, zn_k3)
    call unwrapgrid3d(grid3d, ugrid3d)
    call faceinfo3d(grid3d, ugrid3d, face3d, zn_i3, zn_j3, zn_k3, ftype_i3, ftype_j3, ftype_k3)
    call gridconn3d(grid3d, ugrid3d, face3d, cconn3d)
    call faceconncart3d(grid3d, ugrid3d, face3d, fconn3d)
    call cell2cell3d(ugrid3d, face3d, cconn3d, fconn3d)
    call build_ihop3d(ugrid3d, face3d, fconn3d, cconn3d)

    allocate(BigU3d(ne3d, ugrid3d%nel), BigU_ghost3d(ne3d, ugrid3d%nff))
    allocate(fluxv3d(ne3d, ugrid3d%nff))

    do i = 1, ugrid3d%nel
        yc   = ugrid3d%xce(2,i)
        Tloc = T0 + dTdy*yc
        ploc = rho0 * Rgas * Tloc
        BigU3d(1,i) = rho0
        BigU3d(2,i) = rho0*(u0 + shear*yc)
        BigU3d(3,i) = 0.0d0
        BigU3d(4,i) = 0.0d0
        BigU3d(5,i) = ploc/(gamma-1.0d0) + 0.5d0*rho0*(u0+shear*yc)**2
    end do

    call set_bc_ghost3d(ugrid3d, face3d, fconn3d, BigU3d, gamma, BigU_ghost3d, M_unused, rho0, rho0*Rgas*T0, T0)
    call viscFlux3d(ugrid3d, face3d, fconn3d, BigU3d, BigU_ghost3d, gamma, visc_law, mu0, Pr, imode, fluxv3d)

    print '(A)', '===== check_viscflux3d: 3D viscFlux3d (Green-Gauss) computed ====='
    print '(A,I0,A,I0)', '  3D: nel=', ugrid3d%nel, '  nff=', ugrid3d%nff

    !==================================================================
    ! Check (a): w-momentum viscous flux is exactly zero on i,j-faces.
    !==================================================================
    call check_w_zero(ugrid3d, face3d, fluxv3d, nfail)

    !==================================================================
    ! Check (b): interior i,j-face viscous flux matches the 2D baseline.
    !==================================================================
    call check_flux_match(ugrid2d, face2d, cconn2d, fconn2d, fluxv2d, ugrid3d, face3d, fluxv3d, nfail)

    print '(A)', ''
    if (nfail == 0) then
        print '(A)', 'check_viscflux3d: PASS'
    else
        print '(A,I0,A)', 'check_viscflux3d: FAIL (', nfail, ' mismatches)'
        stop 1
    end if

contains

    subroutine check_w_zero(ugrid3d, face3d, fluxv3d, nfail)
        type(grid_t), intent(in) :: ugrid3d
        type(face_t), intent(in)  :: face3d
        real(8), intent(in)       :: fluxv3d(ne3d,ugrid3d%nff)
        integer, intent(inout)    :: nfail
        integer :: i, nff, n_ij
        real(8) :: maxflux4

        nff = ugrid3d%nff
        maxflux4 = 0.0d0
        n_ij = 0
        do i = 1, nff
            if (face3d%idir(i) == 3) cycle
            n_ij = n_ij + 1
            maxflux4 = max(maxflux4, abs(fluxv3d(4,i)))
        end do

        print '(A)', ''
        print '(A)', '===== check (a): w-momentum viscous flux is exactly zero on i,j-faces ====='
        print '(A,I0)', '  i,j-faces checked: ', n_ij
        print '(A,ES12.4)', '  max |flux_v(rho*w)| = ', maxflux4
        if (maxflux4 /= 0.0d0) then
            print '(A)', '  BAD  expected exact zero'
            nfail = nfail + 1
        else
            print '(A)', '  ok   exact zero, as expected'
        end if
    end subroutine check_w_zero

    ! A cell is "wall-adjacent" if any of its i/j-direction neighbor
    ! faces (faceL/faceR/faceB/faceT) is a boundary face. k-direction
    ! (faceK1/faceK2) is deliberately excluded: in the 1-cell-thick
    ! extrusion EVERY cell is k-adjacent to the symmetry boundary, which
    ! is an artifact of the degenerate test mesh, not a real i,j-wall
    ! effect.
    function cell_wall_adjacent(c, cconn, face) result(adj)
        integer, intent(in) :: c
        type(cell_conn_t), intent(in) :: cconn
        type(face_t), intent(in) :: face
        logical :: adj
        adj = (face%ftype(cconn%faceL(c)) /= 0) .or. (face%ftype(cconn%faceR(c)) /= 0) .or. &
              (face%ftype(cconn%faceB(c)) /= 0) .or. (face%ftype(cconn%faceT(c)) /= 0)
    end function cell_wall_adjacent

    subroutine check_flux_match(ugrid2d, face2d, cconn2d, fconn2d, fluxv2d, ugrid3d, face3d, fluxv3d, nfail)
        type(grid_t), intent(in) :: ugrid2d, ugrid3d
        type(face_t), intent(in)  :: face2d, face3d
        type(cell_conn_t), intent(in) :: cconn2d
        type(face_conn_t), intent(in) :: fconn2d
        real(8), intent(in)       :: fluxv2d(ne,ugrid2d%nff), fluxv3d(ne3d,ugrid3d%nff)
        integer, intent(inout)    :: nfail
        integer :: f2, f3, nmatch_deep, ntot_deep, ntot_adj
        logical :: found, adjacent
        real(8), parameter :: tol_deep = 1.0d-9
        real(8), parameter :: tol_adj  = 3.0d-4    ! informational only, not a hard fail
        real(8) :: err(3), errmax_adj

        print '(A)', ''
        print '(A)', '===== check (b): 3D i,j-face viscous flux vs 2D WLSQ baseline ====='

        nmatch_deep = 0;  ntot_deep = 0
        ntot_adj = 0
        errmax_adj = 0.0d0

        do f2 = 1, ugrid2d%nff
            if (face2d%ftype(f2) /= 0) cycle   ! boundary faces: no 2D-vs-2D comparison meaningful
            found = .false.
            do f3 = 1, ugrid3d%nff
                if (face3d%idir(f3) == 3) cycle
                if (abs(face3d%xcf(1,f3) - face2d%xcf(1,f2)) < 1.0d-9 .and. &
                    abs(face3d%xcf(2,f3) - face2d%xcf(2,f2)) < 1.0d-9 .and. &
                    abs(face3d%xcf(3,f3) - 0.5d0) < 1.0d-9) then
                    found = .true.

                    err(1) = abs(fluxv3d(2,f3) - fluxv2d(2,f2))   ! x-momentum visc flux
                    err(2) = abs(fluxv3d(3,f3) - fluxv2d(3,f2))   ! y-momentum visc flux
                    err(3) = abs(fluxv3d(5,f3) - fluxv2d(4,f2))   ! energy visc flux

                    ! Either neighbor cell being wall-adjacent can bias
                    ! this face's averaged gradient (gbar).
                    adjacent = cell_wall_adjacent(fconn2d%CL(f2), cconn2d, face2d) .or. &
                               cell_wall_adjacent(fconn2d%CR(f2), cconn2d, face2d)

                    if (.not. adjacent) then
                        ntot_deep = ntot_deep + 1
                        if (any(err > tol_deep)) then
                            print '(A,2I6)', '  BAD  deep-interior flux_v mismatch, f2,f3=', f2, f3
                            print '(A,3ES16.8)', '        3D (xmom,ymom,E): ', fluxv3d(2,f3), fluxv3d(3,f3), fluxv3d(5,f3)
                            print '(A,3ES16.8)', '        2D (xmom,ymom,E): ', fluxv2d(2,f2), fluxv2d(3,f2), fluxv2d(4,f2)
                            nfail = nfail + 1
                        else
                            nmatch_deep = nmatch_deep + 1
                        end if
                    else
                        ntot_adj = ntot_adj + 1
                        errmax_adj = max(errmax_adj, maxval(err))
                    end if
                    exit
                end if
            end do
            if (.not. found) then
                print '(A,I6)', '  BAD  2D face has no 3D k=1 i/j-face match, f2=', f2
                nfail = nfail + 1
            end if
        end do

        print '(A,I0,A,I0)', '  deep-interior faces matched to 1e-9: ', nmatch_deep, ' / ', ntot_deep
        print '(A,I0,A,ES10.2,A)', '  wall-adjacent-cell faces (informational only): ', &
              ntot_adj, ' faces, max diff ', errmax_adj, &
              ' -- expected/bounded (wall-ghost vs synthetic-gradient inconsistency, see header)'
        if (nmatch_deep /= ntot_deep) nfail = nfail + 1
        if (errmax_adj > tol_adj) then
            print '(A)', '  BAD  wall-adjacent discrepancy exceeds the expected bound -- investigate'
            nfail = nfail + 1
        end if
    end subroutine check_flux_match

end program check_viscflux3d
