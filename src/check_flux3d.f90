!======================================================================
! check_flux3d: Phase 3 Session 2, step 5 acceptance check.
!
! Runs a Sod-type (piecewise-constant, non-uniform) initial state through
! the full 3D reconstruction + flux pipeline (MUSCL_reconstruct_3d +
! MSW1_flux3d) on a one-cell-thick-in-k extrusion of a 2D ramp_grid, and
! confirms:
!   (a) w (and rho*w) stay EXACTLY zero everywhere -- reconstructed states
!       and the resulting flux's rho*w component -- since the initial and
!       boundary states never inject a w-component and the eigensystem's
!       w-row is linear in w and nz.
!   (b) the i,j-direction fluxes computed by the 3D pipeline match the
!       existing 2D MSW1_MUSCL (Flux2D.f90, Phase 1/2 baseline) pipeline
!       to machine precision, component-by-component (with the energy
!       slot remapped: 2D index 4 -> 3D index 5).
!======================================================================
program check_flux3d
    use grid_io
    use flux_inviscid
    use flux_inviscid_3d
    use recon_muscl3d
    use grad_lsq
    use grad_lsq3d
    implicit none

    ! --- 2D baseline pipeline ---
    type(GridType)     :: grid2d
    type(grid_t)        :: ugrid2d
    type(face_t)         :: face2d
    type(cell_conn_t)    :: cconn2d
    type(face_conn_t)    :: fconn2d
    type(grad_work_t)    :: lsq2d
    integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)
    real(8), allocatable :: BigU2d(:,:), BigU_ghost2d(:,:), flux2d(:,:)
    real(8), allocatable :: Ap2d(:,:,:), Am2d(:,:,:)

    ! --- 3D one-cell-thick extrusion ---
    type(Grid3DType)    :: grid3d
    type(grid_t)         :: ugrid3d
    type(face_t)          :: face3d
    type(cell_conn_t)     :: cconn3d
    type(face_conn_t)     :: fconn3d
    type(grad_work3d_t)   :: lsq3d
    integer, allocatable :: ftype_i3(:,:,:), ftype_j3(:,:,:), ftype_k3(:,:,:)
    integer, allocatable :: zn_i3(:,:,:), zn_j3(:,:,:), zn_k3(:,:,:)
    real(8), allocatable :: BigU3d(:,:), BigU_ghost3d(:,:), UL3d(:,:), UR3d(:,:), flux3d(:,:)
    real(8), allocatable :: Ap3d(:,:,:), Am3d(:,:,:)

    integer :: Nx, Ny, i, nfail
    real(8), parameter :: gamma = 1.4d0
    real(8), parameter :: M_unused = 0.0d0, r0_unused = 1.0d0, P0_unused = 1.0d0, T0_unused = 1.0d0
    ! Sod-type initial state (piecewise constant in x)
    real(8), parameter :: rhoL = 1.0d0, uL = 0.0d0, PL = 1.0d0
    real(8), parameter :: rhoR = 0.125d0, uR = 0.0d0, PR = 0.1d0
    real(8), parameter :: xsplit = 1.5d0
    integer, parameter :: limiter_type = 2, muscl_order = 2   ! van Leer, 2nd order
    real(8) :: r_, u_, p_, x_

    nfail = 0
    Nx = 6;  Ny = 4

    !==================================================================
    ! 2D baseline: ramp_grid -> MSW1_MUSCL (existing Phase 1/2 pipeline)
    !==================================================================
    call ramp_grid(grid2d, Nx, Ny, 3.0d0, 2.0d0, 20.0d0, ftype_i, ftype_j, zn_i, zn_j)
    call unwrapgrid(grid2d, ugrid2d)
    call faceinfo(grid2d, ugrid2d, face2d, zn_i, zn_j, ftype_i, ftype_j)
    call gridconn(grid2d, ugrid2d, face2d, cconn2d)
    call faceconncart(grid2d, ugrid2d, face2d, fconn2d)
    call cell2cell(ugrid2d, face2d, cconn2d, fconn2d)
    call lsq_grad_setup(ugrid2d, face2d, fconn2d, lsq2d)

    allocate(BigU2d(ne, ugrid2d%nel), BigU_ghost2d(ne, ugrid2d%nff))
    allocate(flux2d(ne, ugrid2d%nff), Ap2d(ne,ne,ugrid2d%nff), Am2d(ne,ne,ugrid2d%nff))

    do i = 1, ugrid2d%nel
        x_ = ugrid2d%xce(1,i)
        if (x_ < xsplit) then
            r_ = rhoL;  u_ = uL;  p_ = PL
        else
            r_ = rhoR;  u_ = uR;  p_ = PR
        end if
        BigU2d(1,i) = r_
        BigU2d(2,i) = r_*u_
        BigU2d(3,i) = 0.0d0
        BigU2d(4,i) = p_/(gamma-1.0d0) + 0.5d0*r_*u_*u_
    end do

    call set_bc_ghost(ugrid2d, face2d, fconn2d, BigU2d, gamma, BigU_ghost2d, &
                       M_unused, r0_unused, P0_unused, T0_unused)
    call MSW1_MUSCL(BigU2d, gamma, ugrid2d, face2d, fconn2d, lsq2d, flux2d, &
                     M_unused, BigU_ghost2d, Ap2d, Am2d, limiter_type, muscl_order)

    print '(A)', '===== check_flux3d: 2D MSW1_MUSCL baseline computed ====='
    print '(A,I0,A,I0)', '  2D: nel=', ugrid2d%nel, '  nff=', ugrid2d%nff

    !==================================================================
    ! 3D: one-cell-thick extrusion of the same grid -> 3D pipeline
    !==================================================================
    call extrude_3d(grid2d, 1, 1.0d0, ftype_i, ftype_j, zn_i, zn_j, &
                     grid3d, ftype_i3, ftype_j3, ftype_k3, zn_i3, zn_j3, zn_k3)
    call unwrapgrid3d(grid3d, ugrid3d)
    call faceinfo3d(grid3d, ugrid3d, face3d, zn_i3, zn_j3, zn_k3, ftype_i3, ftype_j3, ftype_k3)
    call gridconn3d(grid3d, ugrid3d, face3d, cconn3d)
    call faceconncart3d(grid3d, ugrid3d, face3d, fconn3d)
    call cell2cell3d(ugrid3d, face3d, cconn3d, fconn3d)
    call lsq_grad_setup3d(ugrid3d, face3d, fconn3d, lsq3d)

    allocate(BigU3d(ne3d, ugrid3d%nel), BigU_ghost3d(ne3d, ugrid3d%nff))
    allocate(UL3d(ne3d, ugrid3d%nff), UR3d(ne3d, ugrid3d%nff))
    allocate(flux3d(ne3d, ugrid3d%nff), Ap3d(ne3d,ne3d,ugrid3d%nff), Am3d(ne3d,ne3d,ugrid3d%nff))

    do i = 1, ugrid3d%nel
        x_ = ugrid3d%xce(1,i)
        if (x_ < xsplit) then
            r_ = rhoL;  u_ = uL;  p_ = PL
        else
            r_ = rhoR;  u_ = uR;  p_ = PR
        end if
        BigU3d(1,i) = r_
        BigU3d(2,i) = r_*u_
        BigU3d(3,i) = 0.0d0
        BigU3d(4,i) = 0.0d0                                          ! rho*w
        BigU3d(5,i) = p_/(gamma-1.0d0) + 0.5d0*r_*u_*u_
    end do

    call set_bc_ghost3d(ugrid3d, face3d, fconn3d, BigU3d, gamma, BigU_ghost3d, &
                         M_unused, r0_unused, P0_unused, T0_unused)
    call MUSCL_reconstruct_3d(BigU3d, BigU_ghost3d, ugrid3d, face3d, fconn3d, lsq3d, UL3d, UR3d, &
                               limiter_type, muscl_order)
    call MSW1_flux3d(UL3d, UR3d, gamma, ugrid3d, face3d, flux3d, Ap3d, Am3d)

    print '(A)', '===== check_flux3d: 3D reconstruction + flux computed ====='
    print '(A,I0,A,I0)', '  3D: nel=', ugrid3d%nel, '  nff=', ugrid3d%nff

    !==================================================================
    ! Check (a): w stays exactly zero -- reconstructed states on all
    ! i,j-faces, and the rho*w flux component on all i,j-faces (k-faces
    ! carry a genuine nonzero p*nz pressure load and are excluded).
    !==================================================================
    call check_w_zero(ugrid3d, face3d, UL3d, UR3d, flux3d, nfail)

    !==================================================================
    ! Check (b): i,j-direction 3D fluxes match the 2D baseline.
    !==================================================================
    call check_flux_match(ugrid2d, face2d, flux2d, ugrid3d, face3d, flux3d, nfail)

    print '(A)', ''
    if (nfail == 0) then
        print '(A)', 'check_flux3d: PASS'
    else
        print '(A,I0,A)', 'check_flux3d: FAIL (', nfail, ' mismatches)'
        stop 1
    end if

contains

    subroutine check_w_zero(ugrid3d, face3d, UL3d, UR3d, flux3d, nfail)
        type(grid_t), intent(in) :: ugrid3d
        type(face_t), intent(in)  :: face3d
        real(8), intent(in)       :: UL3d(ne3d,ugrid3d%nff), UR3d(ne3d,ugrid3d%nff), flux3d(ne3d,ugrid3d%nff)
        integer, intent(inout)    :: nfail
        integer :: i, nff, n_ij
        real(8) :: maxUL4, maxUR4, maxflux4

        nff = ugrid3d%nff
        maxUL4 = 0.0d0;  maxUR4 = 0.0d0;  maxflux4 = 0.0d0
        n_ij = 0

        do i = 1, nff
            if (face3d%idir(i) == 3) cycle   ! k-faces: skip, nz/=0 there
            n_ij = n_ij + 1
            maxUL4 = max(maxUL4, abs(UL3d(4,i)))
            maxUR4 = max(maxUR4, abs(UR3d(4,i)))
            maxflux4 = max(maxflux4, abs(flux3d(4,i)))
        end do

        print '(A)', ''
        print '(A)', '===== check (a): w stays exactly zero on i,j-faces ====='
        print '(A,I0)', '  i,j-faces checked: ', n_ij
        print '(A,ES12.4)', '  max |UL(rho*w)|  = ', maxUL4
        print '(A,ES12.4)', '  max |UR(rho*w)|  = ', maxUR4
        print '(A,ES12.4)', '  max |flux(rho*w)| = ', maxflux4

        if (maxUL4 /= 0.0d0 .or. maxUR4 /= 0.0d0 .or. maxflux4 /= 0.0d0) then
            print '(A)', '  BAD  expected exact zero (no roundoff possible: all inputs are literal 0)'
            nfail = nfail + 1
        else
            print '(A)', '  ok   exact zero, as expected'
        end if
    end subroutine check_w_zero

    subroutine check_flux_match(ugrid2d, face2d, flux2d, ugrid3d, face3d, flux3d, nfail)
        type(grid_t), intent(in) :: ugrid2d, ugrid3d
        type(face_t), intent(in)  :: face2d, face3d
        real(8), intent(in)       :: flux2d(ne,ugrid2d%nff), flux3d(ne3d,ugrid3d%nff)
        integer, intent(inout)    :: nfail
        integer :: f2, f3, nmatch
        logical :: found
        real(8), parameter :: tol = 1.0d-11
        real(8) :: err(4)

        print '(A)', ''
        print '(A)', '===== check (b): 3D i,j-face fluxes match 2D MSW1_MUSCL baseline ====='

        nmatch = 0
        do f2 = 1, ugrid2d%nff
            found = .false.
            do f3 = 1, ugrid3d%nff
                if (face3d%idir(f3) == 3) cycle
                if (abs(face3d%xcf(1,f3) - face2d%xcf(1,f2)) < 1.0d-9 .and. &
                    abs(face3d%xcf(2,f3) - face2d%xcf(2,f2)) < 1.0d-9 .and. &
                    abs(face3d%xcf(3,f3) - 0.5d0) < 1.0d-9) then
                    found = .true.
                    err(1) = abs(flux3d(1,f3) - flux2d(1,f2))
                    err(2) = abs(flux3d(2,f3) - flux2d(2,f2))
                    err(3) = abs(flux3d(3,f3) - flux2d(3,f2))
                    err(4) = abs(flux3d(5,f3) - flux2d(4,f2))   ! energy: 2D idx4 <-> 3D idx5
                    if (any(err > tol)) then
                        print '(A,2I6)', '  BAD  flux mismatch, f2,f3=', f2, f3
                        print '(A,4ES16.8)', '        3D (rho,rhou,rhov,E): ', &
                            flux3d(1,f3), flux3d(2,f3), flux3d(3,f3), flux3d(5,f3)
                        print '(A,4ES16.8)', '        2D (rho,rhou,rhov,E): ', &
                            flux2d(1,f2), flux2d(2,f2), flux2d(3,f2), flux2d(4,f2)
                        nfail = nfail + 1
                    else
                        nmatch = nmatch + 1
                    end if
                    exit
                end if
            end do
            if (.not. found) then
                print '(A,I6,A,2F10.5)', '  BAD  2D face ', f2, ' has no 3D k=1 i/j-face match at centroid ', &
                    face2d%xcf(1,f2), face2d%xcf(2,f2)
                nfail = nfail + 1
            end if
        end do

        print '(A,I0,A,I0)', '  fluxes matched: ', nmatch, ' / ', ugrid2d%nff
        if (nmatch /= ugrid2d%nff) nfail = nfail + 1
    end subroutine check_flux_match

end program check_flux3d
