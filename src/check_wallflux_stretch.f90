!======================================================================
! Ad-hoc diagnostic (Session 4 investigation): apply viscFlux3d to the
! ACTUAL stretched flat_plate_grid geometry (dy1=1e-5, matching the
! real plate case's extreme near-wall aspect ratio) with an EXACTLY
! LINEAR Couette profile u=shear*y, T=T0+dTdy*y, v=w=0. Any consistent
! gradient scheme should recover the exact wall shear tau_w = mu*shear
! regardless of stretching (check_viscflux3d.f90 already confirmed this
! on a UNIFORM grid -- this repeats it on the real stretched mesh to
! isolate whether the wall ghost/deferred-correction geometry itself
! breaks down at extreme aspect ratio, since that combination was never
! previously tested).
!======================================================================
program check_wallflux_stretch
    use grid_io
    use flux_inviscid_3d
    use grad_lsq3d
    use flux_viscous_3d
    implicit none

    type(GridType)     :: grid2d
    type(Grid3DType)   :: grid3d
    type(grid_t)        :: ugrid
    type(face_t)         :: face
    type(cell_conn_t)    :: cconn
    type(face_conn_t)    :: fconn
    type(grad_work3d_t)  :: lsq3d
    integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)
    integer, allocatable :: ftype_i3(:,:,:), ftype_j3(:,:,:), ftype_k3(:,:,:)
    integer, allocatable :: zn_i3(:,:,:), zn_j3(:,:,:), zn_k3(:,:,:)
    real(8), allocatable :: BigU(:,:), BigU_ghost(:,:), flux_v(:,:)

    integer :: Nx, Ny, Nz, i, f, CL
    real(8), parameter :: gamma = 1.4d0
    real(8), parameter :: rho0 = 0.005d0, shear = 1.0d7, T0 = 300.0d0, dTdy = 0.0d0
    real(8), parameter :: mu0 = 1.8d-5, Pr = 0.72d0
    integer, parameter :: visc_law = 0, imode = 2
    real(8) :: yc, Tloc, ploc, u_loc
    real(8) :: tau_exact, tau_num, max_relerr

    Nx = 100; Ny = 100; Nz = 3

    call flat_plate_grid(grid2d, Nx, Ny, 0.5d0, 0.15d0, 1.0d-5, ftype_i, ftype_j, zn_i, zn_j)
    call extrude_3d(grid2d, Nz, 0.1d0, ftype_i, ftype_j, zn_i, zn_j, &
                     grid3d, ftype_i3, ftype_j3, ftype_k3, zn_i3, zn_j3, zn_k3)
    call unwrapgrid3d(grid3d, ugrid)
    call faceinfo3d(grid3d, ugrid, face, zn_i3, zn_j3, zn_k3, ftype_i3, ftype_j3, ftype_k3)
    call gridconn3d(grid3d, ugrid, face, cconn)
    call faceconncart3d(grid3d, ugrid, face, fconn)
    call cell2cell3d(ugrid, face, cconn, fconn)
    call lsq_grad_setup3d(ugrid, face, fconn, lsq3d)

    allocate(BigU(ne3d, ugrid%nel), BigU_ghost(ne3d, ugrid%nff), flux_v(ne3d, ugrid%nff))

    ! Prescribe EXACT Couette state: u = shear*y (linear, v=w=0),
    ! T = T0 + dTdy*y (here dTdy=0, isothermal-gradient-free for
    ! simplicity -- only checking the momentum/shear component).
    do i = 1, ugrid%nel
        yc = ugrid%xce(2,i)
        Tloc = T0 + dTdy*yc
        ploc = rho0 * Rgas * Tloc
        u_loc = shear * yc
        BigU(1,i) = rho0
        BigU(2,i) = rho0*u_loc
        BigU(3,i) = 0.0d0
        BigU(4,i) = 0.0d0
        BigU(5,i) = ploc/(gamma-1.0d0) + 0.5d0*rho0*u_loc**2
    end do

    ! No-slip wall ghost for ftype=4, matching set_bc_ghost3d exactly
    ! (this test bypasses set_bc_ghost3d itself to isolate viscFlux3d's
    ! geometry/deferred-correction handling; ftype=4 no-slip is what
    ! flat_plate_grid's wall actually is).
    BigU_ghost(:,:) = 0.0d0
    do f = ugrid%nif+1, ugrid%nff
        CL = fconn%CL(f)
        if (face%ftype(f) == 4) then
            BigU_ghost(1,f) =  BigU(1,CL)
            BigU_ghost(2,f) = -BigU(2,CL)
            BigU_ghost(3,f) = -BigU(3,CL)
            BigU_ghost(4,f) = -BigU(4,CL)
            BigU_ghost(5,f) =  BigU(5,CL)
        else
            ! Outlet/inlet/symmetry: zero-gradient copy (not the focus
            ! of this test, just needs to be non-garbage).
            BigU_ghost(:,f) = BigU(:,CL)
        end if
    end do

    call viscFlux3d(ugrid, face, fconn, lsq3d, BigU, BigU_ghost, gamma, &
                    visc_law, mu0, Pr, imode, flux_v)

    tau_exact = mu0 * shear
    max_relerr = 0.0d0
    do f = 1, ugrid%nff
        if (face%ftype(f) /= 4) cycle
        ! Wall face: viscous flux row 2 (x-momentum) / face area = -tau_w
        ! (viscous flux opposes the flow's momentum at a stationary wall;
        ! sign convention matches flux_v's own CL->CR direction).
        tau_num = abs(flux_v(2,f)) / face%ss(f)
        max_relerr = max(max_relerr, abs(tau_num - tau_exact)/tau_exact)
    end do

    print '(A,ES14.6)', 'exact tau_w = mu0*shear = ', tau_exact
    print '(A,ES14.6)', 'max relative error over all wall faces = ', max_relerr
    if (max_relerr > 1.0d-6) then
        print *, 'BAD -- wall shear does not match exact linear-profile value'
    else
        print *, 'ok'
    end if

end program check_wallflux_stretch
