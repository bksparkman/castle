!======================================================================
! check_residual3d: load a saved 3D plate solution (write_soln3d format)
! and evaluate ONE steady-state residual with exactly the main3d.f90 RHS
! (set_bc_ghost3d -> MUSCL_reconstruct_3d -> MSW1_flux3d -> viscFlux3d
! -> update_solution), reporting per-EQUATION norms.
!
! Motivation: main3d.f90's printed rho_residual_L2 is built only from
! duex(1,:) (continuity), so a run can look "converged" while momentum
! and energy -- the equations that set the wall shear -- are not. This
! check answers, for a given saved field:
!   (a) how far each equation is from ITS OWN iteration-1 (freestream
!       IC) residual level, and
!   (b) what skin friction the solver's own wall viscous flux implies,
!       vs. the Blasius/post-processed values.
!
! Usage:  check_residual3d.exe <case.nml> <U_final3d.dat>
!======================================================================
program check_residual3d
    use grid_io
    use input_params
    use flux_inviscid_3d
    use grad_lsq3d
    use recon_muscl3d
    use flux_viscous_3d
    use timestep
    implicit none

    type(GridType)       :: grid2d
    type(Grid3DType)     :: grid3d
    type(grid_t)         :: ugrid
    type(face_t)         :: face
    type(cell_conn_t)    :: cconn
    type(face_conn_t)    :: fconn
    type(grad_work3d_t)  :: lsq3d

    integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)
    integer, allocatable :: ftype_i3(:,:,:), ftype_j3(:,:,:), ftype_k3(:,:,:)
    integer, allocatable :: zn_i3(:,:,:), zn_j3(:,:,:), zn_k3(:,:,:)

    type(GridParams)   :: gp
    type(SolverParams) :: sp
    type(FlowParams)   :: fp

    real(8), allocatable :: BigU(:,:), BigU_ghost(:,:), UL(:,:), UR(:,:)
    real(8), allocatable :: flux(:,:), flux_v(:,:), duex(:,:)
    real(8), allocatable :: Ap(:,:,:), Am(:,:,:)
    real(8), allocatable :: res_state(:), res_ic(:), rmax(:)
    integer, allocatable :: cmax(:)

    character(len=256) :: solnfile, line
    real(8) :: xr(3), Vrow(5), Wp(ne3d)
    real(8) :: a0, u0, T_inf, mu_inf, qinf, xw, tauw, cfw, cfb, rex, rat
    real(8) :: cf_sum, cfb_sum
    integer :: i, k, iu, ios, nel, ncf
    real(8), parameter :: mu_ref = 1.458d-6, S_suth = 110.4d0

    call read_input(gp, sp, fp)
    call get_command_argument(2, solnfile)
    if (len_trim(solnfile) == 0) solnfile = 'U_final3d.dat'

    if (gp%gridflag /= 4) then
        print *, 'check_residual3d: expects a flat-plate case (gridflag=4)'
        stop 1
    end if

    call flat_plate_grid(grid2d, gp%Nx, gp%Ny, gp%Lx, gp%Ly, gp%dy1, ftype_i, ftype_j, zn_i, zn_j)
    call extrude_3d(grid2d, gp%Nz, gp%Lz, ftype_i, ftype_j, zn_i, zn_j, &
                    grid3d, ftype_i3, ftype_j3, ftype_k3, zn_i3, zn_j3, zn_k3)
    call unwrapgrid3d(grid3d, ugrid)
    call faceinfo3d(grid3d, ugrid, face, zn_i3, zn_j3, zn_k3, ftype_i3, ftype_j3, ftype_k3)
    call gridconn3d(grid3d, ugrid, face, cconn)
    call faceconncart3d(grid3d, ugrid, face, fconn)
    call cell2cell3d(ugrid, face, cconn, fconn)
    call lsq_grad_setup3d(ugrid, face, fconn, lsq3d)

    nel = ugrid%nel
    allocate(BigU(ne3d,nel), BigU_ghost(ne3d,ugrid%nff))
    allocate(UL(ne3d,ugrid%nff), UR(ne3d,ugrid%nff))
    allocate(flux(ne3d,ugrid%nff), flux_v(ne3d,ugrid%nff), duex(ne3d,nel))
    allocate(Ap(ne3d,ne3d,ugrid%nff), Am(ne3d,ne3d,ugrid%nff))
    allocate(res_state(ne3d), res_ic(ne3d), rmax(ne3d), cmax(ne3d))

    !--- load the saved field, checking centroids line up -------------
    open(newunit=iu, file=trim(solnfile), status='old', action='read', iostat=ios)
    if (ios /= 0) then
        print *, 'check_residual3d: cannot open ', trim(solnfile)
        stop 1
    end if
    read(iu,'(A)') line
    read(iu,'(A)') line
    do i = 1, nel
        read(iu,*,iostat=ios) xr(1), xr(2), xr(3), Vrow(1), Vrow(2), Vrow(3), Vrow(4), Vrow(5)
        if (ios /= 0) then
            print *, 'check_residual3d: read failed at cell ', i
            stop 1
        end if
        if (maxval(abs(xr - ugrid%xce(:,i))) > 1.0d-6*max(1.0d0, maxval(abs(ugrid%xce(:,i))))) then
            print *, 'check_residual3d: centroid mismatch at cell ', i, ' -- wrong nml for this file?'
            print *, '   file: ', xr, '   grid: ', ugrid%xce(:,i)
            stop 1
        end if
        Wp(1) = Vrow(1); Wp(2) = Vrow(2); Wp(3) = Vrow(3); Wp(4) = Vrow(4); Wp(5) = Vrow(5)
        call prim2cons3d(Wp, BigU(:,i), fp%gamma)
    end do
    close(iu)
    print *, 'Loaded ', nel, ' cells from ', trim(solnfile)

    !--- residual of the loaded state ---------------------------------
    call rhs_eval(BigU, res_state, rmax, cmax)
    ! wall-shear report uses flux_v from THIS state (rhs_eval leaves it)
    T_inf  = fp%P0 / (fp%r0 * Rgas)
    mu_inf = mu_ref * T_inf * sqrt(T_inf) / (T_inf + S_suth)
    a0     = sqrt(fp%gamma * fp%P0 / fp%r0)
    u0     = fp%M * a0
    qinf   = 0.5d0 * fp%r0 * u0 * u0

    print *
    print *, '--- Solver wall shear (x-mom viscous flux at ftype-4 faces, k-averaged) ---'
    print '(A)', '     x         tau_w      Cf_solver   Cf_Blasius   ratio'
    cf_sum = 0.0d0;  cfb_sum = 0.0d0;  ncf = 0
    do i = 1, ugrid%nff
        if (face%ftype(i) /= 4) cycle
        xw = face%xcf(1,i)
        ! report only the mid k-layer to keep the table short
        if (abs(face%xcf(3,i) - 0.5d0*gp%Lz) > 0.51d0*gp%Lz/gp%Nz) cycle
        tauw = -flux_v(2,i) / face%ss(i)      ! n=(0,-1,0): flux_v(2)=-tau_xy*ss
        cfw  = tauw / qinf
        rex  = fp%r0 * u0 * xw / mu_inf
        cfb  = 0.664d0 / sqrt(rex)
        if (xw > 0.2d0 .and. xw < 0.45d0) then
            cf_sum  = cf_sum  + cfw
            cfb_sum = cfb_sum + cfb
            ncf = ncf + 1
        end if
        if (mod(nint(xw/ (gp%Lx/gp%Nx) - 0.5d0), max(1,gp%Nx/10)) == 0) &
            print '(F9.4, 4ES13.4)', xw, tauw, cfw, cfb, cfw/cfb
    end do
    if (ncf > 0) print '(A,F8.3)', ' mean Cf_solver/Cf_Blasius over x in (0.2,0.45): ', cf_sum/cfb_sum

    !--- residual at the uniform-freestream IC (= iteration-1 level) --
    do i = 1, nel
        BigU(1,i) = fp%r0
        BigU(2,i) = fp%r0 * u0
        BigU(3,i) = 0.0d0
        BigU(4,i) = 0.0d0
        BigU(5,i) = fp%P0/(fp%gamma-1.0d0) + 0.5d0*fp%r0*u0*u0
    end do
    call rhs_eval(BigU, res_ic, rmax, cmax)

    print *
    print *, '--- Per-equation steady residual  L2( duex/vol ) ---'
    print '(A)', '  eq        state          IC(iter-1)     state/IC'
    do k = 1, ne3d
        if (res_ic(k) > 0.0d0) then
            rat = res_state(k)/res_ic(k)
        else
            rat = -1.0d0
        end if
        print '(I4, 3ES15.5)', k, res_state(k), res_ic(k), rat
    end do
    print *
    print *, '(state/IC ~ 1e-6 on EVERY row = truly converged; O(0.01-1) rows'
    print *, ' mean that equation is still evolving and the field is NOT at'
    print *, ' the solver''s fixed point.)'

contains

    ! One main3d.f90-equivalent RHS evaluation; returns L2(duex/vol) per
    ! equation plus the max-residual cell. Leaves flux_v filled.
    subroutine rhs_eval(Ustate, resL2, resmax, cellmax)
        real(8), intent(in)  :: Ustate(ne3d, nel)
        real(8), intent(out) :: resL2(ne3d), resmax(ne3d)
        integer, intent(out) :: cellmax(ne3d)
        integer :: c, kk
        real(8) :: rv

        call set_bc_ghost3d(ugrid, face, fconn, Ustate, fp%gamma, BigU_ghost, fp%M, fp%r0, fp%P0, fp%T0)
        call MUSCL_reconstruct_3d(Ustate, BigU_ghost, ugrid, face, fconn, lsq3d, UL, UR, sp%lim, sp%iflux)
        call MSW1_flux3d(UL, UR, fp%gamma, ugrid, face, flux, Ap, Am, sp%eps0)
        if (sp%ivisc /= 0) then
            call viscFlux3d(ugrid, face, fconn, lsq3d, Ustate, BigU_ghost, fp%gamma, &
                            fp%visc_law, fp%mu0, fp%Prandtl, sp%ivisc, flux_v)
            flux(:,:) = flux(:,:) - flux_v(:,:)
        end if
        call update_solution(Ustate, flux, ugrid, face, fconn, duex)

        resL2(:)  = 0.0d0
        resmax(:) = 0.0d0
        cellmax(:) = 0
        do c = 1, nel
            do kk = 1, ne3d
                rv = duex(kk,c) / ugrid%vol(c)
                resL2(kk) = resL2(kk) + rv*rv
                if (abs(rv) > resmax(kk)) then
                    resmax(kk) = abs(rv)
                    cellmax(kk) = c
                end if
            end do
        end do
        resL2(:) = sqrt(resL2(:))
    end subroutine rhs_eval

end program check_residual3d
