program FVM_Project
    use makegrid
    use input_params
    use initial_cond
    use TwoD_SS
    use timestep
    use postpar
    use gradient_lsq
    use visc_fluxes
    implicit none

    ! Grid / Setup Parameters
    type(GridType)       :: grid
    type(UGridType)      :: ugrid
    type(FaceType)       :: face
    type(CellConn)       :: cconn
    type(FaceConn)       :: fconn
    type(LSQGradType)    :: lsq
    integer              :: nc

    ! All run parameters come from the namelist file named on the
    ! command line (defaults reproduce the ramp case).
    type(GridParams)     :: gp
    type(SolverParams)   :: sp
    type(FlowParams)     :: fp

    character(len=100)   :: gridfile

    ! Simulation state
    real(8)              :: CFL, time, dt, res_min
    logical              :: unsteady, laststep

    ! Solution variable
    real(8), allocatable :: U(:,:), F(:,:), res(:,:), U_old(:,:), V(:,:), Ug(:,:)
    real(8), allocatable :: U1(:,:), U2(:,:)      ! SSP-RK3 stage arrays
    real(8), allocatable :: Fv(:,:)               ! viscous face fluxes
    real(8), allocatable :: r(:), uvel(:), vvel(:), velmag(:)
    real(8), allocatable :: E(:), P(:), c(:), ho(:)
    real(8), allocatable :: rho_residual(:), rho_residual_L2(:)
    real(8), allocatable :: Ap(:,:,:), Am(:,:,:)
    real(8), allocatable :: deltaU(:,:)
    real(8), allocatable :: E_mat(:,:,:)

    ! Loop / rotation helpers
    integer              :: i, j
    real(8)              :: th, ct, st, xr, yr
    integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)

    ! Kinetic-energy monitor (Taylor-Green validation)
    integer              :: ke_unit

    call read_input(gp, sp, fp)

    ! Viscous implicit runs (ivisc > 0, tflag = 2) include the thin-layer
    ! viscous Jacobians on the LHS (chapter Eq. 53), added to Ap/Am by
    ! add_visc_jacobians below.

    time     = 0.0d0
    CFL      = sp%CFL
    unsteady = (sp%t_end > 0.0d0)
    laststep = .false.
    res_min  = -1.0d0

    if (gp%gridflag == 1) then
        print *, 'calling square grid'
        gridfile = 'square_grid.dat'
        call square_grid(grid, gp%Nx, gp%Ny, gp%Lx, gp%Ly, ftype_i, ftype_j, zn_i, zn_j)
        open(10, file='square_grid.dat', status='replace', action='write')
        open(11, file='square_gridcc.dat', status='replace', action='write')
    elseif (gp%gridflag == 2) then
        gridfile = 'ramp_grid.dat'
        call ramp_grid(grid, gp%Nx, gp%Ny, gp%Lx, gp%Ly, gp%rampangle, ftype_i, ftype_j, zn_i, zn_j)
        open(10, file='ramp_grid.dat', status='replace', action='write')
        open(11, file='ramp_gridcc.dat', status='replace', action='write')
    elseif (gp%gridflag == 3) then
        gridfile = 'cyl_grid.dat'
        call cylinder_grid(grid, gp%Nx, gp%Ny, gp%Rcyl, gp%Rox, gp%Roy, gp%theta_cyl, &
                           gp%stretchFactor, ftype_i, ftype_j, zn_i, zn_j)
        open(10, file='cyl_grid.dat', status='replace', action='write')
        open(11, file='cyl_gridcc.dat', status='replace', action='write')
    elseif (gp%gridflag == 4) then
        gridfile = 'plate_grid.dat'
        call flat_plate_grid(grid, gp%Nx, gp%Ny, gp%Lx, gp%Ly, gp%dy1, ftype_i, ftype_j, zn_i, zn_j)
        open(10, file='plate_grid.dat', status='replace', action='write')
        open(11, file='plate_gridcc.dat', status='replace', action='write')
    end if

    ! Rigid rotation of the whole grid about the origin (rotation
    ! invariance check for the Sod problem). Volumes are unchanged;
    ! all face geometry is computed downstream from the rotated nodes.
    if (gp%rot_angle /= 0.0d0) then
        th = gp%rot_angle * atan(1.0d0) / 45.0d0
        ct = cos(th)
        st = sin(th)
        do j = 1, grid%Ny+1
            do i = 1, grid%Nx+1
                xr = grid%x(i,j)*ct - grid%y(i,j)*st
                yr = grid%x(i,j)*st + grid%y(i,j)*ct
                grid%x(i,j) = xr
                grid%y(i,j) = yr
            end do
        end do
        do j = 1, grid%Ny
            do i = 1, grid%Nx
                xr = grid%xc(i,j)*ct - grid%yc(i,j)*st
                yr = grid%xc(i,j)*st + grid%yc(i,j)*ct
                grid%xc(i,j) = xr
                grid%yc(i,j) = yr
            end do
        end do
        print *, 'Grid rotated by ', gp%rot_angle, ' degrees about the origin'
    end if

    do j = 1, grid%Ny+1
        do i = 1, grid%Nx+1
            write(10, *) grid%x(i,j), grid%y(i,j)
        end do
        write(10,*)
    end do
    close(10)

    do j = 1, grid%Ny
        do i = 1, grid%Nx
            write(11, *) grid%xc(i,j), grid%yc(i,j), grid%vol(i,j)
        end do
        write(11,*)
    end do
    close(11)

    call unwrapgrid(grid, ugrid)
    call faceinfo(grid, ugrid, face, zn_i, zn_j, ftype_i, ftype_j)

    print *, 'grid unwrapped'
    call gridconn(grid, ugrid, face, cconn)
    call faceconncart(grid, ugrid, face, fconn)
    call cell2cell(ugrid, face, cconn, fconn)
    call lsq_grad_setup(ugrid, face, fconn, lsq)

    ! After ugrid is filled in
    allocate(U(neq, ugrid%nc))
    allocate(res(neq, ugrid%nc), U_old(neq, ugrid%nc), V(neq, ugrid%nc))
    allocate(F(neq, ugrid%nf), Ap(neq,neq,ugrid%nf), Am(neq,neq,ugrid%nf))
    allocate(Fv(neq, ugrid%nf))
    allocate(U1(neq, ugrid%nc), U2(neq, ugrid%nc))
    allocate(r(ugrid%nc), uvel(ugrid%nc), vvel(ugrid%nc), velmag(ugrid%nc))
    allocate(E(ugrid%nc), P(ugrid%nc), c(ugrid%nc), ho(ugrid%nc))
    allocate(Ug(neq, ugrid%nf))
    allocate(rho_residual(ugrid%nc), rho_residual_L2(sp%nstop))
    allocate(deltaU(neq, ugrid%nc))
    allocate(E_mat(neq,neq,ugrid%nf))

    res(:,:) = 0.0d0
    F(:,:) = 0.0d0
    Fv(:,:) = 0.0d0
    E_mat(:,:,:) = 0.0d0            ! implicit_BC only fills boundary faces

    ! Now, initialize before starting loop
    if (sp%probflag .eq. 0) then
        call initialize_Sod(ugrid, U, fp%gamma, fp%rhoL, fp%uL, fp%PL, &
                            fp%rhoR, fp%uR, fp%PR, fp%xsplit, gp%rot_angle)
    elseif (sp%probflag .eq. 1) then
        call initialize_Ramp(ugrid, U, fp%r0, fp%P0, fp%gamma, fp%M)
    elseif (sp%probflag .eq. 2) then
        call initialize_cyl(ugrid, U, fp%r0, fp%P0, fp%gamma, fp%M)
    elseif (sp%probflag .eq. 3) then
        call initialize_Ramp(ugrid, U, fp%r0, fp%P0, fp%gamma, fp%M)   ! uniform freestream
    elseif (sp%probflag .eq. 4) then
        call initialize_TG(ugrid, U, fp%gamma, fp%r0, fp%P0, fp%M, gp%Lx)
    end if

    ! Taylor-Green: track total kinetic energy every step (viscous
    ! validation: KE(t)/KE(0) = exp(-4 nu k^2 t) for the full NS terms)
    if (sp%probflag == 4) then
        open(newunit=ke_unit, file='tg_ke.dat', status='replace', action='write')
        write(ke_unit, '(A)') '# time    KE = sum 0.5*rho*|u|^2*vol'
        write(ke_unit, '(2ES20.12)') time, total_ke(U)
    end if

    ! Initialize animation files: ASCII .dat (python-friendly) and
    ! binary .plt (Tecplot), same zones in both.
    call tecplot_init('solution_animation.dat')
    call tecbin_init('solution_animation.plt')

    ! Convert conserved to primitive for initial zone
    call cons2prim(U, fp%gamma, ugrid, face, r, uvel, vvel, velmag, E, P, c, ho)
    V(1,:) = r
    V(2,:) = uvel
    V(3,:) = vvel
    V(4,:) = P

    ! Write initial condition to its own file (primitives, matching the
    ! Density/U/V/P header) and as the first animation zone
    call write_tecplot(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), V, gp%Nx, gp%Ny, 'U_init_tec.dat')
    call tecplot_write_zone(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), V, gp%Nx, gp%Ny, time, 0)
    call tecbin_add_zone(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), V, gp%Nx, gp%Ny, time, 0)

    print *, 'Number of cells = ', ugrid%nc
    print *, 'Number of faces = ', ugrid%nf

    nc = ugrid%nc
    print *, "Minimum cell volume is ", minval(ugrid%vol(:))

    print *, "---Beginning Iterations"
    print *, " Iter           Time              dt             CFL          Residual"
    print *, "-------     ------------     ------------     --------     ------------"

    call implicit_BC(ugrid, face, fconn, cconn, E_mat)

    do i = 1, sp%nstop
        U_old(:,:) = U(:,:)
        rho_residual(:) = 0.0d0
        ! CFL ramp only for implicit (tflag==2). These are TRUE CFLs, so
        ! explicit must stay near ~0.8; only implicit benefits from ramping.
        ! Geometric ramp from sp%CFL up to sp%CFL_max (Wright et al.: start
        ! near CFL~1, increase rapidly to the maximum stable value).
        ! Optional residual-conditioned bound (SER): while a shock is
        ! still moving through the grid the residual stays high and the
        ! linearization is poor, so hold the CFL down; release it as the
        ! residual drops. The bound uses the LOWEST residual seen so far
        ! (a ratchet), not the instantaneous one: feeding the residual
        ! straight back into the CFL couples the two and can lock the
        ! solver into a period-2 limit cycle at the shock.
        if (sp%tflag == 2) then
            CFL = min(sp%CFL_max, sp%CFL * sp%CFL_growth**(i-1))
            if (sp%CFL_ser > 0.0d0 .and. i > 1 .and. res_min > 0.0d0) then
                CFL = min(CFL, max(sp%CFL, sp%CFL_ser * sp%CFL * &
                          rho_residual_L2(1) / res_min))
            end if
        end if

        call compute_timestep(CFL, fp%gamma, U, dt, ugrid, face, fconn, &
                              sp%ivisc, fp%visc_law, fp%mu0, fp%Prandtl)

        ! Time-accurate runs land exactly on t_end
        if (unsteady .and. (time + dt >= sp%t_end)) then
            dt = sp%t_end - time
            laststep = .true.
        end if

        call makeghosts(ugrid, face, fconn, U, fp%gamma, Ug, fp%M, fp%r0, fp%P0, fp%T0)

        if (sp%iuem .eq. 0) then
            ! Standard MSW1
            call MSW1(U, fp%gamma, ugrid, face, fconn, F, fp%M, Ug, Ap, Am, sp%eps0)
        elseif (sp%iuem .eq. 1) then
            ! MSW1 with MUSCL reconstruction (WLSQ-gradient slopes)
            call MSW1_MUSCL(U, fp%gamma, ugrid, face, fconn, lsq, F, fp%M, Ug, Ap, Am, &
                          sp%lim, sp%iflux, sp%eps0)
        end if
        call add_viscous(U)

        ! Viscous LHS Jacobians (chapter Eq. 53): fold the compact
        ! (thin-layer) viscous linearization into the split Jacobians
        ! before the implicit solve consumes them.
        if (sp%tflag == 2 .and. sp%ivisc /= 0) then
            call add_visc_jacobians(ugrid, face, fconn, U, Ug, fp%gamma, &
                                    fp%visc_law, fp%mu0, fp%Prandtl, Ap, Am)
        end if

        !Returns Flux * Face Area. Need to multiply by dt/Vol
        call update_solution(U, F, ugrid, face, fconn, res)

        do j = 1, nc
            rho_residual(j) = rho_residual(j) + res(1,j)**2 / ugrid%vol(j)
        end do

        rho_residual_L2(i) = sqrt(sum(rho_residual))
        if (i == 1) then
            res_min = rho_residual_L2(1)
        else
            res_min = min(res_min, rho_residual_L2(i))
        end if

        if (sp%tflag == 1) then
            ! Forward Euler
            do j = 1, nc
                U(:,j) = U(:,j) + dt / ugrid%vol(j) * res(:,j)
            end do

        elseif (sp%tflag == 2) then
            ! Implicit: DP-LUR point relaxation or DPLR line relaxation
            if (sp%imeth == 1) then
                call dplur_point(ugrid, face, fconn, Ap, Am, E_mat, dt, sp%kmax_imp, res, deltaU)
            else
                call dplr_lines(ugrid, face, fconn, cconn, Ap, Am, E_mat, dt, sp%kmax_imp, res, deltaU)
            end if
            U(:,:) = U(:,:) + deltaU(:,:)

        elseif (sp%tflag == 3) then
            ! SSP-RK3 (Shu-Osher 1988)
            ! res already holds L(U^n) from the stage-1 flux evaluation above.

            ! Stage 1: U1 = U^n + dt * L(U^n)
            do j = 1, nc
                U1(:,j) = U(:,j) + dt / ugrid%vol(j) * res(:,j)
            end do

            ! Stage 2: L(U1)
            call makeghosts(ugrid, face, fconn, U1, fp%gamma, Ug, fp%M, fp%r0, fp%P0, fp%T0)
            if (sp%iuem .eq. 0) then
                call MSW1(U1, fp%gamma, ugrid, face, fconn, F, fp%M, Ug, Ap, Am, sp%eps0)
            elseif (sp%iuem .eq. 1) then
                call MSW1_MUSCL(U1, fp%gamma, ugrid, face, fconn, lsq, F, fp%M, Ug, Ap, Am, sp%lim, sp%iflux, sp%eps0)
            end if
            call add_viscous(U1)
            call update_solution(U1, F, ugrid, face, fconn, res)
            do j = 1, nc
                U2(:,j) = 0.75d0*U(:,j) + 0.25d0*U1(:,j) + 0.25d0*dt/ugrid%vol(j)*res(:,j)
            end do

            ! Stage 3: L(U2) -> U^n+1
            call makeghosts(ugrid, face, fconn, U2, fp%gamma, Ug, fp%M, fp%r0, fp%P0, fp%T0)
            if (sp%iuem .eq. 0) then
                call MSW1(U2, fp%gamma, ugrid, face, fconn, F, fp%M, Ug, Ap, Am, sp%eps0)
            elseif (sp%iuem .eq. 1) then
                call MSW1_MUSCL(U2, fp%gamma, ugrid, face, fconn, lsq, F, fp%M, Ug, Ap, Am, sp%lim, sp%iflux, sp%eps0)
            end if
            call add_viscous(U2)
            call update_solution(U2, F, ugrid, face, fconn, res)
            do j = 1, nc
                U(:,j) = (1.0d0/3.0d0)*U(:,j) + (2.0d0/3.0d0)*U2(:,j) &
                        + (2.0d0/3.0d0)*dt/ugrid%vol(j)*res(:,j)
            end do

        end if

        time = time + dt

        if (sp%probflag == 4) write(ke_unit, '(2ES20.12)') time, total_ke(U)

        print '(I8,4E17.8)', i, time, dt, CFL, rho_residual_L2(i)

        ! Write output every nplot iterations
        if (mod(i, sp%nplot) == 0 .or. i == sp%nstop .or. laststep) then
            call cons2prim(U, fp%gamma, ugrid, face, r, uvel, vvel, velmag, E, P, c, ho)
            V(1,:) = r
            V(2,:) = uvel
            V(3,:) = vvel
            V(4,:) = P

            call tecplot_write_zone(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), V, gp%Nx, gp%Ny, time, i)
            call tecbin_add_zone(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), V, gp%Nx, gp%Ny, time, i)
            print *, '  --> Output written at iteration ', i
        end if

        if (unsteady) then
            if (laststep) then
                print *, 'Reached t_end =', sp%t_end, ' after ', i, ' steps.'
                exit
            end if
        else
            if (rho_residual_L2(i) < ((1.0d-6)*rho_residual_L2(1))) then
                print *, 'Converged after ', i, ' iterations.'
                exit
            end if
        end if

    end do

    ! Close animation files (the binary .plt is assembled here)
    call tecplot_close()
    call tecbin_close()
    if (sp%probflag == 4) close(ke_unit)

    ! Final solution (recomputed from the final U, whatever exit path)
    call cons2prim(U, fp%gamma, ugrid, face, r, uvel, vvel, velmag, E, P, c, ho)
    V(1,:) = r
    V(2,:) = uvel
    V(3,:) = vvel
    V(4,:) = P
    call write_tecplot(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), V, gp%Nx, gp%Ny, 'U_final.dat')
    call write_tecplot_bin(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), V, gp%Nx, gp%Ny, time, 'U_final.plt')

    ! Sod runs: compare against the exact Riemann solution (in the
    ! rotated tube frame, so rotated and unrotated runs are directly
    ! comparable).
    if (sp%probflag == 0 .and. unsteady) then
        call compare_sod(ugrid, V, time, gp%rot_angle, fp%xsplit, fp%gamma, &
                         fp%rhoL, fp%uL, fp%PL, fp%rhoR, fp%uR, fp%PR, 'sod_profile.dat')
    end if

    print *, 'Simulation complete!'
    print *, 'Animation files: solution_animation.plt (binary), solution_animation.dat (ASCII)'
    print *, 'Final solution:  U_final.plt (binary), U_final.dat (ASCII)'

contains

    ! Viscous face fluxes for the state Ucur (ghosts Ug must already be
    ! current for Ucur). Same face orientation as the inviscid flux, so
    ! the NS residual is just F <- F - Fv; update_solution needs no
    ! changes and no zone/BC cases.
    subroutine add_viscous(Ucur)
        real(8), intent(in) :: Ucur(neq, ugrid%nc)
        if (sp%ivisc == 0) return
        call viscFlux(ugrid, face, fconn, lsq, Ucur, Ug, fp%gamma, &
                      fp%visc_law, fp%mu0, fp%Prandtl, sp%ivisc, Fv)
        F(:,:) = F(:,:) - Fv(:,:)
    end subroutine add_viscous

    ! Total kinetic energy, sum over cells of 0.5*rho*|u|^2*vol
    function total_ke(Ucur) result(ke)
        real(8), intent(in) :: Ucur(neq, ugrid%nc)
        real(8) :: ke
        ke = sum(0.5d0 * (Ucur(2,:)**2 + Ucur(3,:)**2) / Ucur(1,:) * ugrid%vol(:))
    end function total_ke

end program FVM_Project
