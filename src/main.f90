program FVM_Project
    use grid_io
    use input_params
    use initial_cond
    use flux_inviscid
    use timestep
    use timestep_lines
    use postpar
    use grad_lsq
    use flux_viscous
    implicit none

    ! Grid / Setup Parameters
    type(GridType)       :: grid
    type(grid_t)      :: ugrid
    type(face_t)       :: face
    type(cell_conn_t)       :: cconn
    type(face_conn_t)       :: fconn
    type(grad_work_t)    :: lsq
    integer              :: nel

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
    real(8), allocatable :: BigU(:,:), flux(:,:), duex(:,:), BigU_old(:,:), Vprim(:,:), BigU_ghost(:,:)
    real(8), allocatable :: BigU1(:,:), BigU2(:,:)      ! SSP-RK3 stage arrays
    real(8), allocatable :: flux_v(:,:)               ! viscous face fluxes
    real(8), allocatable :: r(:), u(:), v(:), velmag(:)
    real(8), allocatable :: E(:), p(:), c(:), ho(:)
    real(8), allocatable :: rho_residual(:), rho_residual_L2(:)
    real(8)              :: res_eq(ne), res_ref(ne), res_ratio
    real(8), allocatable :: Ap(:,:,:), Am(:,:,:)
    real(8), allocatable :: deltaU(:,:)
    real(8), allocatable :: E_mat(:,:,:)

    ! Loop / rotation helpers
    integer              :: i, j
    integer              :: iter   ! main solver loop counter (kept distinct from i=cell)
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
    res_ref(:) = 0.0d0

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
    allocate(BigU(ne, ugrid%nel))
    allocate(duex(ne, ugrid%nel), BigU_old(ne, ugrid%nel), Vprim(ne, ugrid%nel))
    allocate(flux(ne, ugrid%nff), Ap(ne,ne,ugrid%nff), Am(ne,ne,ugrid%nff))
    allocate(flux_v(ne, ugrid%nff))
    allocate(BigU1(ne, ugrid%nel), BigU2(ne, ugrid%nel))
    allocate(r(ugrid%nel), u(ugrid%nel), v(ugrid%nel), velmag(ugrid%nel))
    allocate(E(ugrid%nel), p(ugrid%nel), c(ugrid%nel), ho(ugrid%nel))
    allocate(BigU_ghost(ne, ugrid%nff))
    allocate(rho_residual(ugrid%nel), rho_residual_L2(sp%nstop))
    allocate(deltaU(ne, ugrid%nel))
    allocate(E_mat(ne,ne,ugrid%nff))

    duex(:,:) = 0.0d0
    flux(:,:) = 0.0d0
    flux_v(:,:) = 0.0d0
    E_mat(:,:,:) = 0.0d0            ! setup_implicit_bc only fills boundary faces

    ! Now, initialize before starting loop
    if (sp%probflag .eq. 0) then
        call initialize_Sod(ugrid, BigU, fp%gamma, fp%rhoL, fp%uL, fp%PL, &
                            fp%rhoR, fp%uR, fp%PR, fp%xsplit, gp%rot_angle)
    elseif (sp%probflag .eq. 1) then
        call initialize_Ramp(ugrid, BigU, fp%r0, fp%P0, fp%gamma, fp%M)
    elseif (sp%probflag .eq. 2) then
        call initialize_cyl(ugrid, BigU, fp%r0, fp%P0, fp%gamma, fp%M)
    elseif (sp%probflag .eq. 3) then
        call initialize_Ramp(ugrid, BigU, fp%r0, fp%P0, fp%gamma, fp%M)   ! uniform freestream
    elseif (sp%probflag .eq. 4) then
        call initialize_TG(ugrid, BigU, fp%gamma, fp%r0, fp%P0, fp%M, gp%Lx)
    end if

    ! Taylor-Green: track total kinetic energy every step (viscous
    ! validation: KE(t)/KE(0) = exp(-4 nu k^2 t) for the full NS terms)
    if (sp%probflag == 4) then
        open(newunit=ke_unit, file='tg_ke.dat', status='replace', action='write')
        write(ke_unit, '(A)') '# time    KE = sum 0.5*rho*|u|^2*vol'
        write(ke_unit, '(2ES20.12)') time, total_ke(BigU)
    end if

    ! Initialize animation files: ASCII .dat (python-friendly) and
    ! binary .plt (Tecplot), same zones in both.
    call tecplot_init('solution_animation.dat')
    call tecbin_init('solution_animation.plt')

    ! Convert conserved to primitive for initial zone
    call cons2prim(BigU, fp%gamma, ugrid, face, r, u, v, velmag, E, p, c, ho)
    Vprim(1,:) = r
    Vprim(2,:) = u
    Vprim(3,:) = v
    Vprim(4,:) = p

    ! Write initial condition to its own file (primitives, matching the
    ! Density/BigU/Vprim/p header) and as the first animation zone
    call write_tecplot(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), Vprim, gp%Nx, gp%Ny, 'U_init_tec.dat')
    call tecplot_write_zone(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), Vprim, gp%Nx, gp%Ny, time, 0)
    call tecbin_add_zone(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), Vprim, gp%Nx, gp%Ny, time, 0)

    print *, 'Number of cells = ', ugrid%nel
    print *, 'Number of faces = ', ugrid%nff

    nel = ugrid%nel
    print *, "Minimum cell volume is ", minval(ugrid%vol(:))

    print *, "---Beginning Iterations"
    print *, " Iter           Time              dt             CFL         Residual(rho)     Res(all)/ref"
    print *, "-------     ------------     ------------     --------     -------------     ------------"

    call setup_implicit_bc(ugrid, face, E_mat)

    do iter = 1, sp%nstop
        BigU_old(:,:) = BigU(:,:)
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
            CFL = min(sp%CFL_max, sp%CFL * sp%CFL_growth**(iter-1))
            if (sp%CFL_ser > 0.0d0 .and. iter > 1 .and. res_min > 0.0d0) then
                CFL = min(CFL, max(sp%CFL, sp%CFL_ser * sp%CFL * &
                          rho_residual_L2(1) / res_min))
            end if
        end if

        call compute_timestep(CFL, fp%gamma, BigU, dt, ugrid, face, fconn, &
                              sp%ivisc, fp%visc_law, fp%mu0, fp%Prandtl)

        ! Time-accurate runs land exactly on t_end
        if (unsteady .and. (time + dt >= sp%t_end)) then
            dt = sp%t_end - time
            laststep = .true.
        end if

        call set_bc_ghost(ugrid, face, fconn, BigU, fp%gamma, BigU_ghost, fp%M, fp%r0, fp%P0, fp%T0)

        if (sp%iuem .eq. 0) then
            ! Standard MSW1
            call MSW1(BigU, fp%gamma, ugrid, face, fconn, flux, fp%M, BigU_ghost, Ap, Am, sp%eps0)
        elseif (sp%iuem .eq. 1) then
            ! MSW1 with MUSCL reconstruction (WLSQ-gradient slopes)
            call MSW1_MUSCL(BigU, fp%gamma, ugrid, face, fconn, lsq, flux, fp%M, BigU_ghost, Ap, Am, &
                          sp%lim, sp%iflux, sp%eps0)
        end if
        call add_viscous(BigU)

        ! Viscous LHS Jacobians (chapter Eq. 53): fold the compact
        ! (thin-layer) viscous linearization into the split Jacobians
        ! before the implicit solve consumes them.
        if (sp%tflag == 2 .and. sp%ivisc /= 0) then
            call add_visc_jacobians(ugrid, face, fconn, BigU, BigU_ghost, fp%gamma, &
                                    fp%visc_law, fp%mu0, fp%Prandtl, Ap, Am)
        end if

        !Returns Flux * Face Area. Need to multiply by dt/Vol
        call update_solution(BigU, flux, ugrid, face, fconn, duex)

        do i = 1, nel
            rho_residual(i) = rho_residual(i) + duex(1,i)**2 / ugrid%vol(i)
        end do

        rho_residual_L2(iter) = sqrt(sum(rho_residual))
        if (iter == 1) then
            res_min = rho_residual_L2(1)
        else
            res_min = min(res_min, rho_residual_L2(iter))
        end if

        ! Per-equation residual norms (same convention as the continuity
        ! one above) and a convergence measure covering ALL equations.
        ! The continuity residual alone is structurally blind to wall
        ! shear (momentum/energy never enter it), and its iteration-1
        ! value is exactly ZERO on uniform-freestream ICs (mass fluxes
        ! balance at first order), so "res < 1e-6 * R(1)" could never
        ! fire. Reference = per-equation max over the first 10 iterations.
        do j = 1, ne
            res_eq(j) = sqrt(sum(duex(j,:)**2 / ugrid%vol(:)))
        end do
        if (iter <= 10) res_ref(:) = max(res_ref(:), res_eq(:))
        ! Equations whose reference residual is negligible next to the
        ! largest one (e.g. a velocity component that is identically zero
        ! for the case) carry only roundoff and are excluded, or their
        ! noise floor would keep the ratio from ever converging.
        res_ratio = 0.0d0
        do j = 1, ne
            if (res_ref(j) > 1.0d-12 * maxval(res_ref)) &
                res_ratio = max(res_ratio, res_eq(j)/res_ref(j))
        end do

        if (sp%tflag == 1) then
            ! Forward Euler
            do i = 1, nel
                BigU(:,i) = BigU(:,i) + dt / ugrid%vol(i) * duex(:,i)
            end do

        elseif (sp%tflag == 2) then
            ! Implicit: DP-LUR point relaxation or DPLR line relaxation
            if (sp%imeth == 1) then
                call dplur_point(ugrid, face, fconn, ne, Ap, Am, E_mat, dt, sp%kmax_imp, duex, deltaU)
            else
                call dplr_lines(ugrid, face, fconn, cconn, ne, Ap, Am, E_mat, dt, sp%kmax_imp, duex, deltaU)
            end if
            BigU(:,:) = BigU(:,:) + deltaU(:,:)

        elseif (sp%tflag == 3) then
            ! SSP-RK3 (Shu-Osher 1988)
            ! duex already holds L(BigU^n) from the stage-1 flux evaluation above.

            ! Stage 1: BigU1 = BigU^n + dt * L(BigU^n)
            do i = 1, nel
                BigU1(:,i) = BigU(:,i) + dt / ugrid%vol(i) * duex(:,i)
            end do

            ! Stage 2: L(BigU1)
            call set_bc_ghost(ugrid, face, fconn, BigU1, fp%gamma, BigU_ghost, fp%M, fp%r0, fp%P0, fp%T0)
            if (sp%iuem .eq. 0) then
                call MSW1(BigU1, fp%gamma, ugrid, face, fconn, flux, fp%M, BigU_ghost, Ap, Am, sp%eps0)
            elseif (sp%iuem .eq. 1) then
                call MSW1_MUSCL(BigU1, fp%gamma, ugrid, face, fconn, lsq, flux, fp%M, BigU_ghost, Ap, Am, sp%lim, sp%iflux, sp%eps0)
            end if
            call add_viscous(BigU1)
            call update_solution(BigU1, flux, ugrid, face, fconn, duex)
            do i = 1, nel
                BigU2(:,i) = 0.75d0*BigU(:,i) + 0.25d0*BigU1(:,i) + 0.25d0*dt/ugrid%vol(i)*duex(:,i)
            end do

            ! Stage 3: L(BigU2) -> BigU^n+1
            call set_bc_ghost(ugrid, face, fconn, BigU2, fp%gamma, BigU_ghost, fp%M, fp%r0, fp%P0, fp%T0)
            if (sp%iuem .eq. 0) then
                call MSW1(BigU2, fp%gamma, ugrid, face, fconn, flux, fp%M, BigU_ghost, Ap, Am, sp%eps0)
            elseif (sp%iuem .eq. 1) then
                call MSW1_MUSCL(BigU2, fp%gamma, ugrid, face, fconn, lsq, flux, fp%M, BigU_ghost, Ap, Am, sp%lim, sp%iflux, sp%eps0)
            end if
            call add_viscous(BigU2)
            call update_solution(BigU2, flux, ugrid, face, fconn, duex)
            do i = 1, nel
                BigU(:,i) = (1.0d0/3.0d0)*BigU(:,i) + (2.0d0/3.0d0)*BigU2(:,i) &
                        + (2.0d0/3.0d0)*dt/ugrid%vol(i)*duex(:,i)
            end do

        end if

        time = time + dt

        if (sp%probflag == 4) write(ke_unit, '(2ES20.12)') time, total_ke(BigU)

        print '(I8,5E17.8)', iter, time, dt, CFL, rho_residual_L2(iter), res_ratio

        ! Write output every nplot iterations
        if (mod(iter, sp%nplot) == 0 .or. iter == sp%nstop .or. laststep) then
            call cons2prim(BigU, fp%gamma, ugrid, face, r, u, v, velmag, E, p, c, ho)
            Vprim(1,:) = r
            Vprim(2,:) = u
            Vprim(3,:) = v
            Vprim(4,:) = p

            call tecplot_write_zone(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), Vprim, gp%Nx, gp%Ny, time, iter)
            call tecbin_add_zone(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), Vprim, gp%Nx, gp%Ny, time, iter)
            print *, '  --> Output written at iteration ', iter
        end if

        if (unsteady) then
            if (laststep) then
                print *, 'Reached t_end =', sp%t_end, ' after ', iter, ' steps.'
                exit
            end if
        else
            if (iter > 10 .and. res_ratio < 1.0d-6) then
                print *, 'Converged after ', iter, ' iterations (all equations).'
                exit
            end if
        end if

    end do

    ! Close animation files (the binary .plt is assembled here)
    call tecplot_close()
    call tecbin_close()
    if (sp%probflag == 4) close(ke_unit)

    ! Final solution (recomputed from the final BigU, whatever exit path)
    call cons2prim(BigU, fp%gamma, ugrid, face, r, u, v, velmag, E, p, c, ho)
    Vprim(1,:) = r
    Vprim(2,:) = u
    Vprim(3,:) = v
    Vprim(4,:) = p
    call write_tecplot(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), Vprim, gp%Nx, gp%Ny, 'U_final.dat')
    call write_tecplot_bin(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), Vprim, gp%Nx, gp%Ny, time, 'U_final.plt')

    ! Sod runs: compare against the exact Riemann solution (in the
    ! rotated tube frame, so rotated and unrotated runs are directly
    ! comparable).
    if (sp%probflag == 0 .and. unsteady) then
        call compare_sod(ugrid, Vprim, time, gp%rot_angle, fp%xsplit, fp%gamma, &
                         fp%rhoL, fp%uL, fp%PL, fp%rhoR, fp%uR, fp%PR, 'sod_profile.dat')
    end if

    print *, 'Simulation complete!'
    print *, 'Animation files: solution_animation.plt (binary), solution_animation.dat (ASCII)'
    print *, 'Final solution:  U_final.plt (binary), U_final.dat (ASCII)'

contains

    ! Viscous face fluxes for the state BigU_cur (ghosts BigU_ghost must already be
    ! current for BigU_cur). Same face orientation as the inviscid flux, so
    ! the NS residual is just flux <- flux - flux_v; update_solution needs no
    ! changes and no zone/BC cases.
    subroutine add_viscous(BigU_cur)
        real(8), intent(in) :: BigU_cur(ne, ugrid%nel)
        if (sp%ivisc == 0) return
        call viscFlux(ugrid, face, fconn, lsq, BigU_cur, BigU_ghost, fp%gamma, &
                      fp%visc_law, fp%mu0, fp%Prandtl, sp%ivisc, flux_v)
        flux(:,:) = flux(:,:) - flux_v(:,:)
    end subroutine add_viscous

    ! Total kinetic energy, sum over cells of 0.5*rho*|u|^2*vol
    function total_ke(BigU_cur) result(ke)
        real(8), intent(in) :: BigU_cur(ne, ugrid%nel)
        real(8) :: ke
        ke = sum(0.5d0 * (BigU_cur(2,:)**2 + BigU_cur(3,:)**2) / BigU_cur(1,:) * ugrid%vol(:))
    end function total_ke

end program FVM_Project
