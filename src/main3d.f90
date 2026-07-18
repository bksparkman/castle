!======================================================================
! 3D solver driver (Phase 3 Session 4). Wires together the 3D pieces
! built in Sessions 1-3 (extrude_3d/unwrapgrid3d/faceinfo3d/...,
! MUSCL_reconstruct_3d, MSW1_flux3d, viscFlux3d) plus this session's
! additions (cons2prim3d, initialize_Sod3d/TG3d, compute_timestep3d,
! the neq-generalized timestep.f90 implicit routines) into a runnable
! 5-equation solver.
!
! Mesh is always built by extruding an existing 2D structured generator
! (square_grid/ramp_grid/cylinder_grid/flat_plate_grid) by Nz layers in z
! -- the 2D generators/pipeline stay byte-for-byte unchanged, per the
! Phase 3 design constraint; Nz=1 is the degenerate case used to verify
! this 3D driver reproduces the existing 2D Phase 1 baseline.
!
! Deliberately narrower than main.f90: only the two initial conditions
! this session's regression suite needs (Sod, Taylor-Green) plus a plain
! uniform-freestream IC (probflag=1) used only to exercise the implicit
! DPLR line solve on a genuinely 3D grid -- not a general-purpose 3D
! port of every 2D case.
!======================================================================
program FVM_Project_3D
    use mpi
    use mpi_domain
    use halo_exchange
    use checkpoint_io
    use grid_io
    use input_params
    use initial_cond_3d
    use flux_inviscid_3d
    use grad_lsq3d
    use recon_muscl3d
    use flux_viscous_3d
    use timestep
    use timestep_lines
    use postpar_3d
    implicit none

    ! Grid / setup
    type(GridType)       :: grid2d
    type(Grid3DType)     :: grid3d
    type(grid_t)         :: ugrid
    type(face_t)          :: face
    type(cell_conn_t)     :: cconn
    type(face_conn_t)     :: fconn
    type(grad_work3d_t)   :: lsq3d
    integer :: nel

    ! MPI domain decomposition (Phase 5 Session 1)
    type(mpi_domain_t)  :: dom
    type(MPIParams)     :: mp
    integer :: i0_i, i1_i, iw0_i, iw1_i
    integer :: i0_j, i1_j, iw0_j, iw1_j
    integer :: i0_k, i1_k, iw0_k, iw1_k
    integer :: i0loc_i, i1loc_i, i0loc_j, i1loc_j, i0loc_k, i1loc_k
    integer :: ierr
    character(len=16) :: rank_suffix
    integer :: nel_owned

    integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)
    integer, allocatable :: ftype_i3(:,:,:), ftype_j3(:,:,:), ftype_k3(:,:,:)
    integer, allocatable :: zn_i3(:,:,:), zn_j3(:,:,:), zn_k3(:,:,:)

    type(GridParams)     :: gp
    type(SolverParams)   :: sp
    type(FlowParams)     :: fp

    real(8)              :: CFL, time, dt, res_min
    logical              :: unsteady, laststep

    real(8), allocatable :: BigU(:,:), flux(:,:), duex(:,:), BigU_old(:,:), Vprim(:,:), BigU_ghost(:,:)
    real(8), allocatable :: BigU1(:,:), BigU2(:,:)
    real(8), allocatable :: flux_v(:,:)
    real(8), allocatable :: UL(:,:), UR(:,:)
    real(8), allocatable :: r(:), u(:), v(:), w(:), velmag(:)
    real(8), allocatable :: E(:), p(:), c(:), ho(:)
    real(8), allocatable :: rho_residual(:), rho_residual_L2(:)
    real(8)              :: res_eq(ne3d), res_ref(ne3d), res_ratio
    real(8), allocatable :: Ap(:,:,:), Am(:,:,:)
    real(8), allocatable :: deltaU(:,:)
    real(8), allocatable :: E_mat(:,:,:)

    integer              :: i, iter
    real(8)              :: th, ct, st, xr, yr
    integer              :: ke_unit
    integer              :: iter_restart, iter_final

    call MPI_Init(ierr)
    call read_input(gp, sp, fp, mp)
    call mpi_domain_setup(dom, mp%nprocs_i, mp%nprocs_j, mp%nprocs_k)

    call decompose_1d(gp%Nx, dom%dims(1), dom%coords(1), nhalo, i0_i, i1_i, iw0_i, iw1_i)
    call decompose_1d(gp%Ny, dom%dims(2), dom%coords(2), nhalo, i0_j, i1_j, iw0_j, iw1_j)
    call decompose_1d(gp%Nz, dom%dims(3), dom%coords(3), nhalo, i0_k, i1_k, iw0_k, iw1_k)

    ! Owned range in LOCAL (window-relative) index terms -- ic/jc/kc as
    ! stored by unwrapgrid3d are local to this rank's window, so ownership
    ! is a window-relative bounds check, not a global one.
    i0loc_i = i0_i - iw0_i + 1;  i1loc_i = i1_i - iw0_i + 1
    i0loc_j = i0_j - iw0_j + 1;  i1loc_j = i1_j - iw0_j + 1
    i0loc_k = i0_k - iw0_k + 1;  i1loc_k = i1_k - iw0_k + 1

    ! Per-rank output filenames: empty suffix at nprocs==1 keeps every
    ! filename byte-identical to the pre-Phase-5 serial driver.
    rank_suffix = ''
    if (dom%nprocs > 1) write(rank_suffix, '(A,I0)') '_r', dom%rank

    time     = 0.0d0
    CFL      = sp%CFL
    unsteady = (sp%t_end > 0.0d0)
    laststep = .false.
    res_min  = -1.0d0
    res_ref(:) = 0.0d0

    ! The non-unsteady (steady-state) exit test below is res_ratio<1e-6,
    ! a per-rank-LOCAL convergence measure -- unlike dt (now globally
    ! MPI_MIN'd every iteration above), it is not reduced across ranks.
    ! Under decomposition, different ranks could cross that threshold on
    ! different iterations, so one rank would exit this loop while
    ! another keeps looping and blocks forever on the next iteration's
    ! halo_exchange_3d, waiting for a partner that already left -- the
    ! same deadlock class the dt fix above addresses, just on the other
    ! exit path. Sod (this session's only decomposition-tested case) is
    ! always unsteady (t_end>0) and never reaches this branch, so block
    ! it explicitly rather than leave an untested deadlock for whoever
    ! next runs a steady-state case under nprocs>1.
    if (.not. unsteady .and. dom%nprocs > 1) then
        print *, 'ERROR: steady-state (t_end<=0) convergence exit is not yet MPI-safe (nprocs>1)'
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    end if

    ! Local (windowed) block for every generator: at (nprocs_i,nprocs_j,
    ! nprocs_k)=(1,1,1), decompose_1d gives iw0=1/iw1=Nx (no ghost margin,
    ! no neighbor), so each call below reduces to the pre-Phase-5 call
    ! exactly.
    if (gp%gridflag == 1) then
        call square_grid(grid2d, iw1_i-iw0_i+1, iw1_j-iw0_j+1, gp%Lx, gp%Ly, &
                         ftype_i, ftype_j, zn_i, zn_j, &
                         ioff=iw0_i-1, joff=iw0_j-1, Nx_global=gp%Nx, Ny_global=gp%Ny)
    elseif (gp%gridflag == 2) then
        call ramp_grid(grid2d, iw1_i-iw0_i+1, iw1_j-iw0_j+1, gp%Lx, gp%Ly, gp%rampangle, &
                       ftype_i, ftype_j, zn_i, zn_j, &
                       ioff=iw0_i-1, joff=iw0_j-1, Nx_global=gp%Nx, Ny_global=gp%Ny)
    elseif (gp%gridflag == 3) then
        call cylinder_grid(grid2d, iw1_i-iw0_i+1, iw1_j-iw0_j+1, gp%Rcyl, gp%Rox, gp%Roy, gp%theta_cyl, &
                           gp%stretchFactor, ftype_i, ftype_j, zn_i, zn_j, &
                           ioff=iw0_i-1, joff=iw0_j-1, Nx_global=gp%Nx, Ny_global=gp%Ny)
    elseif (gp%gridflag == 4) then
        call flat_plate_grid(grid2d, iw1_i-iw0_i+1, iw1_j-iw0_j+1, gp%Lx, gp%Ly, gp%dy1, &
                             ftype_i, ftype_j, zn_i, zn_j, &
                             ioff=iw0_i-1, joff=iw0_j-1, Nx_global=gp%Nx, Ny_global=gp%Ny)
    end if

    ! Rigid rotation about the origin (Sod tube-axis rotation, matching
    ! main.f90) -- 2D generator's node/cell coordinates, before extrusion.
    if (gp%rot_angle /= 0.0d0) then
        th = gp%rot_angle * atan(1.0d0) / 45.0d0
        ct = cos(th)
        st = sin(th)
        block
            integer :: ii, jj
            do jj = 1, grid2d%Ny+1
                do ii = 1, grid2d%Nx+1
                    xr = grid2d%x(ii,jj)*ct - grid2d%y(ii,jj)*st
                    yr = grid2d%x(ii,jj)*st + grid2d%y(ii,jj)*ct
                    grid2d%x(ii,jj) = xr
                    grid2d%y(ii,jj) = yr
                end do
            end do
            do jj = 1, grid2d%Ny
                do ii = 1, grid2d%Nx
                    xr = grid2d%xc(ii,jj)*ct - grid2d%yc(ii,jj)*st
                    yr = grid2d%xc(ii,jj)*st + grid2d%yc(ii,jj)*ct
                    grid2d%xc(ii,jj) = xr
                    grid2d%yc(ii,jj) = yr
                end do
            end do
        end block
    end if

    call extrude_3d(grid2d, iw1_k-iw0_k+1, gp%Lz, ftype_i, ftype_j, zn_i, zn_j, &
                     grid3d, ftype_i3, ftype_j3, ftype_k3, zn_i3, zn_j3, zn_k3, &
                     koff=iw0_k-1, Nz_global=gp%Nz)
    call unwrapgrid3d(grid3d, ugrid, fname='cell_indices_3d'//trim(rank_suffix)//'.dat')
    call faceinfo3d(grid3d, ugrid, face, zn_i3, zn_j3, zn_k3, ftype_i3, ftype_j3, ftype_k3)
    call gridconn3d(grid3d, ugrid, face, cconn)
    call faceconncart3d(grid3d, ugrid, face, fconn)
    call cell2cell3d(ugrid, face, cconn, fconn)
    call lsq_grad_setup3d(ugrid, face, fconn, lsq3d)

    nel = ugrid%nel
    call compute_owned_mask(ugrid, i0loc_i, i1loc_i, i0loc_j, i1loc_j, i0loc_k, i1loc_k)
    nel_owned = count(ugrid%owned)

    print *, 'Rank', dom%rank, ' of', dom%nprocs, ' coords=', dom%coords, &
             ' owns global i=[', i0_i, ',', i1_i, ']'
    print *, 'Number of cells = ', ugrid%nel, ' (owned =', nel_owned, ')'
    print *, 'Number of faces = ', ugrid%nff
    print *, 'Minimum cell volume is ', minval(ugrid%vol(:))

    allocate(BigU(ne3d, nel), BigU_old(ne3d, nel), Vprim(ne3d, nel), duex(ne3d, nel))
    allocate(flux(ne3d, ugrid%nff), Ap(ne3d,ne3d,ugrid%nff), Am(ne3d,ne3d,ugrid%nff))
    allocate(flux_v(ne3d, ugrid%nff))
    allocate(UL(ne3d, ugrid%nff), UR(ne3d, ugrid%nff))
    allocate(BigU1(ne3d, nel), BigU2(ne3d, nel))
    allocate(r(nel), u(nel), v(nel), w(nel), velmag(nel))
    allocate(E(nel), p(nel), c(nel), ho(nel))
    allocate(BigU_ghost(ne3d, ugrid%nff))
    allocate(rho_residual(nel), rho_residual_L2(sp%nstop))
    allocate(deltaU(ne3d, nel))
    allocate(E_mat(ne3d,ne3d,ugrid%nff))

    duex(:,:) = 0.0d0
    flux(:,:) = 0.0d0
    flux_v(:,:) = 0.0d0
    E_mat(:,:,:) = 0.0d0

    if (sp%do_restart) then
        ! Every rank independently reads the whole global checkpoint and
        ! slices out its own owned+ghost window (see checkpoint_io.f90's
        ! header) -- this rank's decomposition (iw0_i/j/k) can differ from
        ! whatever wrote the file, that's the whole point of addressing
        ! the checkpoint by global position rather than by rank.
        call read_checkpoint_cgns(sp%checkpoint_file, ne3d, gp%Nx, gp%Ny, gp%Nz, &
                                  iw0_i, iw0_j, iw0_k, ugrid, BigU, time, iter_restart)
        print *, 'Restarted from ', trim(sp%checkpoint_file), '  t=', time, ' iter=', iter_restart
    elseif (sp%probflag == 0) then
        call initialize_Sod3d(ugrid, BigU, fp%gamma, fp%rhoL, fp%uL, fp%PL, &
                              fp%rhoR, fp%uR, fp%PR, fp%xsplit, gp%rot_angle)
    elseif (sp%probflag == 4) then
        call initialize_TG3d(ugrid, BigU, fp%gamma, fp%r0, fp%P0, fp%M, gp%Lx)
    elseif (sp%probflag == 1) then
        ! Plain uniform freestream along x -- used only to exercise the
        ! implicit DPLR line solve on a genuinely 3D (Nz>1) grid; not a
        ! general 3D port of the 2D ramp/cyl/plate cases.
        block
            real(8) :: a0, u0
            a0 = sqrt(fp%gamma * fp%P0 / fp%r0)
            u0 = fp%M * a0
            do i = 1, nel
                BigU(1,i) = fp%r0
                BigU(2,i) = fp%r0 * u0
                BigU(3,i) = 0.0d0
                BigU(4,i) = 0.0d0
                BigU(5,i) = fp%P0/(fp%gamma-1.0d0) + 0.5d0*fp%r0*u0*u0
            end do
        end block
    else
        print *, 'ERROR: main3d supports probflag 0 (Sod), 1 (uniform freestream), 4 (Taylor-Green) only'
        stop 1
    end if

    if (sp%probflag == 4) then
        open(newunit=ke_unit, file='tg_ke3d'//trim(rank_suffix)//'.dat', status='replace', action='write')
        write(ke_unit, '(A)') '# time    KE = sum 0.5*rho*|u|^2*vol    max|w|'
        write(ke_unit, '(3ES20.12)') time, total_ke(BigU), maxval(abs(BigU(4,:)/BigU(1,:)))
    end if

    call cons2prim3d(BigU, fp%gamma, ugrid, r, u, v, w, velmag, E, p, c, ho)
    Vprim(1,:) = r;  Vprim(2,:) = u;  Vprim(3,:) = v;  Vprim(4,:) = w;  Vprim(5,:) = p
    call write_soln3d(ugrid, Vprim, time, 'U_init3d'//trim(rank_suffix)//'.dat')

    call setup_implicit_bc3d(ugrid, face, E_mat)

    print *, '---Beginning Iterations'
    print *, ' Iter           Time              dt             CFL         Residual(rho)     Res(all)/ref'
    print *, '-------     ------------     ------------     --------     -------------     ------------'

    do iter = 1, sp%nstop
        ! Refresh ghost cells from each neighbor rank's current owned
        ! state before this iteration's flux/timestep computation reads
        ! them. A no-op when dom%nprocs==1 (all directions' neighbors are
        ! MPI_PROC_NULL, so halo_exchange_1dir's guards skip every side).
        call halo_exchange_3d(ugrid, dom, ne3d, BigU)

        BigU_old(:,:) = BigU(:,:)
        rho_residual(:) = 0.0d0

        if (sp%tflag == 2) then
            CFL = min(sp%CFL_max, sp%CFL * sp%CFL_growth**(iter-1))
            if (sp%CFL_ser > 0.0d0 .and. iter > 1 .and. res_min > 0.0d0) then
                CFL = min(CFL, max(sp%CFL, sp%CFL_ser * sp%CFL * &
                          rho_residual_L2(1) / res_min))
            end if
        end if

        call compute_timestep3d(CFL, fp%gamma, BigU, dt, ugrid, face, fconn, &
                                sp%ivisc, fp%visc_law, fp%mu0, fp%Prandtl)
        ! compute_timestep3d's minval is over this rank's local cells only
        ! (owned + ghost); every rank must advance by the same GLOBAL dt or
        ! `time`/laststep desync across ranks -- besides being physically
        ! wrong, that desync is a deadlock waiting to happen: whichever
        ! rank reaches t_end first exits this loop while the other, still
        ! short of t_end under its own slightly different dt, loops again
        ! and blocks on halo_exchange_3d waiting for a partner that already
        ! left. Ghost cells' contribution to the local minval doesn't need
        ! excluding here: halo_exchange_3d above made them exact duplicates
        ! of the owning rank's current value, so this MPI_MIN recovers
        ! exactly the same global minimum serial's single array would.
        block
            real(8) :: dt_local
            dt_local = dt
            call MPI_Allreduce(dt_local, dt, 1, MPI_DOUBLE_PRECISION, MPI_MIN, dom%comm_cart, ierr)
        end block

        if (unsteady .and. (time + dt >= sp%t_end)) then
            dt = sp%t_end - time
            laststep = .true.
        end if

        call set_bc_ghost3d(ugrid, face, fconn, BigU, fp%gamma, BigU_ghost, fp%M, fp%r0, fp%P0, fp%T0)
        call MUSCL_reconstruct_3d(BigU, BigU_ghost, ugrid, face, fconn, lsq3d, UL, UR, sp%lim, sp%iflux)
        call MSW1_flux3d(UL, UR, fp%gamma, ugrid, face, flux, Ap, Am, sp%eps0)
        call add_viscous(BigU)

        ! Viscous LHS Jacobians (chapter Eq. 53), 3D counterpart of
        ! main.f90's add_visc_jacobians call: fold the compact
        ! thin-layer viscous linearization into the split Jacobians
        ! before the implicit solve consumes them.
        if (sp%tflag == 2 .and. sp%ivisc /= 0) then
            call add_visc_jacobians3d(ugrid, face, fconn, BigU, BigU_ghost, fp%gamma, &
                                      fp%visc_law, fp%mu0, fp%Prandtl, Ap, Am)
        end if

        call update_solution(BigU, flux, ugrid, face, fconn, duex)

        ! Ghost cells' duex is real (accumulated by the same face loop as
        ! everyone else's), but a ghost cell's OWN residual isn't this
        ! rank's to report -- only owned cells feed the convergence norms
        ! below (mirrors the update-application restriction further down).
        do i = 1, nel
            if (.not. ugrid%owned(i)) cycle
            rho_residual(i) = rho_residual(i) + duex(1,i)**2 / ugrid%vol(i)
        end do
        rho_residual_L2(iter) = sqrt(sum(rho_residual))
        if (iter == 1) then
            res_min = rho_residual_L2(1)
        else
            res_min = min(res_min, rho_residual_L2(iter))
        end if

        ! Per-equation residual norms and an all-equation convergence
        ! measure (see main.f90: the continuity residual alone is blind
        ! to wall shear, and its iteration-1 value is exactly zero on
        ! uniform-freestream ICs, so a 1e-6*R(1) test could never fire).
        block
            integer :: keq
            do keq = 1, ne3d
                res_eq(keq) = sqrt(sum(duex(keq,:)**2 / ugrid%vol(:), mask=ugrid%owned))
            end do
            if (iter <= 10) res_ref(:) = max(res_ref(:), res_eq(:))
            ! Equations whose reference residual is negligible next to
            ! the largest one (e.g. w-momentum on a 2D-degenerate case)
            ! carry only roundoff and are excluded, or their noise floor
            ! would keep the ratio from ever converging.
            res_ratio = 0.0d0
            do keq = 1, ne3d
                if (res_ref(keq) > 1.0d-12 * maxval(res_ref)) &
                    res_ratio = max(res_ratio, res_eq(keq)/res_ref(keq))
            end do
        end block

        ! Ghost cells are never updated here -- their state is this rank's
        ! copy of a neighbor rank's owned cell, refreshed by halo exchange
        ! (Phase 5 Session 1 step 5), not by locally-accumulated flux
        ! residual. A ghost cell's duex above is real (its faces got a
        ! genuine flux from real geometry+state) but only reflects HALF
        ! its true stencil (the far side, into the neighbor rank's own
        ! interior, was never assembled here), so applying it locally
        ! would silently corrupt that cell.
        if (sp%tflag == 1) then
            do i = 1, nel
                if (.not. ugrid%owned(i)) cycle
                BigU(:,i) = BigU(:,i) + dt / ugrid%vol(i) * duex(:,i)
            end do

        elseif (sp%tflag == 2) then
            if (sp%imeth == 1) then
                call dplur_point(ugrid, face, fconn, ne3d, Ap, Am, E_mat, dt, sp%kmax_imp, duex, deltaU)
            else
                call dplr_lines(ugrid, face, fconn, cconn, ne3d, Ap, Am, E_mat, dt, sp%kmax_imp, duex, deltaU)
            end if
            do i = 1, nel
                if (.not. ugrid%owned(i)) cycle
                BigU(:,i) = BigU(:,i) + deltaU(:,i)
            end do

        elseif (sp%tflag == 3) then
            ! SSP-RK3 (Shu-Osher 1988); duex already holds L(BigU^n).
            ! Ghost cells of the intermediate stages BigU1/BigU2 are frozen
            ! at the previous stage's value (rather than left unwritten --
            ! these arrays are allocated once and reused every iteration,
            ! so an unwritten ghost entry would be a stale/garbage read by
            ! the flux calls just below, not just an inert unused value).
            ! Real cross-rank RK-stage coupling needs a halo exchange per
            ! stage, which is step 5's job; this keeps step 4 well-defined
            ! in the meantime.
            do i = 1, nel
                if (ugrid%owned(i)) then
                    BigU1(:,i) = BigU(:,i) + dt / ugrid%vol(i) * duex(:,i)
                else
                    BigU1(:,i) = BigU(:,i)
                end if
            end do
            call halo_exchange_3d(ugrid, dom, ne3d, BigU1)

            call set_bc_ghost3d(ugrid, face, fconn, BigU1, fp%gamma, BigU_ghost, fp%M, fp%r0, fp%P0, fp%T0)
            call MUSCL_reconstruct_3d(BigU1, BigU_ghost, ugrid, face, fconn, lsq3d, UL, UR, sp%lim, sp%iflux)
            call MSW1_flux3d(UL, UR, fp%gamma, ugrid, face, flux, Ap, Am, sp%eps0)
            call add_viscous(BigU1)
            call update_solution(BigU1, flux, ugrid, face, fconn, duex)
            do i = 1, nel
                if (ugrid%owned(i)) then
                    BigU2(:,i) = 0.75d0*BigU(:,i) + 0.25d0*BigU1(:,i) + 0.25d0*dt/ugrid%vol(i)*duex(:,i)
                else
                    BigU2(:,i) = BigU1(:,i)
                end if
            end do
            call halo_exchange_3d(ugrid, dom, ne3d, BigU2)

            call set_bc_ghost3d(ugrid, face, fconn, BigU2, fp%gamma, BigU_ghost, fp%M, fp%r0, fp%P0, fp%T0)
            call MUSCL_reconstruct_3d(BigU2, BigU_ghost, ugrid, face, fconn, lsq3d, UL, UR, sp%lim, sp%iflux)
            call MSW1_flux3d(UL, UR, fp%gamma, ugrid, face, flux, Ap, Am, sp%eps0)
            call add_viscous(BigU2)
            call update_solution(BigU2, flux, ugrid, face, fconn, duex)
            do i = 1, nel
                if (.not. ugrid%owned(i)) cycle
                BigU(:,i) = (1.0d0/3.0d0)*BigU(:,i) + (2.0d0/3.0d0)*BigU2(:,i) &
                        + (2.0d0/3.0d0)*dt/ugrid%vol(i)*duex(:,i)
            end do
        end if

        time = time + dt
        if (sp%probflag == 4) write(ke_unit, '(3ES20.12)') time, total_ke(BigU), maxval(abs(BigU(4,:)/BigU(1,:)))

        print '(I8,5E17.8)', iter, time, dt, CFL, rho_residual_L2(iter), res_ratio

        if (unsteady) then
            if (laststep) then
                print *, 'Reached t_end =', sp%t_end, ' after ', iter, ' steps.'
                iter_final = iter
                exit
            end if
        else
            if (iter > 10 .and. res_ratio < 1.0d-6) then
                print *, 'Converged after ', iter, ' iterations (all equations).'
                iter_final = iter
                exit
            end if
        end if
        iter_final = iter
    end do

    if (sp%probflag == 4) close(ke_unit)

    ! Checkpoint at the end of every run (gather-to-rank-0 CGNS; see
    ! checkpoint_io.f90). This single "always write at the end" hook is
    ! also how mid-run checkpointing works: a run capped by a smaller
    ! nstop writes its checkpoint at that earlier point, and restarting
    ! from it continues the SAME simulation.
    call write_checkpoint_cgns(sp%checkpoint_file, dom, ne3d, gp%Nx, gp%Ny, gp%Nz, &
                               iw0_i, iw0_j, iw0_k, &
                               i0loc_i, i1loc_i, i0loc_j, i1loc_j, i0loc_k, i1loc_k, &
                               grid3d%x, grid3d%y, grid3d%z, ugrid, BigU, time, iter_final)

    call cons2prim3d(BigU, fp%gamma, ugrid, r, u, v, w, velmag, E, p, c, ho)
    Vprim(1,:) = r;  Vprim(2,:) = u;  Vprim(3,:) = v;  Vprim(4,:) = w;  Vprim(5,:) = p
    call write_soln3d(ugrid, Vprim, time, 'U_final3d'//trim(rank_suffix)//'.dat')
    ! write_tecplot_bin3d/slice3d's IMax/JMax/KMax (gp%Nx/Ny/Nz, the GLOBAL
    ! counts) no longer match this rank's local ugrid%nel once nprocs>1 --
    ! multi-rank Tecplot output is not wired up this session (only the
    ! plain-text write_soln3d + the acceptance-gate comparison below need
    ! to be correct for the Sod validation), so skip it under decomposition
    ! rather than write a mismatched/misleading .plt file.
    if (dom%nprocs == 1) then
        call write_tecplot_bin3d(ugrid, Vprim, gp%Nx, gp%Ny, gp%Nz, time, 'full3D.plt')
        call write_tecplot_slice3d(ugrid, Vprim, gp%Nx, gp%Ny, gp%Nz, time, 'symplane.plt')
    end if

    if (sp%probflag == 0 .and. unsteady) then
        call compare_sod3d(ugrid, Vprim, time, fp%xsplit, fp%gamma, &
                           fp%rhoL, fp%uL, fp%PL, fp%rhoR, fp%uR, fp%PR, &
                           'sod_profile3d'//trim(rank_suffix)//'.dat')
    end if

    print *, 'Simulation complete! (3D)'
    if (dom%nprocs == 1) then
        print *, 'Final solution: U_final3d.dat, full3D.plt, symplane.plt'
    else
        print *, 'Final solution: U_final3d'//trim(rank_suffix)//'.dat'
    end if

    call mpi_domain_teardown(dom)
    call MPI_Finalize(ierr)

contains

    subroutine add_viscous(BigU_cur)
        real(8), intent(in) :: BigU_cur(ne3d, ugrid%nel)
        if (sp%ivisc == 0) return
        call viscFlux3d(ugrid, face, fconn, lsq3d, BigU_cur, BigU_ghost, fp%gamma, &
                       fp%visc_law, fp%mu0, fp%Prandtl, sp%ivisc, flux_v)
        flux(:,:) = flux(:,:) - flux_v(:,:)
    end subroutine add_viscous

    function total_ke(BigU_cur) result(ke)
        real(8), intent(in) :: BigU_cur(ne3d, ugrid%nel)
        real(8) :: ke
        ke = sum(0.5d0 * (BigU_cur(2,:)**2 + BigU_cur(3,:)**2 + BigU_cur(4,:)**2) / BigU_cur(1,:) * ugrid%vol(:))
    end function total_ke

end program FVM_Project_3D
