module input_params
    use grid_io, only: Rgas
    implicit none

    type GridParams
        integer :: gridflag = 2
        integer :: Nx       = 101
        integer :: Ny       = 51
        integer :: Nz       = 1          ! 3D driver only: k-extrusion layers (1 = degenerate/2D)
        real(8) :: Lx       = 1.0d0
        real(8) :: Ly       = 0.25d0
        real(8) :: Lz       = 1.0d0      ! 3D driver only: extrusion depth
        real(8) :: rampangle= 15.0d0
        real(8) :: Rcyl     = 0.1d0
        real(8) :: Rox      = 0.25d0
        real(8) :: Roy      = 0.4d0
        real(8) :: theta_cyl= 175.0d0
        real(8) :: stretchFactor = 1.0d0
        real(8) :: dy1      = 1.0d-4
        real(8) :: rot_angle= 0.0d0     ! rigid rotation of the whole grid about the origin (degrees)
    end type GridParams

    type SolverParams
        integer :: probflag = 1
        integer :: tflag    = 1
        integer :: iuem     = 0
        integer :: lim      = 2
        integer :: iflux    = 1
        integer :: ivisc    = 1
        integer :: nstop    = 50000
        integer :: nplot    = 2000
        real(8) :: eps0     = 0.3d0     ! eigenvalue-limiter fraction (of local a)
        real(8) :: CFL      = 0.7d0
        real(8) :: t_end    = -1.0d0    ! > 0: unsteady run, stop exactly at t_end (Sod)
        ! Implicit (tflag=2) controls
        integer :: imeth    = 2         ! 1 = DP-LUR point relaxation, 2 = DPLR line relaxation
        integer :: kmax_imp = 4         ! relaxation steps after the initial solve (paper: 4)
        real(8) :: CFL_max  = -1.0d0    ! ramp target; <= 0 means "no ramp, hold CFL"
        real(8) :: CFL_growth = 1.1d0   ! geometric CFL ramp factor per iteration
        real(8) :: CFL_ser  = 0.0d0     ! > 0: residual-based CFL bound (SER), CFL <= CFL_ser*CFL*R1/Ri
        ! CGNS checkpoint/restart (3D driver only)
        logical :: do_restart     = .false.       ! .true.: load initial state from checkpoint_file instead of the IC
        character(len=256) :: checkpoint_file = 'checkpoint.cgns'
    end type SolverParams

    ! MPI process-grid shape (Phase 5 Session 1, 3D driver only). Each
    ! direction is an independent run-time value -- (1,1,1) is the serial-
    ! equivalent case. Optional in read_input so the 2D driver (main.f90),
    ! which never runs under MPI, does not need to pass or care about this.
    type MPIParams
        integer :: nprocs_i = 1
        integer :: nprocs_j = 1
        integer :: nprocs_k = 1
    end type MPIParams

    type FlowParams
        real(8) :: M        = 2.5d0
        real(8) :: gamma    = 1.4d0
        real(8) :: r0       = 0.1d0
        real(8) :: P0       = 1.0d5
        real(8) :: T0       = 0.0d0     ! derived in read_input: P0/(r0*Rgas)
        ! Transport properties (ivisc > 0)
        integer :: visc_law = 1         ! 0 = constant mu0, 1 = Sutherland (air)
        real(8) :: mu0      = 1.8d-5    ! viscosity for visc_law = 0 [kg/(m s)]
        ! Named Prandtl (not Pr): Fortran is case-insensitive and PR is
        ! already the Sod right-state pressure.
        real(8) :: Prandtl  = 0.71d0
        ! Riemann-problem (Sod) states, used when probflag == 0.
        ! Left/right of a diaphragm at xsplit measured along the (possibly
        ! rotated) tube axis; velocities are along the tube axis.
        real(8) :: rhoL     = 1.0d0
        real(8) :: uL       = 0.0d0
        real(8) :: PL       = 1.0d0
        real(8) :: rhoR     = 0.125d0
        real(8) :: uR       = 0.0d0
        real(8) :: PR       = 0.1d0
        real(8) :: xsplit   = 0.5d0
    end type FlowParams

!======================================================
! Explanations for Grid Parameters
!======================================================
! gridflag : 1 for rectangular, uniform grid
!            2 for Ramp
!            3 for Cylinder
!            4 for Flat plate
! Nx, Ny   : Number of cells in x and y directions
! Lx, Ly   : Domain length in x and y directions
! rampangle: Angle of the ramp (degrees)
! Rcyl     : Radius of the cylinder
! Rox, Roy : Outer ellipse semi-axes of the cylinder grid
! theta_cyl: Angular extent of the cylinder grid (degrees)
! stretchFactor: Grid stretching factor around the cylinder
! dy1      : First wall-normal cell height (flat plate)
! rot_angle: Rigid rotation of the generated grid about the
!            origin, degrees. The Sod initial condition and the
!            exact-solution comparison rotate with it.
!======================================================

!======================================================
! Explanations for Solver Parameters
!======================================================
! probflag : 0 for Sod shock tube
!            1 for Ramp
!            2 for Cylinder
!            3 for Flat plate
!            4 for Taylor-Green vortex (square grid, slip walls =
!              symmetry planes; writes tg_ke.dat kinetic-energy history)

! tflag    : 1 for Explicit (forward Euler)
!            2 for Implicit
!            3 for SSP-RK3

! iuem     : 0 for Standard MSW1
!            1 for MSW1 with MUSCL

! lim      : Slope limiter for the MUSCL path (iuem=1, iflux=2)
!            0=none (unlimited), 1=minmod, 2=vanLeer, 3=superbee,
!            4=vanAlbada

! iflux    : 1=first-order, 2=second-order (MUSCL path only)

! ivisc    : 0 = inviscid
!            1 = thin-layer viscous  (M'(n) dW/dn at each face)
!            2 = full Navier-Stokes  (full face gradient in the M
!                contraction)
!            Implicit (tflag=2) runs include the thin-layer viscous
!            Jacobians on the LHS (chapter Eq. 53).

! visc_law : 0 = constant viscosity mu0, 1 = Sutherland (air)
! mu0      : dynamic viscosity for visc_law = 0 [kg/(m s)]
! Prandtl  : Prandtl number (heat conduction k = mu*cp/Pr)

! nstop    : Maximum number of iterations
! nplot    : Write output every nplot iterations
! eps0     : Eigenvalue-limiter strength (chapter Eq. 32), as a
!            fraction of the local sound speed. 0.3 is right for
!            blunt-body/stagnation robustness; wall-bounded VISCOUS
!            runs need it small (~0.01-0.05) or the limited
!            convective eigenvalue diffuses the boundary layer.
! CFL      : CFL number (true CFL w.r.t. face spectral radii);
!            for implicit runs this is the STARTING CFL of the ramp
! t_end    : If > 0, run time-accurately and stop at t = t_end
!            (final dt is clamped to land on it exactly);
!            if <= 0, run to steady state / nstop.

! imeth    : Implicit relaxation scheme (tflag = 2 only)
!            1 = DP-LUR point relaxation (Wright et al. Eq. 2,
!                full-matrix diagonal)
!            2 = DPLR line relaxation along the body-normal
!                j-index (Wright et al. Eq. 3-4)
! kmax_imp : Number of relaxation steps after the initial solve
!            (4 recommended by Wright et al.)
! CFL_max  : Implicit runs ramp CFL geometrically from CFL up to
!            CFL_max; <= 0 disables the ramp (constant CFL)
! CFL_growth: Per-iteration ramp factor (e.g. 1.1)
! CFL_ser  : If > 0, additionally bound the CFL by the residual
!            drop (switched evolution relaxation):
!              CFL <= max(CFL, CFL_ser * CFL * R(1)/R(i-1))
!            This keeps the time step small while a shock is still
!            moving through the grid (where the linearization is
!            poor) and releases it as the flow converges. 0 = off.
!======================================================

contains

    !----------------------------------------------------------------
    ! Read the three namelists from the file named on the command
    ! line (argument 1). No argument -> keep the defaults above.
    ! Each namelist group is optional in the file.
    !----------------------------------------------------------------
    subroutine read_input(gp, sp, fp, mp)
        type(GridParams),   intent(inout) :: gp
        type(SolverParams), intent(inout) :: sp
        type(FlowParams),   intent(inout) :: fp
        type(MPIParams),    intent(inout), optional :: mp

        character(len=256) :: fname
        integer :: ios, iu
        integer :: nprocs_i, nprocs_j, nprocs_k

        ! Local mirrors of the type components (namelists of plain
        ! variables are more portable than derived-type namelists).
        integer :: gridflag, Nx, Ny, Nz
        real(8) :: Lx, Ly, Lz, rampangle, Rcyl, Rox, Roy, theta_cyl, stretchFactor, dy1, rot_angle
        integer :: probflag, tflag, iuem, lim, iflux, ivisc, nstop, nplot
        integer :: imeth, kmax_imp
        real(8) :: eps0
        real(8) :: CFL, t_end, CFL_max, CFL_growth, CFL_ser
        logical :: do_restart
        character(len=256) :: checkpoint_file
        real(8) :: M, gamma, r0, P0
        integer :: visc_law
        real(8) :: mu0, Prandtl
        real(8) :: rhoL, uL, PL, rhoR, uR, PR, xsplit

        namelist /grid_nml/   gridflag, Nx, Ny, Nz, Lx, Ly, Lz, rampangle, Rcyl, Rox, Roy, &
                              theta_cyl, stretchFactor, dy1, rot_angle
        namelist /solver_nml/ probflag, tflag, iuem, lim, iflux, ivisc, nstop, nplot, eps0, CFL, t_end, &
                              imeth, kmax_imp, CFL_max, CFL_growth, CFL_ser, do_restart, checkpoint_file
        namelist /flow_nml/   M, gamma, r0, P0, visc_law, mu0, Prandtl, &
                              rhoL, uL, PL, rhoR, uR, PR, xsplit
        namelist /mpi_nml/    nprocs_i, nprocs_j, nprocs_k

        ! Seed the locals with the current (default) values
        gridflag = gp%gridflag; Nx = gp%Nx; Ny = gp%Ny; Nz = gp%Nz
        Lx = gp%Lx; Ly = gp%Ly; Lz = gp%Lz; rampangle = gp%rampangle
        Rcyl = gp%Rcyl; Rox = gp%Rox; Roy = gp%Roy
        theta_cyl = gp%theta_cyl; stretchFactor = gp%stretchFactor
        dy1 = gp%dy1; rot_angle = gp%rot_angle

        probflag = sp%probflag; tflag = sp%tflag; iuem = sp%iuem
        lim = sp%lim; iflux = sp%iflux; ivisc = sp%ivisc
        nstop = sp%nstop; nplot = sp%nplot; eps0 = sp%eps0; CFL = sp%CFL; t_end = sp%t_end
        imeth = sp%imeth; kmax_imp = sp%kmax_imp
        CFL_max = sp%CFL_max; CFL_growth = sp%CFL_growth; CFL_ser = sp%CFL_ser
        do_restart = sp%do_restart; checkpoint_file = sp%checkpoint_file

        M = fp%M; gamma = fp%gamma; r0 = fp%r0; P0 = fp%P0
        visc_law = fp%visc_law; mu0 = fp%mu0; Prandtl = fp%Prandtl
        rhoL = fp%rhoL; uL = fp%uL; PL = fp%PL
        rhoR = fp%rhoR; uR = fp%uR; PR = fp%PR; xsplit = fp%xsplit

        nprocs_i = 1; nprocs_j = 1; nprocs_k = 1
        if (present(mp)) then
            nprocs_i = mp%nprocs_i; nprocs_j = mp%nprocs_j; nprocs_k = mp%nprocs_k
        end if

        call get_command_argument(1, fname)
        if (len_trim(fname) > 0) then
            open(newunit=iu, file=trim(fname), status='old', action='read', iostat=ios)
            if (ios /= 0) then
                print *, 'ERROR: cannot open input file "', trim(fname), '"'
                stop 1
            end if
            read(iu, nml=grid_nml, iostat=ios)
            rewind(iu)
            read(iu, nml=solver_nml, iostat=ios)
            rewind(iu)
            read(iu, nml=flow_nml, iostat=ios)
            rewind(iu)
            read(iu, nml=mpi_nml, iostat=ios)
            close(iu)
            print *, 'Input read from ', trim(fname)
        else
            print *, 'No input file given, using built-in defaults (ramp case)'
        end if

        ! Copy back
        gp%gridflag = gridflag; gp%Nx = Nx; gp%Ny = Ny; gp%Nz = Nz
        gp%Lx = Lx; gp%Ly = Ly; gp%Lz = Lz; gp%rampangle = rampangle
        gp%Rcyl = Rcyl; gp%Rox = Rox; gp%Roy = Roy
        gp%theta_cyl = theta_cyl; gp%stretchFactor = stretchFactor
        gp%dy1 = dy1; gp%rot_angle = rot_angle

        sp%probflag = probflag; sp%tflag = tflag; sp%iuem = iuem
        sp%lim = lim; sp%iflux = iflux; sp%ivisc = ivisc
        sp%nstop = nstop; sp%nplot = nplot; sp%eps0 = eps0; sp%CFL = CFL; sp%t_end = t_end
        sp%imeth = imeth; sp%kmax_imp = kmax_imp
        sp%CFL_growth = CFL_growth; sp%CFL_ser = CFL_ser
        sp%do_restart = do_restart; sp%checkpoint_file = checkpoint_file
        ! CFL_max <= 0 means "no ramp": hold the starting CFL
        if (CFL_max > 0.0d0) then
            sp%CFL_max = CFL_max
        else
            sp%CFL_max = CFL
        end if

        fp%M = M; fp%gamma = gamma; fp%r0 = r0; fp%P0 = P0
        fp%T0 = P0 / (r0 * Rgas)
        fp%visc_law = visc_law; fp%mu0 = mu0; fp%Prandtl = Prandtl
        fp%rhoL = rhoL; fp%uL = uL; fp%PL = PL
        fp%rhoR = rhoR; fp%uR = uR; fp%PR = PR; fp%xsplit = xsplit

        if (present(mp)) then
            mp%nprocs_i = nprocs_i; mp%nprocs_j = nprocs_j; mp%nprocs_k = nprocs_k
        end if

    end subroutine read_input

end module input_params
