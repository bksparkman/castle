module input_params
    implicit none
    
    type GridParams
        integer :: gridflag = 2
        integer :: Nx       = 50
        integer :: Ny       = 25
        real(8) :: Lx       = 1.0d0
        real(8) :: Ly       = 0.25d0
        real(8) :: rampangle= 15.0d0
        real(8) :: Rcyl     = 0.1d0
        real(8) :: Rox      = 0.25d0
        real(8) :: Roy      = 0.4d0
        real(8) :: theta    = 190.0d0
        real(8) :: stretchFactor=1.0d0
    end type GridParams

    type SolverParams
        integer :: probflag = 1
        integer :: tflag    = 2
        integer :: iuem     = 0
        integer :: lim      = 1
        integer :: iflux    = 2
        integer :: nstop    = 50000
        integer :: nplot    = 500
        real(8) :: time     = 0.0d0
        real(8) :: CFL      = 15.0d0
    end type SolverParams

    type FlowParams
        real(8) :: M        = 2.5d0
        real(8) :: gamma    = 1.4d0
        real(8) :: r0       = 0.1d0
        real(8) :: P0       = 1.0d5
        real(8) :: T0       = P0 / (r0 * 287.0d0)
    end type FlowParams


!======================================================
! Explanations for Grid Parameters
!======================================================
! gridflag : 1 for rectangular, uniform grid
!            2 for Ramp
!            3 for Cylinder
! Nx, Ny   : Number of cells in x and y directions
! Lx, Ly   : Domain length in x and y directions
! rampangle: Angle of the ramp (degrees)
! Rcyl     : Radius of the cylinder
! Rox, Roy : x and y offsets of the cylinder center
! theta    : Angular extent of the cylinder (degrees)
! stretchFactor: Grid stretching factor around the cylinder
!======================================================

!======================================================
! Explanations for Solver Parameters
!======================================================
! probflag : 0 for SS
!            1 for Ramp
!            2 for Cylinder

! tflag    : 1 for Explicit
!            2 for Implicit

! iuem     : 0 for Standard MSW1
!            1 for MSW1 with MUSCL

! lim      : 0=none
!            1=minmod
!            2=vanLeer
!            3=superbee

! iflux    : 1=first-order
!            2=second-order

! nstop    : Number of iterations to run
! nplot    : Write output every nplot iterations
! time     : Initial time
! CFL      : CFL number for time step calculation
!======================================================

!======================================================
! Explanations for Flow Parameters
!======================================================
! M        : Freestream Mach number
! gamma    : Ratio of specific heats
! r0       : Freestream density
! P0       : Freestream pressure
! T0       : Freestream temperature
!======================================================


end module input_params