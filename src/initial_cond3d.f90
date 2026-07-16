!======================================================================
! 3D initial conditions (Phase 3 Session 4), ne3d=5 counterparts of
! initial_cond.f90. Only the two cases this session's regression suite
! needs: Sod (degenerate-3D-equals-2D check, and genuinely-3D Sod) and
! Taylor-Green (the only case that exercises w-momentum: the existing 2D
! TG case is exactly invariant in z and never generates a w-component,
! Session 4 prompt).
!======================================================================
module initial_cond_3d
    use grid_io
    use flux_inviscid_3d, only: ne3d
    implicit none

    contains

    ! Sod / Riemann-problem initial condition, 3D counterpart of
    ! initialize_Sod (initial_cond.f90): uniform in y and z, split along
    ! the (possibly rotated-in-x,y) tube axis. w = 0 everywhere -- the
    ! same layout Flux2D.f90's set_bc_ghost/set_bc_ghost3d slip walls
    ! preserve exactly, so a 1-cell-thick-in-k extrusion reproduces the
    ! 2D Sod run to machine precision (Session 4 acceptance check).
    subroutine initialize_Sod3d(ugrid, BigU, gamma, rhoL, uL, PL, rhoR, uR, PR, xsplit, theta_deg)
        implicit none
        type(grid_t)      :: ugrid
        real(8), intent(in)  :: gamma, rhoL, uL, PL, rhoR, uR, PR, xsplit, theta_deg
        real(8), intent(out) :: BigU(ne3d,ugrid%nel)
        real(8) :: th, ct, st, xax, r, p, ua, u, v, E
        integer :: i

        th = theta_deg * atan(1.0d0) / 45.0d0     ! degrees to radians
        ct = cos(th)
        st = sin(th)

        do i = 1, ugrid%nel
            xax = ugrid%xce(1,i)*ct + ugrid%xce(2,i)*st
            if (xax < xsplit) then
                r  = rhoL
                p  = PL
                ua = uL
            else
                r  = rhoR
                p  = PR
                ua = uR
            end if
            u = ua * ct
            v = ua * st
            E = p/(gamma-1.0d0) + 0.5d0*r*(u**2 + v**2)
            BigU(1,i) = r
            BigU(2,i) = r*u
            BigU(3,i) = r*v
            BigU(4,i) = 0.0d0
            BigU(5,i) = E
        end do
    end subroutine initialize_Sod3d

    ! 3D Taylor-Green vortex, quarter-domain form on [0,Lx]^3 (cube domain
    ! assumed, same convention as the 2D initialize_TG: k = pi/Lx). u,v,p
    ! carry the extra cos(kz) factor and w=0 at t=0 -- the classical 3D TG
    ! structure, symmetric under z -> -z reflection (even u,v,p; odd w),
    ! which is exactly what the slip-wall/symmetry BCs on the z=0 and
    ! z=Lx faces (extrude_3d's ftype=1 there) require for the analytic
    ! solution to stay consistent with the BC for all time. Unlike the 2D
    ! case (exactly z-invariant, w == 0 for all time), vortex stretching
    ! in the full 3D Euler/NS equations generates a genuine nonzero
    ! w-component as the flow evolves -- this is the case Session 4 needs
    ! to actually exercise w-momentum end to end.
    subroutine initialize_TG3d(ugrid, BigU, gamma, r0, P0, M, Lx)
        implicit none
        type(grid_t)      :: ugrid
        real(8), intent(in)  :: gamma, r0, P0, M, Lx
        real(8), intent(out) :: BigU(ne3d,ugrid%nel)
        real(8) :: kw, a0, U0, x, y, z, u, v, p
        integer :: i

        kw = 4.0d0*atan(1.0d0) / Lx        ! pi / Lx
        a0 = sqrt(gamma * P0 / r0)
        U0 = M * a0

        do i = 1, ugrid%nel
            x = ugrid%xce(1,i)
            y = ugrid%xce(2,i)
            z = ugrid%xce(3,i)
            u = U0 * sin(kw*x) * cos(kw*y) * cos(kw*z)
            v = -U0 * cos(kw*x) * sin(kw*y) * cos(kw*z)
            p = P0 + (r0 * U0**2 / 16.0d0) * (cos(2.0d0*kw*x) + cos(2.0d0*kw*y)) * (cos(2.0d0*kw*z) + 2.0d0)
            BigU(1,i) = r0
            BigU(2,i) = r0 * u
            BigU(3,i) = r0 * v
            BigU(4,i) = 0.0d0
            BigU(5,i) = p/(gamma-1.0d0) + 0.5d0*r0*(u**2 + v**2)
        end do
    end subroutine initialize_TG3d

end module initial_cond_3d
