module initial_cond
    use grid_io
    implicit none

    contains

    !------------------------------------------------------------
    !
    ! Initialize the vector of conservative variables U
    !
    !------------------------------------------------------------

    ! Sod / Riemann-problem initial condition.
    ! The tube axis makes angle theta_deg with the +x axis (the grid is
    ! rotated rigidly about the ORIGIN by the same angle in main).
    ! Axial coordinate of a point:  x' = x*cos(theta) + y*sin(theta).
    ! Left state (rhoL, uL, PL) where x' < xsplit, right state otherwise;
    ! uL/uR are velocities ALONG the tube axis.
    subroutine initialize_Sod(ugrid, BigU, gamma, rhoL, uL, PL, rhoR, uR, PR, xsplit, theta_deg)
        implicit none
        type(grid_t)      :: ugrid
        real(8), intent(in)  :: gamma, rhoL, uL, PL, rhoR, uR, PR, xsplit, theta_deg
        real(8), intent(out) :: BigU(ne,ugrid%nel)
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
            BigU(4,i) = E
        end do
    end subroutine initialize_Sod

    subroutine initialize_Ramp(ugrid, BigU, r0, P0, gamma, M)
        implicit none
        type(grid_t)      :: ugrid
        real(8), intent(in)  :: r0, P0, gamma, M
        real(8), intent(out) :: BigU(ne,ugrid%nel)
        real(8) :: r(ugrid%nel), p(ugrid%nel), u(ugrid%nel), v(ugrid%nel), velmag(ugrid%nel), c(ugrid%nel), E(ugrid%nel), x(ugrid%nel)
        integer :: i, nel

        x(:) = ugrid%xce(1,:)
        nel  = ugrid%nel

        ! Ramp
        do i = 1, nel
            r(i) = r0
            p(i) = P0
            c(i) = sqrt(gamma*p(i) / r(i))
            u(i) = M*c(i)
            v(i) = 0.0d0
            velmag(i) = sqrt(u(i)**2 + v(i)**2)
            E(i) = p(i)/(gamma-1.0d0) + 0.5d0*r(i)*velmag(i)**2
            BigU(1,i) = r(i)
            BigU(2,i) = r(i)*u(i)
            BigU(3,i) = r(i)*v(i)
            BigU(4,i) = E(i)
        end do
    end subroutine initialize_Ramp

    ! Taylor-Green vortex, quarter-domain form on [0,Lx] x [0,Lx]
    ! (square domain assumed; k = pi/Lx):
    !   u =  U0 sin(kx) cos(ky)
    !   v = -U0 cos(kx) sin(ky)
    !   p =  P0 + rho0 U0^2/4 * (cos 2kx + cos 2ky)
    ! with U0 = M * a0. The normal velocity AND the shear stress vanish
    ! on all four boundaries, so the existing slip-wall ghosts (ftype 1,
    ! reflect normal velocity) are exactly the TG symmetry conditions —
    ! no new BC code. Exact incompressible decay for constant nu=mu/rho:
    ! full NS: KE(t) = KE(0) exp(-4 nu k^2 t); the thin-layer operator
    ! decays at (14/3) nu k^2 instead (its spurious cross-term stress).
    subroutine initialize_TG(ugrid, BigU, gamma, r0, P0, M, Lx)
        implicit none
        type(grid_t)      :: ugrid
        real(8), intent(in)  :: gamma, r0, P0, M, Lx
        real(8), intent(out) :: BigU(ne,ugrid%nel)
        real(8) :: kw, a0, U0, x, y, u, v, p
        integer :: i

        kw = 4.0d0*atan(1.0d0) / Lx        ! pi / Lx
        a0 = sqrt(gamma * P0 / r0)
        U0 = M * a0

        do i = 1, ugrid%nel
            x = ugrid%xce(1,i)
            y = ugrid%xce(2,i)
            u = U0 * sin(kw*x) * cos(kw*y)
            v = -U0 * cos(kw*x) * sin(kw*y)
            p    = P0 + 0.25d0 * r0 * U0**2 * (cos(2.0d0*kw*x) + cos(2.0d0*kw*y))
            BigU(1,i) = r0
            BigU(2,i) = r0 * u
            BigU(3,i) = r0 * v
            BigU(4,i) = p/(gamma-1.0d0) + 0.5d0*r0*(u**2 + v**2)
        end do
    end subroutine initialize_TG

    subroutine initialize_cyl(ugrid, BigU, r0, P0, gamma, M)
        implicit none
        type(grid_t)      :: ugrid
        real(8), intent(in)  :: r0, P0, gamma, M
        real(8), intent(out) :: BigU(ne,ugrid%nel)
        real(8) :: r(ugrid%nel), p(ugrid%nel), u(ugrid%nel), v(ugrid%nel), velmag(ugrid%nel), c(ugrid%nel), E(ugrid%nel)
        integer :: i, nel

        nel = ugrid%nel

        ! Cylinder
        do i = 1, nel
            r(i) = r0
            p(i) = P0
            c(i) = sqrt(gamma*p(i) / r(i))
            u(i) = M*c(i)
            v(i) = 0.0d0
            velmag(i) = sqrt(u(i)**2 + v(i)**2)
            E(i) = p(i)/(gamma-1.0d0) + 0.5d0*r(i)*velmag(i)**2
            BigU(1,i) = r(i)
            BigU(2,i) = r(i)*u(i)
            BigU(3,i) = r(i)*v(i)
            BigU(4,i) = E(i)
        end do
    end subroutine initialize_cyl

end module
