module initial_cond
    use makegrid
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
    subroutine initialize_Sod(ugrid, U, gamma, rhoL, uL, PL, rhoR, uR, PR, xsplit, theta_deg)
        implicit none
        type(UGridType)      :: ugrid
        real(8), intent(in)  :: gamma, rhoL, uL, PL, rhoR, uR, PR, xsplit, theta_deg
        real(8), intent(out) :: U(neq,ugrid%nc)
        real(8) :: th, ct, st, xax, r, P, ua, uvel, vvel, E
        integer :: i

        th = theta_deg * atan(1.0d0) / 45.0d0     ! degrees to radians
        ct = cos(th)
        st = sin(th)

        do i = 1, ugrid%nc
            xax = ugrid%xce(1,i)*ct + ugrid%xce(2,i)*st
            if (xax < xsplit) then
                r  = rhoL
                P  = PL
                ua = uL
            else
                r  = rhoR
                P  = PR
                ua = uR
            end if
            uvel = ua * ct
            vvel = ua * st
            E = P/(gamma-1.0d0) + 0.5d0*r*(uvel**2 + vvel**2)
            U(1,i) = r
            U(2,i) = r*uvel
            U(3,i) = r*vvel
            U(4,i) = E
        end do
    end subroutine initialize_Sod

    subroutine initialize_Ramp(ugrid, U, r0, P0, gamma, M)
        implicit none
        type(UGridType)      :: ugrid
        real(8), intent(in)  :: r0, P0, gamma, M
        real(8), intent(out) :: U(neq,ugrid%nc)
        real(8) :: r(ugrid%nc), P(ugrid%nc), uvel(ugrid%nc), vvel(ugrid%nc), velmag(ugrid%nc), c(ugrid%nc), E(ugrid%nc), x(ugrid%nc)
        integer :: i, nc

        x(:) = ugrid%xce(1,:)
        nc   = ugrid%nc

        ! Ramp
        do i = 1, nc
            r(i) = r0
            P(i) = P0
            c(i) = sqrt(gamma*P(i) / r(i))
            uvel(i) = M*c(i)
            vvel(i) = 0.0d0
            velmag(i) = sqrt(uvel(i)**2 + vvel(i)**2)
            E(i) = P(i)/(gamma-1.0d0) + 0.5d0*r(i)*velmag(i)**2
            U(1,i) = r(i)
            U(2,i) = r(i)*uvel(i)
            U(3,i) = r(i)*vvel(i)
            U(4,i) = E(i)
        end do
    end subroutine initialize_Ramp

    subroutine initialize_cyl(ugrid, U, r0, P0, gamma, M)
        implicit none
        type(UGridType)      :: ugrid
        real(8), intent(in)  :: r0, P0, gamma, M
        real(8), intent(out) :: U(neq,ugrid%nc)
        real(8) :: r(ugrid%nc), P(ugrid%nc), uvel(ugrid%nc), vvel(ugrid%nc), velmag(ugrid%nc), c(ugrid%nc), E(ugrid%nc)
        integer :: i, nc

        nc = ugrid%nc

        ! Cylinder
        do i = 1, nc
            r(i) = r0
            P(i) = P0
            c(i) = sqrt(gamma*P(i) / r(i))
            uvel(i) = M*c(i)
            vvel(i) = 0.0d0
            velmag(i) = sqrt(uvel(i)**2 + vvel(i)**2)
            E(i) = P(i)/(gamma-1.0d0) + 0.5d0*r(i)*velmag(i)**2
            U(1,i) = r(i)
            U(2,i) = r(i)*uvel(i)
            U(3,i) = r(i)*vvel(i)
            U(4,i) = E(i)
        end do
    end subroutine initialize_cyl

end module
