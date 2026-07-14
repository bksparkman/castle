module initial_cond
    use makegrid
    implicit none

    contains

    !------------------------------------------------------------
    !
    ! Initialize the vector of conservative variables U
    !
    !------------------------------------------------------------
    subroutine initialize_SS(ugrid, U, r0, P0, gamma)
        implicit none
        type(UGridType)      :: ugrid
        real(8), intent(in)  :: r0, P0, gamma
        real(8), intent(out) :: U(4,ugrid%nc)
        real(8) :: r(ugrid%nc), P(ugrid%nc), uvel(ugrid%nc), vvel(ugrid%nc), velmag(ugrid%nc), E(ugrid%nc), x(ugrid%nc)
        integer :: i, nc

        x(:) = ugrid%xce(1,:)
        nc   = ugrid%nc

        ! Sod Shock Tube
        do i = 1, nc
            if (x(i) < 0.50d0) then
                r(i) = r0
                P(i) = P0
            else
                r(i) = 2.0d0 * r0
                P(i) = 2.0d0 * P0
            end if
            uvel(i) = 0.0d0
            vvel(i) = 0.0d0
            velmag(i) = sqrt(uvel(i)**2 + vvel(i)**2)
            E(i) = P(i)/(gamma-1.0d0) + 0.5d0*r(i)*velmag(i)**2
            U(1,i) = r(i)
            U(2,i) = r(i)*uvel(i)
            U(3,i) = r(i)*vvel(i)
            U(4,i) = E(i)
        end do
    end subroutine initialize_SS

    subroutine initialize_Ramp(ugrid, U, r0, P0, gamma, M)
        implicit none
        type(UGridType)      :: ugrid
        real(8), intent(in)  :: r0, P0, gamma, M
        real(8), intent(out) :: U(4,ugrid%nc)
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
        real(8), intent(out) :: U(4,ugrid%nc)
        real(8) :: r(ugrid%nc), P(ugrid%nc), uvel(ugrid%nc), vvel(ugrid%nc), velmag(ugrid%nc), c(ugrid%nc), E(ugrid%nc), x(ugrid%nc)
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
