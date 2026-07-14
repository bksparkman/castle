!======================================================================
! check_viscjac: viscous implicit Jacobian ingredients (Stage 7).
!
! Test 1 — N = dW/dU by central finite differences.
!   W = (rho, u, v, T) as a function of U = (rho, rho u, rho v, E) is
!   smooth, so visc_N_matrix must match central FD to ~sqrt(eps)
!   accuracy at a generic state.
!
! Test 2 — Frozen-coefficient face Jacobian by central FD.
!   The compact (thin-layer) face flux with the M matrices FROZEN,
!       Fv_c(UL, UR) = Mn * (W(UR) - W(UL)) / ds ,
!   is linear in W, so its exact Jacobians are -Mn*N(UL)/ds and
!   +Mn*N(UR)/ds — the matrices add_visc_jacobians folds into Ap/Am
!   (with the signs for F_total = F - Fv). Check both sides by FD.
!
! Build (after .\build.ps1, from src\):
!   gfortran -O2 -ffree-line-length-none -J build -I build -c check_viscjac.f90 -o build\check_viscjac.o
!   gfortran build\makegrid.o build\gradient.o build\viscflux.o build\check_viscjac.o -o check_viscjac.exe
!======================================================================
program check_viscjac
    use makegrid
    use visc_fluxes
    implicit none

    real(8), parameter :: gam = 1.4d0
    real(8), parameter :: Prn = 0.71d0

    call test_N()
    call test_face_jacobian()

contains

    ! W(U) mapping used by the viscous terms
    function primW(Uc) result(W)
        real(8), intent(in) :: Uc(neq)
        real(8) :: W(neq), P
        W(1) = Uc(1)
        W(2) = Uc(2)/Uc(1)
        W(3) = Uc(3)/Uc(1)
        P    = (gam-1.0d0)*(Uc(4) - 0.5d0*(Uc(2)**2 + Uc(3)**2)/Uc(1))
        W(4) = P / (Uc(1)*Rgas)
    end function primW

    subroutine test_N()
        real(8) :: Uc(neq), N(neq,neq), Nfd(neq,neq)
        real(8) :: Up(neq), Um(neq), h, err
        integer :: k

        ! Generic state: rho=0.7, u=310, v=-120, T=520 K
        Uc(1) = 0.7d0
        Uc(2) = 0.7d0*310.0d0
        Uc(3) = 0.7d0*(-120.0d0)
        Uc(4) = 0.7d0*Rgas*520.0d0/(gam-1.0d0) + 0.5d0*0.7d0*(310.0d0**2+120.0d0**2)

        call visc_N_matrix(Uc, gam, N)

        do k = 1, neq
            h = 1.0d-6 * max(abs(Uc(k)), 1.0d0)
            Up = Uc;  Up(k) = Up(k) + h
            Um = Uc;  Um(k) = Um(k) - h
            Nfd(:,k) = (primW(Up) - primW(Um)) / (2.0d0*h)
        end do

        err = maxval(abs(N - Nfd)) / maxval(abs(Nfd))
        if (err < 1.0d-6) then
            print '(A,ES10.2)', 'ok   N = dW/dU matches central FD, rel Linf err = ', err
        else
            print '(A,ES10.2)', 'BAD  N = dW/dU does NOT match FD,  rel Linf err = ', err
        end if
    end subroutine test_N

    subroutine test_face_jacobian()
        real(8) :: ULc(neq), URc(neq), nx, ny, ds
        real(8) :: uf, vf, Tf, mu, lam, kcond
        real(8) :: Mxx(neq,neq), Mxy(neq,neq), Myx(neq,neq), Myy(neq,neq)
        real(8) :: Mn(neq,neq), NL(neq,neq), NR(neq,neq)
        real(8) :: JL(neq,neq), JR(neq,neq), JLfd(neq,neq), JRfd(neq,neq)
        real(8) :: Up(neq), Um(neq), h, errL, errR
        integer :: k

        ! Two nearby but distinct states across a skewed face
        ULc(1) = 0.9d0
        ULc(2) = 0.9d0*250.0d0
        ULc(3) = 0.9d0*40.0d0
        ULc(4) = 0.9d0*Rgas*400.0d0/(gam-1.0d0) + 0.5d0*0.9d0*(250.0d0**2+40.0d0**2)
        URc(1) = 0.8d0
        URc(2) = 0.8d0*300.0d0
        URc(3) = 0.8d0*(-60.0d0)
        URc(4) = 0.8d0*Rgas*450.0d0/(gam-1.0d0) + 0.5d0*0.8d0*(300.0d0**2+60.0d0**2)
        nx = 0.8d0;  ny = 0.6d0
        ds = 3.0d-4

        ! Frozen face coefficients (exactly as add_visc_jacobians builds them)
        uf = 0.5d0*(ULc(2)/ULc(1) + URc(2)/URc(1))
        vf = 0.5d0*(ULc(3)/ULc(1) + URc(3)/URc(1))
        Tf = 0.5d0*(primT(ULc) + primT(URc))
        mu    = viscosity(Tf, 1, 0.0d0)
        lam   = -2.0d0/3.0d0*mu
        kcond = mu*gam*Rgas/((gam-1.0d0)*Prn)
        call visc_M_matrices(uf, vf, mu, lam, kcond, Mxx, Mxy, Myx, Myy)
        Mn = Mxx*nx*nx + (Mxy+Myx)*nx*ny + Myy*ny*ny

        call visc_N_matrix(ULc, gam, NL)
        call visc_N_matrix(URc, gam, NR)
        JL = -matmul(Mn, NL)/ds        ! dFv_c/dUL
        JR =  matmul(Mn, NR)/ds        ! dFv_c/dUR

        do k = 1, neq
            h = 1.0d-5 * max(abs(ULc(k)), 1.0d0)
            Up = ULc;  Up(k) = Up(k) + h
            Um = ULc;  Um(k) = Um(k) - h
            JLfd(:,k) = matmul(Mn, primW(Up) - primW(Um)) * (-1.0d0) / (2.0d0*h*ds)

            h = 1.0d-5 * max(abs(URc(k)), 1.0d0)
            Up = URc;  Up(k) = Up(k) + h
            Um = URc;  Um(k) = Um(k) - h
            JRfd(:,k) = matmul(Mn, primW(Up) - primW(Um)) / (2.0d0*h*ds)
        end do

        errL = maxval(abs(JL - JLfd)) / maxval(abs(JLfd))
        errR = maxval(abs(JR - JRfd)) / maxval(abs(JRfd))
        if (max(errL, errR) < 1.0d-6) then
            print '(A,2ES10.2)', 'ok   frozen-M face Jacobians match FD, rel errs = ', errL, errR
        else
            print '(A,2ES10.2)', 'BAD  frozen-M face Jacobians vs FD,    rel errs = ', errL, errR
        end if
    end subroutine test_face_jacobian

    function primT(Uc) result(T)
        real(8), intent(in) :: Uc(neq)
        real(8) :: T, W(neq)
        W = primW(Uc)
        T = W(4)
    end function primT

end program check_viscjac
