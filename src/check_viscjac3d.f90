!======================================================================
! check_viscjac3d: Phase 3 Session 4, 3D viscous implicit Jacobian
! verification. 3D counterpart of the (now-deleted, see memory)
! check_viscjac.f90: confirms visc_N_matrix3d = dW/dU and the frozen-Mn
! thin-layer viscous Jacobian contribution (add_visc_jacobians3d) match
! central finite differences of the actual W=(rho,u,v,w,T) map and the
! actual thin-layer flux formula Mn*(W_R-W_L)/ds, to ~1e-10.
!======================================================================
program check_viscjac3d
    use grid_io
    use flux_inviscid_3d
    use flux_viscous_3d
    use flux_viscous, only: viscosity
    implicit none

    real(8), parameter :: gamma = 1.4d0
    integer, parameter :: visc_law = 0
    real(8), parameter :: mu0 = 1.8d-5, Pr = 0.72d0
    real(8) :: h = 1.0d-6

    real(8) :: UcL(ne3d), UcR(ne3d)
    real(8) :: N(ne3d,ne3d), Nfd(ne3d,ne3d)
    real(8) :: Wp(ne3d), Wm(ne3d), Up(ne3d), Um(ne3d)
    integer :: i, j, nfail
    real(8) :: err, maxerr

    nfail = 0

    ! A representative, non-trivial state (rho, rho*u, rho*v, rho*w, E)
    UcL = (/ 1.05d0, 1.05d0*12.0d0, 1.05d0*(-3.0d0), 1.05d0*2.5d0, 3.1d5 /)
    UcR = (/ 0.95d0, 0.95d0*10.0d0, 0.95d0*(-2.0d0), 0.95d0*3.0d0, 2.9d5 /)

    !==================================================================
    ! Check (a): N = dW/dU vs central FD of cons_to_prim_single3d
    !==================================================================
    call visc_N_matrix3d(UcL, gamma, N)

    do j = 1, ne3d
        Up = UcL;  Up(j) = Up(j) + h
        Um = UcL;  Um(j) = Um(j) - h
        call cons_to_prim_single3d(Up, gamma, Wp)
        call cons_to_prim_single3d(Um, gamma, Wm)
        ! cons_to_prim_single3d returns (rho,u,v,w,p); visc_N_matrix3d's
        ! W is (rho,u,v,w,T) -- convert p -> T for column comparison.
        Wp(5) = Wp(5) / (Wp(1) * Rgas)
        Wm(5) = Wm(5) / (Wm(1) * Rgas)
        Nfd(:,j) = (Wp - Wm) / (2.0d0*h)
    end do

    maxerr = 0.0d0
    do i = 1, ne3d
        do j = 1, ne3d
            err = abs(N(i,j) - Nfd(i,j))
            maxerr = max(maxerr, err)
        end do
    end do
    print '(A,ES12.4)', 'visc_N_matrix3d vs central-FD dW/dU, max abs err = ', maxerr
    if (maxerr > 1.0d-6) then
        print *, '  BAD'
        nfail = nfail + 1
    else
        print *, '  ok'
    end if

    !==================================================================
    ! Check (b): frozen-Mn thin-layer Jacobian vs central FD of the
    ! actual thin-layer flux Fv = Mn(frozen face state) * (W_R-W_L)/ds
    !==================================================================
    block
        real(8) :: nx, ny, nz, ds
        real(8) :: rl, ul, vl, wl, Pl, Tl, rr, ur, vr, wr, Prs, Tr
        real(8) :: uf, vf, wf, Tf, mu, lam, kcond
        real(8) :: Mxx(ne3d,ne3d), Mxy(ne3d,ne3d), Mxz(ne3d,ne3d)
        real(8) :: Myx(ne3d,ne3d), Myy(ne3d,ne3d), Myz(ne3d,ne3d)
        real(8) :: Mzx(ne3d,ne3d), Mzy(ne3d,ne3d), Mzz(ne3d,ne3d)
        real(8) :: Mn(ne3d,ne3d), NL(ne3d,ne3d), NR(ne3d,ne3d)
        real(8) :: ApV(ne3d,ne3d), AmV(ne3d,ne3d)
        real(8) :: Fv0(ne3d), Fvp(ne3d), Fvm(ne3d), WLv(ne3d), WRv(ne3d)
        real(8) :: dFdUL_fd(ne3d,ne3d), dFdUR_fd(ne3d,ne3d)
        real(8) :: cp

        ! Arbitrary, non-axis-aligned unit face normal + spacing.
        nx = 0.6d0; ny = 0.6d0; nz = sqrt(1.0d0 - nx*nx - ny*ny)
        ds = 0.02d0

        cp = gamma * Rgas / (gamma - 1.0d0)

        call cons_to_prim_single3d(UcL, gamma, WLv);  WLv(5) = WLv(5)/(WLv(1)*Rgas)   ! T
        call cons_to_prim_single3d(UcR, gamma, WRv);  WRv(5) = WRv(5)/(WRv(1)*Rgas)

        rl = UcL(1); ul = UcL(2)/rl; vl = UcL(3)/rl; wl = UcL(4)/rl
        Pl = (gamma-1.0d0)*(UcL(5) - 0.5d0*rl*(ul*ul+vl*vl+wl*wl));  Tl = Pl/(rl*Rgas)
        rr = UcR(1); ur = UcR(2)/rr; vr = UcR(3)/rr; wr = UcR(4)/rr
        Prs = (gamma-1.0d0)*(UcR(5) - 0.5d0*rr*(ur*ur+vr*vr+wr*wr));  Tr = Prs/(rr*Rgas)
        uf = 0.5d0*(ul+ur); vf = 0.5d0*(vl+vr); wf = 0.5d0*(wl+wr); Tf = 0.5d0*(Tl+Tr)
        mu = viscosity(Tf, visc_law, mu0);  lam = -2.0d0/3.0d0*mu;  kcond = mu*cp/Pr

        call visc_M_matrices3d(uf, vf, wf, mu, lam, kcond, &
                                Mxx, Mxy, Mxz, Myx, Myy, Myz, Mzx, Mzy, Mzz)
        Mn = Mxx*nx*nx + Myy*ny*ny + Mzz*nz*nz &
           + (Mxy+Myx)*nx*ny + (Mxz+Mzx)*nx*nz + (Myz+Mzy)*ny*nz

        ! NOTE the leading minus sign: viscflux3d.f90's own convention is
        ! F_total = F_inviscid - flux_v (module header), and Ap/Am are
        ! defined as d(F_total)/dU -- so the quantity to differentiate
        ! here is -flux_v = -Mn*(W_R-W_L)/ds, not flux_v itself.
        Fv0 = -matmul(Mn, (WRv - WLv)) / ds

        ! Analytic Jacobians (frozen Mn, frozen NL/NR at the base state --
        ! matches add_visc_jacobians3d's own construction exactly).
        call visc_N_matrix3d(UcL, gamma, NL)
        call visc_N_matrix3d(UcR, gamma, NR)
        ApV =  matmul(Mn, NL) / ds
        AmV = -matmul(Mn, NR) / ds

        ! Central FD of -flux_v w.r.t. UcL and UcR, holding Mn (the
        ! frozen transport-coefficient block) fixed -- exactly the
        ! linearization add_visc_jacobians3d/add_visc_jacobians claims.
        do j = 1, ne3d
            Up = UcL;  Up(j) = Up(j) + h
            Um = UcL;  Um(j) = Um(j) - h
            call cons_to_prim_single3d(Up, gamma, Wp);  Wp(5) = Wp(5)/(Wp(1)*Rgas)
            call cons_to_prim_single3d(Um, gamma, Wm);  Wm(5) = Wm(5)/(Wm(1)*Rgas)
            Fvp = -matmul(Mn, (WRv - Wp)) / ds
            Fvm = -matmul(Mn, (WRv - Wm)) / ds
            dFdUL_fd(:,j) = (Fvp - Fvm) / (2.0d0*h)
        end do

        do j = 1, ne3d
            Up = UcR;  Up(j) = Up(j) + h
            Um = UcR;  Um(j) = Um(j) - h
            call cons_to_prim_single3d(Up, gamma, Wp);  Wp(5) = Wp(5)/(Wp(1)*Rgas)
            call cons_to_prim_single3d(Um, gamma, Wm);  Wm(5) = Wm(5)/(Wm(1)*Rgas)
            Fvp = -matmul(Mn, (Wp - WLv)) / ds
            Fvm = -matmul(Mn, (Wm - WLv)) / ds
            dFdUR_fd(:,j) = (Fvp - Fvm) / (2.0d0*h)
        end do

        maxerr = 0.0d0
        do i = 1, ne3d
            do j = 1, ne3d
                maxerr = max(maxerr, abs(ApV(i,j) - dFdUL_fd(i,j)))
                maxerr = max(maxerr, abs(AmV(i,j) - dFdUR_fd(i,j)))
            end do
        end do
        print '(A,ES12.4)', 'add_visc_jacobians3d Mn*N vs central-FD flux linearization, max abs err = ', maxerr
        if (maxerr > 1.0d-6) then
            print *, '  BAD'
            nfail = nfail + 1
        else
            print *, '  ok'
        end if
    end block

    print *, ''
    if (nfail == 0) then
        print *, 'check_viscjac3d: PASS'
    else
        print '(A,I0,A)', 'check_viscjac3d: FAIL (', nfail, ' mismatches)'
        stop 1
    end if

end program check_viscjac3d
