!======================================================================
! check_visc: viscous-flux validation (Stage 6).
!
! Test 1 — Linear exactness (interior faces).
!   With a linear velocity field and uniform temperature the stress
!   tensor is constant, and both gradient ingredients (WLSQ cell
!   gradients, compact face difference) are exact for linear fields,
!   so the M-contraction flux on every INTERIOR face must equal the
!   analytic (tau.n, u.tau.n) to machine precision. Boundary faces are
!   excluded: slip-wall ghosts mirror the state (symmetry physics), so
!   feeding them a non-symmetric linear field is a BC mismatch, not a
!   flux bug.
!
! Test 2 — Taylor-Green dissipation attribution.
!   One viscFlux evaluation on the exact TG field (no time stepping).
!   The discrete kinetic-energy dissipation rate is
!       dKE/dt = sum_f Fv_mom(f) . (u_CL - u_CR)
!   (from res(CL) += Fv, res(CR) -= Fv and dKE = u . d(rho u)).
!   Exact rates: full NS -> -4 nu k^2 KE, thin-layer -> -(14/3) nu k^2 KE.
!   The sum is split into interior and boundary faces at two grid
!   resolutions: the interior part should sit within O((k dx)^2) of
!   exact, and the boundary-face excess should shrink under refinement
!   (one-sided tangential gradients at walls are O(dx)).
!
! Build (after .\build.ps1, from src\):
!   gfortran -O2 -ffree-line-length-none -J build -I build -c check_visc.f90 -o build\check_visc.o
!   gfortran build\makegrid.o build\initial_cond.o build\gradient.o build\viscflux.o build\muscl.o build\Flux2D.o build\check_visc.o -o check_visc.exe
!======================================================================
program check_visc
    use makegrid
    use gradient_lsq
    use visc_fluxes
    use initial_cond
    use TwoD_SS
    implicit none

    real(8), parameter :: pi    = 3.14159265358979d0
    real(8), parameter :: gam   = 1.4d0
    real(8), parameter :: mu0   = 2.0d0
    real(8), parameter :: Prn   = 0.71d0
    real(8), parameter :: r0    = 1.0d0
    real(8), parameter :: P0    = 1.0d5
    real(8), parameter :: Mach  = 0.1d0

    call test_linear(48)
    print '(A)', ''
    call test_tg(64, 2)
    call test_tg(128, 2)
    print '(A)', ''
    call test_tg(64, 1)
    call test_tg(128, 1)

contains

    subroutine build_square(N, ugrid, face, fconn, lsq)
        integer, intent(in) :: N
        type(UGridType),   intent(out) :: ugrid
        type(FaceType),    intent(out) :: face
        type(FaceConn),    intent(out) :: fconn
        type(LSQGradType), intent(out) :: lsq
        type(GridType) :: grid
        integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)

        call square_grid(grid, N, N, pi, pi, ftype_i, ftype_j, zn_i, zn_j)
        call unwrapgrid(grid, ugrid)
        call faceinfo(grid, ugrid, face, zn_i, zn_j, ftype_i, ftype_j)
        call faceconncart(grid, ugrid, face, fconn)
        call lsq_grad_setup(ugrid, face, fconn, lsq)
    end subroutine build_square

    !------------------------------------------------------------------
    ! Linear velocity field, uniform T: constant stress, exact flux
    ! expected on interior faces.
    !------------------------------------------------------------------
    subroutine test_linear(N)
        integer, intent(in) :: N
        type(UGridType)   :: ugrid
        type(FaceType)    :: face
        type(FaceConn)    :: fconn
        type(LSQGradType) :: lsq
        real(8), allocatable :: U(:,:), Ug(:,:), Fv(:,:)
        real(8) :: au,bu,cu, av,bv,cv, T0, P, uvel, vvel, x, y
        real(8) :: lam, txx, tyy, txy, uf, vf, Fex(neq), err
        integer :: c, f, CL, CR

        call build_square(N, ugrid, face, fconn, lsq)
        allocate(U(neq,ugrid%nc), Ug(neq,ugrid%nf), Fv(neq,ugrid%nf))

        au = 1.0d0; bu = 2.0d0; cu = 3.0d0     ! u = au + bu*x + cu*y
        av = 4.0d0; bv = 5.0d0; cv = 6.0d0     ! v = av + bv*x + cv*y
        T0 = 300.0d0
        do c = 1, ugrid%nc
            x = ugrid%xce(1,c);  y = ugrid%xce(2,c)
            uvel = au + bu*x + cu*y
            vvel = av + bv*x + cv*y
            P    = r0 * Rgas * T0
            U(1,c) = r0
            U(2,c) = r0*uvel
            U(3,c) = r0*vvel
            U(4,c) = P/(gam-1.0d0) + 0.5d0*r0*(uvel**2 + vvel**2)
        end do
        Ug(:,:) = 0.0d0   ! boundary faces excluded from the check

        call viscFlux(ugrid, face, fconn, lsq, U, Ug, gam, 0, mu0, Prn, 2, Fv)

        lam = -2.0d0/3.0d0*mu0
        txx = 2.0d0*mu0*bu + lam*(bu+cv)
        tyy = 2.0d0*mu0*cv + lam*(bu+cv)
        txy = mu0*(cu+bv)

        err = 0.0d0
        do f = 1, ugrid%nf
            if (face%ftype(f) /= 0) cycle
            CL = fconn%CL(f);  CR = fconn%CR(f)
            uf = 0.5d0*(U(2,CL)/U(1,CL) + U(2,CR)/U(1,CR))
            vf = 0.5d0*(U(3,CL)/U(1,CL) + U(3,CR)/U(1,CR))
            Fex(1) = 0.0d0
            Fex(2) = txx*face%nx(f) + txy*face%ny(f)
            Fex(3) = txy*face%nx(f) + tyy*face%ny(f)
            Fex(4) = (uf*txx + vf*txy)*face%nx(f) + (uf*txy + vf*tyy)*face%ny(f)
            err = max(err, maxval(abs(Fv(:,f)/face%Sf(f) - Fex)))
        end do

        if (err < 1.0d-9) then
            print '(A,I0,A,ES10.2,A)', 'ok   linear field: interior viscous flux exact (N=', &
                  N, ', Linf err = ', err, ' )'
        else
            print '(A,I0,A,ES10.2,A)', 'BAD  linear field: interior viscous flux NOT exact (N=', &
                  N, ', Linf err = ', err, ' )'
        end if
    end subroutine test_linear

    !------------------------------------------------------------------
    ! TG dissipation attribution, one flux evaluation on the exact IC.
    !------------------------------------------------------------------
    subroutine test_tg(N, imode)
        integer, intent(in) :: N, imode
        type(UGridType)   :: ugrid
        type(FaceType)    :: face
        type(FaceConn)    :: fconn
        type(LSQGradType) :: lsq
        real(8), allocatable :: U(:,:), Ug(:,:), Fv(:,:)
        real(8) :: ke, rate_int, rate_bnd, rate_exact, contrib
        real(8) :: uL(2), uR(2), nu
        integer :: f, CL, CR
        character(len=10) :: mname

        call build_square(N, ugrid, face, fconn, lsq)
        allocate(U(neq,ugrid%nc), Ug(neq,ugrid%nf), Fv(neq,ugrid%nf))

        call initialize_TG(ugrid, U, gam, r0, P0, Mach, pi)
        call makeghosts(ugrid, face, fconn, U, gam, Ug, Mach, r0, P0, 0.0d0)
        call viscFlux(ugrid, face, fconn, lsq, U, Ug, gam, 0, mu0, Prn, imode, Fv)

        ke = sum(0.5d0*(U(2,:)**2 + U(3,:)**2)/U(1,:)*ugrid%vol(:))
        nu = mu0 / r0
        if (imode == 2) then
            rate_exact = -4.0d0*nu*ke          ! k = pi/Lx = 1
            mname = 'full NS   '
        else
            rate_exact = -14.0d0/3.0d0*nu*ke
            mname = 'thin-layer'
        end if

        rate_int = 0.0d0
        rate_bnd = 0.0d0
        do f = 1, ugrid%nf
            CL = fconn%CL(f)
            CR = fconn%CR(f)
            uL = U(2:3,CL)/U(1,CL)
            if (face%ftype(f) == 0) then
                uR = U(2:3,CR)/U(1,CR)
                contrib = dot_product(Fv(2:3,f), uL - uR)
                rate_int = rate_int + contrib
            else
                contrib = dot_product(Fv(2:3,f), uL)
                rate_bnd = rate_bnd + contrib
            end if
        end do

        print '(A,A,I4,A,3ES13.5)', mname, ' N=', N, &
              '  dKE/dt exact / interior / boundary: ', rate_exact, rate_int, rate_bnd
        print '(A,F8.3,A,F8.3,A)', '             interior error = ', &
              100.0d0*(rate_int - rate_exact)/rate_exact, &
              ' %,  boundary excess = ', 100.0d0*rate_bnd/rate_exact, ' %'
    end subroutine test_tg

end program check_visc
