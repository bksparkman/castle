!======================================================================
! check_flux: MSW1 inviscid-flux unit test (Stage 2).
!
! Grid: unit square, Nx=2, Ny=1 -> two cells, ONE interior face at
! x=0.5 with Sf=1, n=(1,0). Setting U(:,1)=left state, U(:,2)=right
! state makes that face an exact 1D two-state Riemann interface, and
! the returned F(:,face) can be checked against hand numbers.
!
! Test 0 (cons_to_prim_single): rho=2, u=10, v=-5, P=200
!   -> E = 200/0.4 + 0.5*2*(100+25) = 625;  W must be (2, 10, -5, 200).
!
! Test 1 (consistency, machine precision): both cells hold the SAME
!   state rho=1, u=100, v=50, P=1e5.  Steger-Warming splits satisfy
!   lambda+ + lambda- = lambda EXACTLY (the eps terms cancel), so
!   Ap+Am = A(U) and, by homogeneity F(U)=A(U)U, the face flux must be
!   the exact analytic flux:
!     E = 1e5/0.4 + 0.5*(100^2+50^2)      = 256250
!     F = (rho*un, rho*u*un+P, rho*v*un, (E+P)*un)
!       = (100, 110000, 5000, 35 625 000)
!
! Test 2 (supersonic right-running, shock-tube-like):
!   L: rho=1,    u=700, v=0, P=1e5 (c=374.2, M=1.87)
!   R: rho=0.01, u=700, v=0, P=100 (c=118.3, M=5.92)
!   All eigenvalues positive on both sides -> upwind flux = F(exact of L):
!     E_L = 1e5/0.4 + 0.5*700^2 = 495000
!     F   = (700, 590 000, 0, (495000+1e5)*700 = 416 500 000)
!
! Test 3 (supersonic left-running, mirror of Test 2 with u=-700):
!   upwind flux = F(exact of R):
!     E_R = 100/0.4 + 0.5*0.01*700^2 = 2700
!     F   = (-7, 5000, 0, (2700+100)*(-700) = -1 960 000)
!   This confirms the Am branch upwinds from the RIGHT state.
!
! Tolerance for Tests 2/3: exact one-sided upwinding only holds for the
! UNLIMITED split. The eigenvalue limiter (chapter Eq. 32, eps = 0.3*a
! with a the local sound speed -- required to keep stagnation regions
! physical, see MSW1) deliberately keeps every split eigenvalue away
! from zero, so ~0.6% of the LARGE state's flux leaks across the face
! even at these Mach numbers. Errors are therefore measured against the
! larger of the two exact flux scales with tol 2e-2: the limiter leakage
! (~6e-3) passes, while a wrong-side/sign/orientation bug is O(1) on
! that scale and still fails hard.
!
! Build (after .\build.ps1, from src\):
!   gfortran -O2 -ffree-line-length-none -J build -I build -c check_flux.f90 -o build\check_flux.o
!   gfortran build\makegrid.o build\initial_cond.o build\muscl.o build\Flux2D.o build\check_flux.o -o check_flux.exe
!======================================================================
program check_flux
    use makegrid
    use TwoD_SS
    implicit none

    type(GridType)  :: grid
    type(UGridType) :: ugrid
    type(FaceType)  :: face
    type(FaceConn)  :: fconn
    integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)

    real(8), allocatable :: U(:,:), Ug(:,:), F(:,:), Ap(:,:,:), Am(:,:,:)
    real(8) :: gamma, W(neq), Uc(neq), Fexp(neq), scale2
    integer :: i, fint, nfail

    gamma = 1.4d0
    nfail = 0

    call square_grid(grid, 2, 1, 1.0d0, 1.0d0, ftype_i, ftype_j, zn_i, zn_j)
    call unwrapgrid(grid, ugrid)
    call faceinfo(grid, ugrid, face, zn_i, zn_j, ftype_i, ftype_j)
    call faceconncart(grid, ugrid, face, fconn)

    ! locate the single interior face and confirm its geometry
    fint = 0
    do i = 1, ugrid%nf
        if (face%ftype(i) == 0) fint = i
    end do
    if (fint == 0 .or. ugrid%nif /= 1) then
        print '(A)', 'BAD: expected exactly one interior face'
        stop 1
    end if
    if (abs(face%Sf(fint)-1.0d0) > 1.0d-12 .or. abs(face%nx(fint)-1.0d0) > 1.0d-12 &
        .or. abs(face%ny(fint)) > 1.0d-12) then
        print '(A)', 'BAD: interior face is not Sf=1, n=(1,0)'
        stop 1
    end if
    print '(A,I2,A,I2,A,I2)', 'Interior face ', fint, ':  Sf=1, n=(1,0),  CL=', &
          fconn%CL(fint), '  CR=', fconn%CR(fint)

    allocate(U(neq, ugrid%nc), Ug(neq, ugrid%nf), F(neq, ugrid%nf))
    allocate(Ap(neq,neq,ugrid%nf), Am(neq,neq,ugrid%nf))

    !----------------------------------------------------------------
    ! Test 0: cons_to_prim_single round trip on a hand state
    !----------------------------------------------------------------
    print '(A)', ''
    print '(A)', '===== Test 0: cons_to_prim_single ====='
    Uc = prim_to_cons(2.0d0, 10.0d0, -5.0d0, 200.0d0, gamma)   ! E = 625
    call cons_to_prim_single(Uc, gamma, W)
    call check_vec('W = (rho,u,v,P)', W, (/2.0d0, 10.0d0, -5.0d0, 200.0d0/), 1.0d-12, nfail)

    !----------------------------------------------------------------
    ! Test 1: uniform state -> exact analytic flux (machine precision)
    !----------------------------------------------------------------
    print '(A)', ''
    print '(A)', '===== Test 1: uniform state (rho=1, u=100, v=50, P=1e5) ====='
    U(:,1) = prim_to_cons(1.0d0, 100.0d0, 50.0d0, 1.0d5, gamma)
    U(:,2) = U(:,1)
    call run_msw1(U, Ug, F, Ap, Am)
    Fexp = exact_flux(1.0d0, 100.0d0, 50.0d0, 1.0d5, gamma, 1.0d0, 0.0d0)  ! * Sf=1
    call check_vec('F(interior face)', F(:,fint), Fexp, 1.0d-12, nfail)

    !----------------------------------------------------------------
    ! Test 2: supersonic right-running two-state -> F = F_exact(UL)
    !----------------------------------------------------------------
    print '(A)', ''
    print '(A)', '===== Test 2: supersonic L/R states, u=+700 -> upwind from LEFT ====='
    U(:,1) = prim_to_cons(1.0d0,  700.0d0, 0.0d0, 1.0d5,  gamma)
    U(:,2) = prim_to_cons(0.01d0, 700.0d0, 0.0d0, 1.0d2,  gamma)
    call run_msw1(U, Ug, F, Ap, Am)
    Fexp = exact_flux(1.0d0, 700.0d0, 0.0d0, 1.0d5, gamma, 1.0d0, 0.0d0)
    ! error scale: larger of the two exact one-sided fluxes (see header)
    scale2 = maxval(max(abs(Fexp), &
             abs(exact_flux(0.01d0, 700.0d0, 0.0d0, 1.0d2, gamma, 1.0d0, 0.0d0))))
    call check_vec('F(interior face)', F(:,fint), Fexp, 2.0d-2, nfail, scale2)

    !----------------------------------------------------------------
    ! Test 3: supersonic left-running two-state -> F = F_exact(UR)
    !----------------------------------------------------------------
    print '(A)', ''
    print '(A)', '===== Test 3: supersonic L/R states, u=-700 -> upwind from RIGHT ====='
    U(:,1) = prim_to_cons(1.0d0,  -700.0d0, 0.0d0, 1.0d5,  gamma)
    U(:,2) = prim_to_cons(0.01d0, -700.0d0, 0.0d0, 1.0d2,  gamma)
    call run_msw1(U, Ug, F, Ap, Am)
    Fexp = exact_flux(0.01d0, -700.0d0, 0.0d0, 1.0d2, gamma, 1.0d0, 0.0d0)
    scale2 = maxval(max(abs(Fexp), &
             abs(exact_flux(1.0d0, -700.0d0, 0.0d0, 1.0d5, gamma, 1.0d0, 0.0d0))))
    call check_vec('F(interior face)', F(:,fint), Fexp, 2.0d-2, nfail, scale2)

    print '(A)', ''
    if (nfail == 0) then
        print '(A)', 'check_flux: PASS (MSW1 reproduces the hand-computed fluxes)'
    else
        print '(A,I0,A)', 'check_flux: FAIL (', nfail, ' mismatches)'
        stop 1
    end if

contains

    ! fill boundary ghosts by zero-order extrapolation, then call MSW1
    subroutine run_msw1(U, Ug, F, Ap, Am)
        real(8), intent(inout) :: U(:,:), Ug(:,:)
        real(8), intent(out)   :: F(:,:), Ap(:,:,:), Am(:,:,:)
        integer :: k
        Ug(:,:) = 0.0d0
        do k = ugrid%nif+1, ugrid%nf
            Ug(:,k) = U(:, fconn%CL(k))
        end do
        call MSW1(U, gamma, ugrid, face, fconn, F, 0.0d0, Ug, Ap, Am)
    end subroutine run_msw1

    function prim_to_cons(rho, u, v, P, gamma) result(Uc)
        real(8), intent(in) :: rho, u, v, P, gamma
        real(8) :: Uc(neq)
        Uc(1) = rho
        Uc(2) = rho*u
        Uc(3) = rho*v
        Uc(4) = P/(gamma-1.0d0) + 0.5d0*rho*(u*u + v*v)
    end function prim_to_cons

    ! exact 2D Euler flux projected on n (per unit face length)
    function exact_flux(rho, u, v, P, gamma, nx, ny) result(Fx)
        real(8), intent(in) :: rho, u, v, P, gamma, nx, ny
        real(8) :: Fx(neq), un, E
        un = u*nx + v*ny
        E  = P/(gamma-1.0d0) + 0.5d0*rho*(u*u + v*v)
        Fx(1) = rho*un
        Fx(2) = rho*u*un + P*nx
        Fx(3) = rho*v*un + P*ny
        Fx(4) = (E + P)*un
    end function exact_flux

    subroutine check_vec(label, got, want, tol, nfail, scale_in)
        character(*), intent(in) :: label
        real(8), intent(in)      :: got(neq), want(neq), tol
        integer, intent(inout)   :: nfail
        real(8), intent(in), optional :: scale_in
        real(8) :: err, scale
        integer :: k
        scale = max(1.0d0, maxval(abs(want)))
        if (present(scale_in)) scale = max(scale, scale_in)
        print '(A,A)',            '  component        computed              expected            rel.err   -- ', label
        do k = 1, neq
            err = abs(got(k) - want(k)) / scale
            if (err <= tol) then
                print '(A,I6,2ES22.13,ES12.2)', '  ok  ', k, got(k), want(k), err
            else
                print '(A,I6,2ES22.13,ES12.2)', '  BAD ', k, got(k), want(k), err
                nfail = nfail + 1
            end if
        end do
    end subroutine check_vec

end program check_flux
