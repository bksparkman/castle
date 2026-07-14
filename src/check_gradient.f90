!======================================================================
! check_gradient: weighted least-squares gradient validation (Stage 5).
!
! Two tests per grid:
!
!  1) Linear exactness. f = 1.7 + 2x + 3y. An LSQ gradient is exact
!     for linear fields on ANY grid, however skewed — so the recovered
!     gradient must equal (2,3) to machine precision. This isolates
!     the algebra (weights, normal matrix, RHS assembly) from
!     discretization error.
!
!  2) Quadratic recovery. f = 0.5*(x^2 + y^2), exact grad = (x, y).
!     A compact-stencil gradient is NOT exact for quadratics on skewed
!     grids; the correct statement is that the error -> 0 with grid
!     refinement (O(h) worst case at one-sided/skewed stencils, O(h^2)
!     on symmetric interior stencils). So each grid is run at two
!     resolutions (fine = coarse doubled, preserving the stretching
!     distribution) and the observed convergence order is checked.
!
! Grids: uniform square (baseline), 15-deg ramp (skewed), cylinder
! fan with radial stretching (curvilinear + stretched).
!
! Build (after .\build.ps1, from src\):
!   gfortran -O2 -ffree-line-length-none -J build -I build -c gradient.f90 -o build\gradient.o
!   gfortran -O2 -ffree-line-length-none -J build -I build -c check_gradient.f90 -o build\check_gradient.o
!   gfortran build\makegrid.o build\gradient.o build\check_gradient.o -o check_gradient.exe
!======================================================================
program check_gradient
    use makegrid
    use gradient_lsq
    implicit none

    integer :: nfail
    real(8) :: elin, einf_c, el2_c, eint_c
    real(8) :: einf_f, el2_f, eint_f
    real(8) :: dum1, dum2
    real(8), parameter :: tol_lin   = 1.0d-10
    real(8), parameter :: min_order = 0.8d0

    nfail = 0

    !------------------------------------------------------------------
    print '(A)', '===== Grid 1: uniform square 40x40 (baseline sanity) ====='
    call run_case(1, 40, 40, 1.0d0, elin, einf_c, el2_c, eint_c)
    call report_linear('square 40x40', elin, tol_lin, nfail)
    print '(A,3ES12.4)', '  quadratic errors (Linf all / Linf interior / L2): ', &
          einf_c, eint_c, el2_c

    !------------------------------------------------------------------
    print '(A)', ''
    print '(A)', '===== Grid 2: 15-deg ramp (Lx=1, Ly=0.25), 60x30 -> 120x60 ====='
    call run_case(2, 60, 30, 1.0d0, elin, einf_c, el2_c, eint_c)
    call report_linear('ramp 60x30 ', elin, tol_lin, nfail)
    call run_case(2, 120, 60, 1.0d0, dum1, einf_f, el2_f, eint_f)
    call report_linear('ramp 120x60', dum1, tol_lin, nfail)
    call report_quadratic('ramp', einf_c, eint_c, el2_c, einf_f, eint_f, el2_f, &
                          min_order, nfail)

    !------------------------------------------------------------------
    print '(A)', ''
    print '(A)', '===== Grid 3: cylinder fan (R=0.1, Rout=0.25/0.4, 175 deg,' // &
                 ' radial stretch), 60x40 -> 120x80 ====='
    ! sf_fine = sqrt(sf_coarse) keeps the same physical radial point
    ! distribution when Ny doubles (sf^Ny invariant), so the two grids
    ! form a genuine refinement pair.
    call run_case(3, 60, 40, 1.10d0, elin, einf_c, el2_c, eint_c)
    call report_linear('cyl 60x40  ', elin, tol_lin, nfail)
    call run_case(3, 120, 80, sqrt(1.10d0), dum2, einf_f, el2_f, eint_f)
    call report_linear('cyl 120x80 ', dum2, tol_lin, nfail)
    call report_quadratic('cylinder', einf_c, eint_c, el2_c, einf_f, eint_f, el2_f, &
                          min_order, nfail)

    !------------------------------------------------------------------
    print '(A)', ''
    if (nfail == 0) then
        print '(A)', 'check_gradient: PASS (linear fields exact on all grids;' // &
                     ' quadratic gradient converges on ramp and cylinder)'
    else
        print '(A,I0,A)', 'check_gradient: FAIL (', nfail, ' checks failed)'
        stop 1
    end if

contains

    !------------------------------------------------------------------
    ! Build one grid, run both fields, return the error measures.
    !   elin : Linf error of grad(1.7 + 2x + 3y) vs (2,3), all cells
    !   einf : Linf error of grad(0.5(x^2+y^2)) vs (x,y), all cells
    !   el2  : volume-weighted L2 of the same
    !   eint : Linf over interior cells only (2..Nx-1, 2..Ny-1) —
    !          separates one-sided boundary stencils from the interior
    !------------------------------------------------------------------
    subroutine run_case(gridkind, Nx, Ny, sf, elin, einf, el2, eint)
        integer, intent(in)  :: gridkind, Nx, Ny
        real(8), intent(in)  :: sf
        real(8), intent(out) :: elin, einf, el2, eint

        type(GridType)    :: grid
        type(UGridType)   :: ugrid
        type(FaceType)    :: face
        type(FaceConn)    :: fconn
        type(LSQGradType) :: lsq
        integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)
        real(8), allocatable :: f(:), grad(:,:)
        integer :: c, nc
        real(8) :: x, y, ex, ey, err, vsum, esum
        logical :: interior

        select case (gridkind)
        case (1)
            call square_grid(grid, Nx, Ny, 1.0d0, 1.0d0, ftype_i, ftype_j, zn_i, zn_j)
        case (2)
            call ramp_grid(grid, Nx, Ny, 1.0d0, 0.25d0, 15.0d0, ftype_i, ftype_j, zn_i, zn_j)
        case (3)
            call cylinder_grid(grid, Nx, Ny, 0.1d0, 0.25d0, 0.4d0, 175.0d0, sf, &
                               ftype_i, ftype_j, zn_i, zn_j)
        end select

        call unwrapgrid(grid, ugrid)
        call faceinfo(grid, ugrid, face, zn_i, zn_j, ftype_i, ftype_j)
        call faceconncart(grid, ugrid, face, fconn)
        call lsq_grad_setup(ugrid, face, fconn, lsq)

        nc = ugrid%nc
        allocate(f(nc), grad(ngdim, nc))

        !--- linear field: exact recovery expected -----------------
        do c = 1, nc
            f(c) = 1.7d0 + 2.0d0*ugrid%xce(1,c) + 3.0d0*ugrid%xce(2,c)
        end do
        call lsq_grad_scalar(ugrid, face, fconn, lsq, f, grad)
        elin = 0.0d0
        do c = 1, nc
            err  = sqrt((grad(1,c) - 2.0d0)**2 + (grad(2,c) - 3.0d0)**2)
            elin = max(elin, err)
        end do

        !--- quadratic field: f = 0.5(x^2+y^2), grad = (x,y) -------
        do c = 1, nc
            f(c) = 0.5d0*(ugrid%xce(1,c)**2 + ugrid%xce(2,c)**2)
        end do
        call lsq_grad_scalar(ugrid, face, fconn, lsq, f, grad)

        einf = 0.0d0;  eint = 0.0d0
        esum = 0.0d0;  vsum = 0.0d0
        do c = 1, nc
            x  = ugrid%xce(1,c)
            y  = ugrid%xce(2,c)
            ex = grad(1,c) - x
            ey = grad(2,c) - y
            err = sqrt(ex*ex + ey*ey)

            einf = max(einf, err)
            esum = esum + ugrid%vol(c)*err*err
            vsum = vsum + ugrid%vol(c)

            interior = (ugrid%ic(c) > 1 .and. ugrid%ic(c) < Nx .and. &
                        ugrid%jc(c) > 1 .and. ugrid%jc(c) < Ny)
            if (interior) eint = max(eint, err)
        end do
        el2 = sqrt(esum/vsum)

        deallocate(f, grad)
    end subroutine run_case

    subroutine report_linear(label, elin, tol, nfail)
        character(*), intent(in) :: label
        real(8), intent(in)      :: elin, tol
        integer, intent(inout)   :: nfail
        if (elin <= tol) then
            print '(A,A,A,ES10.2,A)', '  ok   linear field exact on ', label, &
                  '  (Linf err = ', elin, ' )'
        else
            print '(A,A,A,ES10.2,A)', '  BAD  linear field NOT exact on ', label, &
                  '  (Linf err = ', elin, ' )'
            nfail = nfail + 1
        end if
    end subroutine report_linear

    subroutine report_quadratic(label, einf_c, eint_c, el2_c, einf_f, eint_f, el2_f, &
                                min_order, nfail)
        character(*), intent(in) :: label
        real(8), intent(in)      :: einf_c, eint_c, el2_c, einf_f, eint_f, el2_f
        real(8), intent(in)      :: min_order
        integer, intent(inout)   :: nfail
        real(8) :: p_inf, p_int, p_l2

        p_inf = log(einf_c/einf_f)/log(2.0d0)
        p_int = log(eint_c/eint_f)/log(2.0d0)
        p_l2  = log(el2_c/el2_f)/log(2.0d0)

        print '(A)',          '  quadratic f = 0.5(x^2+y^2), errors vs analytic (x,y):'
        print '(A,2ES12.4,A,F6.2)', '    Linf (all cells)      coarse/fine: ', &
              einf_c, einf_f, '   order = ', p_inf
        print '(A,2ES12.4,A,F6.2)', '    Linf (interior cells) coarse/fine: ', &
              eint_c, eint_f, '   order = ', p_int
        print '(A,2ES12.4,A,F6.2)', '    L2   (vol-weighted)   coarse/fine: ', &
              el2_c, el2_f, '   order = ', p_l2

        if (el2_f < el2_c .and. einf_f < einf_c .and. p_l2 >= min_order) then
            print '(A,A,A)', '  ok   ', label, ': gradient converges to analytic derivative'
        else
            print '(A,A,A,F6.2)', '  BAD  ', label, &
                  ': gradient does not converge as expected, L2 order = ', p_l2
            nfail = nfail + 1
        end if
    end subroutine report_quadratic

end program check_gradient
