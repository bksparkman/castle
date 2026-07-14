!======================================================================
! check_metrics: grid-metrics unit test (Stage 2).
!
! Test A: unit square [0,1]x[0,1] split into two quads (Nx=2, Ny=1).
!   Every face area, normal, centroid, and both cell volumes/centers
!   are compared against hand-computed values:
!     cells:  vol = 0.5, centers (0.25,0.5) and (0.75,0.5)
!     i-faces (len 1):  x=0 n=(-1,0) | x=0.5 n=(+1,0) | x=1 n=(+1,0)
!     j-faces (len 0.5): y=0 n=(0,-1) | y=1 n=(0,+1)
!   Also checks the interior face points CL -> CR.
!
! Test B: 45-degree ramp, Nx=3, Ny=2, Lx=3, Ly=2 (rs=1, re=2, slope=1).
!   Global cell 2 (i=2, j=1) is the first cell on the ramp; its corners
!   are (1,0), (2,1), (1,1), (2,1.5):
!     vol  = 0.75            (shoelace on the quad)
!     xc   = (1.5, 0.875)    (4-node average)
!     faceB: nodes (1,0)-(2,1):   Sf=sqrt(2),    n=( 1,-1)/sqrt(2)  (outward)
!     faceT: nodes (1,1)-(2,1.5): Sf=sqrt(1.25), n=(-0.5,1)/sqrt(1.25)
!     faceL: nodes (1,0)-(1,1):   Sf=1,          n=( 1, 0)
!     faceR: nodes (2,1)-(2,1.5): Sf=0.5,        n=( 1, 0)
!
! Build (after .\build.ps1, from src\):
!   gfortran -O2 -ffree-line-length-none -J build -I build -c check_metrics.f90 -o build\check_metrics.o
!   gfortran build\makegrid.o build\check_metrics.o -o check_metrics.exe
!======================================================================
program check_metrics
    use makegrid
    implicit none
    integer :: nfail

    nfail = 0
    call test_square(nfail)
    call test_ramp(nfail)

    print '(A)', ''
    if (nfail == 0) then
        print '(A)', 'check_metrics: PASS (all hand-computed metrics match)'
    else
        print '(A,I0,A)', 'check_metrics: FAIL (', nfail, ' mismatches)'
        stop 1
    end if

contains

    subroutine expect(label, got, want, tol, nfail)
        character(*), intent(in) :: label
        real(8), intent(in)      :: got, want, tol
        integer, intent(inout)   :: nfail
        real(8) :: err
        err = abs(got - want)
        if (err <= tol*max(1.0d0, abs(want))) then
            print '(A,A40,2F16.12,A)', '  ok   ', label, got, want, ''
        else
            print '(A,A40,2F16.12,A,ES10.2)', '  BAD  ', label, got, want, '  err=', err
            nfail = nfail + 1
        end if
    end subroutine expect

    !------------------------------------------------------------------
    ! Test A: two-cell unit square
    !------------------------------------------------------------------
    subroutine test_square(nfail)
        integer, intent(inout) :: nfail
        type(GridType)  :: grid
        type(UGridType) :: ugrid
        type(FaceType)  :: face
        type(FaceConn)  :: fconn
        integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)
        real(8), parameter :: tol = 1.0d-12
        ! hand table: fcx, fcy, Sf, nx, ny  (matched to computed faces by centroid)
        real(8), parameter :: expf(5,7) = reshape( (/ &
            0.00d0, 0.5d0, 1.0d0, -1.0d0,  0.0d0,  &
            0.50d0, 0.5d0, 1.0d0,  1.0d0,  0.0d0,  &
            1.00d0, 0.5d0, 1.0d0,  1.0d0,  0.0d0,  &
            0.25d0, 0.0d0, 0.5d0,  0.0d0, -1.0d0,  &
            0.75d0, 0.0d0, 0.5d0,  0.0d0, -1.0d0,  &
            0.25d0, 1.0d0, 0.5d0,  0.0d0,  1.0d0,  &
            0.75d0, 1.0d0, 0.5d0,  0.0d0,  1.0d0 /), (/5,7/) )
        integer :: i, k, match, nmatched(7)
        real(8) :: d
        character(len=64) :: lbl

        print '(A)', ''
        print '(A)', '===== Test A: unit square, 2 quad cells (Nx=2, Ny=1) ====='
        call square_grid(grid, 2, 1, 1.0d0, 1.0d0, ftype_i, ftype_j, zn_i, zn_j)
        call unwrapgrid(grid, ugrid)
        call faceinfo(grid, ugrid, face, zn_i, zn_j, ftype_i, ftype_j)
        call faceconncart(grid, ugrid, face, fconn)

        if (ugrid%nc /= 2 .or. ugrid%nf /= 7 .or. ugrid%nif /= 1) then
            print '(A,3I4)', '  BAD  counts (nc, nf, nif) /= (2, 7, 1): ', &
                  ugrid%nc, ugrid%nf, ugrid%nif
            nfail = nfail + 1
        else
            print '(A)', '  ok   counts: nc=2  nf=7  nif=1'
        end if

        ! cell volumes and centers
        call expect('vol(cell 1)        ', ugrid%vol(1), 0.5d0,  tol, nfail)
        call expect('vol(cell 2)        ', ugrid%vol(2), 0.5d0,  tol, nfail)
        call expect('xc(cell 1)         ', ugrid%xce(1,1), 0.25d0, tol, nfail)
        call expect('yc(cell 1)         ', ugrid%xce(2,1), 0.50d0, tol, nfail)
        call expect('xc(cell 2)         ', ugrid%xce(1,2), 0.75d0, tol, nfail)
        call expect('yc(cell 2)         ', ugrid%xce(2,2), 0.50d0, tol, nfail)

        ! match every computed face to the hand table by centroid
        nmatched(:) = 0
        do i = 1, ugrid%nf
            match = 0
            do k = 1, 7
                if (abs(face%fcx(i)-expf(1,k)) < 1.0d-9 .and. &
                    abs(face%fcy(i)-expf(2,k)) < 1.0d-9) match = k
            end do
            if (match == 0) then
                print '(A,I3,A,2F10.5)', '  BAD  face ', i, &
                    ' centroid not in hand table: ', face%fcx(i), face%fcy(i)
                nfail = nfail + 1
                cycle
            end if
            nmatched(match) = nmatched(match) + 1
            write(lbl,'(A,F5.2,A,F4.2,A)') 'Sf  @(', expf(1,match), ',', expf(2,match), ')'
            call expect(lbl, face%Sf(i), expf(3,match), tol, nfail)
            write(lbl,'(A,F5.2,A,F4.2,A)') 'nx  @(', expf(1,match), ',', expf(2,match), ')'
            call expect(lbl, face%nx(i), expf(4,match), tol, nfail)
            write(lbl,'(A,F5.2,A,F4.2,A)') 'ny  @(', expf(1,match), ',', expf(2,match), ')'
            call expect(lbl, face%ny(i), expf(5,match), tol, nfail)
        end do
        if (any(nmatched /= 1)) then
            print '(A)', '  BAD  face<->hand-table matching is not one-to-one'
            nfail = nfail + 1
        end if

        ! interior face must point CL -> CR
        do i = 1, ugrid%nf
            if (face%ftype(i) == 0) then
                d = face%nx(i)*(ugrid%xce(1,fconn%CR(i)) - ugrid%xce(1,fconn%CL(i))) &
                  + face%ny(i)*(ugrid%xce(2,fconn%CR(i)) - ugrid%xce(2,fconn%CL(i)))
                if (d > 0.0d0) then
                    print '(A,I3,A,F8.4,A)', '  ok   interior face ', i, &
                        ':  n.(xcCR - xcCL) = ', d, '  > 0 (CL->CR)'
                else
                    print '(A,I3,A,F8.4)', '  BAD  interior face ', i, &
                        ' normal does not point CL->CR, dot = ', d
                    nfail = nfail + 1
                end if
            end if
        end do
    end subroutine test_square

    !------------------------------------------------------------------
    ! Test B: slanted ramp cell (45 deg), Heron volume + rotated normals
    !------------------------------------------------------------------
    subroutine test_ramp(nfail)
        integer, intent(inout) :: nfail
        type(GridType)  :: grid
        type(UGridType) :: ugrid
        type(FaceType)  :: face
        type(FaceConn)  :: fconn
        type(CellConn)  :: cconn
        integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)
        real(8), parameter :: tol = 1.0d-12
        real(8) :: s2, s125
        integer :: ic, fB, fT, fL, fR

        print '(A)', ''
        print '(A)', '===== Test B: 45-deg ramp cell (Nx=3, Ny=2, Lx=3, Ly=2) ====='
        call ramp_grid(grid, 3, 2, 3.0d0, 2.0d0, 45.0d0, ftype_i, ftype_j, zn_i, zn_j)
        call unwrapgrid(grid, ugrid)
        call faceinfo(grid, ugrid, face, zn_i, zn_j, ftype_i, ftype_j)
        call gridconn(grid, ugrid, face, cconn)
        call faceconncart(grid, ugrid, face, fconn)

        s2   = sqrt(2.0d0)
        s125 = sqrt(1.25d0)
        ic = 2                      ! global cell 2 = (i=2, j=1), first ramp cell
        fB = cconn%faceB(ic)
        fT = cconn%faceT(ic)
        fL = cconn%faceL(ic)
        fR = cconn%faceR(ic)

        call expect('vol(ramp cell)     ', ugrid%vol(ic), 0.75d0,  tol, nfail)
        call expect('xc(ramp cell)      ', ugrid%xce(1,ic), 1.5d0,   tol, nfail)
        call expect('yc(ramp cell)      ', ugrid%xce(2,ic), 0.875d0, tol, nfail)

        ! bottom face = the 45-deg wall segment (1,0)-(2,1)
        call expect('Sf (wall face)     ', face%Sf(fB),  s2,          tol, nfail)
        call expect('nx (wall face)     ', face%nx(fB),  1.0d0/s2,    tol, nfail)
        call expect('ny (wall face)     ', face%ny(fB), -1.0d0/s2,    tol, nfail)
        call expect('fcx(wall face)     ', face%fcx(fB), 1.5d0,       tol, nfail)
        call expect('fcy(wall face)     ', face%fcy(fB), 0.5d0,       tol, nfail)

        ! top face = interior slanted face (1,1)-(2,1.5)
        call expect('Sf (top face)      ', face%Sf(fT),  s125,        tol, nfail)
        call expect('nx (top face)      ', face%nx(fT), -0.5d0/s125,  tol, nfail)
        call expect('ny (top face)      ', face%ny(fT),  1.0d0/s125,  tol, nfail)
        call expect('fcx(top face)      ', face%fcx(fT), 1.5d0,       tol, nfail)
        call expect('fcy(top face)      ', face%fcy(fT), 1.25d0,      tol, nfail)

        ! left face = vertical (1,0)-(1,1)
        call expect('Sf (left face)     ', face%Sf(fL),  1.0d0,       tol, nfail)
        call expect('nx (left face)     ', face%nx(fL),  1.0d0,       tol, nfail)
        call expect('ny (left face)     ', face%ny(fL),  0.0d0,       tol, nfail)

        ! right face = vertical (2,1)-(2,1.5)
        call expect('Sf (right face)    ', face%Sf(fR),  0.5d0,       tol, nfail)
        call expect('nx (right face)    ', face%nx(fR),  1.0d0,       tol, nfail)
        call expect('ny (right face)    ', face%ny(fR),  0.0d0,       tol, nfail)
    end subroutine test_ramp

end program check_metrics
