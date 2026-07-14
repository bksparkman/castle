!======================================================================
! check_geom3d: unit tests for the 3D geometry kernels (hex_cell_volume,
! quad_face_geom) added in geometry.f90 for the Phase 3 3D extension.
!======================================================================
program check_geom3d
    use geometry
    implicit none
    integer :: nfail

    nfail = 0
    call test_unit_cube(nfail)
    call test_skewed_hex(nfail)
    call test_iface_orientation(nfail)
    call test_jface_orientation(nfail)

    print '(A)', ''
    if (nfail == 0) then
        print '(A)', 'check_geom3d: PASS'
    else
        print '(A,I0,A)', 'check_geom3d: FAIL (', nfail, ' mismatches)'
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
            print '(A,A40,2F16.10)', '  ok   ', label, got, want
        else
            print '(A,A40,2F16.10,A,ES10.2)', '  BAD  ', label, got, want, '  err=', err
            nfail = nfail + 1
        end if
    end subroutine expect

    subroutine test_unit_cube(nfail)
        integer, intent(inout) :: nfail
        real(8) :: vol, nx,ny,nz,area,fcx,fcy,fcz

        print '(A)', ''
        print '(A)', '===== unit cube: hex_cell_volume ====='
        vol = hex_cell_volume(0d0,0d0,0d0,  1d0,0d0,0d0,  1d0,1d0,0d0,  0d0,1d0,0d0, &
                               0d0,0d0,1d0,  1d0,0d0,1d0,  1d0,1d0,1d0,  0d0,1d0,1d0)
        call expect('vol(unit cube)      ', vol, 1.0d0, 1.0d-13, nfail)

        print '(A)', '===== unit cube: quad_face_geom (k-face, corners ll,lr,ur,ul) ====='
        call quad_face_geom(0d0,0d0,0d0, 1d0,0d0,0d0, 1d0,1d0,0d0, 0d0,1d0,0d0, &
                             nx,ny,nz, area, fcx,fcy,fcz)
        call expect('area(k-face)        ', area, 1.0d0, 1.0d-13, nfail)
        call expect('nz(k-face)          ', nz,   1.0d0, 1.0d-13, nfail)
        call expect('nx(k-face)          ', nx,   0.0d0, 1.0d-13, nfail)
        call expect('fcx(k-face)         ', fcx,  0.5d0, 1.0d-13, nfail)
        call expect('fcy(k-face)         ', fcy,  0.5d0, 1.0d-13, nfail)
        call expect('fcz(k-face)         ', fcz,  0.0d0, 1.0d-13, nfail)
    end subroutine test_unit_cube

    subroutine test_skewed_hex(nfail)
        integer, intent(inout) :: nfail
        real(8) :: vol

        print '(A)', ''
        print '(A)', '===== skewed hex (shear in x): hex_cell_volume ====='
        vol = hex_cell_volume(0d0,0d0,0d0,   1d0,0d0,0d0,   1d0,1d0,0d0,   0d0,1d0,0d0, &
                               0.3d0,0d0,1d0, 1.3d0,0d0,1d0, 1.3d0,1d0,1d0, 0.3d0,1d0,1d0)
        call expect('vol(sheared hex)    ', vol, 1.0d0, 1.0d-13, nfail)
    end subroutine test_skewed_hex

    ! Reproduce the 2D i-face convention by hand: for an axis-aligned unit
    ! extrusion in z of a single i-face segment (dx,dy) from (0,0)-(0,1)
    ! [a vertical 2D edge], the hand-derived corner order for i-faces is
    ! P1=(i,j,k_lo), P2=(i,j+1,k_lo), P3=(i,j+1,k_hi), P4=(i,j,k_hi).
    ! 2D convention: nx=dy/S, ny=-dx/S. Here dx=0,dy=1,S=1 -> (nx,ny)=(1,0).
    subroutine test_iface_orientation(nfail)
        integer, intent(inout) :: nfail
        real(8) :: nx,ny,nz,area,fcx,fcy,fcz

        print '(A)', ''
        print '(A)', '===== i-face corner order reproduces 2D (nx,ny) convention ====='
        call quad_face_geom(0d0,0d0,0d0,  0d0,1d0,0d0,  0d0,1d0,1d0,  0d0,0d0,1d0, &
                             nx,ny,nz, area, fcx,fcy,fcz)
        call expect('nx(i-face)          ', nx, 1.0d0, 1.0d-13, nfail)
        call expect('ny(i-face)          ', ny, 0.0d0, 1.0d-13, nfail)
        call expect('nz(i-face)          ', nz, 0.0d0, 1.0d-13, nfail)
        call expect('area(i-face)        ', area, 1.0d0, 1.0d-13, nfail)
    end subroutine test_iface_orientation

    ! j-face hand-derived order: P1=(i,j,k_lo), P2=(i,j,k_hi), P3=(i+1,j,k_hi),
    ! P4=(i+1,j,k_lo). 2D convention: nx=-dy/S, ny=dx/S. Edge (0,0)-(1,0):
    ! dx=1,dy=0,S=1 -> (nx,ny)=(0,1).
    subroutine test_jface_orientation(nfail)
        integer, intent(inout) :: nfail
        real(8) :: nx,ny,nz,area,fcx,fcy,fcz

        print '(A)', ''
        print '(A)', '===== j-face corner order reproduces 2D (nx,ny) convention ====='
        call quad_face_geom(0d0,0d0,0d0,  0d0,0d0,1d0,  1d0,0d0,1d0,  1d0,0d0,0d0, &
                             nx,ny,nz, area, fcx,fcy,fcz)
        call expect('nx(j-face)          ', nx, 0.0d0, 1.0d-13, nfail)
        call expect('ny(j-face)          ', ny, 1.0d0, 1.0d-13, nfail)
        call expect('nz(j-face)          ', nz, 0.0d0, 1.0d-13, nfail)
        call expect('area(j-face)        ', area, 1.0d0, 1.0d-13, nfail)
    end subroutine test_jface_orientation

end program check_geom3d
