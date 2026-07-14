!======================================================================
! check_geom3d: unit tests for the 3D geometry kernels (hex_cell_volume,
! quad_face_geom) added in geometry.f90 for the Phase 3 3D extension,
! plus the Session 1 acceptance check: build a one-cell-thick 3D mesh
! from a 2D (i,j) grid and confirm the extracted i,j-face geometry and
! cell volumes match the native 2D generator to machine precision.
!======================================================================
program check_geom3d
    use geometry
    use grid_io
    implicit none
    integer :: nfail

    nfail = 0
    call test_unit_cube(nfail)
    call test_skewed_hex(nfail)
    call test_iface_orientation(nfail)
    call test_jface_orientation(nfail)
    call test_2d_vs_3d_extrusion(nfail)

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

    !------------------------------------------------------------------
    ! Full acceptance check (Session 1, Step 6): ramp_grid (2D) vs. a
    ! one-cell-thick 3D extrusion (dz=1) of the same (i,j) grid, with
    ! symmetry/slip (ftype=1) BCs on the k-faces. With dz=1 the i,j-face
    ! areas/normals/centroids and cell volumes/centers must match the 2D
    ! generator's native output to machine precision.
    !------------------------------------------------------------------
    subroutine test_2d_vs_3d_extrusion(nfail)
        integer, intent(inout) :: nfail
        type(GridType)  :: grid2d
        type(grid_t)    :: ugrid2d
        type(face_t)    :: face2d
        type(cell_conn_t) :: cconn2d
        type(face_conn_t) :: fconn2d
        integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)

        type(Grid3DType) :: grid3d
        type(grid_t)     :: ugrid3d
        type(face_t)     :: face3d
        type(cell_conn_t) :: cconn3d
        type(face_conn_t) :: fconn3d
        integer, allocatable :: ftype_i3(:,:,:), ftype_j3(:,:,:), ftype_k3(:,:,:)
        integer, allocatable :: zn_i3(:,:,:), zn_j3(:,:,:), zn_k3(:,:,:)

        integer :: Nx, Ny, i, j, c2, c3, f2, f3, nmatch_c, nmatch_f
        logical :: found
        real(8), parameter :: tol = 1.0d-12

        print '(A)', ''
        print '(A)', '===== acceptance check: 2D ramp_grid vs 3D one-cell extrusion ====='

        Nx = 6; Ny = 4
        call ramp_grid(grid2d, Nx, Ny, 3.0d0, 2.0d0, 20.0d0, ftype_i, ftype_j, zn_i, zn_j)
        call unwrapgrid(grid2d, ugrid2d)
        call faceinfo(grid2d, ugrid2d, face2d, zn_i, zn_j, ftype_i, ftype_j)
        call gridconn(grid2d, ugrid2d, face2d, cconn2d)
        call faceconncart(grid2d, ugrid2d, face2d, fconn2d)
        call cell2cell(ugrid2d, face2d, cconn2d, fconn2d)
        call build_ihop(ugrid2d, face2d, fconn2d, cconn2d)

        call extrude_3d(grid2d, 1, 1.0d0, ftype_i, ftype_j, zn_i, zn_j, &
                         grid3d, ftype_i3, ftype_j3, ftype_k3, zn_i3, zn_j3, zn_k3)
        call unwrapgrid3d(grid3d, ugrid3d)
        call faceinfo3d(grid3d, ugrid3d, face3d, zn_i3, zn_j3, zn_k3, ftype_i3, ftype_j3, ftype_k3)
        call gridconn3d(grid3d, ugrid3d, face3d, cconn3d)
        call faceconncart3d(grid3d, ugrid3d, face3d, fconn3d)
        call cell2cell3d(ugrid3d, face3d, cconn3d, fconn3d)
        call build_ihop3d(ugrid3d, face3d, fconn3d, cconn3d)

        print '(A,I0,A,I0)', '  2D: nel=', ugrid2d%nel, '  nff=', ugrid2d%nff
        print '(A,I0,A,I0)', '  3D: nel=', ugrid3d%nel, '  nff=', ugrid3d%nff
        if (ugrid3d%nel /= ugrid2d%nel) then
            print '(A)', '  BAD  3D cell count != 2D cell count for a 1-layer extrusion'
            nfail = nfail + 1
        end if

        ! --- cell volumes/centers: cell (i,j) in 2D vs (i,j,1) in 3D ---
        nmatch_c = 0
        do j = 1, Ny
            do i = 1, Nx
                c2 = i + (j-1)*Nx
                c3 = i + (j-1)*Nx
                if (abs(ugrid3d%vol(c3) - ugrid2d%vol(c2)) < tol .and. &
                    abs(ugrid3d%xce(1,c3) - ugrid2d%xce(1,c2)) < tol .and. &
                    abs(ugrid3d%xce(2,c3) - ugrid2d%xce(2,c2)) < tol) then
                    nmatch_c = nmatch_c + 1
                else
                    print '(A,2I4)', '  BAD  cell mismatch at (i,j)=', i, j
                    print '(A,2ES20.12)', '        vol 3D vs 2D: ', ugrid3d%vol(c3), ugrid2d%vol(c2)
                    print '(A,2ES20.12)', '        xc  3D vs 2D: ', ugrid3d%xce(1,c3), ugrid2d%xce(1,c2)
                    print '(A,2ES20.12)', '        yc  3D vs 2D: ', ugrid3d%xce(2,c3), ugrid2d%xce(2,c2)
                    nfail = nfail + 1
                end if
            end do
        end do
        call expect('zc(cell 1, should be 0.5)', ugrid3d%xce(3,1), 0.5d0, tol, nfail)
        print '(A,I0,A,I0)', '  cell volumes/centers matched: ', nmatch_c, ' / ', Nx*Ny

        ! --- i,j-faces: match by (fcx,fcy) centroid between 2D and the k=1
        !     layer of the 3D mesh (3D fcz should be 0.5, an extra dim) ---
        nmatch_f = 0
        do f2 = 1, ugrid2d%nff
            found = .false.
            do f3 = 1, ugrid3d%nff
                if (abs(face3d%xcf(1,f3) - face2d%xcf(1,f2)) < 1.0d-9 .and. &
                    abs(face3d%xcf(2,f3) - face2d%xcf(2,f2)) < 1.0d-9 .and. &
                    abs(face3d%xcf(3,f3) - 0.5d0) < 1.0d-9) then
                    found = .true.
                    if (abs(face3d%ss(f3) - face2d%ss(f2)) > tol .or. &
                        abs(face3d%nx(f3) - face2d%nx(f2)) > tol .or. &
                        abs(face3d%ny(f3) - face2d%ny(f2)) > tol .or. &
                        abs(face3d%nz(f3)) > tol) then
                        print '(A,2I6)', '  BAD  face geometry mismatch, f2,f3=', f2, f3
                        print '(A,2ES20.12)', '        ss 3D vs 2D: ', face3d%ss(f3), face2d%ss(f2)
                        print '(A,3ES16.8)',  '        n  3D (nx,ny,nz): ', face3d%nx(f3), face3d%ny(f3), face3d%nz(f3)
                        print '(A,2ES16.8)',  '        n  2D (nx,ny):    ', face2d%nx(f2), face2d%ny(f2)
                        nfail = nfail + 1
                    else if (any(face3d%ihop(:,:,f3) /= face2d%ihop(:,:,f2))) then
                        ! same cell numbering in-plane (k=1 layer == the 2D
                        ! numbering) means ihop's formulation flag AND hop
                        ! cell index must match exactly, not just the flag
                        print '(A,2I6)', '  BAD  ihop mismatch, f2,f3=', f2, f3
                        print '(A,4I8)', '        3D ihop(1,1/2) hop(1,1/2): ', &
                            face3d%ihop(1,1,f3), face3d%ihop(1,2,f3), face3d%ihop(2,1,f3), face3d%ihop(2,2,f3)
                        print '(A,4I8)', '        2D ihop(1,1/2) hop(1,1/2): ', &
                            face2d%ihop(1,1,f2), face2d%ihop(1,2,f2), face2d%ihop(2,1,f2), face2d%ihop(2,2,f2)
                        nfail = nfail + 1
                    else
                        nmatch_f = nmatch_f + 1
                    end if
                    exit
                end if
            end do
            if (.not. found) then
                print '(A,I6,A,2F10.5)', '  BAD  2D face ', f2, ' has no 3D k=1 match at centroid ', &
                    face2d%xcf(1,f2), face2d%xcf(2,f2)
                nfail = nfail + 1
            end if
        end do
        print '(A,I0,A,I0)', '  i,j-face geometry matched: ', nmatch_f, ' / ', ugrid2d%nff

        ! --- bonus cross-check: k-face area should equal the 2D cell's
        !     footprint area (same quad, dz=1) ---
        block
            integer :: kf
            real(8) :: kfare
            logical :: kmatch
            integer :: nkmatch
            nkmatch = 0
            do j = 1, Ny
                do i = 1, Nx
                    c2 = i + (j-1)*Nx
                    kmatch = .false.
                    do kf = 1, ugrid3d%nff
                        if (abs(face3d%xcf(1,kf) - ugrid2d%xce(1,c2)) < 1.0d-9 .and. &
                            abs(face3d%xcf(2,kf) - ugrid2d%xce(2,c2)) < 1.0d-9 .and. &
                            abs(face3d%xcf(3,kf)) < 1.0d-9) then
                            kfare = face3d%ss(kf)
                            if (abs(kfare - ugrid2d%vol(c2)) < tol) nkmatch = nkmatch + 1
                            kmatch = .true.
                            exit
                        end if
                    end do
                    if (.not. kmatch) then
                        print '(A,2I4)', '  BAD  no bottom k-face found for cell (i,j)=', i, j
                        nfail = nfail + 1
                    end if
                end do
            end do
            print '(A,I0,A,I0)', '  bonus: k-face area == 2D cell area: ', nkmatch, ' / ', Nx*Ny
            if (nkmatch /= Nx*Ny) nfail = nfail + 1
        end block

        ! --- connectivity cross-check: for the single k=1 layer, the 3D
        !     CL/CR/CB/CT in-plane neighbors must equal the 2D ones exactly
        !     (same cell numbering since Nz=1), and CK1/CK2 must both be
        !     the symmetry-boundary ghost sentinel (face%ftype==1) since
        !     there is no second layer to be a real neighbor.
        !------------------------------------------------------------------
        block
            integer :: nconn_match, expect_CB, expect_CT, expect_CL, expect_CR
            nconn_match = 0
            do c2 = 1, Nx*Ny
                c3 = c2
                expect_CL = cconn2d%CL(c2);  expect_CR = cconn2d%CR(c2)
                expect_CB = cconn2d%CB(c2);  expect_CT = cconn2d%CT(c2)
                if (cconn3d%CL(c3) == expect_CL .and. cconn3d%CR(c3) == expect_CR .and. &
                    cconn3d%CB(c3) == expect_CB .and. cconn3d%CT(c3) == expect_CT) then
                    nconn_match = nconn_match + 1
                else
                    print '(A,I0)', '  BAD  connectivity mismatch at cell ', c2
                    print '(A,4I6)', '        3D (CL,CR,CB,CT): ', cconn3d%CL(c3), cconn3d%CR(c3), cconn3d%CB(c3), cconn3d%CT(c3)
                    print '(A,4I6)', '        2D (CL,CR,CB,CT): ', expect_CL, expect_CR, expect_CB, expect_CT
                    nfail = nfail + 1
                end if
                if (face3d%ftype(cconn3d%faceK1(c3)) /= 1 .or. face3d%ftype(cconn3d%faceK2(c3)) /= 1 .or. &
                    cconn3d%CK1(c3) /= cconn3d%faceK1(c3) .or. cconn3d%CK2(c3) /= cconn3d%faceK2(c3)) then
                    print '(A,I0)', '  BAD  k-direction boundary connectivity wrong at cell ', c3
                    nfail = nfail + 1
                end if
            end do
            print '(A,I0,A,I0)', '  in-plane (CL,CR,CB,CT) connectivity matched: ', nconn_match, ' / ', Nx*Ny
            if (nconn_match /= Nx*Ny) nfail = nfail + 1
        end block

    end subroutine test_2d_vs_3d_extrusion

end program check_geom3d
