!======================================================================
! Diagnostic (not part of the regular check suite): tests
! MUSCL_reconstruct_3d's 2nd-order (unlimited) accuracy on a genuinely
! SMOOTH field varying in all three directions, something no existing
! check program does (check_flux3d.f90 uses a piecewise-constant Sod
! step, which has zero gradient almost everywhere and so never
! exercises the CLL/CRR slope machinery for a real 2nd-order test).
!======================================================================
program check_recon3d_smooth
    use grid_io
    use flux_inviscid_3d
    use grad_lsq3d
    use recon_muscl3d
    implicit none

    type(GridType)     :: grid2d
    type(Grid3DType)   :: grid3d
    type(grid_t)        :: ugrid
    type(face_t)         :: face
    type(cell_conn_t)    :: cconn
    type(face_conn_t)    :: fconn
    type(grad_work3d_t)  :: lsq3d
    integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)
    integer, allocatable :: ftype_i3(:,:,:), ftype_j3(:,:,:), ftype_k3(:,:,:)
    integer, allocatable :: zn_i3(:,:,:), zn_j3(:,:,:), zn_k3(:,:,:)
    real(8), allocatable :: BigU(:,:), BigU_ghost(:,:), UL(:,:), UR(:,:)

    integer :: Nx, Ny, Nz, i
    real(8), parameter :: gamma = 1.4d0
    real(8) :: Lx, xc, yc, zc, rho_exact
    real(8) :: err1, err2, err3, max1, max2, max3
    integer :: n1, n2, n3
    real(8) :: xf(3)

    Nx = 16; Ny = 16; Nz = 16
    Lx = 4.0d0*atan(1.0d0)   ! pi

    call square_grid(grid2d, Nx, Ny, Lx, Lx, ftype_i, ftype_j, zn_i, zn_j)
    call extrude_3d(grid2d, Nz, Lx, ftype_i, ftype_j, zn_i, zn_j, &
                     grid3d, ftype_i3, ftype_j3, ftype_k3, zn_i3, zn_j3, zn_k3)
    call unwrapgrid3d(grid3d, ugrid)
    call faceinfo3d(grid3d, ugrid, face, zn_i3, zn_j3, zn_k3, ftype_i3, ftype_j3, ftype_k3)
    call gridconn3d(grid3d, ugrid, face, cconn)
    call faceconncart3d(grid3d, ugrid, face, fconn)
    call cell2cell3d(ugrid, face, cconn, fconn)
    call lsq_grad_setup3d(ugrid, face, fconn, lsq3d)

    allocate(BigU(ne3d, ugrid%nel), BigU_ghost(ne3d, ugrid%nff))
    allocate(UL(ne3d, ugrid%nff), UR(ne3d, ugrid%nff))

    ! Smooth scalar field standing in for density: rho = 2 + sin(x)cos(y)cos(z)
    ! (bounded away from 0, smooth, genuinely 3D). Other conserved
    ! components held at rest / consistent constant pressure so
    ! cons_to_prim/prim2cons round-trips exactly.
    do i = 1, ugrid%nel
        xc = ugrid%xce(1,i); yc = ugrid%xce(2,i); zc = ugrid%xce(3,i)
        BigU(1,i) = 2.0d0 + sin(xc)*cos(yc)*cos(zc)
        BigU(2,i) = 0.0d0
        BigU(3,i) = 0.0d0
        BigU(4,i) = 0.0d0
        BigU(5,i) = 1.0d5/(gamma-1.0d0)
    end do

    ! Ghost states: just mirror the interior state's density/pressure
    ! (walls, zero velocity everywhere so BC physics is irrelevant here).
    BigU_ghost(:,:) = 0.0d0
    do i = ugrid%nif+1, ugrid%nff
        BigU_ghost(:,i) = BigU(:, fconn%CL(i))
    end do

    call MUSCL_reconstruct_3d(BigU, BigU_ghost, ugrid, face, fconn, lsq3d, UL, UR, 0, 2)

    err1 = 0.0d0; err2 = 0.0d0; err3 = 0.0d0
    max1 = 0.0d0; max2 = 0.0d0; max3 = 0.0d0
    n1 = 0; n2 = 0; n3 = 0

    do i = 1, ugrid%nff
        if (face%ftype(i) /= 0) cycle   ! interior faces only
        xf = face%xcf(:,i)
        rho_exact = 2.0d0 + sin(xf(1))*cos(xf(2))*cos(xf(3))
        if (face%idir(i) == 1) then
            n1 = n1 + 1
            err1 = err1 + abs(UL(1,i) - rho_exact) + abs(UR(1,i) - rho_exact)
            max1 = max(max1, abs(UL(1,i)-rho_exact), abs(UR(1,i)-rho_exact))
        else if (face%idir(i) == 2) then
            n2 = n2 + 1
            err2 = err2 + abs(UL(1,i) - rho_exact) + abs(UR(1,i) - rho_exact)
            max2 = max(max2, abs(UL(1,i)-rho_exact), abs(UR(1,i)-rho_exact))
        else
            n3 = n3 + 1
            err3 = err3 + abs(UL(1,i) - rho_exact) + abs(UR(1,i) - rho_exact)
            max3 = max(max3, abs(UL(1,i)-rho_exact), abs(UR(1,i)-rho_exact))
        end if
    end do

    print '(A,I0,A,ES14.6,A,ES14.6)', 'i-family (n=', n1, '): mean err=', err1/max(1,2*n1), '  max err=', max1
    print '(A,I0,A,ES14.6,A,ES14.6)', 'j-family (n=', n2, '): mean err=', err2/max(1,2*n2), '  max err=', max2
    print '(A,I0,A,ES14.6,A,ES14.6)', 'k-family (n=', n3, '): mean err=', err3/max(1,2*n3), '  max err=', max3
    print '(A,ES14.6)', 'dx = ', Lx/Nx
    print '(A,ES14.6)', 'dx^2 = ', (Lx/Nx)**2

end program check_recon3d_smooth
