!======================================================================
! 3D weighted-least-squares gradient (Phase 3 Session 4), replacing the
! ihop/CLL-CRR 4-point stencil in recon_muscl3d with the same
! architecture as the 2D grad_lsq module: a per-cell 3x3 normal matrix
! built from ALL interior face neighbors (not just the two along one
! logical direction), inverted once, then reused for every scalar field.
!
! Unlike 2D (always full-rank once a cell has 2 non-collinear neighbor
! directions), a 3D cell can be rank-deficient in more than one way: a
! 1-cell-thick-in-k extrusion has NO interior k-neighbors (z-row/column
! of S identically zero -> rank <= 2), and a further 1-cell-thick-in-j
! slab (e.g. the Sod tube, Ny=1) leaves only x-connectivity (rank 1).
! Rather than special-case which directions are degenerate, the normal
! matrix is inverted via a Moore-Penrose pseudo-inverse built from its
! eigendecomposition (symmetric 3x3 Jacobi rotation): eigenvalues that
! are negligible relative to the trace are treated as a null direction
! (zero gradient contribution there) exactly as 2D's rank-1 fallback
! (S^+ = S/trace^2) does for its one degenerate case, generalized to
! any rank 1-3.
!======================================================================
module grad_lsq3d
    use mesh_types
    implicit none

    integer, parameter, public :: ngdim3 = 3

    type :: grad_work3d_t
        real(8), allocatable :: wdx(:), wdy(:), wdz(:)
        ! Per-cell inverse (pseudo-inverse) of the symmetric 3x3 normal
        ! matrix, unique upper-triangle entries.
        real(8), allocatable :: ixx(:), ixy(:), ixz(:), iyy(:), iyz(:), izz(:)
    end type grad_work3d_t

contains

    !------------------------------------------------------------------
    ! Precompute face weights and the per-cell (pseudo-)inverted normal
    ! matrix. Call once per grid.
    !------------------------------------------------------------------
    subroutine lsq_grad_setup3d(ugrid, face, fconn, lsq)
        type(grid_t),   intent(in)  :: ugrid
        type(face_t),    intent(in)  :: face
        type(face_conn_t),    intent(in)  :: fconn
        type(grad_work3d_t), intent(out) :: lsq

        real(8), allocatable :: sxx(:), sxy(:), sxz(:), syy(:), syz(:), szz(:)
        integer :: k, c, CL, CR
        real(8) :: dx, dy, dz, w
        real(8) :: S(3,3), Sinv(3,3)

        allocate(lsq%wdx(ugrid%nff), lsq%wdy(ugrid%nff), lsq%wdz(ugrid%nff))
        allocate(lsq%ixx(ugrid%nel), lsq%ixy(ugrid%nel), lsq%ixz(ugrid%nel))
        allocate(lsq%iyy(ugrid%nel), lsq%iyz(ugrid%nel), lsq%izz(ugrid%nel))
        allocate(sxx(ugrid%nel), sxy(ugrid%nel), sxz(ugrid%nel))
        allocate(syy(ugrid%nel), syz(ugrid%nel), szz(ugrid%nel))

        lsq%wdx(:) = 0.0d0;  lsq%wdy(:) = 0.0d0;  lsq%wdz(:) = 0.0d0
        sxx(:) = 0.0d0;  sxy(:) = 0.0d0;  sxz(:) = 0.0d0
        syy(:) = 0.0d0;  syz(:) = 0.0d0;  szz(:) = 0.0d0

        do k = 1, ugrid%nff
            CL = fconn%CL(k)
            CR = fconn%CR(k)
            if (face%ftype(k) /= 0 .or. CR < 1) cycle   ! interior faces only

            dx = ugrid%xce(1,CR) - ugrid%xce(1,CL)
            dy = ugrid%xce(2,CR) - ugrid%xce(2,CL)
            dz = ugrid%xce(3,CR) - ugrid%xce(3,CL)
            w  = 1.0d0 / (dx*dx + dy*dy + dz*dz)

            lsq%wdx(k) = w*dx
            lsq%wdy(k) = w*dy
            lsq%wdz(k) = w*dz

            sxx(CL) = sxx(CL) + w*dx*dx;  sxy(CL) = sxy(CL) + w*dx*dy
            sxz(CL) = sxz(CL) + w*dx*dz;  syy(CL) = syy(CL) + w*dy*dy
            syz(CL) = syz(CL) + w*dy*dz;  szz(CL) = szz(CL) + w*dz*dz

            sxx(CR) = sxx(CR) + w*dx*dx;  sxy(CR) = sxy(CR) + w*dx*dy
            sxz(CR) = sxz(CR) + w*dx*dz;  syy(CR) = syy(CR) + w*dy*dy
            syz(CR) = syz(CR) + w*dy*dz;  szz(CR) = szz(CR) + w*dz*dz
        end do

        do c = 1, ugrid%nel
            if (sxx(c) + syy(c) + szz(c) <= 0.0d0) then
                print *, 'lsq_grad_setup3d: cell ', c, ' has no interior neighbors'
                stop 1
            end if

            S(1,1) = sxx(c);  S(1,2) = sxy(c);  S(1,3) = sxz(c)
            S(2,1) = sxy(c);  S(2,2) = syy(c);  S(2,3) = syz(c)
            S(3,1) = sxz(c);  S(3,2) = syz(c);  S(3,3) = szz(c)

            call sym3x3_pinv(S, Sinv)

            lsq%ixx(c) = Sinv(1,1);  lsq%ixy(c) = Sinv(1,2);  lsq%ixz(c) = Sinv(1,3)
            lsq%iyy(c) = Sinv(2,2);  lsq%iyz(c) = Sinv(2,3);  lsq%izz(c) = Sinv(3,3)
        end do

        deallocate(sxx, sxy, sxz, syy, syz, szz)
    end subroutine lsq_grad_setup3d

    !------------------------------------------------------------------
    ! Gradient of one cell-centered scalar field, same face-loop pattern
    ! as the 2D lsq_grad_scalar.
    !------------------------------------------------------------------
    subroutine lsq_grad_scalar3d(ugrid, face, fconn, lsq, f, grad)
        type(grid_t),   intent(in)  :: ugrid
        type(face_t),    intent(in)  :: face
        type(face_conn_t),    intent(in)  :: fconn
        type(grad_work3d_t), intent(in)  :: lsq
        real(8),           intent(in)  :: f(ugrid%nel)
        real(8),           intent(out) :: grad(ngdim3, ugrid%nel)

        real(8), allocatable :: rx(:), ry(:), rz(:)
        integer :: k, c, CL, CR
        real(8) :: df

        allocate(rx(ugrid%nel), ry(ugrid%nel), rz(ugrid%nel))
        rx(:) = 0.0d0;  ry(:) = 0.0d0;  rz(:) = 0.0d0

        do k = 1, ugrid%nff
            CL = fconn%CL(k)
            CR = fconn%CR(k)
            if (face%ftype(k) /= 0 .or. CR < 1) cycle

            df = f(CR) - f(CL)
            rx(CL) = rx(CL) + lsq%wdx(k)*df;  rx(CR) = rx(CR) + lsq%wdx(k)*df
            ry(CL) = ry(CL) + lsq%wdy(k)*df;  ry(CR) = ry(CR) + lsq%wdy(k)*df
            rz(CL) = rz(CL) + lsq%wdz(k)*df;  rz(CR) = rz(CR) + lsq%wdz(k)*df
        end do

        do c = 1, ugrid%nel
            grad(1,c) = lsq%ixx(c)*rx(c) + lsq%ixy(c)*ry(c) + lsq%ixz(c)*rz(c)
            grad(2,c) = lsq%ixy(c)*rx(c) + lsq%iyy(c)*ry(c) + lsq%iyz(c)*rz(c)
            grad(3,c) = lsq%ixz(c)*rx(c) + lsq%iyz(c)*ry(c) + lsq%izz(c)*rz(c)
        end do

        deallocate(rx, ry, rz)
    end subroutine lsq_grad_scalar3d

    !------------------------------------------------------------------
    ! Symmetric 3x3 eigendecomposition by cyclic Jacobi rotation
    ! (standard textbook algorithm). eigvec's columns are the
    ! (orthonormal) eigenvectors; eigval(k) is eigvec(:,k)'s eigenvalue.
    !------------------------------------------------------------------
    subroutine sym3x3_eig(S, eigval, eigvec)
        real(8), intent(in)  :: S(3,3)
        real(8), intent(out) :: eigval(3), eigvec(3,3)
        real(8) :: A(3,3), V(3,3)
        real(8) :: theta, t, c, s_, tau, App, Aqq, Apq, Aip, Aiq, Vip, Viq, off
        integer :: p, q, i, sweep

        A = S
        V = 0.0d0
        V(1,1) = 1.0d0;  V(2,2) = 1.0d0;  V(3,3) = 1.0d0

        do sweep = 1, 50
            off = abs(A(1,2)) + abs(A(1,3)) + abs(A(2,3))
            if (off < 1.0d-14*(abs(A(1,1))+abs(A(2,2))+abs(A(3,3))+1.0d-300)) exit

            do p = 1, 2
                do q = p+1, 3
                    if (abs(A(p,q)) > 1.0d-300) then
                        theta = (A(q,q) - A(p,p)) / (2.0d0*A(p,q))
                        if (theta >= 0.0d0) then
                            t = 1.0d0/(theta + sqrt(1.0d0+theta*theta))
                        else
                            t = -1.0d0/(-theta + sqrt(1.0d0+theta*theta))
                        end if
                        c  = 1.0d0/sqrt(1.0d0+t*t)
                        s_ = t*c
                        tau = s_/(1.0d0+c)

                        App = A(p,p);  Aqq = A(q,q);  Apq = A(p,q)
                        A(p,p) = App - t*Apq
                        A(q,q) = Aqq + t*Apq
                        A(p,q) = 0.0d0
                        A(q,p) = 0.0d0

                        do i = 1, 3
                            if (i /= p .and. i /= q) then
                                Aip = A(i,p);  Aiq = A(i,q)
                                A(i,p) = Aip - s_*(Aiq + tau*Aip)
                                A(p,i) = A(i,p)
                                A(i,q) = Aiq + s_*(Aip - tau*Aiq)
                                A(q,i) = A(i,q)
                            end if
                        end do

                        do i = 1, 3
                            Vip = V(i,p);  Viq = V(i,q)
                            V(i,p) = Vip - s_*(Viq + tau*Vip)
                            V(i,q) = Viq + s_*(Vip - tau*Viq)
                        end do
                    end if
                end do
            end do
        end do

        eigval(1) = A(1,1);  eigval(2) = A(2,2);  eigval(3) = A(3,3)
        eigvec = V
    end subroutine sym3x3_eig

    !------------------------------------------------------------------
    ! Moore-Penrose pseudo-inverse of a symmetric PSD 3x3 matrix:
    ! eigenvalues negligible relative to the trace are treated as a null
    ! direction (generalizes 2D's single rank-1 special case to any
    ! rank 1-3 without needing to know in advance which direction(s)
    ! are degenerate).
    !------------------------------------------------------------------
    subroutine sym3x3_pinv(S, Sinv)
        real(8), intent(in)  :: S(3,3)
        real(8), intent(out) :: Sinv(3,3)
        real(8) :: eigval(3), eigvec(3,3), trace, tol
        integer :: i, j, k

        call sym3x3_eig(S, eigval, eigvec)
        trace = eigval(1) + eigval(2) + eigval(3)
        tol = 1.0d-10 * trace

        Sinv = 0.0d0
        do k = 1, 3
            if (eigval(k) > tol) then
                do j = 1, 3
                    do i = 1, 3
                        Sinv(i,j) = Sinv(i,j) + eigvec(i,k)*eigvec(j,k)/eigval(k)
                    end do
                end do
            end if
        end do
    end subroutine sym3x3_pinv

end module grad_lsq3d
