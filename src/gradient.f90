!======================================================================
! Weighted least-squares gradient reconstruction (Stage 5).
!
! Computes the gradient of a cell-centered scalar field by minimizing,
! for each cell c with face-neighbors n:
!
!     sum_n  w_n * ( f_n - f_c - gx*dx_n - gy*dy_n )^2 ,
!     dx_n = xc_n - xc_c,  w_n = 1/|d_n|^2  (inverse distance squared)
!
! which gives the 2x2 normal equations
!
!     [ Sxx  Sxy ] [gx]   [ Sum w dx df ]
!     [ Sxy  Syy ] [gy] = [ Sum w dy df ] ,   Sxx = Sum w dx dx, etc.
!
! The stencil is the set of cells across each INTERIOR face of c
! (boundary faces contribute nothing; boundary cells get a one-sided
! but still linearly-exact stencil). Everything is assembled in a
! single loop over faces: for face k with cells (CL, CR) the
! contribution to CR uses (-dx, -df), so the products w*dx*df and
! w*dx*dx are IDENTICAL for both cells — one face computation
! accumulates into both. This keeps the face-based architecture and
! extends to 3D by adding dz rows/columns (3x3 normal matrix).
!
! Usage:
!     call lsq_grad_setup(ugrid, face, fconn, lsq)   ! once, after grid
!     call lsq_grad_scalar(ugrid, face, fconn, lsq, f, grad)  ! per field
!======================================================================
module gradient_lsq
    use grid_io
    implicit none

    ! Spatial dimensions of the gradient (3D: 3, plus dz terms below).
    integer, parameter, public :: ngdim = 2

    type :: LSQGradType
        ! Per-face weighted centroid deltas w*dx, w*dy (zero on boundary
        ! faces, which never enter the stencil).
        real(8), allocatable :: wdx(:), wdy(:)
        ! Per-cell inverse of the symmetric 2x2 normal matrix.
        real(8), allocatable :: ixx(:), ixy(:), iyy(:)
    end type LSQGradType

contains

    !------------------------------------------------------------------
    ! Precompute the geometric part: face weights and the per-cell
    ! inverted normal matrix. Call once per grid.
    !------------------------------------------------------------------
    subroutine lsq_grad_setup(ugrid, face, fconn, lsq)
        type(grid_t),   intent(in)  :: ugrid
        type(face_t),    intent(in)  :: face
        type(face_conn_t),    intent(in)  :: fconn
        type(LSQGradType), intent(out) :: lsq

        real(8), allocatable :: sxx(:), sxy(:), syy(:)
        integer :: k, c, CL, CR
        real(8) :: dx, dy, w, det

        allocate(lsq%wdx(ugrid%nff), lsq%wdy(ugrid%nff))
        allocate(lsq%ixx(ugrid%nel), lsq%ixy(ugrid%nel), lsq%iyy(ugrid%nel))
        allocate(sxx(ugrid%nel), sxy(ugrid%nel), syy(ugrid%nel))

        lsq%wdx(:) = 0.0d0
        lsq%wdy(:) = 0.0d0
        sxx(:) = 0.0d0;  sxy(:) = 0.0d0;  syy(:) = 0.0d0

        do k = 1, ugrid%nff
            CL = fconn%CL(k)
            CR = fconn%CR(k)
            if (face%ftype(k) /= 0 .or. CR < 1) cycle   ! interior faces only

            dx = ugrid%xce(1,CR) - ugrid%xce(1,CL)
            dy = ugrid%xce(2,CR) - ugrid%xce(2,CL)
            w  = 1.0d0 / (dx*dx + dy*dy)

            lsq%wdx(k) = w*dx
            lsq%wdy(k) = w*dy

            ! Same values for CL and CR: CR sees (-dx,-dy), and the
            ! normal-matrix entries are quadratic in the deltas.
            sxx(CL) = sxx(CL) + w*dx*dx
            sxy(CL) = sxy(CL) + w*dx*dy
            syy(CL) = syy(CL) + w*dy*dy
            sxx(CR) = sxx(CR) + w*dx*dx
            sxy(CR) = sxy(CR) + w*dx*dy
            syy(CR) = syy(CR) + w*dy*dy
        end do

        do c = 1, ugrid%nel
            det = sxx(c)*syy(c) - sxy(c)*sxy(c)
            if (sxx(c) + syy(c) <= 0.0d0) then
                ! No interior neighbors at all: broken connectivity.
                print *, 'lsq_grad_setup: cell ', c, ' has no interior neighbors'
                stop 1
            end if
            if (det <= 1.0d-10 * (sxx(c) + syy(c))**2) then
                ! Rank-1 stencil: all neighbor directions collinear (e.g.
                ! a 1-cell-thick grid like the 1D Sod tube, where the only
                ! interior faces run along one line). The gradient is only
                ! determined ALONG that line; use the Moore-Penrose
                ! pseudo-inverse, which gives the exact 1D gradient along
                ! the neighbor direction and zero across it. For the
                ! rank-1 PSD matrix S (eigenvalue trace(S)):
                !     S^+ = S / trace(S)^2
                lsq%ixx(c) = sxx(c) / (sxx(c) + syy(c))**2
                lsq%iyy(c) = syy(c) / (sxx(c) + syy(c))**2
                lsq%ixy(c) = sxy(c) / (sxx(c) + syy(c))**2
            else
                lsq%ixx(c) =  syy(c)/det
                lsq%iyy(c) =  sxx(c)/det
                lsq%ixy(c) = -sxy(c)/det
            end if
        end do

        deallocate(sxx, sxy, syy)
    end subroutine lsq_grad_setup

    !------------------------------------------------------------------
    ! Gradient of one cell-centered scalar field.
    ! grad(1,:) = df/dx, grad(2,:) = df/dy at the cell centers.
    !------------------------------------------------------------------
    subroutine lsq_grad_scalar(ugrid, face, fconn, lsq, f, grad)
        type(grid_t),   intent(in)  :: ugrid
        type(face_t),    intent(in)  :: face
        type(face_conn_t),    intent(in)  :: fconn
        type(LSQGradType), intent(in)  :: lsq
        real(8),           intent(in)  :: f(ugrid%nel)
        real(8),           intent(out) :: grad(ngdim, ugrid%nel)

        real(8), allocatable :: rx(:), ry(:)
        integer :: k, c, CL, CR
        real(8) :: df

        allocate(rx(ugrid%nel), ry(ugrid%nel))
        rx(:) = 0.0d0
        ry(:) = 0.0d0

        ! RHS assembly: one pass over interior faces, each face feeds
        ! both cells with the identical product ((-dx)*(-df) = dx*df).
        do k = 1, ugrid%nff
            CL = fconn%CL(k)
            CR = fconn%CR(k)
            if (face%ftype(k) /= 0 .or. CR < 1) cycle

            df = f(CR) - f(CL)
            rx(CL) = rx(CL) + lsq%wdx(k)*df
            ry(CL) = ry(CL) + lsq%wdy(k)*df
            rx(CR) = rx(CR) + lsq%wdx(k)*df
            ry(CR) = ry(CR) + lsq%wdy(k)*df
        end do

        do c = 1, ugrid%nel
            grad(1,c) = lsq%ixx(c)*rx(c) + lsq%ixy(c)*ry(c)
            grad(2,c) = lsq%ixy(c)*rx(c) + lsq%iyy(c)*ry(c)
        end do

        deallocate(rx, ry)
    end subroutine lsq_grad_scalar

end module gradient_lsq
