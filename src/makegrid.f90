module makegrid
    implicit none
    public :: GridType, square_grid, ramp_grid

    ! Number of conserved equations (2D Euler: rho, rho*u, rho*v, E).
    ! A 3D extension adds rho*w -> change this to 5, nothing else.
    integer, parameter, public :: neq = 4

    ! Specific gas constant for air [J/(kg K)] — single source for the
    ! EOS T = P/(rho*Rgas) (was hardcoded as 287 in several places).
    real(8), parameter, public :: Rgas = 287.0d0

    !====================
    ! Derived type for grid data
    !====================
    type :: GridType
        integer :: Nx, Ny
        real(8), allocatable :: x(:,:), y(:,:)      ! Nodal coordinates
        real(8), allocatable :: xc(:,:), yc(:,:)    ! Cell centers
        real(8), allocatable :: vol(:,:)            ! Cell volumes
        ! integer, allocatable :: zn(:,:)             ! Zone (optional, per boundary)
        ! integer, allocatable :: ftype(:,:)
    end type GridType

    type :: UGridType
        integer :: nn, nf, nc, nif, ng
        real(8), allocatable :: xce(:,:)
        real(8), allocatable :: vol(:)     ! (nc): cell volumes
        integer, allocatable :: ic(:), jc(:) ! (nc): i,j indices of cells
    end type UGridType

    type :: FaceType
        real(8), allocatable :: Sf(:)        ! face length
        real(8), allocatable :: nx(:), ny(:)        ! face normal components
        real(8), allocatable :: fcx(:), fcy(:)      ! face centroid
        integer, allocatable :: zn(:)         ! Which zone the boundary is on
        integer, allocatable :: ftype(:)         ! What type of boundary condition should be applied to faces at this zone
        integer, allocatable :: orig_id(:)
    end type FaceType

type :: CellConn
        integer, allocatable :: global_index(:)
        ! First neighbor faces
        integer, allocatable :: faceL(:), faceR(:), faceB(:), faceT(:)
        ! First neighbor cells
        integer, allocatable :: CL(:), CR(:), CB(:), CT(:)
        ! Second neighbor faces
        integer, allocatable :: fLL(:), fRR(:), fBB(:), fTT(:)
        ! Second neighbor cells
        integer, allocatable :: CLL(:), CRR(:), CBB(:), CTT(:)
    end type CellConn

    type :: FaceConn
        integer, allocatable :: face_index(:), CL(:), CR(:)
    end type FaceConn

    type :: FaceNeighbors
        ! For each face, store the cells needed for MUSCL reconstruction
        ! CL, CR are the immediate left/right cells (already in FaceConn)
        ! CLL, CRR are the second neighbors needed for slope calculation
        integer, allocatable :: face_index(:), CL(:), CR(:), CLL(:), CRR(:)  ! (nf): second neighbors
    end type FaceNeighbors

contains

    !====================
    ! Uniform square grid
    !====================
    subroutine square_grid(grid, Nx, Ny, Lx, Ly, ftype_i, ftype_j, zn_i, zn_j)
        type(GridType), intent(out) :: grid
        integer, intent(in) :: Nx, Ny
        real(8), intent(in) :: Lx, Ly
        real(8) :: dx, dy
        real(8) :: a1, b1, c1, s1, V1
        real(8) :: a2, b2, c2, s2, V2
        integer :: i, j
        integer, allocatable, intent(out ):: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)

        dx = Lx / Nx
        dy = Ly / Ny

        allocate(grid%x(Nx+1, Ny+1))
        allocate(grid%y(Nx+1, Ny+1))
        allocate(grid%xc(Nx, Ny))
        allocate(grid%yc(Nx, Ny))
        allocate(grid%vol(Nx,Ny))
        ! allocate(grid%zn(Nx+1, Ny+1))
        ! allocate(grid%ftype(Nx+1, Ny+1))
        allocate(zn_i(Nx+1,Ny), ftype_i(Nx+1,Ny))
        allocate(zn_j(Nx,Ny+1), ftype_j(Nx,Ny+1))

        grid%Nx = Nx
        grid%Ny = Ny

        ! Node coordinates
        do j = 1, Ny+1
            do i = 1, Nx+1
                grid%x(i,j) = (i-1)*dx
                grid%y(i,j) = (j-1)*dy
            end do
        end do

        ! Cell centers
        do j = 1, Ny
            do i = 1, Nx
                grid%xc(i,j) = 0.5d0*(grid%x(i,j) + grid%x(i+1,j+1))
                grid%yc(i,j) = 0.5d0*(grid%y(i,j) + grid%y(i+1,j+1))

                ! Work on Volumes
                a1 = sqrt((grid%x(i+1,j) - grid%x(i,j))**2 + (grid%y(i+1,j) - grid%y(i,j))**2)
                b1 = sqrt((grid%x(i+1,j+1) - grid%x(i,j))**2 + (grid%y(i+1,j+1) - grid%y(i,j))**2)
                c1 = sqrt((grid%x(i+1,j+1) - grid%x(i+1,j))**2 + (grid%y(i+1,j+1) - grid%y(i+1,j))**2)
                s1 = (a1 + b1 + c1) / 2
                V1 = sqrt(s1*(s1-a1)*(s1-b1)*(s1-c1))
                
                a2 = sqrt((grid%x(i,j+1) - grid%x(i,j))**2 + (grid%y(i,j+1) - grid%y(i,j))**2)
                b2 = b1
                c2 = sqrt((grid%x(i+1,j+1) - grid%x(i,j+1))**2 + (grid%y(i+1,j+1) - grid%y(i,j+1))**2)
                s2 = (a2 + b2 + c2) / 2
                V2 = sqrt(s2*(s2-a2)*(s2-b2)*(s2-c2))

                grid%vol(i, j) = V1 + V2
            end do
        end do

        ! Set up zones and facetypes for square
        do j = 1, Ny
            do i = 1, Nx+1
                if (i == 1) then
                    zn_i(i,j)    = 1      ! left boundary
                    ftype_i(i,j) = 1
                else if (i == Nx+1) then
                    zn_i(i,j)    = 2      ! right boundary
                    ftype_i(i,j) = 1
                else
                    zn_i(i,j)    = 0
                    ftype_i(i,j) = 0
                end if
            end do
        end do

        do j = 1, Ny+1
            do i = 1, Nx
                if (j == 1) then
                    zn_j(i,j)    = 3      ! bottom boundary
                    ftype_j(i,j) = 1
                else if (j == Ny+1) then
                    zn_j(i,j)    = 4      ! top boundary
                    ftype_j(i,j) = 1
                else
                    zn_j(i,j)    = 0
                    ftype_j(i,j) = 0
                end if
            end do
        end do
        print *, 'Square grid generated: ', Nx, ' x ', Ny
    end subroutine square_grid

    !====================
    ! Ramp grid (bottom wall with a ramp)
    !====================
    subroutine ramp_grid(grid, Nx, Ny, Lx, Ly, ramp_angle, ftype_i, ftype_j, zn_i, zn_j)
        type(GridType), intent(out) :: grid
        integer, intent(in) :: Nx, Ny
        real(8), intent(in) :: Lx, Ly, ramp_angle
        real(8) :: dx, dy, rs, re, rampslope, rampmaxh
        real(8) :: a1, b1, c1, s1, V1
        real(8) :: a2, b2, c2, s2, V2
        integer :: i, j
        integer, allocatable, intent(out) :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)

        dx = Lx / Nx
        dy = Ly / Ny
        rs = Lx/3.0d0
        re = 2.0d0*Lx/3.0d0
        rampslope = tan(ramp_angle * atan(1.0d0)/45.0d0)  ! degrees to radians
        rampmaxh = rampslope * (re - rs)

        allocate(grid%x(Nx+1, Ny+1))
        allocate(grid%y(Nx+1, Ny+1))
        allocate(grid%xc(Nx, Ny))
        allocate(grid%yc(Nx, Ny))
        allocate(grid%vol(Nx,Ny))
        ! allocate(grid%zn(Nx+1, Ny+1))
        ! allocate(grid%ftype(Nx+1, Ny+1))
        allocate(zn_i(Nx+1,Ny), ftype_i(Nx+1,Ny))
        allocate(zn_j(Nx,Ny+1), ftype_j(Nx,Ny+1))

        grid%Nx = Nx
        grid%Ny = Ny

        ! Node x positions
        do j = 1, Ny+1
            do i = 1, Nx+1
                grid%x(i,j) = (i-1)*dx
            end do
        end do

        ! Bottom wall ramp profile
        do i = 1, Nx+1
            if (grid%x(i,1) < rs) then
                grid%y(i,1) = 0.0d0
            elseif (grid%x(i,1) <= re) then
                grid%y(i,1) = rampslope*(grid%x(i,1)-rs)
            else
                grid%y(i,1) = rampmaxh
            end if
        end do

        ! Top boundary (flat)
        grid%y(:,Ny+1) = Ly

        ! Interior points (linear in y)
        do j = 2, Ny
            do i = 1, Nx+1
                grid%y(i,j) = (1.0d0 - (j-1.0d0)/Ny)*grid%y(i,1) + ((j-1.0d0)/Ny)*Ly
            end do
        end do

        ! Cell centers
        do j = 1, Ny
            do i = 1, Nx
                grid%xc(i,j) = 0.25d0*(grid%x(i,j)+grid%x(i+1,j)+grid%x(i,j+1)+grid%x(i+1,j+1))
                grid%yc(i,j) = 0.25d0*(grid%y(i,j)+grid%y(i+1,j)+grid%y(i,j+1)+grid%y(i+1,j+1))

                ! Work on Volumes
                a1 = sqrt((grid%x(i+1,j) - grid%x(i,j))**2 + (grid%y(i+1,j) - grid%y(i,j))**2)
                b1 = sqrt((grid%x(i+1,j+1) - grid%x(i,j))**2 + (grid%y(i+1,j+1) - grid%y(i,j))**2)
                c1 = sqrt((grid%x(i+1,j+1) - grid%x(i+1,j))**2 + (grid%y(i+1,j+1) - grid%y(i+1,j))**2)
                s1 = (a1 + b1 + c1) / 2
                V1 = sqrt(s1*(s1-a1)*(s1-b1)*(s1-c1))
                
                a2 = sqrt((grid%x(i,j+1) - grid%x(i,j))**2 + (grid%y(i,j+1) - grid%y(i,j))**2)
                b2 = b1
                c2 = sqrt((grid%x(i+1,j+1) - grid%x(i,j+1))**2 + (grid%y(i+1,j+1) - grid%y(i,j+1))**2)
                s2 = (a2 + b2 + c2) / 2
                V2 = sqrt(s2*(s2-a2)*(s2-b2)*(s2-c2))

                grid%vol(i, j) = V1 + V2
            end do
        end do

        ! Set up zones and facetypes for square
        do j = 1, Ny
            do i = 1, Nx+1
                if (i == 1) then
                    zn_i(i,j)    = 1      ! left boundary
                    ftype_i(i,j) = 2      ! Inflow
                else if (i == Nx+1) then
                    zn_i(i,j)    = 2      ! right boundary
                    ftype_i(i,j) = 3      ! Supersonic outflow
                else
                    zn_i(i,j)    = 0
                    ftype_i(i,j) = 0
                end if
            end do
        end do

        do j = 1, Ny+1
            do i = 1, Nx
                if (j == 1) then
                    zn_j(i,j)    = 3      ! bottom boundary
                    ftype_j(i,j) = 1
                else if (j == Ny+1) then
                    zn_j(i,j)    = 4      ! top boundary
                    ftype_j(i,j) = 1
                else
                    zn_j(i,j)    = 0
                    ftype_j(i,j) = 0
                end if
            end do
        end do
        print *, 'Ramp grid generated: ', Nx, ' x ', Ny, ' ramp angle =', ramp_angle
    end subroutine ramp_grid

    !====================================================================
    ! Flat-plate grid: rectangular domain, nodes clustered toward the
    ! bottom (no-slip) wall with geometric wall-normal spacing.
    !   dy1 = height of the first cell off the wall.
    !   The growth ratio r is solved so the Ny cells sum to Ly.
    ! Boundaries:  bottom = no-slip wall (ftype 1, viscFlux keys on this)
    !              left   = supersonic inflow  (ftype 2)
    !              right  = supersonic outflow (ftype 3)
    !              top    = supersonic far-field / outflow (ftype 3)
    !====================================================================
    subroutine flat_plate_grid(grid, Nx, Ny, Lx, Ly, dy1, ftype_i, ftype_j, zn_i, zn_j)
        type(GridType), intent(out) :: grid
        integer, intent(in) :: Nx, Ny
        real(8), intent(in) :: Lx, Ly, dy1
        integer, allocatable, intent(out) :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)
        real(8) :: dx, rr, rlo, rhi, ssum
        real(8) :: ydist(Ny+1)
        real(8) :: a1,b1,c1,s1,V1, a2,b2,c2,s2,V2
        integer :: i, j, it

        dx = Lx / Nx

        allocate(grid%x(Nx+1,Ny+1), grid%y(Nx+1,Ny+1))
        allocate(grid%xc(Nx,Ny), grid%yc(Nx,Ny), grid%vol(Nx,Ny))
        allocate(zn_i(Nx+1,Ny), ftype_i(Nx+1,Ny))
        allocate(zn_j(Nx,Ny+1), ftype_j(Nx,Ny+1))
        grid%Nx = Nx; grid%Ny = Ny

        ! --- solve geometric ratio r so dy1*(r^Ny - 1)/(r - 1) = Ly ---
        if (dy1*Ny >= Ly) then
            rr = 1.0d0          ! requested first cell too large -> uniform
        else
            rlo = 1.0d0 + 1.0d-9
            rhi = 2.0d0
            do it = 1, 200
                rr = 0.5d0*(rlo+rhi)
                ssum = dy1*(rr**Ny - 1.0d0)/(rr - 1.0d0)
                if (ssum > Ly) then
                    rhi = rr
                else
                    rlo = rr
                end if
            end do
        end if

        ! --- wall-normal node distribution (clustered at j=1) ---
        ydist(1) = 0.0d0
        if (rr == 1.0d0) then
            do j = 2, Ny+1
                ydist(j) = Ly*real(j-1,8)/real(Ny,8)
            end do
        else
            do j = 2, Ny+1
                ydist(j) = dy1*(rr**(j-1) - 1.0d0)/(rr - 1.0d0)
            end do
            ydist(Ny+1) = Ly    ! pin top exactly
        end if

        ! --- nodes (same y-distribution in every column) ---
        do j = 1, Ny+1
            do i = 1, Nx+1
                grid%x(i,j) = (i-1)*dx
                grid%y(i,j) = ydist(j)
            end do
        end do

        ! --- cell centers + volumes (same triangle split as ramp_grid) ---
        do j = 1, Ny
            do i = 1, Nx
                grid%xc(i,j) = 0.25d0*(grid%x(i,j)+grid%x(i+1,j)+grid%x(i,j+1)+grid%x(i+1,j+1))
                grid%yc(i,j) = 0.25d0*(grid%y(i,j)+grid%y(i+1,j)+grid%y(i,j+1)+grid%y(i+1,j+1))

                a1 = sqrt((grid%x(i+1,j)-grid%x(i,j))**2 + (grid%y(i+1,j)-grid%y(i,j))**2)
                b1 = sqrt((grid%x(i+1,j+1)-grid%x(i,j))**2 + (grid%y(i+1,j+1)-grid%y(i,j))**2)
                c1 = sqrt((grid%x(i+1,j+1)-grid%x(i+1,j))**2 + (grid%y(i+1,j+1)-grid%y(i+1,j))**2)
                s1 = 0.5d0*(a1+b1+c1); V1 = sqrt(s1*(s1-a1)*(s1-b1)*(s1-c1))

                a2 = sqrt((grid%x(i,j+1)-grid%x(i,j))**2 + (grid%y(i,j+1)-grid%y(i,j))**2)
                b2 = b1
                c2 = sqrt((grid%x(i+1,j+1)-grid%x(i,j+1))**2 + (grid%y(i+1,j+1)-grid%y(i,j+1))**2)
                s2 = 0.5d0*(a2+b2+c2); V2 = sqrt(s2*(s2-a2)*(s2-b2)*(s2-c2))

                grid%vol(i,j) = V1 + V2
            end do
        end do

        ! --- i-faces: left = inflow (2), right = outflow (3) ---
        do j = 1, Ny
            do i = 1, Nx+1
                if (i == 1) then
                    zn_i(i,j) = 1; ftype_i(i,j) = 2
                elseif (i == Nx+1) then
                    zn_i(i,j) = 2; ftype_i(i,j) = 3
                else
                    zn_i(i,j) = 0; ftype_i(i,j) = 0
                end if
            end do
        end do

        ! --- j-faces: bottom = no-slip wall (1), top = far-field outflow (3) ---
        do j = 1, Ny+1
            do i = 1, Nx
                if (j == 1) then
                    zn_j(i,j) = 3; ftype_j(i,j) = 1
                elseif (j == Ny+1) then
                    zn_j(i,j) = 4; ftype_j(i,j) = 3
                else
                    zn_j(i,j) = 0; ftype_j(i,j) = 0
                end if
            end do
        end do

        print '(A,I0,A,I0,A,ES10.3,A,F8.5)', ' Flat-plate grid: ', Nx, ' x ', Ny, &
              '  dy1=', dy1, '  stretch r=', rr
    end subroutine flat_plate_grid

        !------------------------------------------------------------------
    ! Cylinder/elliptical-outer grid (fan of angle theta_deg, elliptical outer)
    !------------------------------------------------------------------
    subroutine cylinder_grid(grid, Nx, Ny, R, Rout_x, Rout_y, theta_deg, stretchFactor, ftype_i, ftype_j, zn_i, zn_j)
        implicit none
        type(GridType), intent(out) :: grid
        integer, intent(in) :: Nx, Ny                 ! number of cells (i: angular, j: radial)
        real(8), intent(in) :: R                      ! inner radius (m) - e.g., 0.10 for 10 cm
        real(8), intent(in) :: Rout_x, Rout_y         ! outer ellipse semi-axes (m)
        real(8), intent(in) :: theta_deg              ! angular span in degrees (e.g. 160.0d0)
        real(8), intent(in), optional :: stretchFactor ! radial stretching factor (>0), default 1.0 (linear)
        integer, allocatable, intent(out) :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)

        real(8) :: sf
        integer :: i, j
        real(8) :: dtheta, theta_half, theta
        real(8) :: rx_j, ry_j, R_ij
        real(8) :: rfrac_num, rfrac_den
        real(8) :: router_x_j, router_y_j
        real(8) :: a1, b1, c1, s1, V1
        real(8) :: a2, b2, c2, s2, V2
        real(8) :: eps
        real(8), allocatable :: radialR_x(:), radialR_y(:)

        ! local node coordinates
        allocate(grid%x(Nx+1, Ny+1))
        allocate(grid%y(Nx+1, Ny+1))

        ! cell arrays
        allocate(grid%xc(Nx, Ny))
        allocate(grid%yc(Nx, Ny))
        allocate(grid%vol(Nx,Ny))
        ! allocate(grid%zn(Nx+1, Ny+1))
        ! allocate(grid%ftype(Nx+1, Ny+1))
        allocate(zn_i(Nx+1,Ny), ftype_i(Nx+1,Ny))
        allocate(zn_j(Nx,Ny+1), ftype_j(Nx,Ny+1))

        grid%Nx = Nx
        grid%Ny = Ny

        eps = 1.0d-14

        ! stretchFactor default
        if (present(stretchFactor)) then
            sf = stretchFactor
        else
            sf = 1.0d0
        end if

        ! convert theta to radians and half-span
        theta_half = 0.5d0 * theta_deg * atan(1.0d0) * 4.0d0 / 180.0d0  ! theta_deg * pi/180 / 2
        ! angular node spacing: i = 1 .. Nx+1
        dtheta = (2.0d0 * theta_half) / real(Nx, kind=8)

        ! Precompute radial elliptical semi-axes at each radial node (j = 1 .. Ny+1)
        allocate(radialR_x(Ny+1), radialR_y(Ny+1))

        if (abs(sf - 1.0d0) < 1.0d-12) then
            ! linear interpolation from R to Rout_x / Rout_y
            do j = 1, Ny+1
                radialR_x(j) = R + (Rout_x - R) * real(j-1,kind=8) / real(Ny,kind=8)
                radialR_y(j) = R + (Rout_y - R) * real(j-1,kind=8) / real(Ny,kind=8)
            end do
        else
            ! geometric stretching: R_xj = R + (Rout_x - R)*(sf**(j-1) - 1)/(sf**Ny - 1)
            ! j=1 -> R (inner wall), j=Ny+1 -> Rout_x; spacing grows by sf per
            ! layer, so cells cluster at the wall for sf > 1. (The previous
            ! form 1 - sf**(Ny+1-j) put j=1 on the OUTER ellipse, opposite to
            ! the linear branch, so the j=1 wall BC landed on the far field.)
            rfrac_den = sf**real(Ny, kind=8) - 1.0d0
            if (abs(rfrac_den) < eps) then
                ! fallback to linear if denominator too small
                do j = 1, Ny+1
                    radialR_x(j) = R + (Rout_x - R) * real(j-1,kind=8) / real(Ny,kind=8)
                    radialR_y(j) = R + (Rout_y - R) * real(j-1,kind=8) / real(Ny,kind=8)
                end do
            else
                do j = 1, Ny+1
                    rfrac_num = sf**real(j-1, kind=8) - 1.0d0
                    radialR_x(j) = R + (Rout_x - R) * rfrac_num / rfrac_den
                    radialR_y(j) = R + (Rout_y - R) * rfrac_num / rfrac_den
                end do
            end if
        end if

        ! Build nodal coordinates: i -> angular nodes, j -> radial nodes
        ! theta(i) = -theta_half + (i-1)*dtheta
        do i = 1, Nx+1
            theta = -theta_half + dtheta * real(i-1, kind=8)
            do j = 1, Ny+1
                router_x_j = radialR_x(j)
                router_y_j = radialR_y(j)
                ! elliptical radial mapping formula (C++): R_ij = (Rx*Ry) / sqrt(Rx^2*sin^2(theta) + Ry^2*cos^2(theta))
                ! This yields a smooth elliptical outer contour when j = Ny+1.
                R_ij = (router_x_j * router_y_j) / sqrt( (router_x_j*router_x_j)*(sin(theta)**2) + (router_y_j*router_y_j)*(cos(theta)**2) )
                ! map to Cartesian (stagnation at theta=0 -> x positive)
                grid%x(i,j) = -R_ij * cos(theta)
                grid%y(i,j) = R_ij * sin(theta)
            end do
        end do

        ! Compute cell centers and volumes (same triangle-split approach used elsewhere)
        do j = 1, Ny
            do i = 1, Nx
                grid%xc(i,j) = 0.25d0*(grid%x(i,j) + grid%x(i+1,j) + grid%x(i,j+1) + grid%x(i+1,j+1))
                grid%yc(i,j) = 0.25d0*(grid%y(i,j) + grid%y(i+1,j) + grid%y(i,j+1) + grid%y(i+1,j+1))

                ! Triangulate the quad into two triangles and compute areas
                a1 = sqrt((grid%x(i+1,j) - grid%x(i,j))**2 + (grid%y(i+1,j) - grid%y(i,j))**2)
                b1 = sqrt((grid%x(i+1,j+1) - grid%x(i,j))**2 + (grid%y(i+1,j+1) - grid%y(i,j))**2)
                c1 = sqrt((grid%x(i+1,j+1) - grid%x(i+1,j))**2 + (grid%y(i+1,j+1) - grid%y(i+1,j))**2)
                s1 = (a1 + b1 + c1) / 2.0d0
                V1 = sqrt(max(0.0d0, s1*(s1-a1)*(s1-b1)*(s1-c1)))

                a2 = sqrt((grid%x(i,j+1) - grid%x(i,j))**2 + (grid%y(i,j+1) - grid%y(i,j))**2)
                b2 = b1
                c2 = sqrt((grid%x(i+1,j+1) - grid%x(i,j+1))**2 + (grid%y(i+1,j+1) - grid%y(i,j+1))**2)
                s2 = (a2 + b2 + c2) / 2.0d0
                V2 = sqrt(max(0.0d0, s2*(s2-a2)*(s2-b2)*(s2-c2)))

                grid%vol(i, j) = V1 + V2
            end do
        end do

                ! Set up zones and facetypes for square
        do j = 1, Ny
            do i = 1, Nx+1
                if (i == 1) then
                    zn_i(i,j)    = 1      ! left boundary
                    ftype_i(i,j) = 3      ! Inflow
                else if (i == Nx+1) then
                    zn_i(i,j)    = 2      ! right boundary
                    ftype_i(i,j) = 3      ! Supersonic outflow
                else
                    zn_i(i,j)    = 0
                    ftype_i(i,j) = 0
                end if
            end do
        end do

        do j = 1, Ny+1
            do i = 1, Nx
                if (j == 1) then
                    zn_j(i,j)    = 3      ! bottom boundary
                    ftype_j(i,j) = 1
                else if (j == Ny+1) then
                    zn_j(i,j)    = 4      ! top boundary
                    ftype_j(i,j) = 2
                else
                    zn_j(i,j)    = 0
                    ftype_j(i,j) = 0
                end if
            end do
        end do

        ! print *, 'Face types written to facetypes.dat'
        print *, 'Cylinder/elliptical grid generated: ', Nx, ' x ', Ny, ' inner R =', R, &
                 ' outer (Rout_x,Rout_y)=', Rout_x, Rout_y, ' theta_deg=', theta_deg

        deallocate(radialR_x, radialR_y)

    end subroutine cylinder_grid

    subroutine unwrapgrid(grid, ugrid)
        implicit none
        type(GridType), intent(in)   :: grid
        type(UGridType), intent(out) :: ugrid
        integer                      :: nn, nf, nc 
        real(8), allocatable         :: xce(:,:)
        integer :: i, j, global_index, Nx, Ny

        Nx = grid%Nx
        Ny = grid%Ny

        allocate(ugrid%xce(2,Nx*Ny))
        allocate(ugrid%vol(Nx*Ny))
        allocate(ugrid%ic(Nx*Ny))
        allocate(ugrid%jc(Nx*Ny))

        ugrid%nn = (Nx+1) * (Ny+1)
        ugrid%nf = (Nx) * (Ny+1) + (Nx+1) * (Ny)
        ugrid%nc = Nx * Ny


        ! Create array of cell centroids
        do j = 1, Ny
            do i = 1, Nx
                global_index = i+(j-1)*Nx
                ugrid%xce(1, global_index) = grid%xc(i,j)
                ugrid%xce(2, global_index) = grid%yc(i,j)
                ugrid%vol(global_index)    = grid%vol(i,j)
                ugrid%ic(global_index)     = i
                ugrid%jc(global_index)     = j
            end do
        end do

        open(22, file='cell_indices.dat', status='replace', action='write')
        write(22, '(A)') 'Global_Index    i    j    xc         yc        vol'
        do global_index = 1, Nx*Ny
            write(22,'(I6,3X,I3,3X,I3,3X,F10.5,3X,F10.5,3X,E12.4)') global_index, &
                ugrid%ic(global_index), ugrid%jc(global_index), &
                ugrid%xce(1,global_index), ugrid%xce(2,global_index), ugrid%vol(global_index)
        end do
        close(22)

    end subroutine unwrapgrid

    subroutine faceinfo(grid, ugrid, face, zn_i, zn_j, ftype_i, ftype_j)
        implicit none
        type(GridType), intent(in)      :: grid
        type(UGridType), intent(inout)  :: ugrid
        type(FaceType), intent(out)     :: face

        integer :: Nx, Ny, nf
        integer :: i, j, numface, k
        real(8), allocatable :: dx_i(:,:), dy_i(:,:), S_i(:,:), nx_i(:,:), ny_i(:,:), fcx_i(:,:), fcy_i(:,:)
        real(8), allocatable :: dx_j(:,:), dy_j(:,:), S_j(:,:), nx_j(:,:), ny_j(:,:), fcx_j(:,:), fcy_j(:,:)
        integer, intent(in)  :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)
        integer :: idx(ugrid%nf), p, q, tmpi
        real(8) :: tmpr
        ! Now create sorted copies
        real(8), allocatable :: Sf2(:), nx2(:), ny2(:), fcx2(:), fcy2(:)
        integer, allocatable :: zn2(:), ftype2(:), orig2(:)


        Nx = grid%Nx
        Ny = grid%Ny
        nf = ugrid%nf

        ! allocate face-storage sized to face counts:
        allocate(dx_i(Nx+1,Ny), dy_i(Nx+1,Ny), S_i(Nx+1,Ny))
        allocate(nx_i(Nx+1,Ny), ny_i(Nx+1,Ny), fcx_i(Nx+1,Ny), fcy_i(Nx+1,Ny))

        allocate(dx_j(Nx,Ny+1), dy_j(Nx,Ny+1), S_j(Nx,Ny+1))
        allocate(nx_j(Nx,Ny+1), ny_j(Nx,Ny+1), fcx_j(Nx,Ny+1), fcy_j(Nx,Ny+1))

        allocate(face%Sf(nf), face%nx(nf), face%ny(nf), face%fcx(nf), face%fcy(nf), face%zn(nf), face%ftype(nf), face%orig_id(nf))

        !--- Compute i-faces (vertical) (i = 1..Nx+1, j = 1..Ny)
        do j = 1, Ny
            do i = 1, Nx+1
                dx_i(i,j) = grid%x(i,j+1) - grid%x(i,j)
                dy_i(i,j) = grid%y(i,j+1) - grid%y(i,j)
                S_i(i,j)  = sqrt(dx_i(i,j)**2 + dy_i(i,j)**2)

                nx_i(i,j) =  dy_i(i,j)/S_i(i,j)
                ny_i(i,j) = -dx_i(i,j)/S_i(i,j)

                ! Convention: the face normal points from CL toward CR.
                ! (dy,-dx) points in the +i direction, which is CL->CR for
                ! interior faces, but at i=1 the only cell (CL) is on the
                ! +i side, so flip to keep the normal outward (CL -> ghost).
                if (i == 1) then
                    nx_i(i,j) = -nx_i(i,j)
                    ny_i(i,j) = -ny_i(i,j)
                end if

                fcx_i(i,j) = 0.5d0*(grid%x(i,j) + grid%x(i,j+1))
                fcy_i(i,j) = 0.5d0*(grid%y(i,j) + grid%y(i,j+1))
            end do
        end do

        !--- Compute j-faces (horizontal) (i = 1..Nx, j = 1..Ny+1)
        do j = 1, Ny+1
            do i = 1, Nx
                dx_j(i,j) = grid%x(i+1,j) - grid%x(i,j)
                dy_j(i,j) = grid%y(i+1,j) - grid%y(i,j)
                S_j(i,j)  = sqrt(dx_j(i,j)**2 + dy_j(i,j)**2)

                nx_j(i,j) = -dy_j(i,j)/S_j(i,j)
                ny_j(i,j) =  dx_j(i,j)/S_j(i,j)

                ! Same convention as i-faces: (-dy,dx) points in +j (CL->CR
                ! for interior faces), but at j=1 the only cell (CL) is on
                ! the +j side, so flip to keep the normal outward.
                if (j == 1) then
                    nx_j(i,j) = -nx_j(i,j)
                    ny_j(i,j) = -ny_j(i,j)
                end if

                fcx_j(i,j) = 0.5d0*(grid%x(i,j) + grid%x(i+1,j))
                fcy_j(i,j) = 0.5d0*(grid%y(i,j) + grid%y(i+1,j))
            end do
        end do

        !--- Unwrap into 1D face list (i-faces then j-faces)
        numface = 0

        ! i-faces first
        do j = 1, Ny
            do i = 1, Nx+1
                numface = numface + 1
                face%Sf(numface)    = S_i(i,j)
                face%nx(numface)    = nx_i(i,j)
                face%ny(numface)    = ny_i(i,j)
                face%fcx(numface)   = fcx_i(i,j)
                face%fcy(numface)   = fcy_i(i,j)
                face%zn(numface)    = zn_i(i,j)
                face%ftype(numface) = ftype_i(i,j)
                face%orig_id(numface) = numface
            end do
        end do

        ! j-faces next
        do j = 1, Ny+1
            do i = 1, Nx
                numface = numface + 1
                face%Sf(numface)    = S_j(i,j)
                face%nx(numface)    = nx_j(i,j)
                face%ny(numface)    = ny_j(i,j)
                face%fcx(numface)   = fcx_j(i,j)
                face%fcy(numface)   = fcy_j(i,j)
                face%zn(numface)    = zn_j(i,j)
                face%ftype(numface) = ftype_j(i,j)
                face%orig_id(numface) = numface
            end do
        end do

        !--- Now compute nif reliably as count of interior faces (zn==0)
        k = 0
        do i = 1, numface
            if (face%zn(i) == 0) k = k + 1
        end do
        ugrid%nif = k
        ugrid%ng  = numface - k

        !==============================================================
        ! Sort faces: interior (zn=0) first, then by ascending zn
        !==============================================================
        ! Create index list
        do p = 1, nf
            idx(p) = p
        end do

        ! Sort index list by (zn, original_index) using simple stable bubble-sort
        do p = 1, nf-1
            do q = p+1, nf
                if ( (face%zn(idx(p)) > face%zn(idx(q))) ) then
                    tmpi    = idx(p)
                    idx(p)  = idx(q)
                    idx(q)  = tmpi
                end if
            end do
        end do

        allocate(Sf2(nf), nx2(nf), ny2(nf), fcx2(nf), fcy2(nf), zn2(nf), ftype2(nf), orig2(nf))

        do p = 1, nf
            Sf2(p)    = face%Sf(   idx(p) )
            nx2(p)    = face%nx(   idx(p) )
            ny2(p)    = face%ny(   idx(p) )
            fcx2(p)   = face%fcx(  idx(p) )
            fcy2(p)   = face%fcy(  idx(p) )
            zn2(p)    = face%zn(   idx(p) )
            ftype2(p) = face%ftype(idx(p) )
            orig2(p) = face%orig_id(idx(p))
        end do

        ! Copy back to main arrays
        face%Sf    = Sf2
        face%nx    = nx2
        face%ny    = ny2
        face%fcx   = fcx2
        face%fcy   = fcy2
        face%zn    = zn2
        face%ftype = ftype2
        face%orig_id = orig2

        !--- Debugging output
        open(33, file='faces.dat', status='replace', action='write')
        do i = 1, numface
            write(33, *) i, face%Sf(i), face%fcx(i), face%fcy(i), face%nx(i), face%ny(i), face%zn(i), face%ftype(i)
        end do
        close(33)

    end subroutine faceinfo


    subroutine gridconn(grid, ugrid, face, cconn)
        implicit none
        type(GridType), intent(in)  :: grid
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(CellConn), intent(out) :: cconn
        integer :: Nx, Ny, nc, nf, i, orig_id, sorted_id
        integer, allocatable :: orig_to_sorted(:)

        Nx = grid%Nx
        Ny = grid%Ny
        nc = ugrid%nc
        nf = ugrid%nf

        ! Create reverse mapping: original face ID -> sorted face ID
        allocate(orig_to_sorted(nf))
        do sorted_id = 1, nf
            orig_id = face%orig_id(sorted_id)
            orig_to_sorted(orig_id) = sorted_id
        end do

        allocate(cconn%global_index(nc), cconn%faceL(nc), cconn%faceR(nc), cconn%faceB(nc), cconn%faceT(nc))

        ! Loop over all cells and store the sorted face IDs of all 4 faces (L-R-B-T)
        do i = 1, nc
            cconn%global_index(i) = i
            
            ! Compute original face IDs
            orig_id = (Nx+1) * (ugrid%jc(i) - 1) + ugrid%ic(i)
            cconn%faceL(i) = orig_to_sorted(orig_id)
            
            cconn%faceR(i) = orig_to_sorted(orig_id + 1)
            
            orig_id = (Nx+1) * Ny + (ugrid%jc(i)-1)*Nx + ugrid%ic(i)
            cconn%faceB(i) = orig_to_sorted(orig_id)
            
            orig_id = (Nx+1) * Ny + (ugrid%jc(i))*Nx + ugrid%ic(i)
            cconn%faceT(i) = orig_to_sorted(orig_id)
        end do

        open(22, file='gridconn.dat', status='replace', action='write')
        write(22, '(A)') 'Cell  Global_Index  faceL  faceR  faceB  faceT'
        do i = 1, nc
            write(22, '(6I8)') i, cconn%global_index(i), &
                cconn%faceL(i), cconn%faceR(i), &
                cconn%faceB(i), cconn%faceT(i)
        end do
        close(22)
        
        deallocate(orig_to_sorted)

    end subroutine gridconn

    subroutine cell2cell(ugrid, face, cconn, fconn)
        implicit none
        type(UGridType), intent(in)   :: ugrid
        type(FaceType), intent(in)    :: face
        type(FaceConn), intent(in)    :: fconn
        type(CellConn), intent(inout) :: cconn
        integer :: nc, i, fL, fR, fT, fB
        integer :: CL, CR, CT, CB, CLL, CRR, CTT, CBB
        integer :: fLL, fRR, fTT, fBB

        nc = ugrid%nc

        ! Allocate the neighbor arrays
        allocate(cconn%CL(nc), cconn%CR(nc), cconn%CT(nc), cconn%CB(nc))
        allocate(cconn%CLL(nc), cconn%CRR(nc), cconn%CTT(nc), cconn%CBB(nc))
        allocate(cconn%fLL(nc), cconn%fRR(nc), cconn%fTT(nc), cconn%fBB(nc))

        ! Initialize all to -999 (sentinel for non-existent)
        cconn%CL = -999; cconn%CR = -999; cconn%CT = -999; cconn%CB = -999
        cconn%CLL = -999; cconn%CRR = -999; cconn%CTT = -999; cconn%CBB = -999
        cconn%fLL = -999; cconn%fRR = -999; cconn%fTT = -999; cconn%fBB = -999

        ! Loop over all cells and determine neighboring cells
        do i = 1, nc
            ! Get the sorted face indices for this cell
            fL = cconn%faceL(i)
            fR = cconn%faceR(i)
            fT = cconn%faceT(i)
            fB = cconn%faceB(i)

            !========================================
            ! LEFT NEIGHBOR (CL)
            !========================================
            if (face%ftype(fL) /= 0) then
                ! Boundary face - no left neighbor (or use ghost cell index)
                CL = fL  ! or could use fL to indicate ghost cell
                fLL = -999
                CLL = -999
            else
                ! Interior face - current cell should be CR of this face
                if (fconn%CR(fL) == i) then
                    CL = fconn%CL(fL)
                    ! Now get CL's left face and neighbor
                    fLL = cconn%faceL(CL)
                    if (face%ftype(fLL) /= 0) then
                        CLL = fLL  ! CL is on a boundary
                    else
                        if (fconn%CR(fLL) == CL) then
                            CLL = fconn%CL(fLL)
                        else
                            CLL = -999  ! Error case
                        end if
                    end if
                else
                    CL = -999  ! Error: connectivity mismatch
                    fLL = -999
                    CLL = -999
                end if
            end if

            !========================================
            ! RIGHT NEIGHBOR (CR)
            !========================================
            if (face%ftype(fR) /= 0) then
                CR = fR
                fRR = -999
                CRR = -999
            else
                if (fconn%CL(fR) == i) then
                    CR = fconn%CR(fR)
                    fRR = cconn%faceR(CR)
                    if (face%ftype(fRR) /= 0) then
                        CRR = fRR
                    else
                        if (fconn%CL(fRR) == CR) then
                            CRR = fconn%CR(fRR)
                        else
                            CRR = -999
                        end if
                    end if
                else
                    CR = -999
                    fRR = -999
                    CRR = -999
                end if
            end if

            !========================================
            ! BOTTOM NEIGHBOR (CB)
            !========================================
            if (face%ftype(fB) /= 0) then
                CB = fB
                fBB = -999
                CBB = -999
            else
                if (fconn%CR(fB) == i) then
                    CB = fconn%CL(fB)
                    fBB = cconn%faceB(CB)
                    if (face%ftype(fBB) /= 0) then
                        CBB = fBB
                    else
                        if (fconn%CR(fBB) == CB) then
                            CBB = fconn%CL(fBB)
                        else
                            CBB = -999
                        end if
                    end if
                else
                    CB = -999
                    fBB = -999
                    CBB = -999
                end if
            end if

            !========================================
            ! TOP NEIGHBOR (CT)
            !========================================
            if (face%ftype(fT) /= 0) then
                CT = fT
                fTT = -999
                CTT = -999
            else
                if (fconn%CL(fT) == i) then
                    CT = fconn%CR(fT)
                    fTT = cconn%faceT(CT)
                    if (face%ftype(fTT) /= 0) then
                        CTT = fTT
                    else
                        if (fconn%CL(fTT) == CT) then
                            CTT = fconn%CR(fTT)
                        else
                            CTT = -999
                        end if
                    end if
                else
                    CT = -999
                    fTT = -999
                    CTT = -999
                end if
            end if

            ! Store in arrays
            cconn%CL(i)  = CL;   cconn%CR(i) = CR
            cconn%CT(i)  = CT;   cconn%CB(i) = CB
            cconn%CLL(i) = CLL; cconn%CRR(i) = CRR
            cconn%CTT(i) = CTT; cconn%CBB(i) = CBB
            cconn%fLL(i) = fLL; cconn%fRR(i) = fRR
            cconn%fTT(i) = fTT; cconn%fBB(i) = fBB

            ! Print diagnostics
            ! print *, 'Cell ', i
            ! print *, '  faces: L=', fL, ' R=', fR, ' B=', fB, ' T=', fT
            ! print *, '  1st neighbors: L=', CL, ' R=', CR, ' B=', CB, ' T=', CT
            ! print *, '  2nd faces:     L=', fLL, ' R=', fRR, ' B=', fBB, ' T=', fTT
            ! print *, '  2nd neighbors: L=', CLL, ' R=', CRR, ' B=', CBB, ' T=', CTT
        end do

        ! Write to file with aligned headers and columns
        open(24, file='cell2cell.dat', status='replace', action='write')

        ! Print header with same column widths as data
        write(24, ' (A6,1X,A6,1X,A6,1X,A6,1X,A6,1X,A6,1X,A6,1X,A6,1X,A6,1X,A6,1X,A6,1X,A6,1X,A6,1X,A6,1X,A6,1X,A6,1X,A6)') &
            'Cell','CL','CR','CT','CB','CLL','CRR','CTT','CBB','fL','fR','fT','fB','fLL','fRR','fTT','fBB'

        ! Data: use I6 for integers, 1 space between columns
        do i = 1, nc
            write(24, '(17I7)') i, cconn%CL(i), cconn%CR(i), cconn%CT(i), cconn%CB(i), &
                                cconn%CLL(i), cconn%CRR(i), cconn%CTT(i), cconn%CBB(i), &
                                cconn%faceL(i), cconn%faceR(i), cconn%faceT(i), cconn%faceB(i), &
                                cconn%fLL(i), cconn%fRR(i), cconn%fTT(i), cconn%fBB(i)
        end do

        close(24)

    end subroutine cell2cell

    subroutine faceconncart(grid, ugrid, face, fconn)
        implicit none
        type(GridType), intent(in) :: grid
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in) :: face
        type(FaceConn), intent(out):: fconn

        integer :: Nx, Ny, nf
        integer :: i, j, nat_id, sorted_id, nat2

        Nx = grid%Nx
        Ny = grid%Ny
        nf = ugrid%nf

        allocate(fconn%CL(nf), fconn%CR(nf))

        do sorted_id = 1, nf
            nat_id = face%orig_id(sorted_id)

            if (nat_id <= (Nx+1)*Ny) then
                ! i-face
                j = (nat_id-1)/(Nx+1) + 1
                i = nat_id - (j-1)*(Nx+1)

                if (i == 1) then
                    fconn%CL(sorted_id) = (j-1)*Nx + 1
                    fconn%CR(sorted_id) = -1
                elseif (i == Nx+1) then
                    fconn%CL(sorted_id) = j*Nx
                    fconn%CR(sorted_id) = -1
                else
                    fconn%CL(sorted_id) = (j-1)*Nx + (i-1)
                    fconn%CR(sorted_id) = (j-1)*Nx + i
                end if

            else
                ! j-face
                nat2 = nat_id - (Nx+1)*Ny
                j = (nat2-1)/Nx + 1
                i = nat2 - (j-1)*Nx

                if (j == 1) then
                    fconn%CL(sorted_id) = i
                    fconn%CR(sorted_id) = -1
                elseif (j == Ny+1) then
                    fconn%CL(sorted_id) = (Ny-1)*Nx + i
                    fconn%CR(sorted_id) = -1
                else
                    fconn%CL(sorted_id) = (j-2)*Nx + i
                    fconn%CR(sorted_id) = (j-1)*Nx + i
                end if
            end if
        end do

        open(23, file='faceconn.dat', status='replace', action='write') 
        do i = 1, nf
            write(23, *) i, face%orig_id(i), fconn%CL(i), fconn%CR(i)
        end do 
        close(23)
    end subroutine

    subroutine face_neighbors(ugrid, face, fconn, cconn, fneigh)
        implicit none
        type(UGridType), intent(in)  :: ugrid
        type(FaceType), intent(in)   :: face
        type(FaceConn), intent(in)   :: fconn
        type(CellConn), intent(in)   :: cconn
        type(FaceNeighbors), intent(out) :: fneigh
            
        integer :: i, nf, CL, CR
            
        nf = ugrid%nf
            
        allocate(fneigh%face_index(nf))
        allocate(fneigh%CL(nf), fneigh%CR(nf))
        allocate(fneigh%CLL(nf), fneigh%CRR(nf))
            
        fneigh%CLL(:) = -999
        fneigh%CRR(:) = -999
            
        do i = 1, nf
                
            CL = fconn%CL(i)
            CR = fconn%CR(i)

            fneigh%CL(i) = CL
            fneigh%CR(i) = CR

            !=========================================================
            ! BOUNDARY FACE: only CL exists
            !=========================================================
            if (CR == -1) then

                ! Identify which face of CL this is and use opposite neighbor
                if (cconn%faceL(CL) == i) then
                    fneigh%CLL(i) = cconn%CR(CL)
                else if (cconn%faceR(CL) == i) then
                    fneigh%CLL(i) = cconn%CL(CL)
                else if (cconn%faceB(CL) == i) then
                    fneigh%CLL(i) = cconn%CT(CL)
                else if (cconn%faceT(CL) == i) then
                    fneigh%CLL(i) = cconn%CB(CL)
                end if

                fneigh%CRR(i) = -999

            else
            !=========================================================
            ! INTERIOR FACE: both CL and CR exist
            !
            ! We want:
            !   CLL = neighbor of CL on the opposite side of face i
            !   CRR = neighbor of CR on the opposite side of face i
            !=========================================================

                ! ----- CLL computation -----
                if (cconn%faceL(CL) == i) then
                    ! face i is CL's left face, so CLL is to CL's right
                    fneigh%CLL(i) = cconn%CR(CL)
                else if (cconn%faceR(CL) == i) then
                    ! face i is CL's right face, so CLL is to CL's left
                    fneigh%CLL(i) = cconn%CL(CL)
                else if (cconn%faceB(CL) == i) then
                    ! bottom face, CLL is above
                    fneigh%CLL(i) = cconn%CT(CL)
                else if (cconn%faceT(CL) == i) then
                    ! top face, CLL is below
                    fneigh%CLL(i) = cconn%CB(CL)
                end if

                ! ----- CRR computation -----
                if (cconn%faceL(CR) == i) then
                    ! face i is CR's left face, so CRR is to CR's right
                    fneigh%CRR(i) = cconn%CR(CR)
                else if (cconn%faceR(CR) == i) then
                    ! face i is CR's right face, so CRR is to CR's left
                    fneigh%CRR(i) = cconn%CL(CR)
                else if (cconn%faceB(CR) == i) then
                    fneigh%CRR(i) = cconn%CT(CR)
                else if (cconn%faceT(CR) == i) then
                    fneigh%CRR(i) = cconn%CB(CR)
                end if

            end if

        end do
            
        open(25, file='face_neighbors.dat', status='replace', action='write')
        write(25, '(A)') '     Face   CL    CR    CLL   CRR   ftype'
        do i = 1, nf
            write(25, '(6I7)') i, fneigh%CL(i), fneigh%CR(i), &
                            fneigh%CLL(i), fneigh%CRR(i), face%ftype(i)
        end do
        close(25)
            
    end subroutine face_neighbors


end module makegrid