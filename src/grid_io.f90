module grid_io
    use geometry, only: quad_cell_volume, hex_cell_volume, quad_face_geom
    implicit none
    public :: GridType, square_grid, ramp_grid

    ! Number of conserved equations (2D Euler: rho, rho*u, rho*v, E).
    ! A 3D extension adds rho*w -> change this to 5, nothing else.
    integer, parameter, public :: ne = 4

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

    type :: grid_t
        integer :: nn, nff, nel, nif, nbf
        real(8), allocatable :: xce(:,:)   ! (3,nel): cell centroid; row 3 (z) is 0 for 2D grids
        real(8), allocatable :: vol(:)     ! (nel): cell volumes
        integer, allocatable :: ic(:), jc(:), kc(:) ! (nel): i,j,k indices of cells; kc==1 for 2D
    end type grid_t

    type :: face_t
        real(8), allocatable :: ss(:)        ! face measure: length in 2D, area in 3D
        real(8), allocatable :: nx(:), ny(:), nz(:) ! face normal components; nz==0 for 2D
        real(8), allocatable :: xcf(:,:)      ! (3,nff): face centroid; row 3 (z) is 0 for 2D
        integer, allocatable :: zn(:)         ! Which zone the boundary is on
        integer, allocatable :: ftype(:)         ! What type of boundary condition should be applied to faces at this zone
        integer, allocatable :: orig_id(:)
        ! Face family: 1 = i-direction, 2 = j-direction, 3 = k-direction
        ! (k only exists in 3D). Lets a direction-explicit reconstruction
        ! loop (Phase 3 Session 2) filter faces by family without depending
        ! on the post-sort block layout or the caller knowing Nx/Ny/Nz.
        integer, allocatable :: idir(:)
        ! (2,2,nff): higher-order/second-neighbor element info per face, per
        ! side (side=1 -> CL side, side=2 -> CR side; -1/absent for a
        ! boundary face's missing CR side):
        !   ihop(1,side,f) = gradient-formulation flag: 1 = a genuine
        !                    interior "one more hop" cell exists (usable for
        !                    a structured/higher-order reconstruction), 0 =
        !                    that direction hits a domain boundary, caller
        !                    must fall back to an unstructured/one-sided
        !                    treatment (today, WLSQ -- see recon_muscl).
        !   ihop(2,side,f) = the hop cell index when ihop(1,..)==1 (the
        !                    replacement for the old CLL/CRR/CBB/CTT scheme,
        !                    now stored per-face instead of per-cell since
        !                    that's how it's actually consumed); -999 when
        !                    ihop(1,..)==0.
        ! Which formulation a "1" actually selects is not decided yet
        ! (deliberately deferred -- only unstructured WLSQ gradients exist
        ! today); the flag just records where a structured hop is available.
        integer, allocatable :: ihop(:,:,:)
    end type face_t

type :: cell_conn_t
        integer, allocatable :: global_index(:)
        ! First neighbor faces (L/R: i-direction, B/T: j-direction, K1/K2: k-direction)
        integer, allocatable :: faceL(:), faceR(:), faceB(:), faceT(:), faceK1(:), faceK2(:)
        ! First neighbor cells
        integer, allocatable :: CL(:), CR(:), CB(:), CT(:), CK1(:), CK2(:)
    end type cell_conn_t

    type :: face_conn_t
        integer, allocatable :: face_index(:), CL(:), CR(:)
    end type face_conn_t

    !====================================================================
    ! Structured 3D grid container (mirrors GridType, extruded in k).
    ! Built by extruding an existing 2D GridType by Nz layers in z -- the
    ! (i,j) plane is untouched, k is a pure extension, per the Phase 3
    ! design constraint that the 2D generators/pipeline stay byte-for-byte
    ! unchanged.
    !====================================================================
    type :: Grid3DType
        integer :: Nx, Ny, Nz
        real(8), allocatable :: x(:,:,:), y(:,:,:), z(:,:,:)      ! Nodal coordinates
        real(8), allocatable :: xc(:,:,:), yc(:,:,:), zc(:,:,:)   ! Cell centers
        real(8), allocatable :: vol(:,:,:)                        ! Cell volumes
    end type Grid3DType

contains

    !====================
    ! Uniform square grid
    !====================
    subroutine square_grid(grid, Nx, Ny, Lx, Ly, ftype_i, ftype_j, zn_i, zn_j)
        type(GridType), intent(out) :: grid
        integer, intent(in) :: Nx, Ny
        real(8), intent(in) :: Lx, Ly
        real(8) :: dx, dy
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

                grid%vol(i, j) = quad_cell_volume(grid%x(i,j),   grid%y(i,j),   &
                                                   grid%x(i+1,j), grid%y(i+1,j), &
                                                   grid%x(i,j+1), grid%y(i,j+1), &
                                                   grid%x(i+1,j+1), grid%y(i+1,j+1))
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

                grid%vol(i, j) = quad_cell_volume(grid%x(i,j),   grid%y(i,j),   &
                                                   grid%x(i+1,j), grid%y(i+1,j), &
                                                   grid%x(i,j+1), grid%y(i,j+1), &
                                                   grid%x(i+1,j+1), grid%y(i+1,j+1))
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
    ! Boundaries:  bottom = no-slip adiabatic wall (ftype 4)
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

                grid%vol(i,j) = quad_cell_volume(grid%x(i,j),   grid%y(i,j),   &
                                                  grid%x(i+1,j), grid%y(i+1,j), &
                                                  grid%x(i,j+1), grid%y(i,j+1), &
                                                  grid%x(i+1,j+1), grid%y(i+1,j+1))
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

        ! --- j-faces: bottom = no-slip wall (4), top = far-field outflow (3) ---
        do j = 1, Ny+1
            do i = 1, Nx
                if (j == 1) then
                    zn_j(i,j) = 3; ftype_j(i,j) = 4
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

                grid%vol(i, j) = quad_cell_volume(grid%x(i,j),   grid%y(i,j),   &
                                                   grid%x(i+1,j), grid%y(i+1,j), &
                                                   grid%x(i,j+1), grid%y(i,j+1), &
                                                   grid%x(i+1,j+1), grid%y(i+1,j+1))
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

    !====================================================================
    ! Extrude an existing 2D GridType by Nz layers of thickness Lz/Nz to
    ! build a Grid3DType. The (i,j) node/cell layout is copied verbatim at
    ! every k-layer (z = (k-1)*dz) -- nothing about the 2D generator's
    ! geometry is recomputed, only replicated, per the Phase 3 constraint
    ! that the 2D pipeline stay untouched. i/j-face BCs (ftype_i2d/j2d,
    ! zn_i2d/j2d) are likewise replicated at every layer. The two new
    ! k-faces (k=1 and k=Nz+1) get zones 5/6 and ftype=1, reusing the
    ! existing "slip/reflective wall" BC type (already used for e.g. the
    ! square_grid side walls) rather than inventing a new BC -- exactly a
    ! symmetry condition for a one-cell-thick 3D mesh.
    !====================================================================
    subroutine extrude_3d(grid2d, Nz, Lz, ftype_i2d, ftype_j2d, zn_i2d, zn_j2d, &
                           grid3d, ftype_i3d, ftype_j3d, ftype_k3d, zn_i3d, zn_j3d, zn_k3d)
        implicit none
        type(GridType), intent(in) :: grid2d
        integer, intent(in) :: Nz
        real(8), intent(in) :: Lz
        integer, intent(in) :: ftype_i2d(:,:), ftype_j2d(:,:), zn_i2d(:,:), zn_j2d(:,:)
        type(Grid3DType), intent(out) :: grid3d
        integer, allocatable, intent(out) :: ftype_i3d(:,:,:), ftype_j3d(:,:,:), ftype_k3d(:,:,:)
        integer, allocatable, intent(out) :: zn_i3d(:,:,:), zn_j3d(:,:,:), zn_k3d(:,:,:)

        integer :: Nx, Ny, i, j, k
        real(8) :: dz

        Nx = grid2d%Nx
        Ny = grid2d%Ny
        dz = Lz / Nz

        allocate(grid3d%x(Nx+1,Ny+1,Nz+1), grid3d%y(Nx+1,Ny+1,Nz+1), grid3d%z(Nx+1,Ny+1,Nz+1))
        allocate(grid3d%xc(Nx,Ny,Nz), grid3d%yc(Nx,Ny,Nz), grid3d%zc(Nx,Ny,Nz), grid3d%vol(Nx,Ny,Nz))
        grid3d%Nx = Nx;  grid3d%Ny = Ny;  grid3d%Nz = Nz

        ! Nodes: replicate the 2D (i,j) node grid at every k-layer
        do k = 1, Nz+1
            do j = 1, Ny+1
                do i = 1, Nx+1
                    grid3d%x(i,j,k) = grid2d%x(i,j)
                    grid3d%y(i,j,k) = grid2d%y(i,j)
                    grid3d%z(i,j,k) = (k-1)*dz
                end do
            end do
        end do

        ! Cell centers: (x,y) copied from the 2D cell center (a z-extrusion
        ! doesn't move it); z is the layer midpoint. Volume via hex_cell_volume
        ! on the 8 corners (n1..n8 = bottom face ll,lr,ur,ul then top face
        ! same order), which reduces exactly to the 2D quad area * dz for
        ! this right-prism extrusion.
        do k = 1, Nz
            do j = 1, Ny
                do i = 1, Nx
                    grid3d%xc(i,j,k) = grid2d%xc(i,j)
                    grid3d%yc(i,j,k) = grid2d%yc(i,j)
                    grid3d%zc(i,j,k) = 0.5d0*(grid3d%z(i,j,k) + grid3d%z(i,j,k+1))
                    grid3d%vol(i,j,k) = hex_cell_volume( &
                        grid3d%x(i,j,k),       grid3d%y(i,j,k),       grid3d%z(i,j,k),       &
                        grid3d%x(i+1,j,k),     grid3d%y(i+1,j,k),     grid3d%z(i+1,j,k),     &
                        grid3d%x(i+1,j+1,k),   grid3d%y(i+1,j+1,k),   grid3d%z(i+1,j+1,k),   &
                        grid3d%x(i,j+1,k),     grid3d%y(i,j+1,k),     grid3d%z(i,j+1,k),     &
                        grid3d%x(i,j,k+1),     grid3d%y(i,j,k+1),     grid3d%z(i,j,k+1),     &
                        grid3d%x(i+1,j,k+1),   grid3d%y(i+1,j,k+1),   grid3d%z(i+1,j,k+1),   &
                        grid3d%x(i+1,j+1,k+1), grid3d%y(i+1,j+1,k+1), grid3d%z(i+1,j+1,k+1), &
                        grid3d%x(i,j+1,k+1),   grid3d%y(i,j+1,k+1),   grid3d%z(i,j+1,k+1)    )
                end do
            end do
        end do

        ! i-faces / j-faces: replicate the 2D BC pattern at every k-layer
        allocate(ftype_i3d(Nx+1,Ny,Nz), zn_i3d(Nx+1,Ny,Nz))
        allocate(ftype_j3d(Nx,Ny+1,Nz), zn_j3d(Nx,Ny+1,Nz))
        do k = 1, Nz
            ftype_i3d(:,:,k) = ftype_i2d(:,:)
            zn_i3d(:,:,k)    = zn_i2d(:,:)
            ftype_j3d(:,:,k) = ftype_j2d(:,:)
            zn_j3d(:,:,k)    = zn_j2d(:,:)
        end do

        ! k-faces: new face family, symmetry/slip (ftype=1) at k=1 and k=Nz+1,
        ! interior (zn=0, ftype=0) for any layer boundary in between
        allocate(ftype_k3d(Nx,Ny,Nz+1), zn_k3d(Nx,Ny,Nz+1))
        ftype_k3d(:,:,:) = 0
        zn_k3d(:,:,:)     = 0
        ftype_k3d(:,:,1)    = 1;  zn_k3d(:,:,1)    = 5
        ftype_k3d(:,:,Nz+1) = 1;  zn_k3d(:,:,Nz+1) = 6

        print *, 'Extruded 3D grid generated: ', Nx, ' x ', Ny, ' x ', Nz, '  dz =', dz
    end subroutine extrude_3d

    subroutine unwrapgrid(grid, ugrid)
        implicit none
        type(GridType), intent(in)   :: grid
        type(grid_t), intent(out) :: ugrid
        integer                      :: nn, nff, nel
        integer :: i, j, global_index, Nx, Ny

        Nx = grid%Nx
        Ny = grid%Ny

        allocate(ugrid%xce(3,Nx*Ny))
        allocate(ugrid%vol(Nx*Ny))
        allocate(ugrid%ic(Nx*Ny))
        allocate(ugrid%jc(Nx*Ny))
        allocate(ugrid%kc(Nx*Ny))

        ugrid%nn  = (Nx+1) * (Ny+1)
        ugrid%nff = (Nx) * (Ny+1) + (Nx+1) * (Ny)
        ugrid%nel = Nx * Ny


        ! Create array of cell centroids
        do j = 1, Ny
            do i = 1, Nx
                global_index = i+(j-1)*Nx
                ugrid%xce(1, global_index) = grid%xc(i,j)
                ugrid%xce(2, global_index) = grid%yc(i,j)
                ugrid%xce(3, global_index) = 0.0d0
                ugrid%vol(global_index)    = grid%vol(i,j)
                ugrid%ic(global_index)     = i
                ugrid%jc(global_index)     = j
                ugrid%kc(global_index)     = 1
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

    subroutine unwrapgrid3d(grid3d, ugrid)
        implicit none
        type(Grid3DType), intent(in) :: grid3d
        type(grid_t), intent(out) :: ugrid
        integer :: i, j, k, global_index, Nx, Ny, Nz
        integer :: iu

        Nx = grid3d%Nx
        Ny = grid3d%Ny
        Nz = grid3d%Nz

        allocate(ugrid%xce(3, Nx*Ny*Nz))
        allocate(ugrid%vol(Nx*Ny*Nz))
        allocate(ugrid%ic(Nx*Ny*Nz), ugrid%jc(Nx*Ny*Nz), ugrid%kc(Nx*Ny*Nz))

        ugrid%nn  = (Nx+1) * (Ny+1) * (Nz+1)
        ugrid%nff = (Nx+1)*Ny*Nz + Nx*(Ny+1)*Nz + Nx*Ny*(Nz+1)
        ugrid%nel = Nx * Ny * Nz

        do k = 1, Nz
            do j = 1, Ny
                do i = 1, Nx
                    global_index = i + (j-1)*Nx + (k-1)*Nx*Ny
                    ugrid%xce(1, global_index) = grid3d%xc(i,j,k)
                    ugrid%xce(2, global_index) = grid3d%yc(i,j,k)
                    ugrid%xce(3, global_index) = grid3d%zc(i,j,k)
                    ugrid%vol(global_index)    = grid3d%vol(i,j,k)
                    ugrid%ic(global_index)     = i
                    ugrid%jc(global_index)     = j
                    ugrid%kc(global_index)     = k
                end do
            end do
        end do

        open(newunit=iu, file='cell_indices_3d.dat', status='replace', action='write')
        write(iu, '(A)') 'Global_Index    i    j    k    xc         yc        zc        vol'
        do global_index = 1, Nx*Ny*Nz
            write(iu,'(I6,3X,I3,3X,I3,3X,I3,3X,F10.5,3X,F10.5,3X,F10.5,3X,E12.4)') global_index, &
                ugrid%ic(global_index), ugrid%jc(global_index), ugrid%kc(global_index), &
                ugrid%xce(1,global_index), ugrid%xce(2,global_index), ugrid%xce(3,global_index), &
                ugrid%vol(global_index)
        end do
        close(iu)

    end subroutine unwrapgrid3d

    !====================================================================
    ! 3D counterpart of faceinfo: builds all 3 face families (i,j,k) for
    ! a Grid3DType using quad_face_geom. Corner orders below were derived
    ! by hand (see geometry.f90's quad_face_geom docstring and check_geom3d.f90)
    ! to reproduce the 2D i-face/j-face normal conventions exactly for the
    ! i,j directions, and to extend the same "natural direction points from
    ! lower index to higher index, flip only at the low-index (=1) boundary"
    ! rule to the new k-direction:
    !   i-face(i,j,k): P1=(i,j,k)   P2=(i,j+1,k)   P3=(i,j+1,k+1) P4=(i,j,k+1)
    !   j-face(i,j,k): P1=(i,j,k)   P2=(i,j,k+1)   P3=(i+1,j,k+1) P4=(i+1,j,k)
    !   k-face(i,j,k): P1=(i,j,k)   P2=(i+1,j,k)   P3=(i+1,j+1,k) P4=(i,j+1,k)
    !====================================================================
    subroutine faceinfo3d(grid3d, ugrid, face, zn_i, zn_j, zn_k, ftype_i, ftype_j, ftype_k)
        implicit none
        type(Grid3DType), intent(in)   :: grid3d
        type(grid_t), intent(inout)    :: ugrid
        type(face_t), intent(out)      :: face
        integer, intent(in) :: ftype_i(:,:,:), ftype_j(:,:,:), ftype_k(:,:,:)
        integer, intent(in) :: zn_i(:,:,:), zn_j(:,:,:), zn_k(:,:,:)

        integer :: Nx, Ny, Nz, i, j, k, numface, nff
        integer :: idx(ugrid%nff), p, q, tmpi
        real(8) :: nx1,ny1,nz1, area1, fcx1,fcy1,fcz1
        real(8), allocatable :: ss2(:), nx2(:), ny2(:), nz2(:)
        real(8), allocatable :: xcf2(:,:)
        integer, allocatable :: zn2(:), ftype2(:), orig2(:), idir2(:)
        integer :: iu

        Nx = grid3d%Nx;  Ny = grid3d%Ny;  Nz = grid3d%Nz
        nff = ugrid%nff

        allocate(face%ss(nff), face%nx(nff), face%ny(nff), face%nz(nff))
        allocate(face%xcf(3,nff))
        allocate(face%zn(nff), face%ftype(nff), face%orig_id(nff))
        allocate(face%idir(nff))

        numface = 0

        ! --- i-faces: i = 1..Nx+1, j = 1..Ny, k = 1..Nz ---
        do k = 1, Nz
            do j = 1, Ny
                do i = 1, Nx+1
                    call quad_face_geom( &
                        grid3d%x(i,j,k),     grid3d%y(i,j,k),     grid3d%z(i,j,k),     &
                        grid3d%x(i,j+1,k),   grid3d%y(i,j+1,k),   grid3d%z(i,j+1,k),   &
                        grid3d%x(i,j+1,k+1), grid3d%y(i,j+1,k+1), grid3d%z(i,j+1,k+1), &
                        grid3d%x(i,j,k+1),   grid3d%y(i,j,k+1),   grid3d%z(i,j,k+1),   &
                        nx1,ny1,nz1, area1, fcx1,fcy1,fcz1)
                    if (i == 1) then
                        nx1 = -nx1;  ny1 = -ny1;  nz1 = -nz1
                    end if
                    numface = numface + 1
                    face%ss(numface) = area1
                    face%nx(numface) = nx1;  face%ny(numface) = ny1;  face%nz(numface) = nz1
                    face%xcf(1,numface) = fcx1;  face%xcf(2,numface) = fcy1;  face%xcf(3,numface) = fcz1
                    face%zn(numface)    = zn_i(i,j,k)
                    face%ftype(numface) = ftype_i(i,j,k)
                    face%orig_id(numface) = numface
                    face%idir(numface)  = 1
                end do
            end do
        end do

        ! --- j-faces: i = 1..Nx, j = 1..Ny+1, k = 1..Nz ---
        do k = 1, Nz
            do j = 1, Ny+1
                do i = 1, Nx
                    call quad_face_geom( &
                        grid3d%x(i,j,k),     grid3d%y(i,j,k),     grid3d%z(i,j,k),     &
                        grid3d%x(i,j,k+1),   grid3d%y(i,j,k+1),   grid3d%z(i,j,k+1),   &
                        grid3d%x(i+1,j,k+1), grid3d%y(i+1,j,k+1), grid3d%z(i+1,j,k+1), &
                        grid3d%x(i+1,j,k),   grid3d%y(i+1,j,k),   grid3d%z(i+1,j,k),   &
                        nx1,ny1,nz1, area1, fcx1,fcy1,fcz1)
                    if (j == 1) then
                        nx1 = -nx1;  ny1 = -ny1;  nz1 = -nz1
                    end if
                    numface = numface + 1
                    face%ss(numface) = area1
                    face%nx(numface) = nx1;  face%ny(numface) = ny1;  face%nz(numface) = nz1
                    face%xcf(1,numface) = fcx1;  face%xcf(2,numface) = fcy1;  face%xcf(3,numface) = fcz1
                    face%zn(numface)    = zn_j(i,j,k)
                    face%ftype(numface) = ftype_j(i,j,k)
                    face%orig_id(numface) = numface
                    face%idir(numface)  = 2
                end do
            end do
        end do

        ! --- k-faces: i = 1..Nx, j = 1..Ny, k = 1..Nz+1 ---
        do k = 1, Nz+1
            do j = 1, Ny
                do i = 1, Nx
                    call quad_face_geom( &
                        grid3d%x(i,j,k),     grid3d%y(i,j,k),     grid3d%z(i,j,k),     &
                        grid3d%x(i+1,j,k),   grid3d%y(i+1,j,k),   grid3d%z(i+1,j,k),   &
                        grid3d%x(i+1,j+1,k), grid3d%y(i+1,j+1,k), grid3d%z(i+1,j+1,k), &
                        grid3d%x(i,j+1,k),   grid3d%y(i,j+1,k),   grid3d%z(i,j+1,k),   &
                        nx1,ny1,nz1, area1, fcx1,fcy1,fcz1)
                    if (k == 1) then
                        nx1 = -nx1;  ny1 = -ny1;  nz1 = -nz1
                    end if
                    numface = numface + 1
                    face%ss(numface) = area1
                    face%nx(numface) = nx1;  face%ny(numface) = ny1;  face%nz(numface) = nz1
                    face%xcf(1,numface) = fcx1;  face%xcf(2,numface) = fcy1;  face%xcf(3,numface) = fcz1
                    face%zn(numface)    = zn_k(i,j,k)
                    face%ftype(numface) = ftype_k(i,j,k)
                    face%orig_id(numface) = numface
                    face%idir(numface)  = 3
                end do
            end do
        end do

        !--- nif reliably as count of interior faces (zn==0)
        p = 0
        do i = 1, numface
            if (face%zn(i) == 0) p = p + 1
        end do
        ugrid%nif = p
        ugrid%nbf = numface - p

        !==============================================================
        ! Sort faces: interior (zn=0) first, then by ascending zn
        ! (identical stable-bubble-sort scheme to the 2D faceinfo)
        !==============================================================
        do p = 1, nff
            idx(p) = p
        end do
        do p = 1, nff-1
            do q = p+1, nff
                if ( face%zn(idx(p)) > face%zn(idx(q)) ) then
                    tmpi = idx(p);  idx(p) = idx(q);  idx(q) = tmpi
                end if
            end do
        end do

        allocate(ss2(nff), nx2(nff), ny2(nff), nz2(nff), xcf2(3,nff))
        allocate(zn2(nff), ftype2(nff), orig2(nff), idir2(nff))
        do p = 1, nff
            ss2(p)  = face%ss(idx(p));  nx2(p) = face%nx(idx(p));  ny2(p) = face%ny(idx(p));  nz2(p) = face%nz(idx(p))
            xcf2(:,p) = face%xcf(:,idx(p))
            zn2(p)    = face%zn(idx(p))
            ftype2(p) = face%ftype(idx(p))
            orig2(p)  = face%orig_id(idx(p))
            idir2(p)  = face%idir(idx(p))
        end do
        face%ss = ss2;  face%nx = nx2;  face%ny = ny2;  face%nz = nz2
        face%xcf = xcf2
        face%zn = zn2;  face%ftype = ftype2;  face%orig_id = orig2;  face%idir = idir2

        open(newunit=iu, file='faces_3d.dat', status='replace', action='write')
        do i = 1, numface
            write(iu, *) i, face%ss(i), face%xcf(1,i), face%xcf(2,i), face%xcf(3,i), &
                         face%nx(i), face%ny(i), face%nz(i), face%zn(i), face%ftype(i)
        end do
        close(iu)

    end subroutine faceinfo3d

    subroutine faceinfo(grid, ugrid, face, zn_i, zn_j, ftype_i, ftype_j)
        implicit none
        type(GridType), intent(in)      :: grid
        type(grid_t), intent(inout)  :: ugrid
        type(face_t), intent(out)     :: face

        integer :: Nx, Ny, nff
        integer :: i, j, numface, k
        real(8), allocatable :: dx_i(:,:), dy_i(:,:), S_i(:,:), nx_i(:,:), ny_i(:,:), fcx_i(:,:), fcy_i(:,:)
        real(8), allocatable :: dx_j(:,:), dy_j(:,:), S_j(:,:), nx_j(:,:), ny_j(:,:), fcx_j(:,:), fcy_j(:,:)
        integer, intent(in)  :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)
        integer :: idx(ugrid%nff), p, q, tmpi
        real(8) :: tmpr
        ! Now create sorted copies
        real(8), allocatable :: ss2(:), nx2(:), ny2(:)
        real(8), allocatable :: xcf2(:,:)
        integer, allocatable :: zn2(:), ftype2(:), orig2(:), idir2(:)


        Nx = grid%Nx
        Ny = grid%Ny
        nff = ugrid%nff

        ! allocate face-storage sized to face counts:
        allocate(dx_i(Nx+1,Ny), dy_i(Nx+1,Ny), S_i(Nx+1,Ny))
        allocate(nx_i(Nx+1,Ny), ny_i(Nx+1,Ny), fcx_i(Nx+1,Ny), fcy_i(Nx+1,Ny))

        allocate(dx_j(Nx,Ny+1), dy_j(Nx,Ny+1), S_j(Nx,Ny+1))
        allocate(nx_j(Nx,Ny+1), ny_j(Nx,Ny+1), fcx_j(Nx,Ny+1), fcy_j(Nx,Ny+1))

        allocate(face%ss(nff), face%nx(nff), face%ny(nff), face%nz(nff), face%xcf(3,nff), face%zn(nff), face%ftype(nff), face%orig_id(nff))
        allocate(face%idir(nff))
        face%nz(:)  = 0.0d0
        face%xcf(3,:) = 0.0d0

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
                face%ss(numface)    = S_i(i,j)
                face%nx(numface)    = nx_i(i,j)
                face%ny(numface)    = ny_i(i,j)
                face%xcf(1,numface) = fcx_i(i,j)
                face%xcf(2,numface) = fcy_i(i,j)
                face%zn(numface)    = zn_i(i,j)
                face%ftype(numface) = ftype_i(i,j)
                face%orig_id(numface) = numface
                face%idir(numface)  = 1
            end do
        end do

        ! j-faces next
        do j = 1, Ny+1
            do i = 1, Nx
                numface = numface + 1
                face%ss(numface)    = S_j(i,j)
                face%nx(numface)    = nx_j(i,j)
                face%ny(numface)    = ny_j(i,j)
                face%xcf(1,numface) = fcx_j(i,j)
                face%xcf(2,numface) = fcy_j(i,j)
                face%zn(numface)    = zn_j(i,j)
                face%ftype(numface) = ftype_j(i,j)
                face%orig_id(numface) = numface
                face%idir(numface)  = 2
            end do
        end do

        !--- Now compute nif reliably as count of interior faces (zn==0)
        k = 0
        do i = 1, numface
            if (face%zn(i) == 0) k = k + 1
        end do
        ugrid%nif = k
        ugrid%nbf = numface - k

        !==============================================================
        ! Sort faces: interior (zn=0) first, then by ascending zn
        !==============================================================
        ! Create index list
        do p = 1, nff
            idx(p) = p
        end do

        ! Sort index list by (zn, original_index) using simple stable bubble-sort
        do p = 1, nff-1
            do q = p+1, nff
                if ( (face%zn(idx(p)) > face%zn(idx(q))) ) then
                    tmpi    = idx(p)
                    idx(p)  = idx(q)
                    idx(q)  = tmpi
                end if
            end do
        end do

        allocate(ss2(nff), nx2(nff), ny2(nff), xcf2(3,nff), zn2(nff), ftype2(nff), orig2(nff), idir2(nff))

        do p = 1, nff
            ss2(p)    = face%ss(   idx(p) )
            nx2(p)    = face%nx(   idx(p) )
            ny2(p)    = face%ny(   idx(p) )
            xcf2(:,p) = face%xcf(:,idx(p) )
            zn2(p)    = face%zn(   idx(p) )
            ftype2(p) = face%ftype(idx(p) )
            orig2(p) = face%orig_id(idx(p))
            idir2(p) = face%idir(idx(p))
        end do

        ! Copy back to main arrays
        face%ss    = ss2
        face%nx    = nx2
        face%ny    = ny2
        face%xcf   = xcf2
        face%zn    = zn2
        face%ftype = ftype2
        face%orig_id = orig2
        face%idir  = idir2

        !--- Debugging output
        open(33, file='faces.dat', status='replace', action='write')
        do i = 1, numface
            write(33, *) i, face%ss(i), face%xcf(1,i), face%xcf(2,i), face%nx(i), face%ny(i), face%zn(i), face%ftype(i)
        end do
        close(33)

    end subroutine faceinfo


    subroutine gridconn(grid, ugrid, face, cconn)
        implicit none
        type(GridType), intent(in)  :: grid
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(in)  :: face
        type(cell_conn_t), intent(out) :: cconn
        integer :: Nx, Ny, nel, nff, i, orig_id, sorted_id
        integer, allocatable :: orig_to_sorted(:)

        Nx = grid%Nx
        Ny = grid%Ny
        nel = ugrid%nel
        nff = ugrid%nff

        ! Create reverse mapping: original face ID -> sorted face ID
        allocate(orig_to_sorted(nff))
        do sorted_id = 1, nff
            orig_id = face%orig_id(sorted_id)
            orig_to_sorted(orig_id) = sorted_id
        end do

        allocate(cconn%global_index(nel), cconn%faceL(nel), cconn%faceR(nel), cconn%faceB(nel), cconn%faceT(nel))

        ! Loop over all cells and store the sorted face IDs of all 4 faces (L-R-B-T)
        do i = 1, nel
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
        do i = 1, nel
            write(22, '(6I8)') i, cconn%global_index(i), &
                cconn%faceL(i), cconn%faceR(i), &
                cconn%faceB(i), cconn%faceT(i)
        end do
        close(22)

        deallocate(orig_to_sorted)

    end subroutine gridconn

    ! First-neighbor cells only (CL/CR/CB/CT). The old second-neighbor
    ! computation (CLL/CRR/CBB/CTT) was dead code -- computed here but never
    ! read by any consumer since Stage 8 replaced the CLL/CRR MUSCL stencil
    ! with WLSQ-gradient reconstruction (see recon_muscl). That "one more
    ! hop" info now lives per-face in face%ihop instead (build_ihop below),
    ! matching how it's actually consumed.
    subroutine cell2cell(ugrid, face, cconn, fconn)
        implicit none
        type(grid_t), intent(in)   :: ugrid
        type(face_t), intent(in)    :: face
        type(face_conn_t), intent(in)    :: fconn
        type(cell_conn_t), intent(inout) :: cconn
        integer :: nel, i, fL, fR, fT, fB
        integer :: CL, CR, CT, CB

        nel = ugrid%nel

        allocate(cconn%CL(nel), cconn%CR(nel), cconn%CT(nel), cconn%CB(nel))
        cconn%CL = -999; cconn%CR = -999; cconn%CT = -999; cconn%CB = -999

        do i = 1, nel
            fL = cconn%faceL(i)
            fR = cconn%faceR(i)
            fT = cconn%faceT(i)
            fB = cconn%faceB(i)

            if (face%ftype(fL) /= 0) then
                CL = fL  ! boundary: ghost-cell sentinel is the face's own index
            else
                if (fconn%CR(fL) == i) then
                    CL = fconn%CL(fL)
                else
                    CL = -999  ! connectivity mismatch
                end if
            end if

            if (face%ftype(fR) /= 0) then
                CR = fR
            else
                if (fconn%CL(fR) == i) then
                    CR = fconn%CR(fR)
                else
                    CR = -999
                end if
            end if

            if (face%ftype(fB) /= 0) then
                CB = fB
            else
                if (fconn%CR(fB) == i) then
                    CB = fconn%CL(fB)
                else
                    CB = -999
                end if
            end if

            if (face%ftype(fT) /= 0) then
                CT = fT
            else
                if (fconn%CL(fT) == i) then
                    CT = fconn%CR(fT)
                else
                    CT = -999
                end if
            end if

            cconn%CL(i) = CL;  cconn%CR(i) = CR
            cconn%CT(i) = CT;  cconn%CB(i) = CB
        end do

        open(24, file='cell2cell.dat', status='replace', action='write')
        write(24, '(A6,1X,A6,1X,A6,1X,A6,1X,A6,1X,A6,1X,A6,1X,A6)') &
            'Cell','CL','CR','CT','CB','fL','fR','fT'
        do i = 1, nel
            write(24, '(9I7)') i, cconn%CL(i), cconn%CR(i), cconn%CT(i), cconn%CB(i), &
                                cconn%faceL(i), cconn%faceR(i), cconn%faceT(i), cconn%faceB(i)
        end do
        close(24)

    end subroutine cell2cell

    !====================================================================
    ! 3D counterpart of gridconn: per-cell first-neighbor FACE indices
    ! (L/R/B/T/K1/K2) via the same algebraic-orig-id + orig_to_sorted
    ! lookup scheme as 2D gridconn, extended with the offsets into the
    ! i-face/j-face/k-face blocks of the (pre-sort) face numbering used
    ! by faceinfo3d.
    !====================================================================
    subroutine gridconn3d(grid3d, ugrid, face, cconn)
        implicit none
        type(Grid3DType), intent(in) :: grid3d
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(in) :: face
        type(cell_conn_t), intent(out) :: cconn
        integer :: Nx, Ny, Nz, nel, nff, i, orig_id, sorted_id
        integer, allocatable :: orig_to_sorted(:)
        integer :: ic, jc, kc, offset_j, offset_k

        Nx = grid3d%Nx;  Ny = grid3d%Ny;  Nz = grid3d%Nz
        nel = ugrid%nel;  nff = ugrid%nff
        offset_j = (Nx+1)*Ny*Nz
        offset_k = offset_j + Nx*(Ny+1)*Nz

        allocate(orig_to_sorted(nff))
        do sorted_id = 1, nff
            orig_id = face%orig_id(sorted_id)
            orig_to_sorted(orig_id) = sorted_id
        end do

        allocate(cconn%global_index(nel))
        allocate(cconn%faceL(nel), cconn%faceR(nel), cconn%faceB(nel), cconn%faceT(nel))
        allocate(cconn%faceK1(nel), cconn%faceK2(nel))

        do i = 1, nel
            cconn%global_index(i) = i
            ic = ugrid%ic(i);  jc = ugrid%jc(i);  kc = ugrid%kc(i)

            orig_id = (kc-1)*Ny*(Nx+1) + (jc-1)*(Nx+1) + ic
            cconn%faceL(i) = orig_to_sorted(orig_id)
            cconn%faceR(i) = orig_to_sorted(orig_id + 1)

            orig_id = offset_j + (kc-1)*(Ny+1)*Nx + (jc-1)*Nx + ic
            cconn%faceB(i) = orig_to_sorted(orig_id)
            orig_id = offset_j + (kc-1)*(Ny+1)*Nx + jc*Nx + ic
            cconn%faceT(i) = orig_to_sorted(orig_id)

            orig_id = offset_k + (kc-1)*Ny*Nx + (jc-1)*Nx + ic
            cconn%faceK1(i) = orig_to_sorted(orig_id)
            orig_id = offset_k + kc*Ny*Nx + (jc-1)*Nx + ic
            cconn%faceK2(i) = orig_to_sorted(orig_id)
        end do

        deallocate(orig_to_sorted)
    end subroutine gridconn3d

    ! 3D counterpart of cell2cell: first-neighbor cells only (CL/CR/CB/CT/
    ! CK1/CK2). K1 (lower k) mirrors B (lower j): both use the "current cell
    ! is CR of this face" test; K2 (upper k) mirrors T (upper j), because
    ! faceinfo3d gives k-faces the same "CL=lower index, CR=higher index"
    ! convention as j-faces. See cell2cell's comment for why there's no
    ! second-neighbor (KK1/KK2-style) computation here anymore.
    subroutine cell2cell3d(ugrid, face, cconn, fconn)
        implicit none
        type(grid_t), intent(in)   :: ugrid
        type(face_t), intent(in)    :: face
        type(face_conn_t), intent(in)    :: fconn
        type(cell_conn_t), intent(inout) :: cconn
        integer :: nel, i, fL, fR, fT, fB, fK1, fK2
        integer :: CL, CR, CT, CB, CK1, CK2

        nel = ugrid%nel

        allocate(cconn%CL(nel), cconn%CR(nel), cconn%CT(nel), cconn%CB(nel), cconn%CK1(nel), cconn%CK2(nel))
        cconn%CL = -999; cconn%CR = -999; cconn%CT = -999; cconn%CB = -999; cconn%CK1 = -999; cconn%CK2 = -999

        do i = 1, nel
            fL = cconn%faceL(i);  fR = cconn%faceR(i)
            fT = cconn%faceT(i);  fB = cconn%faceB(i)
            fK1 = cconn%faceK1(i);  fK2 = cconn%faceK2(i)

            if (face%ftype(fL) /= 0) then
                CL = fL
            else
                if (fconn%CR(fL) == i) then
                    CL = fconn%CL(fL)
                else
                    CL = -999
                end if
            end if

            if (face%ftype(fR) /= 0) then
                CR = fR
            else
                if (fconn%CL(fR) == i) then
                    CR = fconn%CR(fR)
                else
                    CR = -999
                end if
            end if

            if (face%ftype(fB) /= 0) then
                CB = fB
            else
                if (fconn%CR(fB) == i) then
                    CB = fconn%CL(fB)
                else
                    CB = -999
                end if
            end if

            if (face%ftype(fT) /= 0) then
                CT = fT
            else
                if (fconn%CL(fT) == i) then
                    CT = fconn%CR(fT)
                else
                    CT = -999
                end if
            end if

            if (face%ftype(fK1) /= 0) then
                CK1 = fK1
            else
                if (fconn%CR(fK1) == i) then
                    CK1 = fconn%CL(fK1)
                else
                    CK1 = -999
                end if
            end if

            if (face%ftype(fK2) /= 0) then
                CK2 = fK2
            else
                if (fconn%CL(fK2) == i) then
                    CK2 = fconn%CR(fK2)
                else
                    CK2 = -999
                end if
            end if

            cconn%CL(i) = CL;   cconn%CR(i) = CR
            cconn%CT(i) = CT;   cconn%CB(i) = CB
            cconn%CK1(i) = CK1; cconn%CK2(i) = CK2
        end do

    end subroutine cell2cell3d

    !====================================================================
    ! 3D counterpart of faceconncart: decodes each sorted face's original
    ! (pre-sort) id back into its family (i/j/k) and (i,j,k) indices using
    ! the inverse of faceinfo3d's numbering, then looks up CL/CR (the
    ! lower-index/higher-index neighbor cells; boundary faces get CR=-1
    ! and CL=the one existing neighbor, same convention as 2D).
    !====================================================================
    subroutine faceconncart3d(grid3d, ugrid, face, fconn)
        implicit none
        type(Grid3DType), intent(in) :: grid3d
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(in) :: face
        type(face_conn_t), intent(out):: fconn

        integer :: Nx, Ny, Nz, nff
        integer :: i, j, k, nat_id, sorted_id, nat2, offset_j, offset_k

        Nx = grid3d%Nx;  Ny = grid3d%Ny;  Nz = grid3d%Nz
        nff = ugrid%nff
        offset_j = (Nx+1)*Ny*Nz
        offset_k = offset_j + Nx*(Ny+1)*Nz

        allocate(fconn%CL(nff), fconn%CR(nff))

        do sorted_id = 1, nff
            nat_id = face%orig_id(sorted_id)

            if (nat_id <= offset_j) then
                ! i-face: nat_id = (k-1)*Ny*(Nx+1) + (j-1)*(Nx+1) + i
                nat2 = nat_id
                k = (nat2-1)/(Ny*(Nx+1)) + 1
                nat2 = nat2 - (k-1)*Ny*(Nx+1)
                j = (nat2-1)/(Nx+1) + 1
                i = nat2 - (j-1)*(Nx+1)

                if (i == 1) then
                    fconn%CL(sorted_id) = 1 + (j-1)*Nx + (k-1)*Nx*Ny
                    fconn%CR(sorted_id) = -1
                elseif (i == Nx+1) then
                    fconn%CL(sorted_id) = Nx + (j-1)*Nx + (k-1)*Nx*Ny
                    fconn%CR(sorted_id) = -1
                else
                    fconn%CL(sorted_id) = (i-1) + (j-1)*Nx + (k-1)*Nx*Ny
                    fconn%CR(sorted_id) = i     + (j-1)*Nx + (k-1)*Nx*Ny
                end if

            else if (nat_id <= offset_k) then
                ! j-face: nat2 = (k-1)*(Ny+1)*Nx + (j-1)*Nx + i
                nat2 = nat_id - offset_j
                k = (nat2-1)/((Ny+1)*Nx) + 1
                nat2 = nat2 - (k-1)*(Ny+1)*Nx
                j = (nat2-1)/Nx + 1
                i = nat2 - (j-1)*Nx

                if (j == 1) then
                    fconn%CL(sorted_id) = i + (k-1)*Nx*Ny
                    fconn%CR(sorted_id) = -1
                elseif (j == Ny+1) then
                    fconn%CL(sorted_id) = i + (Ny-1)*Nx + (k-1)*Nx*Ny
                    fconn%CR(sorted_id) = -1
                else
                    fconn%CL(sorted_id) = i + (j-2)*Nx + (k-1)*Nx*Ny
                    fconn%CR(sorted_id) = i + (j-1)*Nx + (k-1)*Nx*Ny
                end if

            else
                ! k-face: nat2 = (k-1)*Ny*Nx + (j-1)*Nx + i, k = 1..Nz+1
                nat2 = nat_id - offset_k
                k = (nat2-1)/(Ny*Nx) + 1
                nat2 = nat2 - (k-1)*Ny*Nx
                j = (nat2-1)/Nx + 1
                i = nat2 - (j-1)*Nx

                if (k == 1) then
                    fconn%CL(sorted_id) = i + (j-1)*Nx
                    fconn%CR(sorted_id) = -1
                elseif (k == Nz+1) then
                    fconn%CL(sorted_id) = i + (j-1)*Nx + (Nz-1)*Nx*Ny
                    fconn%CR(sorted_id) = -1
                else
                    fconn%CL(sorted_id) = i + (j-1)*Nx + (k-2)*Nx*Ny
                    fconn%CR(sorted_id) = i + (j-1)*Nx + (k-1)*Nx*Ny
                end if
            end if
        end do

    end subroutine faceconncart3d

    subroutine faceconncart(grid, ugrid, face, fconn)
        implicit none
        type(GridType), intent(in) :: grid
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(in) :: face
        type(face_conn_t), intent(out):: fconn

        integer :: Nx, Ny, nff
        integer :: i, j, nat_id, sorted_id, nat2

        Nx = grid%Nx
        Ny = grid%Ny
        nff = ugrid%nff

        allocate(fconn%CL(nff), fconn%CR(nff))

        do sorted_id = 1, nff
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
        do i = 1, nff
            write(23, *) i, face%orig_id(i), fconn%CL(i), fconn%CR(i)
        end do
        close(23)
    end subroutine

    ! Given cell c and one of its incident faces f_in (2D: 4 directions
    ! L/R/B/T), find the cell one hop further in the same direction --
    ! i.e. c's neighbor on the side opposite f_in. valid=1 iff that hop
    ! lands on a genuine interior cell (checked via the ftype of the face
    ! actually used for the hop, which is exactly the face cell2cell
    ! already used to decide whether cconn%C*(c) is a real neighbor or a
    ! boundary sentinel); valid=0 (c_opp=-999) at a domain boundary.
    subroutine hop_across_2d(cconn, face, c, f_in, c_opp, valid)
        implicit none
        type(cell_conn_t), intent(in) :: cconn
        type(face_t), intent(in) :: face
        integer, intent(in) :: c, f_in
        integer, intent(out) :: c_opp, valid
        integer :: f_opp

        if (cconn%faceL(c) == f_in) then
            f_opp = cconn%faceR(c);  c_opp = cconn%CR(c)
        else if (cconn%faceR(c) == f_in) then
            f_opp = cconn%faceL(c);  c_opp = cconn%CL(c)
        else if (cconn%faceB(c) == f_in) then
            f_opp = cconn%faceT(c);  c_opp = cconn%CT(c)
        else if (cconn%faceT(c) == f_in) then
            f_opp = cconn%faceB(c);  c_opp = cconn%CB(c)
        else
            f_opp = -999;  c_opp = -999
        end if

        if (f_opp > 0) then
            valid = merge(1, 0, face%ftype(f_opp) == 0)
        else
            valid = 0
        end if
        if (valid == 0) c_opp = -999
    end subroutine hop_across_2d

    ! 3D counterpart of hop_across_2d: same idea over all 6 directions
    ! (adds K1/K2, mirroring B/T exactly as cell2cell3d does).
    subroutine hop_across_3d(cconn, face, c, f_in, c_opp, valid)
        implicit none
        type(cell_conn_t), intent(in) :: cconn
        type(face_t), intent(in) :: face
        integer, intent(in) :: c, f_in
        integer, intent(out) :: c_opp, valid
        integer :: f_opp

        if (cconn%faceL(c) == f_in) then
            f_opp = cconn%faceR(c);  c_opp = cconn%CR(c)
        else if (cconn%faceR(c) == f_in) then
            f_opp = cconn%faceL(c);  c_opp = cconn%CL(c)
        else if (cconn%faceB(c) == f_in) then
            f_opp = cconn%faceT(c);  c_opp = cconn%CT(c)
        else if (cconn%faceT(c) == f_in) then
            f_opp = cconn%faceB(c);  c_opp = cconn%CB(c)
        else if (cconn%faceK1(c) == f_in) then
            f_opp = cconn%faceK2(c);  c_opp = cconn%CK2(c)
        else if (cconn%faceK2(c) == f_in) then
            f_opp = cconn%faceK1(c);  c_opp = cconn%CK1(c)
        else
            f_opp = -999;  c_opp = -999
        end if

        if (f_opp > 0) then
            valid = merge(1, 0, face%ftype(f_opp) == 0)
        else
            valid = 0
        end if
        if (valid == 0) c_opp = -999
    end subroutine hop_across_3d

    ! Populates face%ihop for a 2D mesh: for each face, one hop beyond CL
    ! (side 1) and, for interior faces, one hop beyond CR (side 2). This is
    ! the direct replacement for the old (dead) CLL/CRR/FaceNeighbors
    ! machinery, restated per-face instead of per-cell since that's how a
    ! reconstruction scheme actually consumes it.
    subroutine build_ihop(ugrid, face, fconn, cconn)
        implicit none
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(inout) :: face
        type(face_conn_t), intent(in) :: fconn
        type(cell_conn_t), intent(in) :: cconn
        integer :: i, nff, CL, CR, c_opp, valid, iu

        nff = ugrid%nff
        allocate(face%ihop(2,2,nff))
        face%ihop(:,:,:) = 0
        face%ihop(2,:,:) = -999

        do i = 1, nff
            CL = fconn%CL(i)
            CR = fconn%CR(i)

            call hop_across_2d(cconn, face, CL, i, c_opp, valid)
            face%ihop(1,1,i) = valid
            face%ihop(2,1,i) = c_opp

            if (CR /= -1) then
                call hop_across_2d(cconn, face, CR, i, c_opp, valid)
                face%ihop(1,2,i) = valid
                face%ihop(2,2,i) = c_opp
            end if
        end do

        open(newunit=iu, file='ihop.dat', status='replace', action='write')
        write(iu, '(A)') '   Face  form(CL) hop(CL)  form(CR) hop(CR)'
        do i = 1, nff
            write(iu, '(5I9)') i, face%ihop(1,1,i), face%ihop(2,1,i), face%ihop(1,2,i), face%ihop(2,2,i)
        end do
        close(iu)
    end subroutine build_ihop

    ! 3D counterpart of build_ihop, using hop_across_3d.
    subroutine build_ihop3d(ugrid, face, fconn, cconn)
        implicit none
        type(grid_t), intent(in) :: ugrid
        type(face_t), intent(inout) :: face
        type(face_conn_t), intent(in) :: fconn
        type(cell_conn_t), intent(in) :: cconn
        integer :: i, nff, CL, CR, c_opp, valid, iu

        nff = ugrid%nff
        allocate(face%ihop(2,2,nff))
        face%ihop(:,:,:) = 0
        face%ihop(2,:,:) = -999

        do i = 1, nff
            CL = fconn%CL(i)
            CR = fconn%CR(i)

            call hop_across_3d(cconn, face, CL, i, c_opp, valid)
            face%ihop(1,1,i) = valid
            face%ihop(2,1,i) = c_opp

            if (CR /= -1) then
                call hop_across_3d(cconn, face, CR, i, c_opp, valid)
                face%ihop(1,2,i) = valid
                face%ihop(2,2,i) = c_opp
            end if
        end do

        open(newunit=iu, file='ihop_3d.dat', status='replace', action='write')
        write(iu, '(A)') '   Face  form(CL) hop(CL)  form(CR) hop(CR)'
        do i = 1, nff
            write(iu, '(5I9)') i, face%ihop(1,1,i), face%ihop(2,1,i), face%ihop(1,2,i), face%ihop(2,2,i)
        end do
        close(iu)
    end subroutine build_ihop3d

end module grid_io
