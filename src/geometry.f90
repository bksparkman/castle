module geometry
    ! Pure geometric-calculation kernels: coordinates in, scalars out, no
    ! derived-type arguments. Kept dependency-free so grid_io.f90 can use
    ! this module one-way (grid_io depends on geometry, never the reverse)
    ! without a circular module dependency.
    implicit none

contains

    ! Volume of a quadrilateral cell via a 2-triangle split (Heron's formula).
    ! Corners in (i,j) order: ll=(i,j), lr=(i+1,j), ul=(i,j+1), ur=(i+1,j+1).
    ! max(0, .) guards the sqrt against tiny negative round-off on
    ! near-degenerate cells (previously only applied in cylinder_grid;
    ! harmless elsewhere since those cells are never near-degenerate).
    function quad_cell_volume(x_ll, y_ll, x_lr, y_lr, x_ul, y_ul, x_ur, y_ur) result(vol)
        implicit none
        real(8), intent(in) :: x_ll, y_ll, x_lr, y_lr, x_ul, y_ul, x_ur, y_ur
        real(8) :: vol
        real(8) :: a1, b1, c1, s1, V1
        real(8) :: a2, b2, c2, s2, V2

        a1 = sqrt((x_lr - x_ll)**2 + (y_lr - y_ll)**2)
        b1 = sqrt((x_ur - x_ll)**2 + (y_ur - y_ll)**2)
        c1 = sqrt((x_ur - x_lr)**2 + (y_ur - y_lr)**2)
        s1 = (a1 + b1 + c1) / 2.0d0
        V1 = sqrt(max(0.0d0, s1*(s1-a1)*(s1-b1)*(s1-c1)))

        a2 = sqrt((x_ul - x_ll)**2 + (y_ul - y_ll)**2)
        b2 = b1
        c2 = sqrt((x_ur - x_ul)**2 + (y_ur - y_ul)**2)
        s2 = (a2 + b2 + c2) / 2.0d0
        V2 = sqrt(max(0.0d0, s2*(s2-a2)*(s2-b2)*(s2-c2)))

        vol = V1 + V2
    end function quad_cell_volume

    ! Unsigned volume of the tetrahedron (a,b,c,d).
    function tet_volume(ax,ay,az, bx,by,bz, cx,cy,cz, dx,dy,dz) result(vol)
        implicit none
        real(8), intent(in) :: ax,ay,az, bx,by,bz, cx,cy,cz, dx,dy,dz
        real(8) :: vol
        real(8) :: ux,uy,uz, vx,vy,vz, wx,wy,wz

        ux = bx-ax;  uy = by-ay;  uz = bz-az
        vx = cx-ax;  vy = cy-ay;  vz = cz-az
        wx = dx-ax;  wy = dy-ay;  wz = dz-az

        vol = abs( ux*(vy*wz - vz*wy) - uy*(vx*wz - vz*wx) + uz*(vx*wy - vy*wx) ) / 6.0d0
    end function tet_volume

    ! Volume of a hexahedral cell via decomposition into 6 tetrahedra about
    ! the main diagonal n1-n7 (Grandy, "Efficient Computation of Volume of
    ! Hexahedral Cells", LLNL UCRL-ID-128886, 1997 -- the standard robust
    ! method, exact even when the hex's quad faces are not planar).
    ! Corner numbering follows the usual structured (i,j,k) hex convention:
    !   n1=(i,j,k)     n2=(i+1,j,k)     n3=(i+1,j+1,k)     n4=(i,j+1,k)
    !   n5=(i,j,k+1)   n6=(i+1,j,k+1)   n7=(i+1,j+1,k+1)   n8=(i,j+1,k+1)
    ! Each of the 3 quad faces touching n1 (bottom, front, left) is split
    ! along its own diagonal (not through n1) and coned with the opposite
    ! corner n7, giving 6 tets that exactly tile the hex with no gap/overlap.
    function hex_cell_volume(x1,y1,z1, x2,y2,z2, x3,y3,z3, x4,y4,z4, &
                              x5,y5,z5, x6,y6,z6, x7,y7,z7, x8,y8,z8) result(vol)
        implicit none
        real(8), intent(in) :: x1,y1,z1, x2,y2,z2, x3,y3,z3, x4,y4,z4
        real(8), intent(in) :: x5,y5,z5, x6,y6,z6, x7,y7,z7, x8,y8,z8
        real(8) :: vol

        vol = tet_volume(x1,y1,z1, x2,y2,z2, x3,y3,z3, x7,y7,z7) &   ! bottom face split
            + tet_volume(x1,y1,z1, x3,y3,z3, x4,y4,z4, x7,y7,z7) &
            + tet_volume(x1,y1,z1, x2,y2,z2, x6,y6,z6, x7,y7,z7) &   ! front face split
            + tet_volume(x1,y1,z1, x6,y6,z6, x5,y5,z5, x7,y7,z7) &
            + tet_volume(x1,y1,z1, x4,y4,z4, x8,y8,z8, x7,y7,z7) &   ! left face split
            + tet_volume(x1,y1,z1, x8,y8,z8, x5,y5,z5, x7,y7,z7)
    end function hex_cell_volume

    ! Area vector, area, and centroid of a (possibly non-planar)
    ! quadrilateral face whose 4 corners are given in order around the
    ! perimeter. A = 0.5*(p3-p1) x (p4-p2): the cross product of the two
    ! face diagonals. Exact for a planar quad; the standard structured-grid
    ! approximation for a twisted one. The direction (sign) is entirely
    ! determined by the corner order the caller supplies -- see faceinfo3d
    ! for the per-face-family orderings that reproduce the existing 2D
    ! (nx,ny) conventions exactly (i-faces and j-faces need opposite
    ! winding to match the independent rotation each already uses).
    subroutine quad_face_geom(x1,y1,z1, x2,y2,z2, x3,y3,z3, x4,y4,z4, &
                               nx,ny,nz, area, fcx,fcy,fcz)
        implicit none
        real(8), intent(in)  :: x1,y1,z1, x2,y2,z2, x3,y3,z3, x4,y4,z4
        real(8), intent(out) :: nx,ny,nz, area, fcx,fcy,fcz
        real(8) :: d1x,d1y,d1z, d2x,d2y,d2z, ax,ay,az

        d1x = x3-x1;  d1y = y3-y1;  d1z = z3-z1
        d2x = x4-x2;  d2y = y4-y2;  d2z = z4-z2

        ax = 0.5d0*(d1y*d2z - d1z*d2y)
        ay = 0.5d0*(d1z*d2x - d1x*d2z)
        az = 0.5d0*(d1x*d2y - d1y*d2x)

        area = sqrt(ax*ax + ay*ay + az*az)
        nx = ax/area;  ny = ay/area;  nz = az/area

        fcx = 0.25d0*(x1+x2+x3+x4)
        fcy = 0.25d0*(y1+y2+y3+y4)
        fcz = 0.25d0*(z1+z2+z3+z4)
    end subroutine quad_face_geom

end module geometry
