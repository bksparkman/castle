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

end module geometry
