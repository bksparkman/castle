!======================================================================
! check_normals: connectivity/normal-orientation diagnostic.
!
! Convention that must hold for EVERY face, any zone:
!   - interior face: normal points from CL toward CR
!       => n . (xc_CR - xc_CL) > 0
!   - boundary face: CL is the interior cell, CR is the ghost, so the
!     normal points out of the domain
!       => n . (fc - xc_CL) > 0
!
! For each grid this prints a per-zone summary (counts and the minimum
! normalized dot product) and writes one line per boundary face to
! normals_<grid>.dat so every face can be inspected individually.
!======================================================================
program check_normals
    use makegrid
    implicit none

    type(GridType)  :: grid
    integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)

    ! Ramp case (same parameters as main.f90, gridflag=2)
    call ramp_grid(grid, 101, 51, 1.0d0, 0.25d0, 15.0d0, ftype_i, ftype_j, zn_i, zn_j)
    call check_one_grid(grid, 'ramp', ftype_i, ftype_j, zn_i, zn_j)
    deallocate(ftype_i, ftype_j, zn_i, zn_j)

    ! Cylinder case (same parameters as main.f90, gridflag=3)
    call cylinder_grid(grid, 101, 51, 0.1d0, 0.25d0, 0.4d0, 175.0d0, 1.0d0, &
                       ftype_i, ftype_j, zn_i, zn_j)
    call check_one_grid(grid, 'cyl', ftype_i, ftype_j, zn_i, zn_j)

contains

    subroutine check_one_grid(grid, label, ftype_i, ftype_j, zn_i, zn_j)
        type(GridType), intent(in) :: grid
        character(*), intent(in)   :: label
        integer, intent(in)        :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)

        type(UGridType) :: ugrid
        type(FaceType)  :: face
        type(FaceConn)  :: fconn
        integer  :: i, z, CL, CR, nbad_int
        integer  :: nface(0:4), nbad(0:4)
        real(8)  :: dotmin(0:4), d, dx, dy, dist
        character(len=32) :: fname

        call unwrapgrid(grid, ugrid)
        call faceinfo(grid, ugrid, face, zn_i, zn_j, ftype_i, ftype_j)
        call faceconncart(grid, ugrid, face, fconn)

        nface(:)  = 0
        nbad(:)   = 0
        dotmin(:) = 1.0d99
        nbad_int  = 0

        fname = 'normals_' // trim(label) // '.dat'
        open(41, file=fname, status='replace', action='write')
        write(41,'(A)') '  face  zn ftype       nx           ny          fcx          fcy         xcCL         ycCL      n.(fc-xcCL)/|fc-xcCL|'

        do i = 1, ugrid%nf
            z  = face%zn(i)
            CL = fconn%CL(i)
            CR = fconn%CR(i)
            nface(z) = nface(z) + 1

            if (z == 0) then
                ! interior: normal must point from CL to CR
                dx = ugrid%xce(1,CR) - ugrid%xce(1,CL)
                dy = ugrid%xce(2,CR) - ugrid%xce(2,CL)
            else
                ! boundary: normal must point from CL out through the face
                dx = face%fcx(i) - ugrid%xce(1,CL)
                dy = face%fcy(i) - ugrid%xce(2,CL)
            end if
            dist = sqrt(dx*dx + dy*dy)
            d = (face%nx(i)*dx + face%ny(i)*dy) / dist   ! cos(angle), +1 = aligned

            dotmin(z) = min(dotmin(z), d)
            if (d <= 0.0d0) then
                nbad(z) = nbad(z) + 1
                if (z == 0) nbad_int = nbad_int + 1
            end if

            if (z /= 0) then
                write(41,'(I6,2I4,6F13.6,F14.6)') i, z, face%ftype(i), &
                    face%nx(i), face%ny(i), face%fcx(i), face%fcy(i), &
                    ugrid%xce(1,CL), ugrid%xce(2,CL), d
            end if
        end do
        close(41)

        print '(A)', ''
        print '(3A)', '===== ', trim(label), ' grid: normal orientation check ====='
        print '(A)',  ' zone  faces  inward-pointing  min[ n.(dir)/|dir| ]'
        do z = 0, 4
            if (nface(z) > 0) then
                print '(I4,I8,I12,6X,F12.6)', z, nface(z), nbad(z), dotmin(z)
            end if
        end do
        print '(A,I0)', ' interior-face CL->CR violations: ', nbad_int
        if (sum(nbad) == 0) then
            print '(3A)', ' PASS: every normal points CL->CR / outward.  (full list: ', trim(fname), ')'
        else
            print '(3A)', ' FAIL: flipped normals found - see ', trim(fname), ' for the per-face list.'
        end if
    end subroutine check_one_grid

end program check_normals
