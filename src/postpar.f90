module postpar
    use makegrid
    use TwoD_SS
    implicit none
    
    integer, save :: tec_unit = 20
    logical, save :: tec_file_open = .false.

contains

    !===============================================================
    subroutine write_U(ugrid, U, filename)
        use makegrid
        implicit none

        type(UGridType), intent(in) :: ugrid
        real(8), intent(in)         :: U(4, ugrid%nc)
        character(*), intent(in)    :: filename

        integer :: i, var, nc

        nc = ugrid%nc

        open(33, file=filename, status='replace', action='write')

        ! Header (optional)
        write(33, '(A)') '# var_index   cell_index     U_value'

        do i = 1, nc
            write(33,*) var, i, U(1,i), U(2,i), U(3,i), U(4,i)
        end do

        close(33)
    end subroutine write_U
    
    !===============================================================
    ! Initialize the Tecplot file (call once at the beginning)
    !===============================================================
    subroutine tecplot_init(filename)
        implicit none
        character(len=*), intent(in) :: filename
        integer :: ios
        
        open(unit=tec_unit, file=filename, status='replace', action='write', iostat=ios)
        if (ios /= 0) stop 'Cannot open Tecplot file'
        
        write(tec_unit,'(A)') 'TITLE = "Unsteady Solution"'
        write(tec_unit,'(A)') 'VARIABLES = "X","Y","Density","U","V","P"'
        
        tec_file_open = .true.
        
    end subroutine tecplot_init
    
    !===============================================================
    ! Write a single zone (call every N iterations)
    !===============================================================
    subroutine tecplot_write_zone(ugrid, xc, yc, U, Nx, Ny, time, iteration)
        implicit none
        type(UGridType), intent(in) :: ugrid
        integer, intent(in) :: Nx, Ny, iteration
        real(8), intent(in) :: xc(:), yc(:), U(4,ugrid%nc), time
        integer :: i, j, k
        
        if (.not. tec_file_open) then
            print *, 'Error: Tecplot file not initialized!'
            return
        end if
        
        ! Write zone header with solution time
        write(tec_unit,'("ZONE T=""Iter",I0,""", I=",I0,", J=",I0,", F=POINT, SOLUTIONTIME=",1PE14.6)') iteration, Nx, Ny, time


        
        ! Write data points in row-wise order (j-fastest for structured grid)
        k = 1
        do j = 1, Ny
            do i = 1, Nx
                write(tec_unit,'(6E20.12)') xc(k), yc(k), U(1,k), U(2,k), U(3,k), U(4,k)
                k = k + 1
            end do
        end do
        
        ! Flush to ensure data is written
        flush(tec_unit)
        
    end subroutine tecplot_write_zone
    
    !===============================================================
    ! Close the Tecplot file (call at the end)
    !===============================================================
    subroutine tecplot_close()
        implicit none
        
        if (tec_file_open) then
            close(tec_unit)
            tec_file_open = .false.
        end if
        
    end subroutine tecplot_close

    !===============================================================
    ! Legacy routine for single-zone output (backward compatible)
    !===============================================================
    subroutine write_tecplot(ugrid, xc, yc, U, Nx, Ny, filename)
        implicit none
        type(UGridType), intent(in) :: ugrid
        integer, intent(in) :: Nx, Ny
        real(8), intent(in) :: xc(:), yc(:), U(4,ugrid%nc)
        character(len=*), intent(in) :: filename
        integer :: i, j, k
        integer :: nc
        integer :: ios
        
        nc = ugrid%nc
        open(unit=21, file=filename, status='replace', action='write', iostat=ios)
        if (ios /= 0) stop 'Cannot open file'

        write(21,'(A)') 'TITLE = "Solution"'
        write(21,'(A)') 'VARIABLES = "X","Y","Density","U","V","P"'
        write(21,'(A,I0,A,I0,A)') 'ZONE T="IC", I=', Nx, ', J=', Ny, ', F=POINT'

        ! Tecplot expects points in row-wise order (j-fastest)
        k = 1
        do j = 1, Ny
            do i = 1, Nx
                write(21,'(6E20.12)') xc(k), yc(k), U(1,k), U(2,k), U(3,k), U(4,k)
                k = k + 1
            end do
        end do

        close(21)
    end subroutine write_tecplot

end module postpar