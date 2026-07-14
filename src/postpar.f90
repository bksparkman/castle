module postpar
    use makegrid
    use TwoD_SS
    implicit none

    integer, save :: tec_unit = 20
    logical, save :: tec_file_open = .false.

    !---------------------------------------------------------------
    ! Binary Tecplot (.plt, TDV112) transient writer state.
    ! The legacy binary format requires ALL zone headers before the
    ! data section, so zones are buffered in memory as they arrive
    ! and the file is assembled in tecbin_close().
    ! Variables: X, Y, Density, U, V, P (same as the ASCII writers).
    !---------------------------------------------------------------
    integer, parameter :: tecbin_nvar = 6
    character(len=256), save :: tecbin_fname = ''
    logical, save :: tecbin_active = .false.
    integer, save :: tecbin_nzones = 0
    integer, save :: tecbin_ni = 0, tecbin_nj = 0
    real(8), allocatable, save :: tecbin_buf(:,:,:)    ! (npts, nvar, capacity)
    real(8), allocatable, save :: tecbin_times(:)
    integer, allocatable, save :: tecbin_iters(:)

contains

    !===============================================================
    subroutine write_U(ugrid, U, filename)
        use makegrid
        implicit none

        type(UGridType), intent(in) :: ugrid
        real(8), intent(in)         :: U(neq, ugrid%nc)
        character(*), intent(in)    :: filename

        integer :: i, nc

        nc = ugrid%nc

        open(33, file=filename, status='replace', action='write')

        ! Header (optional)
        write(33, '(A)') '# cell_index     U(1:neq)'

        do i = 1, nc
            write(33,*) i, U(:,i)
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
        real(8), intent(in) :: xc(:), yc(:), U(neq,ugrid%nc), time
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
        real(8), intent(in) :: xc(:), yc(:), U(neq,ugrid%nc)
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

    !===============================================================
    ! Exact solution of the Riemann problem (ideal gas), sampled at
    ! similarity coordinate xi = (x - xsplit)/t.  Standard exact
    ! solver (Toro, "Riemann Solvers...", ch. 4): Newton iteration
    ! for p*, then wave-by-wave sampling.
    !===============================================================
    subroutine sod_exact(gamma, rhoL, uL, PL, rhoR, uR, PR, xi, rho, u, P)
        implicit none
        real(8), intent(in)  :: gamma, rhoL, uL, PL, rhoR, uR, PR, xi
        real(8), intent(out) :: rho, u, P

        real(8) :: aL, aR, ps, us, pold, fL, fR, dfL, dfR, change
        real(8) :: g1, g2, g3, g4, g5, g6, g7
        real(8) :: SL, SR, SHL, STL, SHR, STR, aSL, aSR, rhoSL, rhoSR, a
        integer :: it
        integer, parameter :: itmax = 100
        real(8), parameter :: tol = 1.0d-12

        g1 = (gamma - 1.0d0) / (2.0d0*gamma)
        g2 = (gamma + 1.0d0) / (2.0d0*gamma)
        g3 = 2.0d0*gamma / (gamma - 1.0d0)
        g4 = 2.0d0 / (gamma - 1.0d0)
        g5 = 2.0d0 / (gamma + 1.0d0)
        g6 = (gamma - 1.0d0) / (gamma + 1.0d0)
        g7 = (gamma - 1.0d0) / 2.0d0

        aL = sqrt(gamma*PL/rhoL)
        aR = sqrt(gamma*PR/rhoR)

        ! Vacuum check (not expected for Sod-type data)
        if (g4*(aL + aR) <= uR - uL) then
            print *, 'ERROR: sod_exact: initial data generate vacuum'
            stop
        end if

        ! --- Newton iteration for star pressure ---
        ! Initial guess: primitive-variable (PVRS) estimate, floored
        ps = 0.5d0*(PL + PR) - 0.125d0*(uR - uL)*(rhoL + rhoR)*(aL + aR)
        ps = max(tol, ps)
        do it = 1, itmax
            call pressure_function(ps, PL, rhoL, aL, fL, dfL)
            call pressure_function(ps, PR, rhoR, aR, fR, dfR)
            pold = ps
            ps = ps - (fL + fR + (uR - uL)) / (dfL + dfR)
            if (ps < 0.0d0) ps = tol
            change = 2.0d0*abs(ps - pold)/(ps + pold)
            if (change < tol) exit
        end do
        us = 0.5d0*(uL + uR) + 0.5d0*(fR - fL)

        ! --- Sample the solution at xi ---
        if (xi <= us) then
            ! Left of contact
            if (ps > PL) then
                ! Left shock
                SL = uL - aL*sqrt(g2*ps/PL + g1)
                if (xi <= SL) then
                    rho = rhoL; u = uL; P = PL
                else
                    rho = rhoL*(ps/PL + g6)/(g6*ps/PL + 1.0d0)
                    u   = us
                    P   = ps
                end if
            else
                ! Left rarefaction
                SHL = uL - aL
                aSL = aL*(ps/PL)**g1
                STL = us - aSL
                if (xi <= SHL) then
                    rho = rhoL; u = uL; P = PL
                elseif (xi >= STL) then
                    rho = rhoL*(ps/PL)**(1.0d0/gamma)
                    u   = us
                    P   = ps
                else
                    ! Inside the fan
                    u   = g5*(aL + g7*uL + xi)
                    a   = g5*(aL + g7*(uL - xi))
                    rho = rhoL*(a/aL)**g4
                    P   = PL*(a/aL)**g3
                end if
            end if
        else
            ! Right of contact
            if (ps > PR) then
                ! Right shock
                SR = uR + aR*sqrt(g2*ps/PR + g1)
                if (xi >= SR) then
                    rho = rhoR; u = uR; P = PR
                else
                    rho = rhoR*(ps/PR + g6)/(g6*ps/PR + 1.0d0)
                    u   = us
                    P   = ps
                end if
            else
                ! Right rarefaction
                SHR = uR + aR
                aSR = aR*(ps/PR)**g1
                STR = us + aSR
                if (xi >= SHR) then
                    rho = rhoR; u = uR; P = PR
                elseif (xi <= STR) then
                    rho = rhoR*(ps/PR)**(1.0d0/gamma)
                    u   = us
                    P   = ps
                else
                    u   = g5*(-aR + g7*uR + xi)
                    a   = g5*(aR - g7*(uR - xi))
                    rho = rhoR*(a/aR)**g4
                    P   = PR*(a/aR)**g3
                end if
            end if
        end if

    contains

        subroutine pressure_function(p, pK, rhoK, aK, f, df)
            real(8), intent(in)  :: p, pK, rhoK, aK
            real(8), intent(out) :: f, df
            real(8) :: coefA, coefB, qrt
            if (p > pK) then
                ! Shock branch
                coefA = g5/rhoK
                coefB = g6*pK
                qrt = sqrt(coefA/(coefB + p))
                f  = (p - pK)*qrt
                df = qrt*(1.0d0 - 0.5d0*(p - pK)/(coefB + p))
            else
                ! Rarefaction branch
                f  = g4*aK*((p/pK)**g1 - 1.0d0)
                df = (1.0d0/(rhoK*aK))*(p/pK)**(-g2)
            end if
        end subroutine pressure_function

    end subroutine sod_exact

    !===============================================================
    ! Compare a numerical Sod solution against the exact one.
    ! V(:,k) = (rho, u, v, P) at cell k.  The tube axis makes angle
    ! theta_deg with +x (grid rotated rigidly about the origin), so
    ! every cell is mapped back to tube coordinates first:
    !   x'  =  x*ct + y*st        (axial position)
    !   u'  =  u*ct + v*st        (axial velocity)
    !   v'  = -u*st + v*ct        (transverse velocity, exact = 0)
    ! Prints error norms and writes a per-cell profile file that is
    ! directly comparable between rotated and unrotated runs.
    !===============================================================
    subroutine compare_sod(ugrid, V, time, theta_deg, xsplit, gamma, &
                           rhoL, uL, PL, rhoR, uR, PR, fname)
        implicit none
        type(UGridType), intent(in) :: ugrid
        real(8), intent(in) :: V(neq, ugrid%nc), time, theta_deg, xsplit, gamma
        real(8), intent(in) :: rhoL, uL, PL, rhoR, uR, PR
        character(len=*), intent(in) :: fname

        real(8) :: th, ct, st, xax, uax, vtr, xi
        real(8) :: rho_e, u_e, P_e
        real(8) :: err_r, err_u, err_P                  ! running L1 sums
        real(8) :: linf_r, linf_u, linf_P, vtr_max
        integer :: k, nc, iu

        th = theta_deg * atan(1.0d0) / 45.0d0
        ct = cos(th)
        st = sin(th)
        nc = ugrid%nc

        err_r = 0.0d0; err_u = 0.0d0; err_P = 0.0d0
        linf_r = 0.0d0; linf_u = 0.0d0; linf_P = 0.0d0
        vtr_max = 0.0d0

        open(newunit=iu, file=fname, status='replace', action='write')
        write(iu,'(A)') '#   x_axial        rho_num         rho_exact       u_ax_num        u_ax_exact      P_num           P_exact         v_trans_num'

        do k = 1, nc
            xax =  ugrid%xce(1,k)*ct + ugrid%xce(2,k)*st
            uax =  V(2,k)*ct + V(3,k)*st
            vtr = -V(2,k)*st + V(3,k)*ct
            xi  = (xax - xsplit) / time
            call sod_exact(gamma, rhoL, uL, PL, rhoR, uR, PR, xi, rho_e, u_e, P_e)

            err_r = err_r + abs(V(1,k) - rho_e)
            err_u = err_u + abs(uax    - u_e)
            err_P = err_P + abs(V(4,k) - P_e)
            linf_r = max(linf_r, abs(V(1,k) - rho_e))
            linf_u = max(linf_u, abs(uax    - u_e))
            linf_P = max(linf_P, abs(V(4,k) - P_e))
            vtr_max = max(vtr_max, abs(vtr))

            write(iu,'(8E16.8)') xax, V(1,k), rho_e, uax, u_e, V(4,k), P_e, vtr
        end do
        close(iu)

        print *, '--- Sod exact-solution comparison at t =', time, '---'
        print '(A,E12.4,A,E12.4)', '  rho: L1 = ', err_r/nc, '   Linf = ', linf_r
        print '(A,E12.4,A,E12.4)', '  u  : L1 = ', err_u/nc, '   Linf = ', linf_u
        print '(A,E12.4,A,E12.4)', '  P  : L1 = ', err_P/nc, '   Linf = ', linf_P
        print '(A,E12.4)',         '  max |v_transverse| = ', vtr_max
        print *, '  profile written to ', trim(fname)

    end subroutine compare_sod

    !===============================================================
    ! Binary Tecplot writers — legacy .plt format, version TDV112
    ! (Tecplot 360 Data Format Guide). Ordered zones, block packing,
    ! all variables double precision at the nodes (= cell centers of
    ! the FV grid, matching the ASCII writers).
    !===============================================================

    ! Write one int32-encoded, null-terminated string (the .plt
    ! header stores each character as an int32).
    subroutine tecbin_wstr(iu, s)
        implicit none
        integer, intent(in) :: iu
        character(len=*), intent(in) :: s
        integer :: i
        do i = 1, len_trim(s)
            write(iu) int(iachar(s(i:i)), 4)
        end do
        write(iu) 0_4
    end subroutine tecbin_wstr

    ! Start buffering a transient binary .plt file.
    subroutine tecbin_init(filename)
        implicit none
        character(len=*), intent(in) :: filename
        tecbin_fname  = filename
        tecbin_active = .true.
        tecbin_nzones = 0
        tecbin_ni = 0
        tecbin_nj = 0
        if (allocated(tecbin_buf))   deallocate(tecbin_buf)
        if (allocated(tecbin_times)) deallocate(tecbin_times)
        if (allocated(tecbin_iters)) deallocate(tecbin_iters)
    end subroutine tecbin_init

    ! Buffer one snapshot (zone). Same argument convention as
    ! tecplot_write_zone: xc, yc are cell-center coordinates and
    ! V(1:4,:) = (rho, u, v, P), k running j-fastest over (Nx, Ny).
    subroutine tecbin_add_zone(ugrid, xc, yc, V, Nx, Ny, time, iteration)
        implicit none
        type(UGridType), intent(in) :: ugrid
        integer, intent(in) :: Nx, Ny, iteration
        real(8), intent(in) :: xc(:), yc(:), V(neq, ugrid%nc), time

        real(8), allocatable :: tmp(:,:,:)
        real(8), allocatable :: ttmp(:)
        integer, allocatable :: itmp(:)
        integer :: cap, npts

        if (.not. tecbin_active) return

        npts = Nx * Ny
        if (tecbin_nzones == 0) then
            tecbin_ni = Nx
            tecbin_nj = Ny
            allocate(tecbin_buf(npts, tecbin_nvar, 8))
            allocate(tecbin_times(8), tecbin_iters(8))
        else if (Nx /= tecbin_ni .or. Ny /= tecbin_nj) then
            print *, 'tecbin_add_zone: zone dimensions changed mid-file, skipping'
            return
        end if

        ! Grow by doubling when full
        cap = size(tecbin_buf, 3)
        if (tecbin_nzones == cap) then
            allocate(tmp(npts, tecbin_nvar, 2*cap))
            tmp(:,:,1:cap) = tecbin_buf
            call move_alloc(tmp, tecbin_buf)
            allocate(ttmp(2*cap));  ttmp(1:cap) = tecbin_times
            call move_alloc(ttmp, tecbin_times)
            allocate(itmp(2*cap));  itmp(1:cap) = tecbin_iters
            call move_alloc(itmp, tecbin_iters)
        end if

        tecbin_nzones = tecbin_nzones + 1
        tecbin_buf(:, 1, tecbin_nzones) = xc(1:npts)
        tecbin_buf(:, 2, tecbin_nzones) = yc(1:npts)
        tecbin_buf(:, 3, tecbin_nzones) = V(1, 1:npts)
        tecbin_buf(:, 4, tecbin_nzones) = V(2, 1:npts)
        tecbin_buf(:, 5, tecbin_nzones) = V(3, 1:npts)
        tecbin_buf(:, 6, tecbin_nzones) = V(4, 1:npts)
        tecbin_times(tecbin_nzones) = time
        tecbin_iters(tecbin_nzones) = iteration
    end subroutine tecbin_add_zone

    ! Assemble and write the buffered zones as a TDV112 file.
    subroutine tecbin_close()
        implicit none
        integer :: iu, z, v, ios
        character(len=32) :: zname

        if (.not. tecbin_active) return
        tecbin_active = .false.
        if (tecbin_nzones == 0) return

        open(newunit=iu, file=trim(tecbin_fname), status='replace', &
             access='stream', form='unformatted', action='write', iostat=ios)
        if (ios /= 0) then
            print *, 'tecbin_close: cannot open ', trim(tecbin_fname)
            return
        end if

        ! ---- Header section ----
        write(iu) '#!TDV112'
        write(iu) 1_4                     ! byte-order magic
        write(iu) 0_4                     ! file type 0 = FULL
        call tecbin_wstr(iu, 'CASTLE solution')
        write(iu) int(tecbin_nvar, 4)
        call tecbin_wstr(iu, 'X')
        call tecbin_wstr(iu, 'Y')
        call tecbin_wstr(iu, 'Density')
        call tecbin_wstr(iu, 'U')
        call tecbin_wstr(iu, 'V')
        call tecbin_wstr(iu, 'P')

        do z = 1, tecbin_nzones
            write(iu) 299.0_4             ! zone marker
            write(zname, '(A,I0)') 'Iter', tecbin_iters(z)
            call tecbin_wstr(iu, trim(zname))
            write(iu) -1_4                ! parent zone: none
            ! StrandID: one common strand when there are multiple zones
            ! (Tecplot animates them over SolutionTime); a single zone
            ! is written static.
            if (tecbin_nzones > 1) then
                write(iu) 1_4
            else
                write(iu) -1_4
            end if
            write(iu) tecbin_times(z)     ! solution time (float64)
            write(iu) -1_4                ! not used (zone color)
            write(iu) 0_4                 ! zone type 0 = ORDERED
            write(iu) 0_4                 ! var location: all nodal
            write(iu) 0_4                 ! raw local face neighbors: none
            write(iu) 0_4                 ! misc user-defined neighbors: 0
            write(iu) int(tecbin_ni, 4)   ! IMax
            write(iu) int(tecbin_nj, 4)   ! JMax
            write(iu) 1_4                 ! KMax
            write(iu) 0_4                 ! no auxiliary data
        end do

        write(iu) 357.0_4                 ! end of header

        ! ---- Data section (block packed) ----
        do z = 1, tecbin_nzones
            write(iu) 299.0_4             ! zone marker
            do v = 1, tecbin_nvar
                write(iu) 2_4             ! data format 2 = double
            end do
            write(iu) 0_4                 ! no passive variables
            write(iu) 0_4                 ! no variable sharing
            write(iu) -1_4                ! no connectivity sharing
            do v = 1, tecbin_nvar
                write(iu) minval(tecbin_buf(:, v, z))
                write(iu) maxval(tecbin_buf(:, v, z))
            end do
            do v = 1, tecbin_nvar
                write(iu) tecbin_buf(:, v, z)
            end do
        end do

        close(iu)

        deallocate(tecbin_buf, tecbin_times, tecbin_iters)
        tecbin_nzones = 0
    end subroutine tecbin_close

    ! Single-zone convenience wrapper: write one snapshot straight to
    ! its own binary .plt file (used for the final solution).
    subroutine write_tecplot_bin(ugrid, xc, yc, V, Nx, Ny, time, filename)
        implicit none
        type(UGridType), intent(in) :: ugrid
        integer, intent(in) :: Nx, Ny
        real(8), intent(in) :: xc(:), yc(:), V(neq, ugrid%nc), time
        character(len=*), intent(in) :: filename

        ! Preserve any in-progress animation buffer around the call
        character(len=256) :: save_fname
        logical :: save_active
        integer :: save_nz, save_ni, save_nj
        real(8), allocatable :: save_buf(:,:,:), save_times(:)
        integer, allocatable :: save_iters(:)

        save_fname  = tecbin_fname
        save_active = tecbin_active
        save_nz     = tecbin_nzones
        save_ni     = tecbin_ni
        save_nj     = tecbin_nj
        if (allocated(tecbin_buf))   call move_alloc(tecbin_buf, save_buf)
        if (allocated(tecbin_times)) call move_alloc(tecbin_times, save_times)
        if (allocated(tecbin_iters)) call move_alloc(tecbin_iters, save_iters)

        call tecbin_init(filename)
        call tecbin_add_zone(ugrid, xc, yc, V, Nx, Ny, time, 0)
        call tecbin_close()

        tecbin_fname  = save_fname
        tecbin_active = save_active
        tecbin_nzones = save_nz
        tecbin_ni     = save_ni
        tecbin_nj     = save_nj
        if (allocated(save_buf))   call move_alloc(save_buf, tecbin_buf)
        if (allocated(save_times)) call move_alloc(save_times, tecbin_times)
        if (allocated(save_iters)) call move_alloc(save_iters, tecbin_iters)
    end subroutine write_tecplot_bin

end module postpar