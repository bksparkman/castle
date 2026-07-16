!======================================================================
! Minimal 3D post-processing (Phase 3 Session 4). Deliberately NOT a
! full 3D Tecplot writer (postpar.f90's tecplot_write_zone/tecbin_add_zone
! assume a structured (Nx,Ny) 2D zone with no z/w -- extending the binary
! .plt format to (Nx,Ny,Nz) hex zones is out of scope for this session,
! which is about correctness, not visualization). This gives just enough
! I/O for the regression suite: a plain-text cell-centered dump for
! inspection, and a 3D Sod exact-solution comparison reusing postpar.f90's
! sod_exact (already dimension-agnostic: a scalar similarity-coordinate
! sampler).
!======================================================================
module postpar_3d
    use grid_io
    use flux_inviscid_3d, only: ne3d
    use postpar, only: sod_exact, tecbin_wstr
    implicit none

    contains

    ! Plain-text cell-center dump: x, y, z, rho, u, v, w, p, one row per
    ! cell. V = (rho, u, v, w, p) primitives (ne3d rows).
    subroutine write_soln3d(ugrid, V, time, fname)
        implicit none
        type(grid_t), intent(in) :: ugrid
        real(8), intent(in) :: V(ne3d, ugrid%nel), time
        character(len=*), intent(in) :: fname
        integer :: k, iu

        open(newunit=iu, file=fname, status='replace', action='write')
        write(iu,'(A,ES16.8)') '# time = ', time
        write(iu,'(A)') '#   x               y               z               rho             u               v               w               p'
        do k = 1, ugrid%nel
            write(iu,'(8E16.8)') ugrid%xce(1,k), ugrid%xce(2,k), ugrid%xce(3,k), &
                                  V(1,k), V(2,k), V(3,k), V(4,k), V(5,k)
        end do
        close(iu)
    end subroutine write_soln3d

    ! 3D counterpart of postpar.f90's compare_sod: tube along +x, uniform
    ! in y and z (no rotation support -- not needed for this session's
    ! genuinely-3D Sod case), so the axial coordinate/velocity are just x
    ! and u themselves; v and w are the (exactly zero) transverse
    ! components.
    subroutine compare_sod3d(ugrid, V, time, xsplit, gamma, &
                             rhoL, uL, PL, rhoR, uR, PR, fname)
        implicit none
        type(grid_t), intent(in) :: ugrid
        real(8), intent(in) :: V(ne3d, ugrid%nel), time, xsplit, gamma
        real(8), intent(in) :: rhoL, uL, PL, rhoR, uR, PR
        character(len=*), intent(in) :: fname

        real(8) :: xi, rho_e, u_e, P_e
        real(8) :: err_r, err_u, err_P
        real(8) :: linf_r, linf_u, linf_P, vtr_max
        integer :: k, nel, iu

        nel = ugrid%nel
        err_r = 0.0d0; err_u = 0.0d0; err_P = 0.0d0
        linf_r = 0.0d0; linf_u = 0.0d0; linf_P = 0.0d0
        vtr_max = 0.0d0

        open(newunit=iu, file=fname, status='replace', action='write')
        write(iu,'(A)') '#   x               rho_num         rho_exact       u_num           u_exact         P_num           P_exact         v_trans_max     w_trans_max'

        do k = 1, nel
            xi = (ugrid%xce(1,k) - xsplit) / time
            call sod_exact(gamma, rhoL, uL, PL, rhoR, uR, PR, xi, rho_e, u_e, P_e)

            err_r = err_r + abs(V(1,k) - rho_e)
            err_u = err_u + abs(V(2,k) - u_e)
            err_P = err_P + abs(V(5,k) - P_e)
            linf_r = max(linf_r, abs(V(1,k) - rho_e))
            linf_u = max(linf_u, abs(V(2,k) - u_e))
            linf_P = max(linf_P, abs(V(5,k) - P_e))
            vtr_max = max(vtr_max, abs(V(3,k)), abs(V(4,k)))

            write(iu,'(9E16.8)') ugrid%xce(1,k), V(1,k), rho_e, V(2,k), u_e, V(5,k), P_e, abs(V(3,k)), abs(V(4,k))
        end do
        close(iu)

        print *, '--- 3D Sod exact-solution comparison at t =', time, '---'
        print '(A,E12.4,A,E12.4)', '  rho: L1 = ', err_r/nel, '   Linf = ', linf_r
        print '(A,E12.4,A,E12.4)', '  u  : L1 = ', err_u/nel, '   Linf = ', linf_u
        print '(A,E12.4,A,E12.4)', '  P  : L1 = ', err_P/nel, '   Linf = ', linf_P
        print '(A,E12.4)',         '  max |v,w transverse| = ', vtr_max
        print *, '  profile written to ', trim(fname)
    end subroutine compare_sod3d

    !------------------------------------------------------------------
    ! Full 3D binary Tecplot (.plt, TDV112) writer -- single ORDERED
    ! zone, IMax=Nx, JMax=Ny, KMax=Nz. Variables: X,Y,Z,Density,U,V,W,P.
    ! Reuses postpar.f90's TDV112 header/string helpers (tecbin_wstr)
    ! rather than duplicating the binary-format bookkeeping; unlike the
    ! 2D tecbin_* routines this only ever writes ONE zone (no animation
    ! buffering), since that's what main3d.f90 needs (a single final-
    ! solution snapshot). Cells are already stored in exactly IJK order
    ! by unwrapgrid3d (global_index = i + (j-1)*Nx + (k-1)*Nx*Ny), so no
    ! reordering is needed before writing the data block.
    !------------------------------------------------------------------
    subroutine write_tecplot_bin3d(ugrid, V, Nx, Ny, Nz, time, filename)
        implicit none
        type(grid_t), intent(in) :: ugrid
        integer, intent(in) :: Nx, Ny, Nz
        real(8), intent(in) :: V(ne3d, ugrid%nel), time
        character(len=*), intent(in) :: filename

        integer, parameter :: nvar3d = 8
        integer :: iu, v_idx, ios, nel
        real(8), allocatable :: buf(:,:)

        nel = ugrid%nel
        allocate(buf(nel, nvar3d))
        buf(:,1) = ugrid%xce(1,:)
        buf(:,2) = ugrid%xce(2,:)
        buf(:,3) = ugrid%xce(3,:)
        buf(:,4) = V(1,:)
        buf(:,5) = V(2,:)
        buf(:,6) = V(3,:)
        buf(:,7) = V(4,:)
        buf(:,8) = V(5,:)

        open(newunit=iu, file=trim(filename), status='replace', &
             access='stream', form='unformatted', action='write', iostat=ios)
        if (ios /= 0) then
            print *, 'write_tecplot_bin3d: cannot open ', trim(filename)
            return
        end if

        ! ---- Header section ----
        write(iu) '#!TDV112'
        write(iu) 1_4                     ! byte-order magic
        write(iu) 0_4                     ! file type 0 = FULL
        call tecbin_wstr(iu, 'CASTLE 3D solution')
        write(iu) int(nvar3d, 4)
        call tecbin_wstr(iu, 'X')
        call tecbin_wstr(iu, 'Y')
        call tecbin_wstr(iu, 'Z')
        call tecbin_wstr(iu, 'Density')
        call tecbin_wstr(iu, 'U')
        call tecbin_wstr(iu, 'V')
        call tecbin_wstr(iu, 'W')
        call tecbin_wstr(iu, 'P')

        write(iu) 299.0_4                 ! zone marker
        call tecbin_wstr(iu, 'Full3D')
        write(iu) -1_4                    ! parent zone: none
        write(iu) -1_4                    ! StrandID: static (single zone)
        write(iu) time                    ! solution time (float64)
        write(iu) -1_4                    ! not used (zone color)
        write(iu) 0_4                     ! zone type 0 = ORDERED
        write(iu) 0_4                     ! var location: all nodal
        write(iu) 0_4                     ! raw local face neighbors: none
        write(iu) 0_4                     ! misc user-defined neighbors: 0
        write(iu) int(Nx, 4)               ! IMax
        write(iu) int(Ny, 4)               ! JMax
        write(iu) int(Nz, 4)               ! KMax
        write(iu) 0_4                     ! no auxiliary data

        write(iu) 357.0_4                 ! end of header

        ! ---- Data section (block packed) ----
        write(iu) 299.0_4                 ! zone marker
        do v_idx = 1, nvar3d
            write(iu) 2_4                 ! data format 2 = double
        end do
        write(iu) 0_4                     ! no passive variables
        write(iu) 0_4                     ! no variable sharing
        write(iu) -1_4                    ! no connectivity sharing
        do v_idx = 1, nvar3d
            write(iu) minval(buf(:,v_idx))
            write(iu) maxval(buf(:,v_idx))
        end do
        do v_idx = 1, nvar3d
            write(iu) buf(:,v_idx)
        end do

        close(iu)
        deallocate(buf)
        print *, 'write_tecplot_bin3d: wrote ', trim(filename)
    end subroutine write_tecplot_bin3d

    !------------------------------------------------------------------
    ! One symmetry-plane slice (a single k-layer, default k=1 -- the
    ! z=0 domain boundary that extrude_3d always assigns ftype=1
    ! slip/symmetry, so it's a genuine symmetry plane for any case run
    ! through main3d.f90) as a 2D ORDERED zone, IMax=Nx, JMax=Ny.
    ! Variables: X,Y,Density,U,V,W,P -- W is kept (not dropped) even
    ! though it should be ~0 on a true symmetry plane by construction,
    ! since seeing it stay small is itself a useful sanity check.
    ! Cells at a fixed k occupy the contiguous global_index range
    ! [(k-1)*Nx*Ny+1, k*Nx*Ny] in exactly IJ order (unwrapgrid3d), so
    ! this is a plain contiguous slice, not a general extraction.
    !------------------------------------------------------------------
    subroutine write_tecplot_slice3d(ugrid, V, Nx, Ny, Nz, time, filename, kslice_in)
        implicit none
        type(grid_t), intent(in) :: ugrid
        integer, intent(in) :: Nx, Ny, Nz
        real(8), intent(in) :: V(ne3d, ugrid%nel), time
        character(len=*), intent(in) :: filename
        integer, intent(in), optional :: kslice_in

        integer, parameter :: nvar2d = 7
        integer :: iu, v_idx, ios, npts, kslice, lo, hi
        real(8), allocatable :: buf(:,:)

        kslice = 1
        if (present(kslice_in)) kslice = kslice_in
        if (kslice < 1 .or. kslice > Nz) then
            print *, 'write_tecplot_slice3d: kslice out of range, using k=1'
            kslice = 1
        end if

        npts = Nx * Ny
        lo = (kslice-1)*npts + 1
        hi = kslice*npts

        allocate(buf(npts, nvar2d))
        buf(:,1) = ugrid%xce(1, lo:hi)
        buf(:,2) = ugrid%xce(2, lo:hi)
        buf(:,3) = V(1, lo:hi)
        buf(:,4) = V(2, lo:hi)
        buf(:,5) = V(3, lo:hi)
        buf(:,6) = V(4, lo:hi)
        buf(:,7) = V(5, lo:hi)

        open(newunit=iu, file=trim(filename), status='replace', &
             access='stream', form='unformatted', action='write', iostat=ios)
        if (ios /= 0) then
            print *, 'write_tecplot_slice3d: cannot open ', trim(filename)
            return
        end if

        write(iu) '#!TDV112'
        write(iu) 1_4
        write(iu) 0_4
        call tecbin_wstr(iu, 'CASTLE 3D symmetry-plane slice')
        write(iu) int(nvar2d, 4)
        call tecbin_wstr(iu, 'X')
        call tecbin_wstr(iu, 'Y')
        call tecbin_wstr(iu, 'Density')
        call tecbin_wstr(iu, 'U')
        call tecbin_wstr(iu, 'V')
        call tecbin_wstr(iu, 'W')
        call tecbin_wstr(iu, 'P')

        write(iu) 299.0_4
        call tecbin_wstr(iu, 'SymPlane')
        write(iu) -1_4
        write(iu) -1_4
        write(iu) time
        write(iu) -1_4
        write(iu) 0_4
        write(iu) 0_4
        write(iu) 0_4
        write(iu) 0_4
        write(iu) int(Nx, 4)
        write(iu) int(Ny, 4)
        write(iu) 1_4
        write(iu) 0_4

        write(iu) 357.0_4

        write(iu) 299.0_4
        do v_idx = 1, nvar2d
            write(iu) 2_4
        end do
        write(iu) 0_4
        write(iu) 0_4
        write(iu) -1_4
        do v_idx = 1, nvar2d
            write(iu) minval(buf(:,v_idx))
            write(iu) maxval(buf(:,v_idx))
        end do
        do v_idx = 1, nvar2d
            write(iu) buf(:,v_idx)
        end do

        close(iu)
        deallocate(buf)
        print *, 'write_tecplot_slice3d: wrote ', trim(filename), ' (k=', kslice, ')'
    end subroutine write_tecplot_slice3d

end module postpar_3d
