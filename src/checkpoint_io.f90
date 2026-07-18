module checkpoint_io
    ! CGNS checkpoint/restart I/O (gather-to-rank-0 design), SPINS-only.
    !
    ! Every rank's genuine parallel HDF5 is not available on this
    ! toolchain (MSYS2's mingw-w64-x86_64-hdf5 is a serial build; CGNS's
    ! parallel extension, cgp_*, needs both HDF5 and CGNS rebuilt from
    ! source against MPI). Instead: at write time, every rank sends its
    ! OWNED cells' data (tagged by GLOBAL i,j,k) to rank 0, which alone
    ! writes ONE CGNS file addressed by global position -- a structured
    ! IJK zone, real node coordinates, conserved-variable FlowSolution.
    ! At read time, every rank independently opens that file and reads
    ! the WHOLE global field (simple, symmetric with the writer, no
    ! partial/hyperslab I/O needed), then slices out its own owned+ghost
    ! window using ITS OWN decomposition -- which can use a different
    ! nprocs_i/j/k than the run that wrote the file, since the file is
    ! addressed by global position, not by rank.
    !
    ! Conserved (not primitive) variables are persisted for exact
    ! restart fidelity, using CGNS SIDS-standard field names (Density,
    ! MomentumX/Y/Z, EnergyStagnationDensity) so other CGNS-aware tools
    ! (Tecplot, ParaView) recognize them as flow quantities directly.
    use mpi
    use mpi_domain, only: mpi_domain_t
    use mesh_types, only: grid_t
    use cgns
    implicit none

    private
    public :: write_checkpoint_cgns, read_checkpoint_cgns

contains

    !------------------------------------------------------------------
    ! Gather a tagged local array to a dense global array on rank 0
    ! only (unallocated on every other rank). local_tags(m) is the
    ! 1-based GLOBAL flat index that local_vals(m) belongs at; n_global
    ! is the total element count of the assembled array. Used for both
    ! node coordinate components and cell conserved-variable components
    ! -- the packing differs, this reduction step doesn't.
    !------------------------------------------------------------------
    subroutine gather_real_to_global(comm, rank, nprocs, local_tags, local_vals, n_global, global_vals)
        integer, intent(in)  :: comm, rank, nprocs
        integer, intent(in)  :: local_tags(:)
        real(8), intent(in)  :: local_vals(:)
        integer, intent(in)  :: n_global
        real(8), allocatable, intent(out) :: global_vals(:)

        integer :: n_local, ierr, r, total, m
        integer, allocatable :: counts(:), displs(:)
        integer, allocatable :: all_tags(:)
        real(8), allocatable :: all_vals(:)

        n_local = size(local_tags)
        allocate(counts(nprocs), displs(nprocs))
        call MPI_Gather(n_local, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, 0, comm, ierr)

        if (rank == 0) then
            displs(1) = 0
            do r = 2, nprocs
                displs(r) = displs(r-1) + counts(r-1)
            end do
            total = sum(counts)
        else
            total = 0
        end if
        allocate(all_tags(max(total,1)), all_vals(max(total,1)))

        call MPI_Gatherv(local_tags, n_local, MPI_INTEGER, all_tags, counts, displs, &
                          MPI_INTEGER, 0, comm, ierr)
        call MPI_Gatherv(local_vals, n_local, MPI_DOUBLE_PRECISION, all_vals, counts, displs, &
                          MPI_DOUBLE_PRECISION, 0, comm, ierr)

        if (rank == 0) then
            allocate(global_vals(n_global))
            do m = 1, total
                global_vals(all_tags(m)) = all_vals(m)
            end do
        end if
        deallocate(counts, displs, all_tags, all_vals)
    end subroutine gather_real_to_global

    !------------------------------------------------------------------
    ! Write one global checkpoint. Called by every rank (all ranks
    ! participate in the MPI_Gather[v] calls); only rank 0 actually
    ! touches the CGNS file.
    !
    ! grid3d_x/y/z: this rank's LOCAL (window-relative) node arrays,
    ! sized (Nxl+1,Nyl+1,Nzl+1) -- i.e. grid3d%x/y/z straight from
    ! extrude_3d, still in scope in main3d.f90 at checkpoint time.
    ! iw0_i/j/k: this rank's window start (GLOBAL node/cell index of
    ! local index 1), needed to map local node indices to global ones.
    ! i0loc_i/i1loc_i (etc.): this rank's OWNED cell range in LOCAL
    ! index terms (same i0loc_i.. as main3d.f90 already computes for
    ! the owned mask).
    !------------------------------------------------------------------
    subroutine write_checkpoint_cgns(fname, dom, ne, Nxg, Nyg, Nzg, &
                                      iw0_i, iw0_j, iw0_k, &
                                      i0loc_i, i1loc_i, i0loc_j, i1loc_j, i0loc_k, i1loc_k, &
                                      grid3d_x, grid3d_y, grid3d_z, ugrid, BigU, time, iter)
        character(len=*), intent(in)   :: fname
        type(mpi_domain_t), intent(in) :: dom
        integer, intent(in) :: ne, Nxg, Nyg, Nzg
        integer, intent(in) :: iw0_i, iw0_j, iw0_k
        integer, intent(in) :: i0loc_i, i1loc_i, i0loc_j, i1loc_j, i0loc_k, i1loc_k
        real(8), intent(in) :: grid3d_x(:,:,:), grid3d_y(:,:,:), grid3d_z(:,:,:)
        type(grid_t), intent(in) :: ugrid
        real(8), intent(in) :: BigU(:,:)
        real(8), intent(in) :: time
        integer, intent(in) :: iter

        integer :: nnode_local, ncell_local, c, li, lj, lk, gi, gj, gk, m, eq
        integer, allocatable :: node_tag(:), cell_tag(:), owned_idx(:)
        real(8), allocatable :: node_x(:), node_y(:), node_z(:), cell_val(:)
        real(8), allocatable :: gx(:), gy(:), gz(:), gvar(:)
        integer :: fn, base, zone, csn, ierr
        integer(cgsize_t) :: isize(3,3)
        integer(cgsize_t) :: an_id
        character(len=32) :: varnames(5)
        real(8), allocatable :: xbuf(:,:,:), ybuf(:,:,:), zbuf(:,:,:), fbuf(:,:,:)
        real(8), allocatable :: timebuf(:,:,:), iterbuf(:,:,:)

        varnames = ['Density                 ', 'MomentumX               ', &
                    'MomentumY               ', 'MomentumZ               ', &
                    'EnergyStagnationDensity ']

        ! --- pack local node data: owned-cell-range+1 nodes in each
        ! direction, tagged by GLOBAL node flat index (1-based, IJK
        ! order over the (Nxg+1,Nyg+1,Nzg+1) node grid). Overlapping
        ! writes at shared rank boundaries are idempotent: adjacent
        ! ranks' windows were built from the same global dx/dy/dz basis
        ! (grid_io.f90), so they carry bit-identical values there.
        nnode_local = (i1loc_i-i0loc_i+2) * (i1loc_j-i0loc_j+2) * (i1loc_k-i0loc_k+2)
        allocate(node_tag(nnode_local), node_x(nnode_local), node_y(nnode_local), node_z(nnode_local))
        m = 0
        do lk = i0loc_k, i1loc_k+1
            gk = iw0_k - 1 + lk
            do lj = i0loc_j, i1loc_j+1
                gj = iw0_j - 1 + lj
                do li = i0loc_i, i1loc_i+1
                    gi = iw0_i - 1 + li
                    m = m + 1
                    node_tag(m) = gi + (gj-1)*(Nxg+1) + (gk-1)*(Nxg+1)*(Nyg+1)
                    node_x(m) = grid3d_x(li,lj,lk)
                    node_y(m) = grid3d_y(li,lj,lk)
                    node_z(m) = grid3d_z(li,lj,lk)
                end do
            end do
        end do

        ! --- pack local cell data: OWNED cells only (no overlap, cells
        ! partition exactly), tagged by GLOBAL cell flat index ---
        ncell_local = count(ugrid%owned)
        allocate(cell_tag(ncell_local), cell_val(ncell_local), owned_idx(ncell_local))
        m = 0
        do c = 1, ugrid%nel
            if (.not. ugrid%owned(c)) cycle
            m = m + 1
            owned_idx(m) = c
            gi = ugrid%ic(c) + iw0_i - 1
            gj = ugrid%jc(c) + iw0_j - 1
            gk = ugrid%kc(c) + iw0_k - 1
            cell_tag(m) = gi + (gj-1)*Nxg + (gk-1)*Nxg*Nyg
        end do

        ! --- gather nodes (3 components) ---
        call gather_real_to_global(dom%comm_cart, dom%rank, dom%nprocs, node_tag, node_x, &
                                    (Nxg+1)*(Nyg+1)*(Nzg+1), gx)
        call gather_real_to_global(dom%comm_cart, dom%rank, dom%nprocs, node_tag, node_y, &
                                    (Nxg+1)*(Nyg+1)*(Nzg+1), gy)
        call gather_real_to_global(dom%comm_cart, dom%rank, dom%nprocs, node_tag, node_z, &
                                    (Nxg+1)*(Nyg+1)*(Nzg+1), gz)

        ! --- rank 0: open file, write zone + coordinates once ---
        if (dom%rank == 0) then
            call cg_open_f(trim(fname), CG_MODE_WRITE, fn, ierr)
            if (ierr /= CG_OK) then
                print *, 'ERROR: checkpoint_io cg_open_f (write) failed for ', trim(fname)
                call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
            end if
            call cg_base_write_f(fn, 'Base', 3, 3, base, ierr)
            isize(1,1) = Nxg+1;  isize(2,1) = Nyg+1;  isize(3,1) = Nzg+1
            isize(1,2) = Nxg;    isize(2,2) = Nyg;    isize(3,2) = Nzg
            isize(1,3) = 0;      isize(2,3) = 0;      isize(3,3) = 0
            call cg_zone_write_f(fn, base, 'Zone1', isize, Structured, zone, ierr)

            allocate(xbuf(Nxg+1,Nyg+1,Nzg+1), ybuf(Nxg+1,Nyg+1,Nzg+1), zbuf(Nxg+1,Nyg+1,Nzg+1))
            xbuf = reshape(gx, [Nxg+1,Nyg+1,Nzg+1])
            ybuf = reshape(gy, [Nxg+1,Nyg+1,Nzg+1])
            zbuf = reshape(gz, [Nxg+1,Nyg+1,Nzg+1])
            call cg_coord_write_f(fn, base, zone, RealDouble, 'CoordinateX', xbuf, an_id, ierr)
            call cg_coord_write_f(fn, base, zone, RealDouble, 'CoordinateY', ybuf, an_id, ierr)
            call cg_coord_write_f(fn, base, zone, RealDouble, 'CoordinateZ', zbuf, an_id, ierr)
            deallocate(xbuf, ybuf, zbuf)

            call cg_sol_write_f(fn, base, zone, 'FlowSolution', CellCenter, csn, ierr)
        end if

        ! --- gather + write each conserved-variable component ---
        allocate(gvar(0))  ! placate non-root ranks' unused-before-set warnings
        do eq = 1, ne
            do m = 1, ncell_local
                cell_val(m) = BigU(eq, owned_idx(m))
            end do
            call gather_real_to_global(dom%comm_cart, dom%rank, dom%nprocs, cell_tag, cell_val, &
                                        Nxg*Nyg*Nzg, gvar)
            if (dom%rank == 0) then
                allocate(fbuf(Nxg,Nyg,Nzg))
                fbuf = reshape(gvar, [Nxg,Nyg,Nzg])
                call cg_field_write_f(fn, base, zone, csn, RealDouble, trim(varnames(eq)), fbuf, an_id, ierr)
                deallocate(fbuf)
                deallocate(gvar)
            end if
        end do

        ! --- time/iteration metadata: broadcast-scalar extra fields in
        ! the same FlowSolution node (cg_goto_f/Descriptor_t is not
        ! usable on this toolchain -- see module header) ---
        if (dom%rank == 0) then
            allocate(timebuf(Nxg,Nyg,Nzg), iterbuf(Nxg,Nyg,Nzg))
            timebuf = time
            iterbuf = real(iter, 8)
            call cg_field_write_f(fn, base, zone, csn, RealDouble, 'SimTime', timebuf, an_id, ierr)
            call cg_field_write_f(fn, base, zone, csn, RealDouble, 'SimIter', iterbuf, an_id, ierr)
            deallocate(timebuf, iterbuf)
            call cg_close_f(fn, ierr)
            print *, 'checkpoint_io: wrote ', trim(fname), '  t=', time, ' iter=', iter
        end if

        deallocate(node_tag, node_x, node_y, node_z, cell_tag, cell_val, owned_idx)
    end subroutine write_checkpoint_cgns

    !------------------------------------------------------------------
    ! Read a global checkpoint. Every rank calls this independently and
    ! reads the WHOLE global field (no MPI needed here at all -- see
    ! module header) then slices out its own owned+ghost window.
    ! BigU is sized (ne,ugrid%nel) and gets every LOCAL cell's value
    ! (owned AND ghost) filled from the global data at that cell's
    ! global position, so ghost cells start correctly populated even
    ! before the first halo_exchange_3d call.
    !------------------------------------------------------------------
    subroutine read_checkpoint_cgns(fname, ne, Nxg, Nyg, Nzg, iw0_i, iw0_j, iw0_k, &
                                     ugrid, BigU, time, iter)
        character(len=*), intent(in) :: fname
        integer, intent(in) :: ne, Nxg, Nyg, Nzg, iw0_i, iw0_j, iw0_k
        type(grid_t), intent(in) :: ugrid
        real(8), intent(out) :: BigU(:,:)
        real(8), intent(out) :: time
        integer, intent(out) :: iter

        integer :: fn, base_idx, ierr, c, eq, gi, gj, gk
        integer(cgsize_t) :: rmin(3), rmax(3)
        real(8), allocatable :: fbuf(:,:,:)
        real(8) :: timeval
        character(len=32) :: varnames(5)

        varnames = ['Density                 ', 'MomentumX               ', &
                    'MomentumY               ', 'MomentumZ               ', &
                    'EnergyStagnationDensity ']

        call cg_open_f(trim(fname), CG_MODE_READ, fn, ierr)
        if (ierr /= CG_OK) then
            print *, 'ERROR: checkpoint_io cg_open_f (read) failed for ', trim(fname)
            call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
        end if
        base_idx = 1
        rmin = 1
        rmax(1) = Nxg;  rmax(2) = Nyg;  rmax(3) = Nzg

        allocate(fbuf(Nxg,Nyg,Nzg))
        do eq = 1, ne
            call cg_field_read_f(fn, base_idx, 1, 1, trim(varnames(eq)), RealDouble, rmin, rmax, fbuf, ierr)
            if (ierr /= CG_OK) then
                print *, 'ERROR: checkpoint_io cg_field_read_f failed for ', trim(varnames(eq))
                call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
            end if
            do c = 1, ugrid%nel
                gi = ugrid%ic(c) + iw0_i - 1
                gj = ugrid%jc(c) + iw0_j - 1
                gk = ugrid%kc(c) + iw0_k - 1
                BigU(eq, c) = fbuf(gi, gj, gk)
            end do
        end do

        call cg_field_read_f(fn, base_idx, 1, 1, 'SimTime', RealDouble, rmin, rmax, fbuf, ierr)
        timeval = fbuf(1,1,1)
        time = timeval
        call cg_field_read_f(fn, base_idx, 1, 1, 'SimIter', RealDouble, rmin, rmax, fbuf, ierr)
        iter = nint(fbuf(1,1,1))
        deallocate(fbuf)

        call cg_close_f(fn, ierr)
    end subroutine read_checkpoint_cgns

end module checkpoint_io
