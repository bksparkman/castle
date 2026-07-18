module mpi_domain
    ! MPI Cartesian process topology over the logical (i,j,k) index space
    ! (Phase 5 Session 1). Parameterized by (nprocs_i, nprocs_j, nprocs_k)
    ! as three independent run-time values -- nothing here assumes any one
    ! of the three directions is unsplittable, even though near-term
    ! testing (Sod, 1D) only exercises i/k splits.
    !
    ! Scope: this module only builds the process topology (who is my
    ! rank's (i,j,k) coordinate, who are my 6 face-neighbor ranks) --
    ! it does not touch grid decomposition (Session step 3) or halo
    ! exchange (step 5). The caller is responsible for calling MPI_Init
    ! before mpi_domain_setup and MPI_Finalize after mpi_domain_teardown
    ! (kept outside this module so a caller that needs other MPI setup
    ! first, e.g. error handlers, is free to sequence it).
    use mpi
    use mesh_types, only: grid_t
    implicit none

    type :: mpi_domain_t
        integer :: comm_cart              ! Cartesian communicator
        integer :: rank                    ! this rank's number within comm_cart
        integer :: nprocs                  ! total ranks (== nprocs_i*nprocs_j*nprocs_k)
        integer :: dims(3)                  ! (nprocs_i, nprocs_j, nprocs_k)
        integer :: coords(3)                ! this rank's (i,j,k) coordinate, 0-based
        ! Face-neighbor ranks; MPI_PROC_NULL where this rank is on that
        ! domain boundary (no neighbor, e.g. dims(d)==1 or coords at an edge).
        integer :: nbr_ilo, nbr_ihi
        integer :: nbr_jlo, nbr_jhi
        integer :: nbr_klo, nbr_khi
    end type mpi_domain_t

contains

    !------------------------------------------------------------------
    ! Build the Cartesian communicator. MPI_Init must already have been
    ! called by the driver. Aborts (all ranks) if nprocs_i*nprocs_j*nprocs_k
    ! does not match the MPI world size -- a silent mismatch would leave
    ! some ranks outside the topology entirely, which is worse than
    ! failing loudly at startup.
    !------------------------------------------------------------------
    subroutine mpi_domain_setup(dom, nprocs_i, nprocs_j, nprocs_k)
        type(mpi_domain_t), intent(out) :: dom
        integer, intent(in)  :: nprocs_i, nprocs_j, nprocs_k
        integer :: ierr, world_size, world_rank, expected
        logical :: periods(3)

        call MPI_Comm_size(MPI_COMM_WORLD, world_size, ierr)
        call MPI_Comm_rank(MPI_COMM_WORLD, world_rank, ierr)

        expected = nprocs_i * nprocs_j * nprocs_k
        if (expected /= world_size) then
            if (world_rank == 0) then
                print *, 'ERROR: nprocs_i*nprocs_j*nprocs_k =', expected, &
                         ' does not match MPI world size =', world_size
            end if
            call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
        end if

        dom%dims(1) = nprocs_i
        dom%dims(2) = nprocs_j
        dom%dims(3) = nprocs_k
        dom%nprocs  = world_size

        ! No periodic wraparound in rank space and no MPI-chosen reordering:
        ! reorder=.false. keeps a rank's number in comm_cart identical to
        ! its number in MPI_COMM_WORLD, which keeps run logs/debugging
        ! predictable. Revisit if a case needs physically periodic BCs
        ! (e.g. Taylor-Green) to also wrap at rank boundaries.
        periods = .false.
        call MPI_Cart_create(MPI_COMM_WORLD, 3, dom%dims, periods, .false., dom%comm_cart, ierr)
        call MPI_Comm_rank(dom%comm_cart, dom%rank, ierr)
        call MPI_Cart_coords(dom%comm_cart, dom%rank, 3, dom%coords, ierr)

        ! MPI_Cart_shift(comm, direction, disp=+1, source, dest): source is
        ! the neighbor at coords-1 along `direction` (who would send TO this
        ! rank), dest is the neighbor at coords+1 (who this rank would send
        ! TO) -- i.e. (source, dest) = (lo-neighbor, hi-neighbor).
        call MPI_Cart_shift(dom%comm_cart, 0, 1, dom%nbr_ilo, dom%nbr_ihi, ierr)
        call MPI_Cart_shift(dom%comm_cart, 1, 1, dom%nbr_jlo, dom%nbr_jhi, ierr)
        call MPI_Cart_shift(dom%comm_cart, 2, 1, dom%nbr_klo, dom%nbr_khi, ierr)
    end subroutine mpi_domain_setup

    subroutine mpi_domain_teardown(dom)
        type(mpi_domain_t), intent(inout) :: dom
        integer :: ierr
        call MPI_Comm_free(dom%comm_cart, ierr)
    end subroutine mpi_domain_teardown

    !------------------------------------------------------------------
    ! Split one logical direction's global cell range 1..N_global into
    ! `nprocs` contiguous, as-equal-as-possible blocks (the first
    ! mod(N_global,nprocs) ranks get one extra cell), and return this
    ! rank's owned range [i0_owned,i1_owned] plus that range widened by
    ! an nhalo-deep margin on each side that has a neighbor -- [iw0,iw1]
    ! -- clamped to the global domain. No MPI calls: nprocs/coord fully
    ! determine the answer, so this is called once per direction (i,j,k)
    ! with that direction's dom%dims/coords component.
    !------------------------------------------------------------------
    subroutine decompose_1d(N_global, nprocs, coord, nhalo, i0_owned, i1_owned, iw0, iw1)
        integer, intent(in)  :: N_global, nprocs, coord, nhalo
        integer, intent(out) :: i0_owned, i1_owned, iw0, iw1
        integer :: base, rem, nlo_ghost, nhi_ghost

        base = N_global / nprocs
        rem  = mod(N_global, nprocs)

        if (coord < rem) then
            i0_owned = coord * (base+1) + 1
            i1_owned = i0_owned + base
        else
            i0_owned = rem*(base+1) + (coord-rem)*base + 1
            i1_owned = i0_owned + base - 1
        end if

        nlo_ghost = 0;  if (coord > 0)         nlo_ghost = nhalo
        nhi_ghost = 0;  if (coord < nprocs-1)  nhi_ghost = nhalo

        iw0 = max(1,        i0_owned - nlo_ghost)
        iw1 = min(N_global, i1_owned + nhi_ghost)
    end subroutine decompose_1d

    !------------------------------------------------------------------
    ! Allocate and fill ugrid%owned from the three directions' LOCAL
    ! (window-relative) owned-index bounds, i.e. decompose_1d's
    ! i0_owned/i1_owned shifted by that direction's window start
    ! (iw0-1). Shared by main3d.f90 and check_halo_exchange.f90 so the
    ! ownership definition can't drift between the solver and its
    ! standalone validator.
    !------------------------------------------------------------------
    subroutine compute_owned_mask(ugrid, i0loc, i1loc, j0loc, j1loc, k0loc, k1loc)
        type(grid_t), intent(inout) :: ugrid
        integer, intent(in) :: i0loc, i1loc, j0loc, j1loc, k0loc, k1loc
        integer :: c

        allocate(ugrid%owned(ugrid%nel))
        do c = 1, ugrid%nel
            ugrid%owned(c) = (ugrid%ic(c) >= i0loc .and. ugrid%ic(c) <= i1loc) .and. &
                              (ugrid%jc(c) >= j0loc .and. ugrid%jc(c) <= j1loc) .and. &
                              (ugrid%kc(c) >= k0loc .and. ugrid%kc(c) <= k1loc)
        end do
    end subroutine compute_owned_mask

end module mpi_domain
