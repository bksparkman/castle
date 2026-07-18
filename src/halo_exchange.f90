module halo_exchange
    ! MPI ghost-cell halo exchange (Phase 5 Session 1 step 5), SPINS-only:
    ! refreshes a rank's ghost-cell entries of a (neq,nel) field from the
    ! corresponding owned cells on the neighboring rank(s), using each
    ! cell's stored logical (ic,jc,kc) index -- same "no unstructured
    ! neighbor search" approach dplr_lines already uses for its line
    ! construction (timestep_lines.f90).
    !
    ! Directions are exchanged in i -> j -> k order so a later direction
    ! sees the earlier direction's just-updated ghosts -- needed for
    ! correct edge/corner ghost cells when more than one direction is
    ! split at once (this session's own tests only split one direction
    ! at a time, so the ordering isn't exercised yet, but nothing here
    ! assumes it never will be).
    use mpi
    use mpi_domain, only: mpi_domain_t
    use mesh_types, only: grid_t
    implicit none

contains

    subroutine halo_exchange_3d(ugrid, dom, neq, field)
        type(grid_t), intent(in)        :: ugrid
        type(mpi_domain_t), intent(in)  :: dom
        integer, intent(in)             :: neq
        real(8), intent(inout)          :: field(neq, ugrid%nel)

        integer, allocatable :: cell_at(:,:,:)
        integer :: Nxl, Nyl, Nzl, c

        Nxl = maxval(ugrid%ic);  Nyl = maxval(ugrid%jc);  Nzl = maxval(ugrid%kc)
        allocate(cell_at(Nxl, Nyl, Nzl))
        do c = 1, ugrid%nel
            cell_at(ugrid%ic(c), ugrid%jc(c), ugrid%kc(c)) = c
        end do

        call halo_exchange_1dir(dom%comm_cart, dom%nbr_ilo, dom%nbr_ihi, neq, ugrid%nel, field, &
                                 cell_at, Nxl, Nyl, Nzl, 1, minval(ugrid%ic, mask=ugrid%owned), &
                                 maxval(ugrid%ic, mask=ugrid%owned))
        call halo_exchange_1dir(dom%comm_cart, dom%nbr_jlo, dom%nbr_jhi, neq, ugrid%nel, field, &
                                 cell_at, Nxl, Nyl, Nzl, 2, minval(ugrid%jc, mask=ugrid%owned), &
                                 maxval(ugrid%jc, mask=ugrid%owned))
        call halo_exchange_1dir(dom%comm_cart, dom%nbr_klo, dom%nbr_khi, neq, ugrid%nel, field, &
                                 cell_at, Nxl, Nyl, Nzl, 3, minval(ugrid%kc, mask=ugrid%owned), &
                                 maxval(ugrid%kc, mask=ugrid%owned))

        deallocate(cell_at)
    end subroutine halo_exchange_3d

    !------------------------------------------------------------------
    ! One direction's exchange. i0o/i1o are this rank's OWNED bounds
    ! along `dir` (in local, window-relative index terms); the ghost
    ! depth on each side is derived from the window itself (1..i0o-1 on
    ! the low side, i1o+1..Nxl on the high side) rather than passed in,
    ! so this is correct for whatever ghost depth the caller's grid was
    ! actually built with.
    !------------------------------------------------------------------
    subroutine halo_exchange_1dir(comm, nbr_lo, nbr_hi, neq, nel, field, cell_at, Nxl, Nyl, Nzl, &
                                   dir, i0o, i1o)
        integer, intent(in)    :: comm, nbr_lo, nbr_hi, neq, nel, Nxl, Nyl, Nzl, dir, i0o, i1o
        real(8), intent(inout) :: field(neq, nel)
        integer, intent(in)    :: cell_at(Nxl, Nyl, Nzl)

        integer :: Nlast, nb, ierr, m
        integer :: status(MPI_STATUS_SIZE)
        integer, allocatable :: idx_send(:), idx_recv(:)
        real(8), allocatable :: buf_send(:,:), buf_recv(:,:)

        select case (dir)
        case (1);  Nlast = Nxl
        case (2);  Nlast = Nyl
        case default;  Nlast = Nzl
        end select

        ! --- low side: send my lowest-i0o owned layer (depth = however
        ! many ghost cells sit below i0o), receive into my low ghost
        ! layer (indices 1..i0o-1) ---
        if (nbr_lo /= MPI_PROC_NULL) then
            nb = i0o - 1
            idx_send = layer_indices(cell_at, Nxl, Nyl, Nzl, dir, i0o, i0o + nb - 1)
            idx_recv = layer_indices(cell_at, Nxl, Nyl, Nzl, dir, 1, i0o - 1)
            allocate(buf_send(neq, size(idx_send)), buf_recv(neq, size(idx_recv)))
            do m = 1, size(idx_send)
                buf_send(:,m) = field(:, idx_send(m))
            end do
            call MPI_Sendrecv(buf_send, neq*size(idx_send), MPI_DOUBLE_PRECISION, nbr_lo, dir, &
                               buf_recv, neq*size(idx_recv), MPI_DOUBLE_PRECISION, nbr_lo, dir, &
                               comm, status, ierr)
            do m = 1, size(idx_recv)
                field(:, idx_recv(m)) = buf_recv(:,m)
            end do
            deallocate(idx_send, idx_recv, buf_send, buf_recv)
        end if

        ! --- high side: send my highest-i1o owned layer (depth = however
        ! many ghost cells sit above i1o), receive into my high ghost
        ! layer (indices i1o+1..Nlast) ---
        if (nbr_hi /= MPI_PROC_NULL) then
            nb = Nlast - i1o
            idx_send = layer_indices(cell_at, Nxl, Nyl, Nzl, dir, i1o - nb + 1, i1o)
            idx_recv = layer_indices(cell_at, Nxl, Nyl, Nzl, dir, i1o + 1, Nlast)
            allocate(buf_send(neq, size(idx_send)), buf_recv(neq, size(idx_recv)))
            do m = 1, size(idx_send)
                buf_send(:,m) = field(:, idx_send(m))
            end do
            call MPI_Sendrecv(buf_send, neq*size(idx_send), MPI_DOUBLE_PRECISION, nbr_hi, dir, &
                               buf_recv, neq*size(idx_recv), MPI_DOUBLE_PRECISION, nbr_hi, dir, &
                               comm, status, ierr)
            do m = 1, size(idx_recv)
                field(:, idx_recv(m)) = buf_recv(:,m)
            end do
            deallocate(idx_send, idx_recv, buf_send, buf_recv)
        end if
    end subroutine halo_exchange_1dir

    ! Flat cell indices with logical coordinate `dir` in [Lo,Hi], looping
    ! over the full range of the other two directions -- e.g. dir=1
    ! (i-direction) returns cell_at(Lo:Hi,:,:) flattened, one entry per
    ! (i,j,k) with i in [Lo,Hi] and every (j,k).
    function layer_indices(cell_at, Nxl, Nyl, Nzl, dir, Lo, Hi) result(idx)
        integer, intent(in) :: Nxl, Nyl, Nzl, dir, Lo, Hi
        integer, intent(in) :: cell_at(Nxl, Nyl, Nzl)
        integer, allocatable :: idx(:)

        select case (dir)
        case (1)
            idx = reshape(cell_at(Lo:Hi, :, :), [(Hi-Lo+1)*Nyl*Nzl])
        case (2)
            idx = reshape(cell_at(:, Lo:Hi, :), [Nxl*(Hi-Lo+1)*Nzl])
        case default
            idx = reshape(cell_at(:, :, Lo:Hi), [Nxl*Nyl*(Hi-Lo+1)])
        end select
    end function layer_indices

end module halo_exchange
