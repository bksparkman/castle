!======================================================================
! Standalone validation for mpi_domain's Cartesian communicator (Phase 5
! Session 1 step 2) -- no grid, no solver, just the process topology.
! Usage:  mpiexec -n <P> check_mpi_domain.exe <nprocs_i> <nprocs_j> <nprocs_k>
! (P must equal nprocs_i*nprocs_j*nprocs_k or mpi_domain_setup aborts.)
! Each rank prints its own (i,j,k) coordinate and its 6 face-neighbor
! ranks (MPI_PROC_NULL == -1 at a domain boundary) so runs at several
! (nprocs_i,nprocs_j,nprocs_k) shapes can be eyeballed against what a
! Cartesian grid of that shape should look like.
!======================================================================
program check_mpi_domain
    use mpi
    use mpi_domain
    implicit none

    type(mpi_domain_t) :: dom
    integer :: ierr, r
    integer :: nprocs_i, nprocs_j, nprocs_k
    character(len=32) :: arg

    call MPI_Init(ierr)

    call get_command_argument(1, arg); read(arg, *) nprocs_i
    call get_command_argument(2, arg); read(arg, *) nprocs_j
    call get_command_argument(3, arg); read(arg, *) nprocs_k

    call mpi_domain_setup(dom, nprocs_i, nprocs_j, nprocs_k)

    ! Serialize the prints rank-by-rank (barrier + rank-ordered turns) so
    ! output from different ranks doesn't interleave mid-line.
    do r = 0, dom%nprocs - 1
        call MPI_Barrier(dom%comm_cart, ierr)
        if (dom%rank == r) then
            print '(A,I3,A,3I3,A,6I4)', &
                'rank ', dom%rank, '  coords(i,j,k)= ', dom%coords, &
                '  nbr(ilo,ihi,jlo,jhi,klo,khi)= ', &
                dom%nbr_ilo, dom%nbr_ihi, dom%nbr_jlo, dom%nbr_jhi, dom%nbr_klo, dom%nbr_khi
        end if
    end do
    call MPI_Barrier(dom%comm_cart, ierr)

    call mpi_domain_teardown(dom)
    call MPI_Finalize(ierr)
end program check_mpi_domain
