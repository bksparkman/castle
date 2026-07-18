!======================================================================
! Standalone validation for halo_exchange_3d (Phase 5 Session 1 step 5):
! no physics, just geometry + a known linear field. Usage:
!   mpiexec -n <P> check_halo_exchange.exe <nprocs_i> <nprocs_j> <nprocs_k> <Nx> <Ny> <Nz>
! (P must equal nprocs_i*nprocs_j*nprocs_k.) Each rank initializes
! f(c) = global_i + 1000*global_j + 1e6*global_k at its OWNED cells only
! (a value that encodes a cell's full global position and so must match
! exactly, not just "be close"), leaves ghost cells at a sentinel, calls
! halo_exchange_3d once, then checks every ghost cell's post-exchange
! value against the same formula evaluated at THAT cell's own global
! position -- i.e. against what the owning neighbor rank actually holds,
! not a locally recomputed guess. Encodes distinct per-direction digits
! so a mismatch also reveals which direction's data leaked into another
! (an axis-transposition bug), not just that something mismatched.
!======================================================================
program check_halo_exchange
    use mpi
    use mpi_domain
    use grid_io
    use halo_exchange
    implicit none

    type(mpi_domain_t) :: dom
    type(GridType)      :: grid2d
    type(Grid3DType)    :: grid3d
    type(grid_t)        :: ugrid
    integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)
    integer, allocatable :: ftype_i3(:,:,:), ftype_j3(:,:,:), ftype_k3(:,:,:)
    integer, allocatable :: zn_i3(:,:,:), zn_j3(:,:,:), zn_k3(:,:,:)

    integer :: nprocs_i, nprocs_j, nprocs_k, Nx, Ny, Nz
    integer :: i0_i, i1_i, iw0_i, iw1_i
    integer :: i0_j, i1_j, iw0_j, iw1_j
    integer :: i0_k, i1_k, iw0_k, iw1_k
    integer :: i0loc_i, i1loc_i, i0loc_j, i1loc_j, i0loc_k, i1loc_k
    character(len=32) :: arg
    integer :: ierr, c, r, gi, gj, gk, nfail_local, nfail_total
    real(8) :: expected
    real(8), allocatable :: field(:,:)
    real(8), parameter :: SENTINEL = -1.0d30

    call MPI_Init(ierr)

    call get_command_argument(1, arg); read(arg,*) nprocs_i
    call get_command_argument(2, arg); read(arg,*) nprocs_j
    call get_command_argument(3, arg); read(arg,*) nprocs_k
    call get_command_argument(4, arg); read(arg,*) Nx
    call get_command_argument(5, arg); read(arg,*) Ny
    call get_command_argument(6, arg); read(arg,*) Nz

    call mpi_domain_setup(dom, nprocs_i, nprocs_j, nprocs_k)

    call decompose_1d(Nx, dom%dims(1), dom%coords(1), nhalo, i0_i, i1_i, iw0_i, iw1_i)
    call decompose_1d(Ny, dom%dims(2), dom%coords(2), nhalo, i0_j, i1_j, iw0_j, iw1_j)
    call decompose_1d(Nz, dom%dims(3), dom%coords(3), nhalo, i0_k, i1_k, iw0_k, iw1_k)
    i0loc_i = i0_i - iw0_i + 1;  i1loc_i = i1_i - iw0_i + 1
    i0loc_j = i0_j - iw0_j + 1;  i1loc_j = i1_j - iw0_j + 1
    i0loc_k = i0_k - iw0_k + 1;  i1loc_k = i1_k - iw0_k + 1

    call square_grid(grid2d, iw1_i-iw0_i+1, iw1_j-iw0_j+1, 1.0d0, 1.0d0, &
                     ftype_i, ftype_j, zn_i, zn_j, &
                     ioff=iw0_i-1, joff=iw0_j-1, Nx_global=Nx, Ny_global=Ny)
    call extrude_3d(grid2d, iw1_k-iw0_k+1, 1.0d0, ftype_i, ftype_j, zn_i, zn_j, &
                     grid3d, ftype_i3, ftype_j3, ftype_k3, zn_i3, zn_j3, zn_k3, &
                     koff=iw0_k-1, Nz_global=Nz)
    call unwrapgrid3d(grid3d, ugrid, fname='check_halo_cells_r'//itoa(dom%rank)//'.dat')
    call compute_owned_mask(ugrid, i0loc_i, i1loc_i, i0loc_j, i1loc_j, i0loc_k, i1loc_k)

    allocate(field(1, ugrid%nel))
    do c = 1, ugrid%nel
        if (ugrid%owned(c)) then
            gi = ugrid%ic(c) + iw0_i - 1
            gj = ugrid%jc(c) + iw0_j - 1
            gk = ugrid%kc(c) + iw0_k - 1
            field(1,c) = real(gi,8) + 1.0d3*real(gj,8) + 1.0d6*real(gk,8)
        else
            field(1,c) = SENTINEL
        end if
    end do

    call halo_exchange_3d(ugrid, dom, 1, field)

    nfail_local = 0
    do c = 1, ugrid%nel
        if (ugrid%owned(c)) cycle
        gi = ugrid%ic(c) + iw0_i - 1
        gj = ugrid%jc(c) + iw0_j - 1
        gk = ugrid%kc(c) + iw0_k - 1
        expected = real(gi,8) + 1.0d3*real(gj,8) + 1.0d6*real(gk,8)
        if (abs(field(1,c) - expected) > 1.0d-9) then
            nfail_local = nfail_local + 1
            print '(A,I3,A,I6,A,3I4,A,F14.2,A,F14.2)', &
                'rank ', dom%rank, ' MISMATCH cell ', c, ' global(i,j,k)=', gi, gj, gk, &
                ' got=', field(1,c), ' expected=', expected
        end if
    end do

    call MPI_Allreduce(nfail_local, nfail_total, 1, MPI_INTEGER, MPI_SUM, dom%comm_cart, ierr)

    do r = 0, dom%nprocs - 1
        call MPI_Barrier(dom%comm_cart, ierr)
        if (dom%rank == r) then
            print '(A,I3,A,I6,A,I6,A,I6)', 'rank ', dom%rank, ' nel=', ugrid%nel, &
                ' owned=', count(ugrid%owned), ' ghost_mismatches=', nfail_local
        end if
    end do
    call MPI_Barrier(dom%comm_cart, ierr)

    if (dom%rank == 0) then
        if (nfail_total == 0) then
            print *, 'PASS: all ghost cells match their owning rank exactly'
        else
            print *, 'FAIL:', nfail_total, ' ghost cell mismatches across all ranks'
        end if
    end if

    call mpi_domain_teardown(dom)
    call MPI_Finalize(ierr)

contains

    function itoa(n) result(s)
        integer, intent(in) :: n
        character(len=12) :: s
        write(s, '(I0)') n
    end function itoa

end program check_halo_exchange
