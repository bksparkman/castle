module mesh_types
    ! Core mesh/state container types and constants shared by every physics
    ! module (flux, viscous flux, reconstruction, gradients, time
    ! integration). Split out of grid_io.f90 (Phase 4) because grid_io.f90
    ! also holds the structured grid GENERATORS (square_grid, ramp_grid,
    ! cylinder_grid, extrude_3d, gridconn, ...), which stay structured-only
    ! and do not carry over to an unstructured build -- but the physics
    ! layer only ever needed the containers below, never the generators.
    !
    ! None of these types encode cell shape, a fixed face count per cell,
    ! or corner ordering: grid_t/face_t/face_conn_t are plain unstructured
    ! containers (per-cell / per-face arrays, CL/CR face connectivity).
    ! grid_t additionally carries each cell's logical (ic,jc,kc) index as
    ! metadata alongside the unstructured arrays -- an unstructured mesh
    ! reader is free to leave those unallocated/unused.
    !
    ! cell_conn_t (structured face-family neighbor lookup: faceL/faceR/
    ! faceB/faceT/faceK1/faceK2) is NOT here -- it has no unstructured
    ! equivalent and stays in grid_io.f90 with its one consumer,
    ! timestep_lines.f90's dplr_lines (DPLR line relaxation).
    implicit none

    ! Number of conserved equations for the 2D path (rho, rho*u, rho*v, E).
    ! The 3D path uses its own ne3d = 5 (flux_inviscid_3d); the full
    ! ne 4->5 unification is deferred (see flux3d.f90's module header).
    integer, parameter, public :: ne = 4

    ! Specific gas constant for air [J/(kg K)] -- single source for the
    ! EOS T = P/(rho*Rgas) (was hardcoded as 287 in several places).
    real(8), parameter, public :: Rgas = 287.0d0

    ! MPI ghost-cell layer depth (Phase 5 Session 1), SPINS-only (PINUS's
    ! future unstructured parallelization will use its own connectivity-
    ! based halo, not a fixed depth). Sized for the LSQ gradient's 1-ring
    ! stencil (grad_lsq3d.f90): a rank-boundary-adjacent owned cell's
    ! gradient needs its ghost neighbors' state (depth 1), and MUSCL
    ! reconstruction at that boundary face needs THAT gradient, which in
    ! turn needs the ghost cell's own 1-ring neighbors (depth 2) to be
    ! correctly computed -- so nhalo=2 gives one full layer of correctly-
    ! computed halo gradients, not just correctly-halo-exchanged state.
    integer, parameter, public :: nhalo = 2

    type :: grid_t
        integer :: nn, nff, nel, nif, nbf
        real(8), allocatable :: xce(:,:)   ! (3,nel): cell centroid; row 3 (z) is 0 for 2D grids
        real(8), allocatable :: vol(:)     ! (nel): cell volumes
        integer, allocatable :: ic(:), jc(:), kc(:) ! (nel): i,j,k indices of cells; kc==1 for 2D
        ! MPI ghost cells (Phase 5 Session 1, SPINS-only): owned(c) is
        ! .true. for cells this rank is responsible for updating, .false.
        ! for ghost cells whose state comes from halo exchange with a
        ! neighbor rank. Unallocated in the single-rank/serial case (every
        ! consumer must be written to treat "not allocated" the same as
        ! "all owned", matching the pre-Phase-5 behavior).
        logical, allocatable :: owned(:)
    end type grid_t

    type :: face_t
        real(8), allocatable :: ss(:)        ! face measure: length in 2D, area in 3D
        real(8), allocatable :: nx(:), ny(:), nz(:) ! face normal components; nz==0 for 2D
        real(8), allocatable :: xcf(:,:)      ! (3,nff): face centroid; row 3 (z) is 0 for 2D
        integer, allocatable :: zn(:)         ! Which zone the boundary is on
        integer, allocatable :: ftype(:)         ! What type of boundary condition should be applied to faces at this zone
        integer, allocatable :: orig_id(:)
        ! Face family: 1 = i-direction, 2 = j-direction, 3 = k-direction
        ! (k only exists in 3D). Lets a direction-explicit reconstruction
        ! loop filter faces by family without depending on the post-sort
        ! block layout or the caller knowing Nx/Ny/Nz.
        integer, allocatable :: idir(:)
    end type face_t

    type :: face_conn_t
        integer, allocatable :: face_index(:), CL(:), CR(:)
    end type face_conn_t

end module mesh_types
