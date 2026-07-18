# Build script for the FVM project.
# Compiles modules in dependency order, then links main.f90 (2D solver)
# and main3d.f90 (3D solver, Phase 3) as two executables sharing the
# common object files.

$ErrorActionPreference = "Stop"

$FC = "gfortran"
$FFLAGS = @("-O2", "-ffree-line-length-none")
$Build = "build"

# MS-MPI SDK for mingw-w64/gfortran (Phase 5 Session 1), installed via
# `pacman -S mingw-w64-x86_64-msmpi`. Only the 3D driver (main3d.f90) and
# mpi_domain.f90 actually `use mpi`; the 2D driver stays MPI-free.
$MPI_INC = "C:/msys64/mingw64/include"
$MPI_LIB = "C:/msys64/mingw64/lib"

# Order matters: each file only after the modules it "use"s.
#   physics/mesh_types -> (no deps)
#   geometry           -> (no deps)
#   grid_io            -> geometry (quad_cell_volume), physics/mesh_types
#   input_params       -> grid_io (Rgas)
#   initial_cond       -> grid_io
#   physics/gradient   -> physics/mesh_types (module grad_lsq)
#   physics/viscflux   -> physics/mesh_types, physics/gradient (module flux_viscous)
#   physics/muscl      -> physics/mesh_types, physics/gradient (module recon_muscl)
#   physics/Flux2D     -> physics/mesh_types, physics/gradient, physics/muscl (module flux_inviscid)
#   physics/flux3d     -> physics/mesh_types, physics/Flux2D (module flux_inviscid_3d)
#   physics/timestep   -> physics/mesh_types, physics/Flux2D, physics/viscflux, physics/flux3d (module timestep)
#   timestep_lines     -> grid_io, physics/Flux2D (module timestep_lines; dplr_lines line relaxation)
#   postpar            -> grid_io, physics/Flux2D
#
# src/physics/ is the shared physics layer (Phase 4): topology-agnostic,
# no dependency on grid_io.f90's structured grid GENERATORS. It moves to
# PINUS verbatim.
$CommonSources = @(
    "physics/mesh_types.f90",
    "geometry.f90",
    "grid_io.f90",
    "input_params.f90",
    "initial_cond.f90",
    "physics/gradient.f90",
    "physics/viscflux.f90",
    "physics/muscl.f90",
    "physics/Flux2D.f90",
    "physics/flux3d.f90",
    "physics/timestep.f90",
    "timestep_lines.f90",
    "postpar.f90"
)

# 3D-only sources (Phase 3), each after the common modules it uses:
#   physics/grad_lsq3d -> physics/mesh_types (module grad_lsq3d, 3D WLSQ gradient)
#   physics/muscl3d    -> physics/flux3d, physics/muscl, physics/grad_lsq3d (module recon_muscl3d)
#   physics/viscflux3d -> physics/flux3d, physics/viscflux (module flux_viscous_3d)
#   initial_cond3d     -> physics/flux3d (module initial_cond_3d)
#   postpar3d          -> physics/flux3d, postpar (module postpar_3d)
#   mpi_domain         -> `use mpi`, physics/mesh_types (module mpi_domain,
#                          Phase 5 Session 1 Cartesian communicator + 1D
#                          block decomposition + owned-mask helper)
#   halo_exchange      -> `use mpi`, mpi_domain, physics/mesh_types
#                          (module halo_exchange, Phase 5 Session 1 step 5)
#   checkpoint_io      -> `use mpi`, `use cgns`, mpi_domain, physics/mesh_types
#                          (module checkpoint_io, gather-to-rank-0 CGNS
#                          restart/checkpoint I/O)
$Sources3D = @(
    "physics/grad_lsq3d.f90",
    "physics/muscl3d.f90",
    "physics/viscflux3d.f90",
    "initial_cond3d.f90",
    "postpar3d.f90",
    "mpi_domain.f90",
    "halo_exchange.f90",
    "checkpoint_io.f90"
)

New-Item -ItemType Directory -Force -Path $Build | Out-Null

function Compile-One($f, [switch]$MPI) {
    Write-Host "  $f"
    $leaf = Split-Path $f -Leaf
    $obj = Join-Path $Build ($leaf -replace '\.f90$', '.o')
    if ($MPI) {
        & $FC @FFLAGS -I $MPI_INC -J $Build -I $Build -c $f -o $obj
    } else {
        & $FC @FFLAGS -J $Build -I $Build -c $f -o $obj
    }
    if ($LASTEXITCODE -ne 0) {
        Write-Host "Compilation failed on $f" -ForegroundColor Red
        exit 1
    }
    return $obj
}

Write-Host "Compiling common modules..."
$CommonObjects = @()
foreach ($f in $CommonSources) {
    $CommonObjects += Compile-One $f
}

Write-Host "Compiling 2D driver..."
$MainObj = Compile-One "main.f90"

Write-Host "Linking fvm_solver.exe..."
& $FC @FFLAGS -J $Build -I $Build @CommonObjects $MainObj -o "fvm_solver.exe"
if ($LASTEXITCODE -ne 0) {
    Write-Host "Linking failed (fvm_solver.exe)" -ForegroundColor Red
    exit 1
}
Write-Host "Build succeeded -> fvm_solver.exe" -ForegroundColor Green

Write-Host "Compiling 3D modules..."
$Objects3D = @()
foreach ($f in $Sources3D) {
    if ($f -eq "mpi_domain.f90" -or $f -eq "halo_exchange.f90" -or $f -eq "checkpoint_io.f90") {
        $Objects3D += Compile-One $f -MPI
    } else {
        $Objects3D += Compile-One $f
    }
}

Write-Host "Compiling 3D driver..."
$Main3DObj = Compile-One "main3d.f90" -MPI

Write-Host "Linking fvm_solver3d.exe..."
& $FC @FFLAGS -J $Build -I $Build @CommonObjects @Objects3D $Main3DObj -o "fvm_solver3d.exe" -L $MPI_LIB -lmsmpi -lcgns
if ($LASTEXITCODE -ne 0) {
    Write-Host "Linking failed (fvm_solver3d.exe)" -ForegroundColor Red
    exit 1
}
Write-Host "Build succeeded -> fvm_solver3d.exe" -ForegroundColor Green
