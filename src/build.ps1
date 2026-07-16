# Build script for the FVM project.
# Compiles modules in dependency order, then links main.f90 (2D solver)
# and main3d.f90 (3D solver, Phase 3) as two executables sharing the
# common object files.

$ErrorActionPreference = "Stop"

$FC = "gfortran"
$FFLAGS = @("-O2", "-ffree-line-length-none")
$Build = "build"

# Order matters: each file only after the modules it "use"s.
#   geometry      -> (no deps)
#   grid_io       -> geometry (quad_cell_volume)
#   input_params  -> grid_io (Rgas)
#   initial_cond  -> grid_io
#   gradient      -> grid_io (module grad_lsq)
#   viscflux      -> grid_io, gradient (module flux_viscous)
#   muscl         -> grid_io, gradient (module recon_muscl)
#   Flux2D        -> grid_io, gradient, muscl, initial_cond (module flux_inviscid)
#   flux3d        -> grid_io, Flux2D (module flux_inviscid_3d)
#   timestep      -> grid_io, Flux2D, viscflux, flux3d (module timestep)
#   postpar       -> grid_io, Flux2D
$CommonSources = @(
    "geometry.f90",
    "grid_io.f90",
    "input_params.f90",
    "initial_cond.f90",
    "gradient.f90",
    "viscflux.f90",
    "muscl.f90",
    "Flux2D.f90",
    "flux3d.f90",
    "timestep.f90",
    "postpar.f90"
)

# 3D-only sources (Phase 3), each after the common modules it uses:
#   grad_lsq3d     -> grid_io (module grad_lsq3d, 3D WLSQ gradient)
#   muscl3d        -> flux3d, muscl, grad_lsq3d (module recon_muscl3d)
#   viscflux3d     -> flux3d, viscflux (module flux_viscous_3d)
#   initial_cond3d -> flux3d (module initial_cond_3d)
#   postpar3d      -> flux3d, postpar (module postpar_3d)
$Sources3D = @(
    "grad_lsq3d.f90",
    "muscl3d.f90",
    "viscflux3d.f90",
    "initial_cond3d.f90",
    "postpar3d.f90"
)

New-Item -ItemType Directory -Force -Path $Build | Out-Null

function Compile-One($f) {
    Write-Host "  $f"
    $obj = Join-Path $Build ($f -replace '\.f90$', '.o')
    & $FC @FFLAGS -J $Build -I $Build -c $f -o $obj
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
    $Objects3D += Compile-One $f
}

Write-Host "Compiling 3D driver..."
$Main3DObj = Compile-One "main3d.f90"

Write-Host "Linking fvm_solver3d.exe..."
& $FC @FFLAGS -J $Build -I $Build @CommonObjects @Objects3D $Main3DObj -o "fvm_solver3d.exe"
if ($LASTEXITCODE -ne 0) {
    Write-Host "Linking failed (fvm_solver3d.exe)" -ForegroundColor Red
    exit 1
}
Write-Host "Build succeeded -> fvm_solver3d.exe" -ForegroundColor Green
