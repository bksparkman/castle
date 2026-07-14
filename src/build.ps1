# Build script for the FVM project.
# Compiles modules in dependency order, then links main.f90.

$ErrorActionPreference = "Stop"

$FC = "gfortran"
$FFLAGS = @("-O2", "-ffree-line-length-none")
$Build = "build"
$Target = "fvm_solver.exe"

# Order matters: each file only after the modules it "use"s.
#   geometry      -> (no deps)
#   grid_io       -> geometry (quad_cell_volume)
#   input_params  -> grid_io (Rgas)
#   initial_cond  -> grid_io
#   gradient      -> grid_io (module grad_lsq)
#   viscflux      -> grid_io, gradient (module flux_viscous)
#   muscl         -> grid_io, gradient (module recon_muscl)
#   Flux2D        -> grid_io, gradient, muscl, initial_cond (module flux_inviscid)
#   timestep      -> grid_io, Flux2D, viscflux (module timestep)
#   postpar       -> grid_io, Flux2D
#   main          -> all of the above
$Sources = @(
    "geometry.f90",
    "grid_io.f90",
    "input_params.f90",
    "initial_cond.f90",
    "gradient.f90",
    "viscflux.f90",
    "muscl.f90",
    "Flux2D.f90",
    "timestep.f90",
    "postpar.f90",
    "main.f90"
)

New-Item -ItemType Directory -Force -Path $Build | Out-Null

Write-Host "Compiling..."
$Objects = @()
foreach ($f in $Sources) {
    Write-Host "  $f"
    $obj = Join-Path $Build ($f -replace '\.f90$', '.o')
    & $FC @FFLAGS -J $Build -I $Build -c $f -o $obj
    if ($LASTEXITCODE -ne 0) {
        Write-Host "Compilation failed on $f" -ForegroundColor Red
        exit 1
    }
    $Objects += $obj
}

Write-Host "Linking..."
& $FC @FFLAGS -J $Build -I $Build @Objects -o $Target
if ($LASTEXITCODE -ne 0) {
    Write-Host "Linking failed" -ForegroundColor Red
    exit 1
}

Write-Host "Build succeeded -> $Target" -ForegroundColor Green
