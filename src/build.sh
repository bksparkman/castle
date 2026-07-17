#!/bin/bash
set -e
cd "$(dirname "$0")"
mkdir -p build
FFLAGS="-O2 -ffree-line-length-none -J build -I build"

echo "== physics/mesh_types =="
gfortran $FFLAGS -c physics/mesh_types.f90 -o build/mesh_types.o

echo "== geometry =="
gfortran $FFLAGS -c geometry.f90 -o build/geometry.o

echo "== grid_io =="
gfortran $FFLAGS -c grid_io.f90 -o build/grid_io.o

echo "== input_params =="
gfortran $FFLAGS -c input_params.f90 -o build/input_params.o

echo "== initial_cond =="
gfortran $FFLAGS -c initial_cond.f90 -o build/initial_cond.o

echo "== physics/gradient (grad_lsq) =="
gfortran $FFLAGS -c physics/gradient.f90 -o build/gradient.o

echo "== physics/viscflux (flux_viscous) =="
gfortran $FFLAGS -c physics/viscflux.f90 -o build/viscflux.o

echo "== physics/muscl (recon_muscl) =="
gfortran $FFLAGS -c physics/muscl.f90 -o build/muscl.o

echo "== physics/Flux2D (flux_inviscid) =="
gfortran $FFLAGS -c physics/Flux2D.f90 -o build/Flux2D.o

echo "== physics/timestep =="
gfortran $FFLAGS -c physics/timestep.f90 -o build/timestep.o

echo "== timestep_lines =="
gfortran $FFLAGS -c timestep_lines.f90 -o build/timestep_lines.o

echo "== postpar =="
gfortran $FFLAGS -c postpar.f90 -o build/postpar.o

echo "== main =="
gfortran $FFLAGS -c main.f90 -o build/main.o

echo "== link =="
gfortran $FFLAGS -o castle_solver \
    build/mesh_types.o build/geometry.o build/grid_io.o build/input_params.o build/initial_cond.o \
    build/gradient.o build/viscflux.o build/muscl.o build/Flux2D.o \
    build/timestep.o build/timestep_lines.o build/postpar.o build/main.o

echo "Build complete: ./castle_solver"
