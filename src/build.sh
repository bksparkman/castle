#!/bin/bash
set -e
cd /home/claude/castle
mkdir -p build
FFLAGS="-O2 -ffree-line-length-none -J build -I build"

echo "== makegrid =="
gfortran $FFLAGS -c makegrid.f90 -o build/makegrid.o

echo "== input_params =="
gfortran $FFLAGS -c input_params.f90 -o build/input_params.o

echo "== initial_cond =="
gfortran $FFLAGS -c initial_cond.f90 -o build/initial_cond.o

echo "== gradient (gradient_lsq) =="
gfortran $FFLAGS -c gradient.f90 -o build/gradient.o

echo "== muscl =="
gfortran $FFLAGS -c muscl.f90 -o build/muscl.o

echo "== Flux2D (TwoD_SS) =="
gfortran $FFLAGS -c Flux2D.f90 -o build/Flux2D.o

echo "== viscflux =="
gfortran $FFLAGS -c viscflux.f90 -o build/viscflux.o

echo "== timestep =="
gfortran $FFLAGS -c timestep.f90 -o build/timestep.o

echo "== postpar =="
gfortran $FFLAGS -c postpar.f90 -o build/postpar.o

echo "== main =="
gfortran $FFLAGS -c main.f90 -o build/main.o

echo "== link =="
gfortran $FFLAGS -o castle_solver \
    build/makegrid.o build/input_params.o build/initial_cond.o \
    build/gradient.o build/muscl.o build/Flux2D.o build/viscflux.o \
    build/timestep.o build/postpar.o build/main.o

echo "Build complete: ./castle_solver"
