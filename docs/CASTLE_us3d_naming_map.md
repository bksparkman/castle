# CASTLE Naming Map — US3D Conventions (Revised)

## Overview
This document maps CASTLE's current variable and subroutine names to official US3D conventions.
Reference: US3D Variables documentation (official lab resource).

---

## Core Array Sizes and Counts

| Old Name | New Name | US3D Reference | Notes |
|---|---|---|---|
| `neq` | `ne` | `MODULE sizing: ne` | Number of equations (conserved variables). CASTLE-S 2D: ne = 4 (ρ, ρu, ρv, ρE). |
| `nc` | `nel` (interior) or `pnc` (post-MPI) | `MODULE sizing: nel`, `pnc` | Number of interior cells/elements. CASTLE-S Phase 2 (serial) uses `nel`. Phase 3+ (MPI) uses `pnc` (processor-local). |
| `nf` | `nff` (total) or `pnf` (post-MPI) | `MODULE sizing: nff`, `pnf` | Total number of faces. CASTLE-S Phase 2: `nff`. Phase 3+: `pnf` (processor-local). |
| `nif` | `nif` | `MODULE sizing: nif` | **Keep unchanged.** Boundary face offset: interior faces = 1:nif, boundary = nif+1:nff. |
| `ng` | `nbf` | Internal CASTLE convention | **Rename to `nbf`** (number of boundary faces). Ghost cell count = `nbf`. |

---

## Conserved and Primitive Arrays

| Old Name | New Name | US3D Reference | Notes |
|---|---|---|---|
| `U(neq, nc)` | `BigU(ne, nel)` | `MODULE simvars: q` | **Conserved state array.** CASTLE uses `BigU` instead of US3D's `q` for clarity. `BigU(n, i)` = conserved variable n in element i. For CASTLE-S Phase 2: `BigU(ne, nel)` suffices; will extend to include ghosts in Phase 3+. |
| `Ucur`, `U1`, `U2` | `BigU_cur`, `BigU1`, `BigU2` | Derived from conserved array | Time-stepping stage arrays. |
| `V(neq, nc)` | Split into individual primitive arrays | `MODULE simvars: r, u, v, w, t, p` | **Primitives in US3D are pointers into slices of `bigu`.** For CASTLE-S, allocate separately: `r(nel)`, `u(nel)`, `v(nel)`, `t(nel)`, `p(nel)`. These are density, x-velocity, y-velocity (z=0 for 2D), temperature, pressure. |
| `r` (density) | `r(nel)` | `MODULE simvars: r(net)` | **Keep name.** Array of densities. |
| `uvel`, `vvel` | `u(nel)`, `v(nel)` | `MODULE simvars: u, v, w` | **Use single letters.** US3D convention: `u`, `v`, `w` for x, y, z velocities. |
| `P` (pressure) | `p(nel)` | `MODULE simvars: p(net)` | **Use lowercase `p`.** Array of pressures. |
| `E` (total energy) | Energy stored in `BigU(ne, :)` | `MODULE simvars: q(ne,:)` | Conserved total energy per unit volume = `BigU(ne, i)`. Specific energy `et = BigU(ne, i) / BigU(1, i)` (J/kg, derived quantity). |
| `c` (sound speed) | `c(nel)` or derived on-the-fly | Not directly stored in simvars | Compute as needed: `c = sqrt(gamma * p / r)`. |
| `ho` (total enthalpy) | `h0(nel)` or on-the-fly | Not standardized in simvars | Compute if needed: `h0 = (BigU(ne) + p) / r`. |

---

## Flux and Residual Arrays

| Old Name | New Name | US3D Reference | Notes |
|---|---|---|---|
| `F(neq, nf)` | `flux(ne, nff)` or `flux_inv(ne, nff)` | Not directly in simvars; user responsibility | **Inviscid flux array.** `flux(n, j)` = flux of equation n at face j. Use descriptive name. For clarity, optionally suffix: `flux_inv` (inviscid). |
| `Fv(neq, nf)` | `flux_v(ne, nff)` | Not in simvars; user responsibility | **Viscous flux array.** Suffix `_v` for viscous. |
| `res(neq, nc)` | `duex(ne, nel)` | `MODULE simvars: duex(ne, net)` | **Explicit RHS / residual.** US3D calls this `duex` (RHS of Navier–Stokes). Store residual before time-stepping update. For CASTLE-S Phase 2, sized to interior cells only. |
| `Ug(neq, ng)` | `BigU_ghost(ne, nbf)` | Ghosts in separate array | **Ghost/boundary conserved state.** Keep as separate array indexed by boundary face count `nbf`. Phase 3+ (MPI) will integrate into larger array. |

---

## Connectivity and Mesh Structures

| Old Name | New Name | US3D Reference | Notes |
|---|---|---|---|
| `UGridType` (derived type) | `grid_t` | `MODULE US3D_GRID: us3d_grid_t` | **Mesh/grid structure.** Stores all topological info (cells, faces, nodes, connectivity). Rename to simple `grid_t` for CASTLE-S. After fork, CASTLE-U defines its own `grid_t`. |
| `FaceType` (derived type) | `face_t` | US3D embeds in `us3d_grid_t` | **Face geometry/properties.** Normal vectors, area, centroid. Rename to Fortran convention `_t` suffix. |
| `FaceConn` (derived type) | `face_conn_t` | US3D: `ife(1:nel, 2)` = face-to-element | **Face connectivity.** Maps face → left/right cells. Rename per Fortran convention. |
| `CellConn` (derived type) | `cell_conn_t` | US3D: `iee(0:6, 1:nel)` = cell-to-cell | **Cell connectivity.** Maps cell → neighbor cells. Rename per Fortran convention. |
| `LSQGradType` (derived type) | `grad_work_t` | Not standardized in US3D | **Gradient computation working arrays** (LSQ stencils, weights). Shorten name for tight-loop usage. |

---

## Module Names

| Old Module | New Module | Notes |
|---|---|---|
| `makegrid` | `grid_io` | Handles grid generation, I/O (writing grid files to disk). |
| `input_params` | `input_params` | Keep (standard name for parameter reading). |
| `initial_cond` | `initial_cond` | Keep (standard name for IC setup). |
| `TwoD_SS` | `flux_inviscid` or `inviscid_flux` | Inviscid flux calculations. Rename for clarity (current name describes 2D + split-source implementation, not function). |
| `visc_fluxes` | `flux_viscous` or `viscous_flux` | Viscous flux calculations. Parallel naming with inviscid module. |
| `gradient_lsq` | `grad_lsq` or `gradients_lsq` | Least-squares gradient computations. Can pluralize for clarity. |
| `MUSCL_reconstruction` | `recon_muscl` or `reconstruction_muscl` | MUSCL reconstruction scheme. Reorder for consistency. |
| `timestep` | `timestep` | Keep (standard name). |
| `postpar` | `postpar` or `post_process` | Keep or rename for clarity. |

---

## Subroutine Names

| Old Subroutine | New Subroutine | Notes |
|---|---|---|
| `MSW1` | Keep `msw1` OR rename to `calc_flux_inviscid_msw1` | Steger–Warming flux splitting. US3D doesn't standardize flux routine names. **Recommend: keep as `msw1`** if known to team; rename if internal-use only. |
| `MSW1_MUSCL` | Keep `msw1_muscl` OR rename to `calc_flux_inviscid_muscl` | MUSCL-reconstructed MSW1 flux. |
| `cons2prim` | **Keep `cons2prim`** | Conserved → primitive conversion. Standard US3D routine name; do not change. |
| `makeghosts` | `set_bc_ghost` or `fill_ghost_cells` | Set boundary conditions on ghost cells. Rename for clarity. |
| `implicit_BC` | `setup_implicit_bc` or `bc_implicit_setup` | Implicit boundary condition matrix setup. Rename for clarity. |
| `viscFlux` | `calc_flux_viscous` or `flux_viscous_calc` | Viscous flux calculation. Replace camelCase with snake_case. |
| `update_solution` | `update_solution` | Keep (clear function). |
| `write_tecplot` | `write_tecplot` | Keep (I/O routine). |

---

## Loop Index Variables (US3D Convention)

**Adopt these loop index meanings throughout CASTLE code:**

| Variable | Meaning | Notes |
|---|---|---|
| `i` | Element / interior cell | Loop: `do i = 1, nel`. **Note:** Structured grids will adjust loop structure during Phase 3 (e.g., `do i = 1, Nx; do j = 1, Ny` for 2D structured), but variable `i` still refers to cell index. |
| `ii` | Ghost element / right neighbor | Used when iterating boundary ghosts or face-neighbor pairs. |
| `j` | Face | Loop: `do j = 1, nff`. **Note:** Structured grids may use `j, k` as face indices once parallelization is introduced. |
| `jj` | Boundary face offset | For boundary face `j`, offset `jj = j - nif` (for BC-specific logic). |
| `k` | Zone / boundary condition type | Used in zone-based loops or BC-type iteration. |
| `n` | Species / nodes / time-step / equation number | Context-dependent: `do n = 1, ne` (equation loop), `do n = 1, ns` (species), etc. |

**CASTLE-S Phase 2 action:** Update all loop headers to follow US3D convention. Example:
```fortran
! OLD:
do i = 1, ugrid%nc
do j = 1, ugrid%nf

! NEW (US3D convention):
do i = 1, nel
do j = 1, nff
```

**Phase 3 note:** When transitioning to structured domain decomposition (MPI), loop structure will change (e.g., nested `i,j,k` loops for structured faces), but loop index *semantics* remain the same (i=cell, j=face, k=boundary type/zone).

---

## Important Sizing Notes (for Phase 3+ MPI Planning)

Once CASTLE-S transitions to MPI (Phase 3), adopt these US3D array-sizing patterns:

| Quantity | Serial (Phase 2) | Parallel (Phase 3+) | US3D Example |
|---|---|---|---|
| Interior cells | `nel` | `pnc` (processor-local interior) | `pnc = number of cells this processor stores` |
| Interior + ghost cells | `nel + nbf` (after halo) | `pnt` (processor total) = `pnc + nbf + nse` | `pnt = pnc + pgf + nse` in `us3d_grid_t` |
| Total faces | `nff` | `pnf` (processor-local) | `pnf = number of faces this processor stores` |
| Interior faces | `nif` | `pif` (processor interior faces) | `pif = pnf - pgf - psf` (interior, not ghost, not shared) |
| Boundary/ghost faces | `nbf` | `pgf` (processor ghost faces) | `pgf = number of faces bounding ghost cells` |

**Phase 2 serial code can use `nel`, `nff`, `nif`, `nbf` directly.**
**Phase 3+ will replace these with processor-local versions for MPI communications.**

---

## Quick Reference Table: Direct Renamings

For a rapid Phase 2 refactor, use this table for find-and-replace:

| Find | Replace | Priority |
|---|---|---|
| `U(neq,` | `BigU(ne,` | HIGH |
| `Ucur` | `BigU_cur` | HIGH |
| `Ug(neq,` | `BigU_ghost(ne,` | HIGH |
| `res(neq,` | `duex(ne,` | HIGH |
| `F(neq,` | `flux(ne,` | MEDIUM |
| `Fv(neq,` | `flux_v(ne,` | MEDIUM |
| `neq` | `ne` | HIGH |
| `nc)` or `,nc` | `,nel)` or `,nel` (context) | MEDIUM |
| `nf)` or `,nf` | `,nff)` or `,nff` | MEDIUM |
| `ng` | `nbf` | MEDIUM |
| `uvel` | `u` | HIGH |
| `vvel` | `v` | HIGH |
| `TwoD_SS` → module | `flux_inviscid` → module | MEDIUM |
| `visc_fluxes` → module | `flux_viscous` → module | MEDIUM |
| `viscFlux` | `calc_flux_viscous` | MEDIUM |
| `do i = 1, ugrid%nc` | `do i = 1, nel` | MEDIUM |
| `do j = 1, ugrid%nf` | `do j = 1, nff` | MEDIUM |

---

## Decision Checklist for Phase 2 Session 1

Before starting the rename cascade, confirm these decisions:

- [x] Use `ne` for number of equations.
- [x] Use `BigU(ne, nel)` for conserved array in Phase 2 (will scale to `BigU(ne, pnt)` in Phase 3+).
- [x] Rename `ng` → `nbf` (number of boundary faces).
- [x] Keep `BigU_ghost(ne, nbf)` as separate array in Phase 2 (integrate into `BigU` in Phase 3+).
- [x] Use `duex(ne, nel)` for explicit residual (US3D standard).
- [x] Split `V` into individual primitive arrays: `r(nel)`, `u(nel)`, `v(nel)`, `t(nel)`, `p(nel)`.
- [x] Keep `cons2prim` unchanged (US3D standard).
- [x] Adopt US3D loop index convention: `i`=cell, `j`=face, `k`=zone, `n`=species/eqn.
- [x] Rename module `TwoD_SS` → `flux_inviscid`.
- [x] Rename module `visc_fluxes` → `flux_viscous`.
- [x] Rename derived types with `_t` suffix: `face_t`, `face_conn_t`, `cell_conn_t`, `grad_work_t`, `grid_t`.
- [x] Note loop structure will change in Phase 3 for structured domain decomposition, but loop index semantics remain.
- [x] Document any decisions that differ from this map in the repo's `docs/` folder.

