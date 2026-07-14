# CASTLE Phase 2 — Detailed Task Breakdown
## Rename to US3D Conventions + Fork into CASTLE-S and CASTLE-U (Skeleton)

**Current state:** 10 modules, structured grid only, no parallelization, names like `U`, `Ucur`, `V`, `Ug`, `neq`, `UGridType`, `TwoD_SS`, etc. No explicit CASTLE branding yet.

**Goal after Phase 2:** One verified codebase renamed to US3D conventions, cleanly split into:
- `CASTLE-S/src/` (structured-only, ready for MPI parallelization)
- `CASTLE-U/` (unstructured skeleton, full build deferred to Phase 5)

Both will share a common `physics/` layer and verify identically against Phase 1 test suite.

---

## Phase 2 Session 1: Scope, Rename Mapping, and Setup
**Est. 1 session (Claude Code)**

### Tasks

1. **Create a renaming reference document** (`docs/us3d_naming_map.md`)
   - This is your rosetta stone for the whole team and future-you. Mechanically create it **before** writing any code.
   - Format: two columns, old name → new name, with rationale (e.g., "Fortran neq convention is nvar in US3D").
   - Include examples: variable arrays, subroutine names, type names, loop variables where they differ.

   **Key renames anticipated:**

   | Old Name | New Name | Reason |
   |---|---|---|
   | `neq` | `nvar` | US3D uses `nvar` for number of equations (mass, 3×momentum, energy) |
   | `U(neq, nc)` | `q(nvar, nc)` | US3D conserved array is `q`, matches e.g. `q(1)=ρ, q(2)=ρu, q(3)=ρv, q(4)=ρw, q(5)=ρE` |
   | `Ucur`, `U1`, `U2` | `qcur`, `q1`, `q2` | Consistency with `q` naming |
   | `V(neq, nc)` | `w(nvar, nc)` | US3D primitives array is `w` (rho, u, v, w, T, p, ...) but your 2D is `w(1:4)` = (rho, u, v, T) |
   | `r`, `uvel`, `vvel`, `P`, `E` | `rho`, `u`, `v`, `p`, `et` | Expand abbreviations for clarity; use `et` for total energy per unit mass (J/kg), `E` for vector (ambiguous) |
   | `F(neq, nf)` | `flux(nvar, nf)` | Avoid single-letter array names in production code |
   | `res(neq, nc)` | `rhs(nvar, nc)` | `res` → `rhs` (right-hand side, matches implicit-solver language) |
   | `Fv(neq, nf)` | `flux_v(nvar, nf)` | Subscript `_v` (viscous) instead of prefix |
   | `Ug(neq, nf)` | `qbc(nvar, nf)` | Ghost cell conserved state; use `qbc` to emphasize BC origin |
   | `TwoD_SS` module | `flux_inviscid` module | Describe what, not how (2D, split-source) |
   | `visc_fluxes` module | (stays, or rename to `flux_viscous`) | Optional: parallel the inviscid name |
   | `gradient_lsq` module | (stays, or rename to `gradients_lsq`) | Optional: pluralize for consistency |
   | `UGridType` | `GridType` or `mesh_t` | Simplify; prefix `U` (unstructured context) no longer applies post-fork |
   | `FaceType`, `FaceConn` | (stays) | Keep these; they're topology-agnostic |
   | `CellConn` | (stays) | Keep these; they're topology-agnostic |
   | `LSQGradType` | `grad_work_t` | Optional: shorten if used heavily in loops |
   | `makegrid` module | `grid_init` or `mesh_io` | More descriptive (grid generation, I/O, geometry) |
   | Subroutine `MSW1` | `invflux_msw1` (or keep as is) | Optional: prefix to group flux subroutines; US3D doesn't have a universal prefix |
   | Subroutine `cons2prim` | (stays) | Already unambiguous |
   | Subroutine `viscFlux` | `visc_flux_calc` | Replace camelCase with snake_case (Fortran convention) |

2. **Create a repository branch for Phase 2 work**
   - In your Claude Code project (or on GitHub/local), create `dev/phase-2-rename` branch.
   - Keep `main` untouched for bisecting later if a rename breaks something.

3. **Plan the refactoring order** (to minimize recompilation cycles):
   - Session 1: Rename parameters and derived types in `input_params.f90` (foundational).
   - Session 2: Rename arrays and subroutines in flux/gradient modules (mid-tier dependencies).
   - Session 3: Rename in `main.f90` and glue routines (top-level).
   - Session 4: Re-verify full test suite (Sod, Lax, Shu–Osher, Couette, Poiseuille, MMS).
   - Between sessions: run `Makefile` and spot-check `grep` for stray old names.

4. **Prepare verification checklist**
   - After rename is complete, you'll run Phase 1 test suite.
   - Expected: **all results match baseline to machine precision** (or document tolerance, e.g., L2 norm of error < 1e-14).
   - Create a `tests/phase1_verification.sh` script that runs all test cases and compares outputs.
   - Store baseline outputs in `tests/baselines/` for regression checking.

---

## Phase 2 Session 2: Rename Parameters and Types
**Est. 1 session (Claude Code)**

### File: `input_params.f90`

**Rename type members and parameters:**

Current:
```fortran
type GridParams
    integer :: Nx, Ny
    real(8) :: Lx, Ly, rampangle
    ! ...
end type

type SolverParams
    integer :: probflag, tflag, iuem, lim, iflux, ivisc, nstop, nplot
    real(8) :: eps0, CFL, t_end
    ! ...
end type

type FlowParams
    real(8) :: M, gamma, r0, P0, T0
    integer :: visc_law
    real(8) :: mu0, Prandtl
    real(8) :: rhoL, uL, PL, rhoR, uR, PR, xsplit
end type
```

Keep the type names (`GridParams`, `SolverParams`, `FlowParams`) but rename ambiguous scalar fields:
- `r0` → `rho0` (density, not radius)
- `P0` → `p0` (pressure, lowercase for scalars; US3D convention)
- `Prandtl` → `prandtl` (scalar property)
- `M` → `mach` (or keep `M` if already used extensively in flux calcs; decide in-session)
- `gamma` → `gamma` (keep, standard)
- `rhoL`, `uL`, `PL`, `rhoR`, `uR`, `PR` → keep as is (Sod problem states, clear in context)
- `mu0` → `mu_ref` (reference viscosity)
- `visc_law` → keep (flag value, clear in context)
- `eps0` → keep (Riemann solver eigenvalue limiter, standard notation)
- `iuem`, `tflag`, `iflux`, `imeth` → keep (integer flags, keep their meaning in comments)

In `read_input` subroutine, update namelist parsing to match.

### File: `makegrid.f90` (data types only, not grid generation)

Current:
```fortran
type GridType
    integer :: Nx, Ny
    real(8), allocatable :: x(:,:), y(:,:), xc(:,:), yc(:,:), vol(:,:), ...
end type

type UGridType  ! "unstructured" grid, but here structured
    integer :: nc, nf, nif, ng
    real(8), allocatable :: xce(:,:), yc(:,:), vol(:)
    ! face arrays
end type

type FaceType
    real(8), allocatable :: nx(:), ny(:), area(:)
    integer, allocatable :: ftype(:)
end type

type FaceConn
    integer, allocatable :: CL(:), CR(:)
end type

type CellConn
    ! connectivity for implicit line relaxation
end type

type LSQGradType
    ! stencil and LSQ weights
end type
```

**Renames:**
- `UGridType` → `GridType_S` (or just `GridType`, since post-fork this IS the structured grid)
  - Rationale: after fork, CASTLE-S only uses structured; CASTLE-U will have its own `GridType_U`.
  - For now, rename to `GridType` and accept that `GridType` (from old code) becomes `GridType_legacy` in comments.
  - **Simplest:** rename `UGridType` → `GridType` and the old `GridType` → `GridType_node` (if it's still needed; most code uses `UGridType`).

- `FaceType` → keep (topology-agnostic)
- `FaceConn` → keep (topology-agnostic)
- `CellConn` → keep (topology-agnostic)
- `LSQGradType` → `GradWork_t` (shorter, Fortran `_t` convention for derived types)

Update all allocations and member accesses throughout the codebase to use new type names.

### Task: Verify renaming is syntactically complete
- Compile `input_params.f90` and `makegrid.f90` standalone (or with minimal stubs).
- Confirm no old names leak into error messages.

---

## Phase 2 Session 3: Rename Arrays and Flux Subroutines
**Est. 1 session (Claude Code)**

### Primary files: `Flux2D.f90` (flux_inviscid.f90), `viscflux.f90`, `gradient.f90`, `muscl.f90`

**In `Flux2D.f90` (rename module to `flux_inviscid`):**

Subroutine signatures and calls:
- `subroutine MSW1(U, gamma, ...)` → `subroutine invflux_msw1(q, gamma, ...)`
- `subroutine MSW1_MUSCL(U, gamma, ...)` → `subroutine invflux_msw1_muscl(q, gamma, ...)`
- `subroutine implicit_BC(...)` → keep or rename to `bc_implicit_setup(...)`

Local variables in flux routines:
- `Ap, Am` (Jacobian-plus/minus) → keep (standard for split-Roe; too late to change elsewhere)
- `F` (flux array on input; becomes `flux` in caller) → inside the routine, rename to `flux_out` to clarify it's the output
- `Ucl, Ucr` (left/right conservative states) → `qL, qR`
- `rc, uc, vc, Ec, Pc` (cell-averaged states) → `rhoc, uc, vc, etc_c, pc` (where `etc_c` is total energy density)

**In `viscflux.f90`:**
- Module name: `visc_fluxes` → `flux_viscous` (or keep as is for symmetry with `Flux2D`)
- Subroutine `viscFlux` → `visc_flux_calc`
- Local arrays `Fv_x, Fv_y` → `fv_x, fv_y` (lowercase, interior variables)
- Parameters `Mxx, Mxy, Myx, Myy` → keep (standard transport matrix notation)

**In `gradient.f90` and `muscl.f90`:**
- Module name: `gradient_lsq` → keep (or rename to `gradient_calc`)
- Module name: `MUSCL_reconstruction` → keep (descriptive)
- Subroutine parameters: where `U` appears, rename to `q`; return gradients in output arrays `dq_dx, dq_dy` (not `dU_dx`, etc.).

### Task: Search-and-replace campaign
- Use a systematic approach: search for old array names in flux routines and replace.
- After each module rename, compile and confirm no undefined symbols.
- Keep a changelog in comments (e.g., "! (Phase 2) renamed Ucl -> qL for US3D convention").

---

## Phase 2 Session 4: Rename in `main.f90` and Top-Level Glue
**Est. 1 session (Claude Code)**

### File: `main.f90` (program `FVM_Project`)

**Renaming:**

```fortran
! OLD: real(8), allocatable :: U(:,:), F(:,:), res(:,:), U_old(:,:), V(:,:), Ug(:,:)
! NEW:
real(8), allocatable :: q(:,:), flux(:,:), rhs(:,:), q_old(:,:), w(:,:), qbc(:,:)

! OLD: real(8), allocatable :: U1(:,:), U2(:,:)
! NEW:
real(8), allocatable :: q1(:,:), q2(:,:)

! OLD: real(8), allocatable :: r(:), uvel(:), vvel(:), velmag(:)
! NEW:
real(8), allocatable :: rho(:), u(:), v(:), vel_mag(:)

! OLD: real(8), allocatable :: E(:), P(:), c(:), ho(:)
! NEW:
real(8), allocatable :: et(:), p(:), c(:), h0(:)

! OLD: real(8), allocatable :: Fv(:,:)
! NEW:
real(8), allocatable :: flux_v(:,:)
```

**Subroutine calls:**
- Replace all `MSW1(U, ...)` → `invflux_msw1(q, ...)`
- Replace all `MSW1_MUSCL(U, ...)` → `invflux_msw1_muscl(q, ...)`
- Replace all `viscFlux(...)` → `visc_flux_calc(...)`
- Replace all `cons2prim(U, ..., r, uvel, vvel, ..., E, P, c, ho)` → `cons2prim(q, ..., rho, u, v, ..., et, p, c, h0)`
- Replace all `F(:,:) = ...` → `flux(:,:) = ...`
- Replace all `res(:,:) = ...` → `rhs(:,:) = ...`

**Key sections:**
1. **Variable declarations** (lines 34–42): rename all arrays per above.
2. **Initialization** (lines 159–169): update subroutine call signatures.
3. **Main loop flux calls** (lines 244–305): rename `F`, `U`, `Ug`, etc.
4. **Solution update** (lines 261–325): rename `res` → `rhs`, `U` → `q`.
5. **Output** (lines 335–342): rename `V`, primitives arrays.
6. **Comparison** (lines 378–380): rename call arguments.

**Subroutines at bottom of main (lines 386–406):**
- `subroutine add_viscous(Ucur)` → `subroutine add_viscous(qcur)`
- `function total_ke(Ucur)` → `function total_ke(qcur)`
- Update body: `Ucur(2,:), Ucur(3,:), Ucur(1,:)` → `qcur(2,:), qcur(3,:), qcur(1,:)`

### Task: Cascade updates through dependent modules

After renaming in `main.f90`, you'll need to update callers in:
- `postpar.f90` (output routines like `cons2prim`, `write_tecplot`, etc.)
- `timestep.f90` (time-step calculation subroutines)
- `initial_cond.f90` (initialization routines)

Each of these has its own `subroutine` signatures that now take `q` instead of `U`. Cascade the renaming down.

### Task: Recompile and spot-check for errors

After Phase 2 Session 4, attempt a full compile. Expected errors:
- Undefined symbols from incomplete cascade (e.g., a routine in `postpar.f90` still expects `U`; update its signature).
- Typos in rename (e.g., `qs` instead of `qcur`); use compiler error messages to locate and fix.

---

## Phase 2 Session 5: Rename Remaining Modules (`postpar.f90`, `timestep.f90`, `initial_cond.f90`)
**Est. 1 session (Claude Code)**

### File: `postpar.f90`

**Subroutines that appear in `main.f90`:**
- `subroutine cons2prim(U, gamma, ugrid, face, r, uvel, vvel, velmag, E, P, c, ho)`
  → `subroutine cons2prim(q, gamma, mesh, face, rho, u, v, vel_mag, et, p, c, h0)`
  
- `subroutine write_tecplot(..., U_final.dat)`
  → rename to same (subroutine is fine, just array args change)
  
- `subroutine tecplot_write_zone(...)` and `tecbin_add_zone(...)`, `tecbin_init`, `tecbin_close`
  → These take primitive arrays; update argument names where primitives are passed.
  
- `subroutine compare_sod(ugrid, V, ...)` where `V` is primitives
  → `subroutine compare_sod(mesh, w, ...)` (use `w` for primitive vector, matching US3D)

### File: `timestep.f90`

**Subroutines:**
- `subroutine compute_timestep(CFL, gamma, U, dt, ugrid, face, fconn, ...)`
  → `subroutine compute_timestep(cfl, gamma, q, dt, mesh, face, fconn, ...)`
  
Note: `CFL` is a parameter, keep uppercase (or lowercase `cfl` — decide in-session; US3D uses lowercase for scalars).

### File: `initial_cond.f90`

**Subroutines:**
- `subroutine initialize_Sod(ugrid, U, gamma, ...)`
  → `subroutine initialize_sod(mesh, q, gamma, ...)`
  
- `subroutine initialize_Ramp(ugrid, U, ...)`
  → `subroutine initialize_ramp(mesh, q, ...)`
  
- `subroutine initialize_cyl(ugrid, U, ...)`
  → `subroutine initialize_cyl(mesh, q, ...)`
  
- `subroutine initialize_TG(ugrid, U, ...)`
  → `subroutine initialize_tg(mesh, q, ...)`

### Task: Finish the cascade

After this session, the entire codebase should use consistent naming. Compile again, fix remaining undefined symbols, and prepare for verification.

---

## Phase 2 Session 6: Full Verification Against Phase 1 Baseline
**Est. 1 session (Claude Code)**

### Pre-session checklist:
- Ensure all 10 modules compile cleanly without warnings.
- Confirm the naming mapping document (`docs/us3d_naming_map.md`) has been updated with any decisions made in Sessions 2–5.
- Have the Phase 1 test cases ready: Sod, Lax, Shu–Osher, Couette, Poiseuille, MMS, Taylor-Green.

### Tasks:

1. **Create a test harness script** (`tests/run_verification.sh` or `.py`)
   - For each test case (Sod, Lax, etc.), set the namelist parameters, run the solver, and extract key metrics (e.g., density L2 norm, pressure max, kinetic energy).
   - Compare against baseline outputs (stored in `tests/baselines/`).
   - Expected: maximum relative error < 1e-13 (or document if larger, with explanation).

2. **Run all verification cases**
   - Sod shock tube (unsteady, probflag=0)
   - Lax shock tube (unsteady, probflag=0, different IC)
   - Shu–Osher problem (for accuracy of MUSCL on smooth + shock)
   - Couette flow (viscous, constant velocity)
   - Poiseuille flow (viscous, viscous-dominated)
   - MMS (manufactured solution for truncation error)
   - Taylor-Green vortex (if you set it up; kinetic energy decay)

3. **Document results**
   - Create a summary table: test case, final time, cells, grid, solver mode (inviscid/viscous), error metric, result (PASS/FAIL).
   - If any test fails, debug the rename or revert a suspicious change (use `git diff` to compare against baseline).
   - Store the summary in `tests/phase1_verification_results_phase2.txt` (or .md).

4. **Fix any issues**
   - If a test fails, check:
     - Did a rename break a subroutine call (e.g., `cons2prim` argument order)?
     - Did a type rename break an allocate statement (e.g., `allocate(U(neq, ugrid%nc))` but `neq` is now undefined)?
     - Is there a leftover old name in a critical loop?
   - Use compiler error messages and `grep` to hunt down stray names.

### Success criteria:
- **All 7–10 Phase 1 test cases pass** to baseline tolerance (< 1e-12 relative error).
- **No compiler warnings** (or only benign ones, e.g., unused variables in stubs).
- **Codebase compiles in < 10 seconds** (rough sanity check; recompilation should be fast).
- **Documentation updated:** namelist parameter names in `input_params.f90` are consistent with US3D (where applicable).

---

## Phase 2 Session 7: Fork into CASTLE-S and CASTLE-U (Skeleton)
**Est. 1 session (Claude Code)**

### Goal:
Create two branches from the verified rename:
- `CASTLE-S/`: Structured solver, ready for Phase 3 (MPI).
- `CASTLE-U/`: Unstructured skeleton (minimal build-out; deferred to Phase 5).

### Tasks:

1. **Copy verified Phase 2 codebase to `CASTLE-S/`**
   - Directory structure:
     ```
     CASTLE-S/
     ├── Makefile
     ├── docs/
     │   ├── us3d_naming_map.md
     │   └── architecture.md
     ├── src/
     │   ├── main.f90
     │   ├── grid_init.f90        (old makegrid.f90)
     │   ├── input_params.f90
     │   ├── initial_cond.f90
     │   ├── flux_inviscid.f90    (old Flux2D.f90)
     │   ├── flux_viscous.f90     (old viscflux.f90)
     │   ├── gradient_calc.f90    (old gradient.f90)
     │   ├── muscl_reconst.f90    (old muscl.f90)
     │   ├── timestep.f90
     │   └── postpar.f90
     ├── tests/
     │   ├── baselines/           (Sod, Lax, etc. reference outputs)
     │   └── run_verification.sh
     └── build/                   (compiled .o, .mod files)
     ```

2. **Create `CASTLE-U/` skeleton**
   - Copy directory structure but with unstructured placeholders:
     ```
     CASTLE-U/
     ├── Makefile
     ├── docs/
     │   ├── us3d_naming_map.md   (shared with CASTLE-S)
     │   └── architecture.md
     ├── src/
     │   ├── main.f90             (skeleton, with comments: "Phase 5 TODO")
     │   ├── mesh_io.f90          (TODO: read unstructured mesh)
     │   ├── connectivity.f90     (TODO: build face-cell, cell-cell graphs)
     │   ├── input_params.f90     (copied from CASTLE-S, but with unstructured-specific params)
     │   ├── [shared physics layer]
     │   │   ├── flux_inviscid.f90
     │   │   ├── flux_viscous.f90
     │   │   └── (symlink or copy of common modules)
     │   └── [stubs for Phase 5]
     └── tests/
         └── run_verification.sh  (will test against CASTLE-S on equivalent mesh)
     ```

3. **Add Phase 3+ roadmap to CASTLE-S repo**
   - Store the generic Phase 3–8 roadmap in `CASTLE-S/docs/roadmap_phases3plus.md`.
   - Update it with CASTLE-S-specific paths (e.g., "in `src/mpi/communicator.f90`, implement `MPI_Cart_create`").

4. **Add a README to both**
   - `CASTLE-S/README.md`:
     ```
     # CASTLE-S: Structured Compressible Solver
     
     A 2D finite-volume compressible Navier–Stokes solver using:
     - Structured (logically Cartesian) grids
     - Steger-Warming split-flux (MSW1) inviscid scheme
     - MUSCL reconstruction (optional)
     - Thin-layer or full Navier–Stokes viscous terms
     - Forward Euler, SSP-RK3, or implicit line relaxation time integration
     
     ## Verification
     Phase 1 tests (Sod, Lax, Couette, etc.) verified after Phase 2 rename.
     See `tests/phase1_verification_results_phase2.txt`.
     
     ## Next: Phase 3 (MPI Parallelization)
     See `docs/roadmap_phases3plus.md`.
     ```

   - `CASTLE-U/README.md`:
     ```
     # CASTLE-U: Unstructured Compressible Solver (In Development)
     
     Skeleton for an unstructured version of CASTLE.
     Phase 5 will implement connectivity, partitioning, and halo exchange.
     
     **Status:** Not yet functional (Phase 1–4 are structured-only; Phase 5 coming).
     ```

5. **Commit both repos to version control**
   - If using GitHub, create `CASTLE-S` and `CASTLE-U` branches or separate repos.
   - If using local Git, tag the verified Phase 2 state as `phase2-verified`.
   - Include the verification results in a commit message: `Phase 2 complete: renamed to US3D conventions, verified against baseline, split into CASTLE-S and CASTLE-U skeleton.`

### Success criteria:
- **CASTLE-S compiles cleanly** (all 10 modules, no warnings).
- **CASTLE-S re-runs Phase 1 tests** with identical results to Phase 2 Session 6 verification.
- **CASTLE-U skeleton exists** with a plausible directory structure and a TODO roadmap.
- **Documentation is clear** about what's in each repo and what Phase 3–5 entail.

---

## Summary: What Phase 2 Deliverables Look Like

After Phase 2 (7 sessions), you have:

1. ✅ **Verified, renamed codebase** using US3D conventions throughout.
2. ✅ **Naming reference** (`docs/us3d_naming_map.md`) for future contributors.
3. ✅ **Phase 1 baseline verified** (all 7–10 test cases pass).
4. ✅ **CASTLE-S/** ready for Phase 3 (MPI parallelization).
5. ✅ **CASTLE-U/** skeleton in place, deferred to Phase 5.
6. ✅ **Architecture documentation** explaining the split and module purposes.
7. ✅ **Continuous integration** script for regression testing.

**Total time estimate: 7–9 Claude Code sessions** (most are pure refactor + re-verify; low risk of new bugs if rename is done methodically).

---

## Notes for Claude Code Sessions

When starting each session:
1. **Load the codebase** (it should already be in your Claude Code project folder).
2. **Reference the naming map** as you write; keep it open in another tab.
3. **Compile after every 2–3 file edits** (don't batch 10 files and then compile; you'll have too many errors to untangle).
4. **Use git status / git diff** to see what changed; if a session introduces a compiler error, roll back that file and retry.
5. **Test the renamed code locally before moving to the next session** — run a quick Sod or Lax case to sanity-check.

---

## Open Questions / Decisions for In-Session

1. **Fortran naming conventions:** Stick with `snake_case` for subroutines and lowercase for scalar variables, or adopt another style (e.g., CamelCase for derived types only)?
2. **"Old" GridType:** After rename, `GridType` will refer to the structured grid. If code still uses the old `GridType` (node-based grid) anywhere, do we keep it as a legacy type or phase it out entirely?
3. **Module naming:** Keep `TwoD_SS` or rename to `flux_inviscid`? (Recommended: rename for clarity.)
4. **CASTLE-U build pace:** Should CASTLE-U skeleton include stub implementations (e.g., dummy `read_mesh`, connectivity routines that error out gracefully) or truly empty until Phase 5?

**Recommendation:** Make these decisions in Session 1 and document them in `docs/us3d_naming_map.md` so all subsequent sessions follow the same rules.

---

## UPDATED: Session 1 Now References Official US3D Naming Map

The naming map has been generated separately as `CASTLE_us3d_naming_map.md` (included in outputs).

**For Phase 2 Session 1:**
1. Download and review `CASTLE_us3d_naming_map.md`.
2. Read the decision checklist at the bottom and confirm all decisions with your advisor/team.
3. Commit this map to your repo: `git add docs/us3d_naming_map.md && git commit -m "Phase 2: Add US3D naming conventions map"`
4. Use the "Quick Reference Table: Direct Renamings" section to guide find-and-replace operations in Sessions 2–5.
5. Loop index convention update: replace all `do i = 1, ugrid%nc` with `do i = 1, nel`, etc., across all modules.

**The map is faithful to official US3D documentation:**
- `ne` = number of equations (US3D: `MODULE sizing: ne`)
- `q(ne, net)` = conserved state (US3D: `MODULE simvars: q`)
- `r`, `u`, `v`, `p`, `t` = primitives (US3D: individual arrays, not pointers in CASTLE-S)
- `nif` = interior/boundary face offset (US3D: kept as-is)
- Loop vars: `i`=cell, `j`=face, `k`=zone, `n`=species/eqn (US3D standard)

