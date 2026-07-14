# CASTLE Phase 2 (Updated) — US3D Rename Only
**Status: Phase 1 complete. This supersedes the old 2-session Phase 2 doc — the fork that
was Session 2 has moved to its own phase (new Phase 4), run *after* 3D extension instead of
right after rename.**

---

## 0. What changed and why

Original plan: rename → fork into CASTLE/PINUS → parallelize.
New plan: rename → **extend to 3D** → fork → parallelize.

Reasoning: if you fork before going 3D, you extract a 2D-only shared physics layer, then
have to touch every file in that layer again for 3D anyway — the mesh-topology-agnostic vs.
structured-specific judgment call gets made once against incomplete information (2D-only
code) and then partially redone. Doing 3D first means the fork happens once, against code
that's already dimensionally complete, so the "is this file topology-agnostic" analysis in
Session 2 (now Phase 4) only has to happen once and is more likely to be right.

This phase (rename) is unaffected by the reorder — it's still pure mechanical find/replace
against a locked naming table, so it doesn't matter what order it runs in relative to 3D
work. Do it first because it makes every subsequent phase's diffs easier to read.

---

## 1. Naming map (unchanged from original — authoritative)

### Core array sizes

| Old | New | Notes |
|---|---|---|
| `neq` | `ne` | Number of equations. 2D: `ne = 4`. **3D will become `ne = 5`** (adds ρw) — that change happens in Phase 3, not here; don't pre-add it now. |
| `nc` | `nel` (serial) / `pnc` (post-MPI) | Interior cells. |
| `nf` | `nff` (serial) / `pnf` (post-MPI) | Total faces. |
| `nif` | `nif` | Unchanged. |
| `ng` | `nbf` | Boundary faces / ghost cell count. |

### Conserved / primitive arrays

| Old | New | Notes |
|---|---|---|
| `U(neq, nc)` | `BigU(ne, nel)` | Conserved state. |
| `Ucur`, `U1`, `U2` | `BigU_cur`, `BigU1`, `BigU2` | Time-stepping stage arrays. |
| `V(neq, nc)` | split: `r(nel)`, `u(nel)`, `v(nel)`, `t(nel)`, `p(nel)` | Not a block array. |
| `uvel`, `vvel` | `u`, `v` | Single-letter US3D convention. `w` reserved, added in Phase 3. |
| `P` | `p` | Lowercase. |
| `c`, `h0` | computed on the fly | Not stored. |

### Flux / residual / ghost arrays

| Old | New | Notes |
|---|---|---|
| `F(neq, nf)` | `flux(ne, nff)` | Inviscid flux. |
| `Fv(neq, nf)` | `flux_v(ne, nff)` | Viscous flux. |
| `res(neq, nc)` | `duex(ne, nel)` | Explicit RHS. |
| `Ug(neq, ng)` | `BigU_ghost(ne, nbf)` | Kept separate here; folds into `BigU` in Phase 5 (MPI). |

### Derived types

| Old | New |
|---|---|
| `UGridType` | `grid_t` |
| `FaceType` | `face_t` |
| `FaceConn` | `face_conn_t` |
| `CellConn` | `cell_conn_t` |
| `LSQGradType` | `grad_work_t` |

### Modules

| Old | New |
|---|---|
| `makegrid` | `grid_io` |
| `TwoD_SS` | `flux_inviscid` |
| `visc_fluxes` | `flux_viscous` |
| `gradient_lsq` | `grad_lsq` |
| `MUSCL_reconstruction` | `recon_muscl` |
| `input_params`, `initial_cond`, `timestep`, `postpar` | unchanged |

### Subroutines

| Old | New |
|---|---|
| `MSW1`, `MSW1_MUSCL` | keep as-is, or `calc_flux_inviscid_msw1` — pick one |
| `cons2prim` | keep unchanged |
| `makeghosts` | `set_bc_ghost` |
| `implicit_BC` | `setup_implicit_bc` |
| `viscFlux` | `calc_flux_viscous` |
| `update_solution`, `write_tecplot` | unchanged |

### Face geometry (added during Step 4, from US3D `geometry` module reference)

The user supplied a US3D `MODULE geometry` reference snippet
(`xce`, `xcf`, `xcn`, `dw`, `tnw`, `ss`, `sx`, `voli`) partway through this
session. Only the fields that are pure 1:1 renames of existing data are
applied now; fields that imply a data/semantic restructuring are deferred
to Phase 3 (3D extension), where that restructuring happens anyway.

| Old | New | Notes |
|---|---|---|
| `Sf` | `ss` | Face area magnitude. Pure rename, applied in `grid_io.f90`. |
| `fcx`, `fcy` | *(unchanged for now)* | US3D stores this as `xcf(3,1:nff)`, a single 3-vector per face. Ours is two separate scalar arrays (`fcx`, `fcy`); collapsing them into one vector-valued array is a restructuring, not a rename — deferred to Phase 3 alongside adding the 3rd (z) component. |
| `nx`, `ny` | *(unchanged for now)* | US3D stores face orientation as `sx(1:3,1:3,1:nff)`, a full orthonormal basis per face. Ours is a 2-component unit normal. Not a rename — deferred to Phase 3. |
| `vol` (on `grid_t`) | *(unchanged for now)* | US3D stores `voli`, the **inverse** volume. Renaming the identifier without inverting every consumer would silently change semantics. Deferred to Phase 3, done together with the actual inversion. |
| — | `dw`, `tnw` | Wall distance / wall temperature — don't exist in this codebase yet. New fields, not renames — deferred to Phase 3. |
| `xce` | `xce` | Already matches; no change needed. |
| — | `xcn` | Node locations — not currently stored as a standalone array. New field, deferred to Phase 3. |

### Loop index semantics

`i` = cell, `ii` = ghost/right-neighbor, `j` = face, `jj` = boundary-face offset, `zid` =
zone/BC type (renamed from `k`), `n` = equation index. **`k` is deliberately freed up here**
for the 3D spatial index that Phase 3 introduces — this is the whole reason the zone/BC-type
rename happens now instead of being deferred.

---

## 2. Session — Mechanical rename + full regression

One session. Compile after each file; commit after each file or small group.

1. **Lock in the naming table** — commit this doc into `docs/us3d_naming_map.md` first.
2. **`input_params.f90` / `initial_cond.f90`** — low-dependency, shakes out find/replace
   mistakes early.
3. **Mesh layer — `makegrid.f90` → `grid_io.f90` / `geometry.f90`.** Apply `grid_t`,
   `face_t`, `face_conn_t`, `cell_conn_t` renames.
   **Stop-and-look:** confirm the logical `(i,j)` metadata field survives the split
   untouched. Phase 3's 3D extension and Phase 5's MPI decomposition both depend on it.
4. **Physics — `eos.f90`, `transport.f90`.** `TwoD_SS` → `flux_inviscid`, `visc_fluxes` →
   `flux_viscous`. Don't extract a shared layer — that's Phase 4 now, not this session.
5. **Numerics — `reconstruction.f90`, `flux.f90`, `time_integrator.f90`.**
6. **`main.f90` cascade** — biggest mechanical diff. Cascade `BigU`/`duex`/`flux`/`flux_v`.
   **Stop-and-look:** read the full diff before committing.
7. **`postpar.f90` + remaining renames.** `makeghosts` → `set_bc_ghost`, `implicit_BC` →
   `setup_implicit_bc`. `k` → `zid` **only** at zone/BC-type sites — hand-review each one,
   don't blind find-replace (a real 3D `k` is coming next phase).
8. **Repo-wide grep sweep** for `neq`, `nc`, `nf`, `ng`, `uvel`, `vvel`, `U(`, `Ug(`, `res(`.
   Manual spot-check for the `k`→`zid` rename instead of a blind grep.
9. **Full Phase 1 regression suite** — Sod (1D/2D/rotated), ramp, cylinder, Taylor-Green KE
   decay, flat plate Cf, limiter ordering. Match Phase 1 baseline to tolerance. Stop and
   debug any drift before calling this done.

## 3. Model and effort

**Sonnet, effort = Medium**, bumped to **High** at the two stop-and-look checkpoints (step 3
mesh split, step 6 `main.f90`). No reason for anything stronger — this is still a fully
locked mechanical rename.

## 4. Claude Code prompt

```
We're doing CASTLE Phase 2: a mechanical rename cascade against a naming table that is
already fully locked in — no design decisions to make, just apply the table correctly and
verify at each step. Note: the fork into CASTLE/PINUS does NOT happen this phase — that's
been moved to after 3D extension (Phase 4), so don't extract any shared layer here.

Read docs/us3d_naming_map.md first — that table is authoritative for every rename below.

Work through these steps in order. Compile with build.sh after each file, show me the diff,
commit after each file or small tightly-related group — don't batch multiple files into an
uncommitted, uncompiled state.

1. input_params.f90, initial_cond.f90 — low-dependency, do these first.

2. Mesh layer: split makegrid.f90 into grid_io.f90 and geometry.f90. Apply grid_t, face_t,
   face_conn_t, cell_conn_t renames.
   STOP HERE and verify: does the logical (i,j) metadata field survive the split completely
   unchanged? Show me exactly where it's populated and where it's read, before and after,
   so we can both confirm nothing moved or got dropped. This is a hard requirement — the
   upcoming 3D extension phase and the later MPI phase both depend on it, and a break here
   would compile clean and fail silently later.

3. Physics files: eos.f90, transport.f90. TwoD_SS -> flux_inviscid, visc_fluxes ->
   flux_viscous module renames. Don't extract a shared layer — that happens in a later
   phase, after 3D extension, not now.

4. Numerics files: reconstruction.f90 (MUSCL), flux.f90 (MSW1), time_integrator.f90.

5. main.f90 cascade. Cascade the BigU/duex/flux/flux_v renames through here.
   STOP HERE before committing and show me the full diff — this is the most likely place
   for a rename to hide a real bug behind a clean compile.

6. postpar.f90 + remaining subroutine renames: makeghosts -> set_bc_ghost, implicit_BC ->
   setup_implicit_bc. Also rename the zone/BC-type loop variable k to zid everywhere it's
   used for THAT purpose only — k is a common generic loop variable elsewhere, and we're
   deliberately freeing it up for a real 3D spatial index in the next phase. Show me each
   site you change and confirm it's actually zone/BC-type before renaming.

7. Repo-wide grep sweep for neq, nc, nf, ng, uvel, vvel, U(, Ug(, res( — confirm zero hits
   outside comments/docs. For k->zid, do a manual spot-check instead of a blind grep.

8. Run the full Phase 1 regression suite: Sod (1D/2D/rotated), ramp, cylinder, Taylor-Green
   KE decay, flat plate Cf, limiter ordering. Compare against Phase 1 baseline and tell me
   explicitly whether each case matches to the prior tolerance. If anything drifts, stop and
   help me find which rename caused it before we consider this done.

Confirm you've read the naming map before starting step 1.
```
