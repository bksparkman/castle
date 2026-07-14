# CASTLE Phase 2 Roadmaps — Complete Package

You have three documents to guide Phase 2 (Rename + Split into CASTLE-S / CASTLE-U):

## 1. Generic Phase 2–8 Roadmap
**File:** `CASTLE_suite_roadmap_phases2plus.md`

**What it covers:**
- High-level overview of all phases (2–8)
- Estimated session counts for each phase
- How structured and unstructured solvers diverge
- When to tackle parallelization vs. numerics
- Long-term vision (GPU, advanced physics)

**Use this for:** Understanding the big picture, planning timeline, seeing how Phase 2 fits into your 12–24 month roadmap.

**Key insight:** Phase 2 is a "lightweight" refactor phase (7–9 sessions total), mostly renaming and re-verifying. Bulk of new code comes in Phases 3+ (MPI), 4 (advanced numerics), and 5+ (advanced physics).

---

## 2. Detailed Phase 2 Task Breakdown
**File:** `CASTLE_Phase2_detailed_tasks.md`

**What it covers:**
- Session-by-session breakdown of Phase 2 (7 sessions total)
- File-by-file task lists (what to rename in `main.f90`, `Flux2D.f90`, etc.)
- How to cascade renames through dependent modules
- Verification strategy (regression testing against Phase 1 baseline)
- Directory structure for forking into CASTLE-S and CASTLE-U

**Use this for:** Actual Claude Code session planning. Open this doc and work through Session 1, then Session 2, etc.

**Key structure:**
- Sessions 1–5: Execute the rename cascade
- Session 6: Full regression verification (all Phase 1 test cases must pass)
- Session 7: Fork repos and create CASTLE-S (production) + CASTLE-U (skeleton)

---

## 3. Official US3D Naming Map
**File:** `CASTLE_us3d_naming_map.md`

**What it covers:**
- Direct mapping of CASTLE names → US3D conventions
- Tables for: array sizes, conserved/primitive arrays, flux arrays, mesh structures, module names, subroutine names
- Loop index conventions (e.g., `i`=cell, `j`=face, `k`=zone, `n`=species)
- Quick reference table for find-and-replace (with priority levels)
- Important notes on scaling from serial (Phase 2) to MPI (Phase 3+)
- Decision checklist to confirm before starting

**Use this for:** The authoritative reference during actual renaming. Keep it open in one window, code editor in another.

**Key tables:**
- Core array sizes: `neq`→`ne`, `nc`→`nel`, `nf`→`nff`, `nif` stays, `ng`→`nbf`
- Conserved state: `U`→`BigU`, primitives split into `r`, `u`, `v`, `p`, `t`
- Residual: `res`→`duex` (explicit RHS, US3D standard)
- Ghosts: `Ug`→`BigU_ghost`, indexed by `nbf` (number of boundary faces)
- Modules: `TwoD_SS`→`flux_inviscid`, `visc_fluxes`→`flux_viscous`
- Loop vars: adopt US3D standard; note loop structure changes in Phase 3 for structured grids

---

## Workflow: How to Use These Three Documents

### **Before you start any coding:**

1. **Read** `CASTLE_suite_roadmap_phases2plus.md` (20 min)
   - Understand where Phase 2 fits in the big picture
   - Confirm you're comfortable with 7–9 sessions for this phase

2. **Review** `CASTLE_us3d_naming_map.md` (30 min)
   - Study the naming tables
   - Check the decision checklist at the bottom (all checked ✓)
   - Confirm all naming decisions with your advisor (e.g., "BigU, duex, nbf all confirmed")
   - **Print a copy or keep it in a separate window** during coding

3. **Skim** `CASTLE_Phase2_detailed_tasks.md` (15 min)
   - Get the session breakdown
   - Note which files change in which sessions
   - Confirm the 7-session structure matches your timeline

### **For each Claude Code session (Sessions 1–7):**

1. Open the relevant section in `CASTLE_Phase2_detailed_tasks.md`
2. Keep `CASTLE_us3d_naming_map.md` visible in another window
3. Use the "Quick Reference Table: Direct Renamings" to guide find-and-replace
4. Compile after every 2–3 files to catch errors early
5. At the end of the session, compile cleanly and commit to your `dev/phase-2-rename` branch
6. Document any decisions you made that differed from the maps (e.g., "decided to keep `viscFlux` as-is")

### **After Phase 2 is complete (Session 8+):**

- Archive these three documents in your repo: `CASTLE-S/docs/`
- Start Phase 3 (MPI) roadmap planning (will follow the same structure)
- Keep the `us3d_naming_map.md` as a permanent reference for the team

---

## Quick Summary: What Changes in Phase 2

| Category | Old Names | New Names |
|---|---|---|
| **Array counts** | `neq`, `nc`, `nf`, `ng` | `ne`, `nel`, `nff`, `nbf` |
| **Conserved state** | `U(neq, nc)` | `BigU(ne, nel)` |
| **Time-stepping** | `Ucur`, `U1`, `U2` | `BigU_cur`, `BigU1`, `BigU2` |
| **Primitives** | `V(neq, nc)` + `r`, `uvel`, `vvel`, `P` | Split: `r(nel)`, `u(nel)`, `v(nel)`, `p(nel)`, `t(nel)` |
| **Residual/RHS** | `res(neq, nc)` | `duex(ne, nel)` (explicit RHS) |
| **Fluxes** | `F`, `Fv` | `flux`, `flux_v` |
| **Ghosts** | `Ug(neq, ng)` | `BigU_ghost(ne, nbf)` |
| **Modules** | `TwoD_SS`, `visc_fluxes` | `flux_inviscid`, `flux_viscous` |
| **Types** | `UGridType`, `FaceType` | `grid_t`, `face_t` |
| **Loop vars** | scattered `i,j,k,n` | US3D standard: `i`=cell, `j`=face, `k`=zone, `n`=eqn |

---

## File Listing

You should now have four files (this README + three roadmaps):

1. `README_Phase2_Roadmaps.md` (this file) — overview and workflow
2. `CASTLE_suite_roadmap_phases2plus.md` — phases 2–8 at 10,000 ft
3. `CASTLE_Phase2_detailed_tasks.md` — session-by-session implementation plan
4. `CASTLE_us3d_naming_map.md` — authoritative naming conventions (from official US3D docs)

All four should live in your repo under `CASTLE-S/docs/` after Phase 2 is done.

---

## Key Changes from Original Draft

**Incorporates your feedback:**
- ✅ **Use `BigU`** instead of `q` for conserved array (clarity)
- ✅ **Use `duex`** instead of `rhs` for explicit residual (US3D standard)
- ✅ **Use `nbf`** instead of `ng` for number of boundary faces
- ✅ **Keep `BigU_ghost(ne, nbf)`** as separate array in Phase 2 (integrate in Phase 3+)
- ✅ **Note loop structure changes** for Phase 3 structured domain decomposition (but loop semantics stay the same)

---

## Questions Before You Start?

1. **On naming:** All decisions in checklist are confirmed (BigU, duex, nbf)?
2. **On timeline:** Are 7–9 sessions realistic for your schedule?
3. **On testing:** Do you have Phase 1 verification cases ready to re-run?
4. **On git:** Set up `dev/phase-2-rename` branch and ready to tag `phase2-verified`?

---

## Next Steps

1. ✅ Read all three documents (aim for 1 hour total)
2. ✅ Confirm naming decisions with your advisor (or consider confirmed if solo)
3. ✅ Create a `dev/phase-2-rename` git branch
4. ✅ Commit the three roadmap documents to your repo: `git add docs/ && git commit -m "Phase 2 roadmaps and naming conventions"`
5. ✅ In Claude Code Session 1: commit the naming map, finalize checklist
6. ✅ Begin Session 2 (input_params renaming pass)

Good luck! Phase 2 is a long slog of mechanical refactoring, but it's low-risk (every change is reversible via git) and pays huge dividends in code clarity for the parallelization work ahead.
