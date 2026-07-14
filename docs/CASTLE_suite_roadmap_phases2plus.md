# CASTLE Suite — Roadmap for Phases 2+ (Claude Code Sessions)

**Context:** Phase 1 (baseline viscous/inviscid solver + verification) is done. This roadmap
covers the transition to a two-code suite — a structured solver and an unstructured solver —
sharing US3D-style variable naming and module conventions, with parallelization and advanced
numerics rolled out structured-first, then unstructured. Advanced physics and GPU acceleration
come last, as in the original ChatGPT roadmap.

Session estimates assume Claude Fable 5 (or whichever model you're running in Claude Code) with
the existing Phase 1 code as a starting point — these are refactor/extend sessions, not
from-scratch builds, so they should be noticeably shorter than Phase 1 work.

---

## Phase 2 — Rename, Restructure, and Split

**Goal:** One verified codebase becomes two: `CASTLE-S` (structured) and `CASTLE-U`
(unstructured, deferred build-out), sharing naming conventions and a common physics layer.

**Est. sessions: 3–5**

### 2a. US3D-style renaming pass (1–2 sessions)
- Rename conserved-variable arrays, indices, and routine names to match US3D conventions
  (e.g. `qsub`/`q`, `nspec`, `qres`, `visc`, consistent `i,j,k` face/cell indexing language).
- Do this as a single mechanical pass with a name-mapping table checked into the repo
  (`docs/us3d_naming_map.md`) so future contributors (or future-you) can cross-reference old
  vs. new names.
- Re-run Phase 1 verification suite (Sod, Lax, Shu–Osher, Couette, Poiseuille, MMS) after the
  rename to confirm it's purely cosmetic — no behavior change.

### 2b. Physics/numerics layer separation (1 session)
- Pull `eos.f90`, `transport.f90`, `viscous_flux.f90`, `reconstruction.f90`, `flux.f90`,
  `time_integrator.f90` into a shared layer that doesn't assume a mesh topology. This is the
  layer both CASTLE-S and CASTLE-U will eventually import.
- Keep face-loop structure (as you noted) — structured just indexes faces via `(i,j,k)` offsets
  instead of a face list; this makes the shared-layer boundary cleaner later.

### 2c. Fork into CASTLE-S (1–2 sessions)
- `mesh/grid.f90`, `geometry.f90` become structured-only (logically Cartesian index space,
  `(i,j,k)` face addressing).
- Stub out `CASTLE-U` as a skeleton repo (mesh/connectivity placeholders, shared physics layer
  imported) but don't build it out yet — that's Phase 5.
- Confirm CASTLE-S reproduces Phase 1 verification results bit-for-bit (or to tolerance) post-fork.

**Claude Code session framing:** each of these is a good single-session unit — "rename per
this mapping table and re-verify," "extract shared physics module," "fork structured mesh
layer and confirm regression tests pass." Keep the verification framework from Phase 1 as the
acceptance gate for every session in this phase.

---

## Phase 3 — Parallelize CASTLE-S (Structured MPI)

**Goal:** Structured MPI decomposition, since it's the simpler topology to get right first.

**Est. sessions: 4–6**

1. **Cartesian communicator + single-direction split (1 session).** `MPI_Cart_create`,
   2-rank split in one index direction, ghost cell layer, halo exchange for one variable.
   Verify with a trivial constant-field case (halo exchange should be a no-op on a uniform field).
2. **Full halo exchange for all conserved variables + viscous gradients (1 session).** Gradients
   need wider stencils than fluxes — make sure ghost cell depth matches your viscous flux
   stencil width, not just the inviscid one.
3. **2D block decomposition (1 session).** Generalize from 1D to 2D splits; re-run halo exchange
   tests across corner/edge neighbors, not just face neighbors.
4. **Parallel residual + time integration (1 session).** Confirm RK stages exchange halos
   correctly at each stage, not just once per step.
5. **Scaling verification (1–2 sessions).** Re-run Phase 1 verification cases decomposed across
   2, 4, 8+ ranks; confirm results match serial baseline to machine precision (or documented
   tolerance) and check strong/weak scaling on Loki/Kari.

**Note:** this is the phase most likely to benefit from having actual cluster access in the
Claude Code session (SLURM submission, multi-rank runs) — worth flagging in-session whether
Claude Code can execute `mpirun`/`srun` in your environment or whether you're validating
locally first.

---

## Phase 4 — Advanced Numerics in CASTLE-S

**Goal:** Low-dissipation central fluxes + shock-capturing blend, structured code only for now.

**Est. sessions: 5–7**

1. **Reconstruction upgrades (1–2 sessions).** WENO-5, then WENO-Z or TENO if you want the
   sharper shock behavior. Verify each independently against Shu–Osher and double Mach
   reflection before moving on.
2. **Split central/dissipative flux architecture (1 session).** Refactor `flux.f90` so
   `F = F_central + F_dissipation` is an explicit, swappable structure rather than a monolithic
   Riemann solver call. This is mostly plumbing — get the interface right, since Phase 6
   (unstructured) will reuse it.
3. **KEC flux implementation (1 session).** Simpler predecessor to KEEP — get this verified
   (kinetic energy conservation on smooth flow, no shocks) before attempting KEEP.
4. **KEEP flux implementation (1 session).** Verify entropy behavior in addition to KE
   conservation.
5. **Shock sensor + adaptive blending (1 session).** Ducros sensor is a reasonable first choice
   given your compressible/hypersonic focus (works well with dilatation-heavy flows). Verify the
   blend recovers pure WENO behavior at φ→1 and pure KEEP at φ→0, then run double Mach
   reflection and a smooth turbulence-relevant test case (e.g. Taylor-Green vortex) to confirm
   both regimes behave.

**This phase is a natural candidate for a validation-only Claude Code session per flux type** —
i.e., separate "implement KEC" from "verify KEC against TGV" into two sessions if you want
tighter scoping and easier rollback if a verification fails.

---

## Phase 5 — Parallelize CASTLE-U (Unstructured MPI)

**Goal:** Now that structured MPI patterns are proven, extend to unstructured connectivity.

**Est. sessions: 5–8** (more than Phase 3, since face/cell connectivity and partitioning are
genuinely harder problems than index-space splitting)

1. **Build out CASTLE-U mesh/connectivity layer (1–2 sessions).** Face-cell, cell-cell
   connectivity, boundary tagging. This is the part of Phase 2 you deferred — do it now with
   parallelization in mind from the start (avoid a serial-only connectivity structure you'll
   have to redo).
2. **Partitioning (1 session).** This is where ParMETIS (or METIS, or a simpler geometric
   partitioner if your meshes are modest size) actually becomes appropriate, unlike the
   structured case. Decide serial partitioning vs. reading a pre-partitioned mesh vs. in-code
   partitioning.
3. **Ghost cell exchange over arbitrary connectivity (1–2 sessions).** Harder than structured
   halo exchange — communication patterns are irregular, so you're building a proper
   send/recv map keyed by neighbor rank rather than a fixed-offset halo.
4. **Parallel residual + time integration (1 session).** Reuse logic from Phase 3 where possible;
   the shared physics layer from Phase 2 should make this mostly a connectivity-and-communication
   problem, not a physics problem.
5. **Verification against CASTLE-S on a structured-equivalent unstructured mesh (1–2 sessions).**
   Build an unstructured mesh that's topologically equivalent to a structured Phase 3 case, and
   confirm CASTLE-U reproduces CASTLE-S results. This is your strongest regression check for the
   unstructured solver.

---

## Phase 6 — Advanced Numerics in CASTLE-U

**Goal:** Port the Phase 4 flux architecture to unstructured connectivity.

**Est. sessions: 4–6** (lighter than Phase 4 since the flux math is already verified — this is
primarily about adapting stencils/reconstruction to irregular connectivity)

1. **Reconstruction on unstructured stencils (1–2 sessions).** WENO on unstructured meshes needs
   stencil selection logic that structured indexing gave you for free — this is the main new
   complexity.
2. **KEC/KEEP flux port (1 session).** If Phase 4's central/dissipative split was done cleanly,
   this should mostly be "port the flux math, adapt the face-normal geometry."
3. **Shock sensor + blending port (1 session).** Same sensor logic, unstructured geometry inputs.
4. **Verification against CASTLE-S equivalent cases (1–2 sessions).**

---

## Phase 7 — Advanced Physics (both codes, shared layer)

**Goal:** Real gas models, chemical nonequilibrium, finite-rate chemistry, turbulence/wall models.

**Est. sessions: highly variable — treat each sub-item as its own multi-session mini-roadmap
when you get here.** Rough starting points:

- **Variable specific heat ratio / real gas EOS:** 2–3 sessions, shared physics layer, verify
  against NASA CEA or similar reference data.
- **Finite-rate chemistry:** likely your largest lift here — given your ME5351 experience with
  JetSurF/Cantera mechanism reduction, you may want to scope this as its own roadmap document
  when you arrive, since mechanism integration, stiff ODE solvers, and species transport all
  interact.
- **Turbulence/wall models:** given your DNS background, you may initially want this mainly for
  LES-mode runs or RANS comparison cases rather than as a primary research tool — worth deciding
  scope before sizing sessions.
- **Radiation coupling:** likely lowest priority given your current research focus; defer sizing
  until the others are underway.

This phase is where I'd actually recommend re-scoping with a fresh roadmap once you're closer to
it — advanced physics session sizing depends heavily on which sub-capability you tackle first
and how deep you want to go, which is hard to estimate accurately this far in advance.

---

## Phase 8 — GPU / Accelerator Computing

**Goal:** Only after both codes are MPI-stable and the numerics are settled.

**Est. sessions: not yet scoped.** Per the original roadmap's own guidance, this should wait
until the MPI architecture is stable in both codes — attempting it earlier risks having to
redo communication/computation separation work. Worth revisiting this phase's roadmap once
Phases 3–6 are complete, since your choice of CUDA Fortran vs. OpenACC vs. OpenMP target
offload may also depend on what's practical on Loki/Kari vs. wherever you'd run GPU work.

---

## Suggested sequencing summary

| Phase | Focus | Est. sessions |
|---|---|---|
| 2 | Rename + split into CASTLE-S / CASTLE-U | 3–5 |
| 3 | Parallelize CASTLE-S (MPI) | 4–6 |
| 4 | Advanced numerics in CASTLE-S | 5–7 |
| 5 | Parallelize CASTLE-U (MPI) | 5–8 |
| 6 | Advanced numerics in CASTLE-U | 4–6 |
| 7 | Advanced physics (shared) | scope later |
| 8 | GPU acceleration | scope later |

**Total through Phase 6: roughly 21–32 Claude Code sessions**, assuming each session ends with
a passing verification gate before moving to the next. If a session doesn't converge to a clean
verification pass, it's worth splitting further rather than pushing forward — the Phase 1
regression suite is your safety net through all of this, so keep it running at the end of every
session, not just at phase boundaries.

---

## Open question for tightening this further

If you share your current `src/` tree structure and how far the US3D renaming pass has already
gotten (fully done, in progress, not started), I can adjust Phase 2's session count and give you
literal file-by-file task lists instead of the general structure above.
