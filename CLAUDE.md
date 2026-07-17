# FVM CFD Rewrite — Project Context

This project is a staged rewrite of an existing Fortran finite-volume CFD solver
(2D, structured-grid-generated / unstructured-stored, currently inviscid explicit
first-order MSW1 flux). The rewrite follows a fixed roadmap of 8 stages, each run
as its own Claude Code session.

## Session discipline

- Each session = one stage of the roadmap. Only touch the files given for that
  stage's prompt. Do not attempt to fix problems that belong to a later stage —
  note them instead and move on.
- Every stage ends with a concrete, described validation check. Do not declare a
  stage "done" until that check passes and you've shown the evidence (diagnostic
  output, comparison numbers, etc.), not just "should work now."
- Prefer root-cause fixes over compensating patches. If you find yourself adding
  a special case (e.g. "if zone == X, flip the sign") to make two pieces of code
  agree, treat that as a signal there's an inconsistency upstream to fix instead
  of paper over.
- After a stage passes its check, stop. The user will review (`git diff`,
  discussion) and explicitly say when to commit and move to the next stage.

## Design constraints (apply to every stage, not just Stage 1)

Forward compatibility for 3D and parallelization later — not needed now, but the
architecture must not require a rewrite to add them:

- Keep the face-based/unstructured storage and face-loop residual assembly as
  the primary architecture (loop over faces, accumulate flux into CL, subtract
  from CR). This pattern is dimension-agnostic — it extends to 3D by extending
  face geometry (add nz, true 3D areas/volumes) and adding a 5th conserved
  variable, without restructuring the loop. Do NOT convert to explicit
  structured i,j (or future i,j,k) nested-loop sweeps.
- Retain each cell's logical structured index (i,j, later i,j,k) as metadata
  alongside the unstructured cell/face arrays — the grids are generated
  structured before `unwrapgrid` flattens them. Don't discard this. It makes
  DPLR line construction (walking fixed i, varying j in the body-normal
  direction) trivial without a general unstructured line-search, and it will
  make future domain decomposition simpler (slice along the structured index
  rather than general graph partitioning).
- Parameterize the state-vector length (currently hardcoded as 4, e.g.
  `U(4, ugrid%nc)`) into a single named constant (e.g. `neq`). A future 3D pass
  adds a 5th equation; this should be a one-line change, not a search-and-replace.
- Parallelization itself (MPI, domain decomposition, halo exchange) is NOT to be
  implemented now — just don't paint the code into a corner. The data-parallel
  property DP-LUR/DPLR rely on comes from the relaxation step being computable
  per-cell/per-line from previous-iteration data — an algorithm property, not a
  storage-format property, so it doesn't conflict with the face-based loop.

## Reference materials

- `references/wright_candler_bose.pdf` — Wright, Candler, Bose DPLR paper
  (needed from Stage 4 onward)
- `references/hypersonic_cfd_chapter.pdf` — Candler, Subbareddy, Nompelis
  hypersonic-CFD chapter (needed from Stage 4 onward)

## Known baseline state

- Toolchain confirmed working: gfortran + `build.ps1` compiles and links
  `fvm_solver.exe`, runs and produces sane iteration output on the ramp case.
- One bug already fixed in the baseline commit: `cons_to_prim_single` was called
  in `Flux2D.f90` but never defined anywhere in the project. It was added back
  (single-state conserved->primitive conversion, same EOS as the existing
  `cons2prim` array routine in the same file). This was a reconstruction, not
  a verified match to any original — Stage 1 or later work touching `Flux2D.f90`
  should sanity-check it against the codebase's conventions rather than assume
  it's correct.
- `input_params.f90` is now live code: both drivers (`main.f90`, `main3d.f90`)
  read all run parameters through its `read_input` namelist reader, and it
  compiles cleanly as part of the normal build. (`test.f90` has been deleted.)
  The stale note that it was dead code predates the Stage-2+ rework.
