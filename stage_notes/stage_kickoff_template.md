# Stage Kickoff Template

Copy this into a fresh Claude Code session (after /model → Fable 5) to start
any stage. Fill in the bracketed parts from the staged-prompts document.

---

Stage [N] of the FVM rewrite.

Relevant files for this stage: [comma-separated file list, e.g. src/makegrid.f90, src/Flux2D.f90, src/viscflux.f90, src/timestep.f90]

[If this stage needs the reference papers, add:]
Reference materials for this stage: references/wright_candler_bose.pdf, references/hypersonic_cfd_chapter.pdf — confirm you've read these before proceeding.

[Paste the full stage prompt text here, verbatim from the staged-prompts document.]

Do not proceed past this stage's check without showing me the evidence it passed.

---

## Per-stage fill-in reference

Stage 1 — files: src/makegrid.f90, src/Flux2D.f90, src/viscflux.f90, src/timestep.f90
Stage 2 — files: src/makegrid.f90, src/Flux2D.f90, src/test.f90
Stage 3 — files: src/main.f90, src/initial_cond.f90, src/input_params.f90, src/timestep.f90, src/postpar.f90
Stage 4 — files: src/timestep.f90 | papers: both
Stage 5 — files: src/muscl.f90 (context only)
Stage 6 — files: src/viscflux.f90 (reference only), Stage 5 gradient code | papers: both
Stage 7 — files: everything from Stage 4 and Stage 6
Stage 8 — files: src/muscl.f90, Stage 5 gradient code, src/input_params.f90

## After each stage

1. Review: ask "show me what changed and why", run `git diff`
2. Push back if anything looks like a patch instead of a root-cause fix
3. Confirm the stage's check passed with actual shown evidence
4. Say: "commit this stage with a descriptive message"
5. Exit or /clear, start the next stage in a new session
