# `ai_notes/` Index

Shared cross-session engineering notes for SCUFF-EM. Read the relevant note(s) below before re-exploring the codebase, and update this index whenever adding or superseding a note.

## Current Architecture & Reference

- [`build-and-repo-architecture-2026-12-02.md`](build-and-repo-architecture-2026-12-02.md) — Current snapshot of the CMake build system, options, dependencies, CI jobs (`.github/workflows/cmake.yml`), CTest unit/integration suites, and mesh-reading/visualization architecture. **Start here for general orientation.**
- [`workstation-build-and-test-2026-12-03.md`](workstation-build-and-test-2026-12-03.md) — This-workstation build/test convention: verify on two sanitizer builds (`build-full` GSL+libGDSII ON / `build-min` all OFF, DCUTRI unavailable upstream), `detect_leaks=0` (yama ptrace_scope=2), never set `LD_LIBRARY_PATH=~/.local/lib` (stale pre-existing scuff libs; the old `libscuff*` set was deleted 2026-12-03), pin `/usr/bin/{gcc,g++}-13` and `-DHDF5_ROOT=/usr` (shadowing), `~/.local` dependency installs (GSL 2.8, PIC libGDSII), CTest parallelism preference.
- [`msh4-and-libgmsh-assessment-2026-12-02.md`](msh4-and-libgmsh-assessment-2026-12-02.md) — Native GMSH MSH v4 (4.0/4.1/4.2 ASCII & binary) reader implementation, `libgmsh` linking feasibility/footprint/ABI/singleton evaluation, optional `SCUFF_WITH_GMSH` C-API backend architecture, and future runtime mesh-generation roadmap.
- [`clang-tidy-ci-fix-2026-11-08.md`](clang-tidy-ci-fix-2026-11-08.md) — `.clang-tidy` changed-lines ratchet setup, `.github/scripts/filter-diff-to-db.py`, clang-tidy 18 vs 22 differences, and local reproduction without root.
- [`documentation-2026-11-01.md`](documentation-2026-11-01.md) — LaTeX technical memos (`doc/docs/tex/`, CMake target `memos`) and Doxygen build (`doc/Doxyfile.in`, target `docs`).

## Integrations & Bug-Fix Notes

- [`upstream-issues-triage-2026-12-03.md`](upstream-issues-triage-2026-12-03.md) — Triage of open issues from `HomerReid/scuff-em` (excluding installation issues): bug/gap summaries, repro info, already-fixed status on `oc`, and live reproduction results.
- [`qpms-integration-assessment-2026-11-07.md`](qpms-integration-assessment-2026-11-07.md) — Design assessment for embedding `libscuff` into QPMS (`scatspec`, hybrid VSWF+BEM `T`/`X`/`M`/`B` operators, API requirements).
- [`scuffem-bugreport-fixes-2026-11-08.md`](scuffem-bugreport-fixes-2026-11-08.md) — Fixes from QPMS integration testing (relative vertex-weld tolerance, `--Omega` unit docs, `SetErrExitHandler()`, `.TMatrix` precision, single-row `MatProp` tables).

## C++23 & Core Guidelines Modernization Workstream

- [`c++23-status-2026-10-27.md`](c++23-status-2026-10-27.md) — Orientation & status log for the C++23 / CLI11 / ownership-discipline / Core Guidelines modernization workstream.
- [`core-guidelines-survey-2026-10-27.md`](core-guidelines-survey-2026-10-27.md) — Repository-wide ISO C++ Core Guidelines defect survey, C vs C++23 disposition, and `.clang-tidy` ratchet plan.
- [`c++23-migration-plan-2026-10-26.md`](c++23-migration-plan-2026-10-26.md) — Master plan for C++23 modernization and CLI11 migration.
- [`c++23-phase1-2026-10-26.md`](c++23-phase1-2026-10-26.md) — Phase 1 correctness and string-handling fixes.
- [`c++23-sanitizers-2026-10-26.md`](c++23-sanitizers-2026-10-26.md) — Initial ASan/UBSan and `-Wformat-truncation` cleanup.
- [`c++23-cli11-adapter-2026-10-26.md`](c++23-cli11-adapter-2026-10-26.md) — Historical Stage A CLI11 compatibility adapter (legacy parsers were later removed in Stage C).
- [`c++23-typed-cli-2026-10-26.md`](c++23-typed-cli-2026-10-26.md) — Stage B typed CLI11 wrapper (`libs/libhrutil/ScuffCLI.{h,cc}`) and `scuff-tmatrix` migration.

## Historical Build-System Migration (Completed)

- [`autotools-removal-2026-10-26.md`](autotools-removal-2026-10-26.md) — Removal of Autotools and obsolete SWIG/Python bindings.
- [`cmake-implementation-2026-10-26.md`](cmake-implementation-2026-10-26.md) — Initial CMake build implementation and validation matrix.
- [`cmake-migration-plan-2026-10-26.md`](cmake-migration-plan-2026-10-26.md) — Original CMake migration design plan.
- [`build-notes-2026-10-26.md`](build-notes-2026-10-26.md) — Initial pre-migration build notes and dependency inventory.

---

## Machine-Specific Notes (`ai_notes/local/`)

Notes that apply to a single build machine live in `ai_notes/local/<machine-name>/` and are exempt from the machine-independence expectations of top-level notes: they may contain machine-local paths, commands, and recipes (toolchain quirks, locally installed dependencies, per-machine build/test conventions, environment divergences). Top-level notes remain machine-independent — keep absolute paths and machine-specific install recipes out of them.

- [`local/brute/`](local/brute/) — workstation `brute`: two-build verification convention (`build-full`/`build-min` with sanitizers), `~/.local` dependency installs, toolchain shadowing gotchas.

---

## Conventions for Adding or Updating Notes

1. Name new notes `<topic>-YYYY-MM-DD.md` and add a one-line entry in the appropriate section above.
2. When a newer note supersedes an older reference, move the older one to a historical section (or add a pointer to the newer note).
3. Use paths relative to the SCUFF-EM repository root. For external git repositories, state the repository-relative path and where the repo can be obtained (e.g. its remote URL). Use local absolute paths only when relative paths do not make sense.
4. Machine-specific notes go into `ai_notes/local/<machine-name>/` (see the section above); never put machine-local facts into top-level notes.
5. Commit note changes using the `[ai_notes]` prefix.
