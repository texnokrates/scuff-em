# `ai_notes/` Index

Shared cross-session engineering notes for SCUFF-EM. Read the relevant note(s) below before re-exploring the codebase, and update this index whenever adding or superseding a note.

## Current Architecture & Reference

- [`build-and-repo-architecture-2026-12-02.md`](build-and-repo-architecture-2026-12-02.md) — Current snapshot of the CMake build system, options, dependencies, CI jobs (`.github/workflows/cmake.yml`), CTest unit/integration suites, and mesh-reading/visualization architecture. **Start here for general orientation.**
- [`msh4-and-libgmsh-assessment-2026-12-02.md`](msh4-and-libgmsh-assessment-2026-12-02.md) — Native GMSH MSH v4 (4.0/4.1/4.2 ASCII & binary) reader implementation, `libgmsh` linking feasibility/footprint/ABI/singleton evaluation, optional `SCUFF_WITH_GMSH` C-API backend architecture, and future runtime mesh-generation roadmap.
- [`clang-tidy-ci-fix-2026-11-08.md`](clang-tidy-ci-fix-2026-11-08.md) — `.clang-tidy` changed-lines ratchet setup, `.github/scripts/filter-diff-to-db.py`, clang-tidy 18 vs 22 differences, and local reproduction without root.
- [`ci-tidy-ratchet-and-dsi-flake-2026-12-23.md`](ci-tidy-ratchet-and-dsi-flake-2026-12-23.md) — Re-greening of the clang-tidy ratchet (11 December-regressed warnings fixed; `omp.h` `__malloc__` clang-diagnostic-error spam suppressed via `-D__malloc__(...)=` shim; clang ≤19 vs ≥20 support boundary; clang-22 loses `gsl::owner` sugar through `std::vector::value_type`) plus the machine-dependent `ScuffNEQDSI` EMTPFT reciprocity flake analyzed (absolute ~1e-15 roundoff floor; `OMP_NUM_THREADS` and OpenBLAS `OPENBLAS_CORETYPE` sweep reproduced the CI pass→fail flip).
- [`webdocs-mkdocs-2026-12-07.md`](webdocs-mkdocs-2026-12-07.md) — MkDocs web-documentation rebuild (target `webdocs`, material 9, self-hosted MathJax 3, local `scuff_wikilinks`/`scuff_mathfix` extensions, no GA/Disqus/CDN, header git-version badge) for hosting at https://scuff-em.necada.org.
- [`documentation-2026-11-01.md`](documentation-2026-11-01.md) — LaTeX technical memos (`doc/docs/tex/`, CMake target `memos`) and Doxygen build (`doc/Doxyfile.in`, target `docs`).

## Integrations & Bug-Fix Notes

- [`test-suite-speedups-2026-12-22.md`](test-suite-speedups-2026-12-22.md) — CTest-suite speedups with minimal coverage loss (sampling reductions in BEMComplexOmega/ScuffNEQImpedance/Mie/Fresnel, reference-data regeneration recipe, measured native 731.9→284.9 s wall and ASan timings, and the deliberately-not-reduced tests).
- [`scuff-rf-substrate-mode-2026-12-06.md`](scuff-rf-substrate-mode-2026-12-06.md) — Implicit substrate support in `scuff-rf` (`--substratefile` / `SUBSTRATE` geo section delegating to the `libscuffSolver` MOI pipeline; resolves texnokrates#1 ≈ HomerReid #236/#211/#145 scuff-rf half) plus three upstream defects fixed en route: `UpdateBoundingBox` first-three-vertices bbox, `GetZMatrix` reaction/delta-gap term mixing, and `InitSubstrate` deleting geo-defined substrates.
- [`scuff-neq-impedance-sheets-2026-12-21.md`](scuff-neq-impedance-sheets-2026-12-21.md) — `SURFACE_IMPEDANCE` sheets as thermal sources/destinations in `scuff-neq` (resolves HomerReid #117): FDT sheet bare-Rytov kernel `sym(-Zeta·O)`, PEC-aware dressed-Rytov bilinear indexing (fixes previously-corrupt FSC fluxes on any geometry with PEC surfaces), lifted DSI/SRFlux PEC abort, surface-aware `UndoSCUFFMatrixTransformation`, OPFT sheet-term driven-mode gating, LATTICE+sheet rejection, analytic PvH validation; merged 2026-12-22 with the independent belgrad implementation (periodic home-cell stamp + `.byRegion` fix + deterministic-limit tests; see its merge addendum).
- [`complex-omega-audit-2026-12-06.md`](complex-omega-audit-2026-12-06.md) — Holomorphicity audit of `AssembleBEMMatrix` in complex Omega (prompted by QPMS Issue 027): `csqrt2` branch-flip convention, `MP_INTERP` non-holomorphicity, benign algorithm thresholds, PBC real-axis patches, the `SCUFF_TBLOCK_PATH` cache size-inversion bug, and the `BEMComplexOmega` Cauchy–Riemann unit test.
- [`svd-eig-gauge-portability-audit-2026-12-03.md`](svd-eig-gauge-portability-audit-2026-12-03.md) — Audit of SVD/eigensolver basis-gauge portability (prompted by QPMS Issue 029), cross-check against upstream issues, and related `libBeyn`/`LBWrappers` defects.
- [`upstream-issues-triage-2026-12-03.md`](upstream-issues-triage-2026-12-03.md) — Triage of open issues from `HomerReid/scuff-em` (excluding installation issues): bug/gap summaries, repro info, already-fixed status on `oc`, and live reproduction results.
- [`upstream-issues-batch8-2026-12-22.md`](upstream-issues-batch8-2026-12-22.md) — Eighth upstream-issue batch: **#171 fixed** (`scuff-ldos --HalfSpace --SkipBZIntegration` all-NaN: uninitialized `q2`, missing `k0` Jacobian, wrong on-axis `J1/qρ` limit; validated to ≤1.6e-6 vs the exact image method), **#141 verified resolved** (sphere T-matrix vs analytic Mie) **plus a `RWGGeometry` MESHPATH use-after-free fixed**, **#58/#243/#120 verified resolved** with new CTests (`ScuffLDOSHalfSpace`, `TMatrixSphere`, `ScuffNEQEPTrans`, `PECBeam1D`, `ScuffStaticPlates`), **`MutexLog` format-string double-expansion fixed**, #144 triaged as a non-manifold input-mesh defect, and a `filter-diff-to-db.py` symlink-robustness fix.
- [`upstream-issues-batch10-2026-12-25.md`](upstream-issues-batch10-2026-12-25.md) — Tenth upstream-issue batch: **#143 fixed** (`scuff-static --SaveMatrix`/`--LoadMatrix` factorized-BEM-matrix cache with content-hash geometry/material/substrate fingerprint; new `HMatrix` HDF5 string-dataset helpers), **#173 fixed** (native modern COMSOL `.mphtxt`/`.mphbin` reader — Mesh-object v2/v4, binary, entity-index MESHTAG selection, planar embedding, verified against deal.II's real COMSOL fixtures), plus pre-existing teardown fixes (InitEdgeList error-path state; RWGSurface/RWGGeometry ctor leaks under recoverable ErrExit).
- [`upstream-issues-batch9-2026-12-23.md`](upstream-issues-batch9-2026-12-23.md) — Ninth upstream-issue batch: **#29 fixed** (TaylorDuffy MFIE NaN is a genuine divergence → clean ErrExit; `TD_NMULLERC` C[3] typo; scale-relative Upsilon zero filter — fixes silently-zeroed PMCHWC/FIBBI coefficients on sub-30nm panels), **#242 fixed** (missing cache preload file no longer warns per the documented contract; errno on real failures; empty-cache round-trip `mallocEC(0)` misreport fixed), **#130 fixed** (`PointSource::GetFields` small-|kr| Taylor stabilization + exact finite imaginary dipole self-field at r=r0; ≤2.2e-15 vs mpmath; #57-class near-field DGF routes benefit), and the #243 `AmosBessel(|z|=0)` log-noise guard; #247 investigated (bit-deterministic `.pol`, guarded); #57 root-caused and fixed (three causes: `PointSource` cancellation via #130; empty-lattice `RWGGeometry` ctor crash + always-inf `AveragePanelArea`; and the decisive silent `--MaxEvals`-budget truncation of the BZ `--HalfSpace` reciprocal-lattice shell sum -- real parts ~32 % low at small z while imaginary/LDOS stayed exact -- now warns on exhaustion and is validated against the exact image method in `ScuffLDOSHalfSpace` part 4)., #24 not reproducible on the rebuilt issue-class geometry (new `ScuffTransmission` CTest; GBar sentinel abort now a named region diagnostic), #64 fixed (flux monitors auto-placed beyond the near field; calibration-verified), #139 reproduced with the reporter's original files and hardened (mesh-degeneracy guards + conjugate-stable LogFac + named contact error)
- [`qpms-integration-assessment-2026-11-07.md`](qpms-integration-assessment-2026-11-07.md) — Design assessment for embedding `libscuff` into QPMS (`scatspec`, hybrid VSWF+BEM `T`/`X`/`M`/`B` operators, API requirements).
- [`scuffem-bugreport-fixes-2026-11-08.md`](scuffem-bugreport-fixes-2026-11-08.md) — Fixes from QPMS integration testing (relative vertex-weld tolerance, `--Omega` unit docs, `SetErrExitHandler()`, `.TMatrix` precision, single-row `MatProp` tables).

## C++23 & Core Guidelines Modernization Workstream

- [`libscuff-stdlib-modernization-2026-12-05.md`](libscuff-stdlib-modernization-2026-12-05.md) — 2026-12-05 session: libscuff/libscuffSolver bare-new/delete containerization, GBarAccelerator + EquivalentEdgePairs + port-list ownership, string_view/std::string/std::filesystem sweeps, USE_PTHREAD-backend validation, clang-tidy toolchain-pin gotchas, and the standing *stdlib-over-custom-helpers* convention (user directive 2026-12-05).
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

- [`local/brute/`](local/brute/) — workstation `brute`: [`workstation-build-and-test-2026-12-03.md`](local/brute/workstation-build-and-test-2026-12-03.md) — three-build verification convention (`build-full` GSL+libGDSII ON / `build-min` all OFF, both gcc-13+OpenMP; `build-clang-pthreads` clang-23+Pthreads backend, all with sanitizers; intentionally divergent BLAS/LAPACK), `~/.local` dependency installs (GSL 2.8, PIC libGDSII, LLVM 23), toolchain shadowing and LSan/ptrace gotchas.
- [`local/belgrad/`](local/belgrad/) — workstation `belgrad`: [`workstation-build-and-test-2026-12-21.md`](local/belgrad/workstation-build-and-test-2026-12-21.md) — GCC 14.2 system toolchain, clang-tidy-22 ratchet with the `--gcc-install-dir=…/14` pin, standing `build/`+`build-asan/`+`build-dev/` trees.
- [`local/malakiitti/`](local/malakiitti/) — workstation `malakiitti` (batch-8/9 machine): [`workstation-build-and-test-2026-12-23.md`](local/malakiitti/workstation-build-and-test-2026-12-23.md) — pinned `/usr/bin/g++-13` (stale GCC 10.2.1 shadowing in `~/.local/bin`), clang-tidy gcc-install-dir pin, standing `build/`+`build-full/`+`build-min/`+`build-clang-pthreads/` trees, and the machine-wide `yama.ptrace_scope=2` LSan lockdown (run ASan app suites with `detect_leaks=0`).

---

## Conventions for Adding or Updating Notes

1. Name new notes `<topic>-YYYY-MM-DD.md` and add a one-line entry in the appropriate section above.
2. When a newer note supersedes an older reference, move the older one to a historical section (or add a pointer to the newer note).
3. Use paths relative to the SCUFF-EM repository root. For external git repositories, state the repository-relative path and where the repo can be obtained (e.g. its remote URL). Use local absolute paths only when relative paths do not make sense.
4. Machine-specific notes go into `ai_notes/local/<machine-name>/` (see the section above); never put machine-local facts into top-level notes.
5. Commit note changes using the `[ai_notes]` prefix.
