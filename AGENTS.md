# AGENTS.md — Instructions for AI Agents Working in SCUFF-EM

This repository contains the modernized CMake + C++23 fork of SCUFF-EM (active development branch: `oc`; main branch: `mmn_master`).

## 1. Read `ai_notes/` First (Avoid Re-Exploring)

Before doing broad codebase exploration, read [`ai_notes/README.md`](ai_notes/README.md) to find the relevant architecture references, workstream status, and prior assessments. In particular:

- [`ai_notes/build-and-repo-architecture-2026-12-02.md`](ai_notes/build-and-repo-architecture-2026-12-02.md) — build system, CMake options, dependencies, CI jobs, test suite, and mesh-reading layout.
- [`ai_notes/c++23-status-2026-10-27.md`](ai_notes/c++23-status-2026-10-27.md) — C++23/Core Guidelines modernization status and backlog.
- [`ai_notes/clang-tidy-ci-fix-2026-11-08.md`](ai_notes/clang-tidy-ci-fix-2026-11-08.md) — `.clang-tidy` ratchet setup and clang-18 vs clang-22 details.
- [`ai_notes/msh4-and-libgmsh-assessment-2026-12-02.md`](ai_notes/msh4-and-libgmsh-assessment-2026-12-02.md) — MSH v4 native reader and optional `libgmsh` backend design.
- [`ai_notes/qpms-integration-assessment-2026-11-07.md`](ai_notes/qpms-integration-assessment-2026-11-07.md) — `libscuff` embedding architecture for QPMS.

### Maintaining `ai_notes/`

`ai_notes/` is the shared cross-session knowledge base (accessible to any agent or human without harness-specific memory):

- Record reusable exploration findings, design decisions, assessments, gotchas, and verification results in dated markdown files (`ai_notes/<topic>-YYYY-MM-DD.md`).
- Keep [`ai_notes/README.md`](ai_notes/README.md) organized and up-to-date whenever adding, superseding, or updating notes, and update status / "Remaining work" sections of existing notes as tasks land.
- **Paths in notes:** prefer paths relative to this repository root so notes stay valid in clones elsewhere. When referring to files in another git repository, give the path relative to that repo's root and state where the repo can be obtained (e.g. its git remote URL). Use local absolute paths only when relative paths do not make sense.
- **Machine-specific notes:** notes that apply to a single build machine (toolchain quirks, locally installed dependencies, per-machine build/test conventions, environment divergences) live in a per-machine subdirectory, `ai_notes/local/<machine-name>/` (e.g. `ai_notes/local/brute/`). Notes there may freely contain machine-local paths, commands, and recipes. Everything under `ai_notes/local/` is understood to be machine-local; the top-level `ai_notes/` namespace must stay machine-independent — absolute paths and machine-specific install recipes do not belong there (this strengthens the paths rule above for all top-level notes).
- Commit note changes in the established `[ai_notes]` commit-message style.

## 2. Build, Test, and Static-Analysis Commands

CMake (>= 3.20) is the sole build system (Autotools and SWIG/Python bindings were removed). Standard local build directories (if present): `build/` (RelWithDebInfo), `build-dev/` (`SCUFF_BUILD_DEV_PROGRAMS=ON`), `build-asan/` (`SCUFF_ENABLE_SANITIZERS=ON`). `compile_commands.json` is exported automatically.

```bash
# Configure & build default RelWithDebInfo
cmake -S . -B build -DCMAKE_BUILD_TYPE=RelWithDebInfo
cmake --build build -j "$(nproc)"

# Fast unit tests (~5s total) vs full CTest suite (24 tests, ~5 min at -j 2
# on a 6-core desktop with the default SCUFF_TEST_OMP_THREADS=2)
ctest --test-dir build --output-on-failure -R '^(UnitTests|TypedCli|Geometry|Spherical|MeshParser|Beyn)$'
ctest --test-dir build --output-on-failure -j 2

# The Mie/Fresnel reference data is tied to the scripts' sampling (tests/Mie/OmegaFile,
# --ThetaPoints in tests/Fresnel/TestFresnel.sh).  If you change the sampling,
# regenerate the reference files with the current build and matching thread count:
#   PATH=build/bin:$PATH CHECKSCUFFDATA=build/bin/CheckSCUFFData OMP_NUM_THREADS=2 \
#     bash tests/Mie/TestMie.sh --reference        # run from a scratch dir with the inputs
# and copy the generated reference/ files back under tests/{Mie,Fresnel}/reference/.

# ASan + UBSan + LSan on unit tests
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 \
  ctest --test-dir build-asan --output-on-failure -R '^(UnitTests|TypedCli|Geometry|MeshParser)$'

# Optional libgmsh C-API backend (default OFF)
cmake -S . -B /tmp/scuff-build-gmsh -DSCUFF_WITH_GMSH=ON
```

### `clang-tidy` Changed-Lines Ratchet

CI (`.github/workflows/cmake.yml`) lints changed lines in DB-resolvable `.cc` files using `.clang-tidy` (0 warnings expected on changed lines; CI runs clang-tidy 18 on Ubuntu 24.04 while newer workstations may have clang-tidy 22 — keep changed lines clean under both):

```bash
GCC_INC=$(g++ -print-file-name=include)
git diff -U0 origin/mmn_master...HEAD -- libs/ applications/ tests/ \
  | python3 .github/scripts/filter-diff-to-db.py build \
  | clang-tidy-diff-22.py -p1 -path build -clang-tidy-binary clang-tidy-22 \
      -extra-arg="-isystem$GCC_INC" -quiet
```

## 3. Coding Conventions & Guardrails

- **Standards:** C11 (`CMAKE_C_STANDARD=11`) and GNU C++23 (`SCUFF_CXX_STANDARD=23`). Sources that are effectively C may be kept or converted to plain C with thin C++ wrappers.
- **ISO C++ Core Guidelines:**
  - Prefer `std::unique_ptr` and `std::vector` for heap ownership; annotate unavoidable raw owning pointers with `gsl::owner<T *>` (`libs/libhrutil/Owner.h`).
  - Provide default member initializers (NSDMIs) on structs/classes, delete copy operations on owning types, and split allocating/filling APIs into separate overloads (returning `std::unique_ptr<T>` vs taking `T &`).
  - Keep public headers free of `using namespace std;`.
  - All CLI apps use the typed CLI11 wrapper in `libs/libhrutil/ScuffCLI.{h,cc}` (legacy `ProcessOptions`/`ProcessArguments` were removed).
  - `ErrExit()` is overridable via `SetErrExitHandler()` (`libs/libhrutil/libhrutil.h`) for library embedders (e.g. QPMS); avoid throwing exceptions inside numerical kernels.
- **Minimal churn & numerical fidelity:**
  - Do not perform wholesale formatting or `modernize-*` sweeps on untouched legacy code.
  - Keep numerical kernel outputs byte-for-byte identical unless fixing a documented defect (note: OpenMP assembly can vary slightly run-to-run).
  - Every `NOLINT(...)` comment must list explicit check names and a brief rationale.
- **Copyright headers:** in new files, use `Copyright (C) <year> M. Nečada` (or omit the copyright line). Never copy Homer Reid's `2005-2011` copyright line into newly created files.
- **Build-target hygiene:** verify that every modified or newly added source file is actually compiled by a CMake target, and rebuild `build-dev/` after library API changes. `applications/scuff-cas2D/` is dormant/unbuilt — leave it alone unless explicitly asked to revive it.
- **Commits:** small, focused commits in `[area] summary` style (e.g. `[libscuff] ...`, `[cmake] ...`, `[ai_notes] ...`). **Commit automatically:** once a unit of work is complete and verified (build/tests/lint green), commit it locally during the same session without asking for pre-approval; split unrelated concerns into separate commits. Never push — pushing happens only on an explicit request.
