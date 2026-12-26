# libscuff / libscuffSolver stdlib & ownership modernization — 2026-12-05

Status: **session note; all sweeps landed and verified.**  Continues the
C++23 / Core Guidelines workstream
(`c++23-status-2026-10-27.md`, `core-guidelines-survey-2026-10-27.md`)
with the library core: `libs/libscuff` first, then `libs/libscuffSolver`.

## New standing convention (user directive, 2026-12-05)

**Wherever libhrutil — or any other custom helper — provides
functionality that the C++23 standard library also provides, prefer the
standard library at call sites.**  This applies to helper parts generally,
not only libhrutil.  Exemptions:

- Numerical micro-kernels (`Vec*`, `EqualFloat`, `expi`, `S2CD/CD2S`,
  …): no drop-in stdlib equivalent and the byte-for-byte numerical
  fidelity rule dominates.
- Case-insensitive comparisons: `strcasecmp`/`strncasecmp` stay (there is
  no stdlib case-insensitive compare; they are POSIX, not libhrutil).
- libhrutil's own helper *implementations* stay; only call sites convert.

## Commits (one focused sweep each; build + tests green per commit)

| Commit | Sweep |
| --- | --- |
| `15488dde` | **[libscuff] Delete dead BORTObject.cc** — not compiled by any CMake target, zero references tree-wide, and rotted beyond repair (`strncpy(dst, 100, src)` swapped-argument calls in its `.scuffgeo`-section parser). |
| `fb775103` | **[libscuff,libscuffSolver] Containerize bare new[]/delete[] scratch arrays** — `AssembleRHSVector.cc` (worker IF lists; the `USE_PTHREAD` dispatch kept and containerized, `pthread_create` failures now `ErrExit`), `GetFields.cc` (`ZRels`/`ks`, `RegionGBAs`), `PanelCubature.cc` (cubature scratch incl. the `ResultPP/PM/MP/MM` quadruple), `Visualize.cc` (per-vertex averaging vectors, Poynting `Values`, `make_unique`), `DSIPFT.cc`, the unreachable `#if 0` body in `GetDipoleMoments.cc` deleted, and `unique_ptr(new EquivalentEdgePairTable(...))` → `make_unique` (2018 assembly + libscuffSolver MOI). |
| `27199e0c` | **[libscuff] GBarAccelerator: unique_ptr interpolator members** — `I2D`/`I3D`/`Interp` → `unique_ptr` (NSDMIs, `make_unique`, boolean null tests); struct `new`-value-initialized (preserves `mallocEC`'s zeroing for partially-filled members such as `LBV` rows beyond `LDim`); `DestroyGBarAccelerator` = `delete GBA`; the deliberately-raw opaque factory API annotated `gsl::owner<>` per `libs/libhrutil/Owner.h` (the accelerator is embedded by bare pointer in libscuff's internal arg structs). Local Interp2D/3D tuning scratch RAII'd. |
| `b608b2f7` | **[libscuff] EquivalentEdgePairs: unique_ptr-owned sub-table** — `MasterTable` `void *` → `unique_ptr<EquivalentEdgePairSubTable>` (forward-declared in the installed header, out-of-line destructor kept for the incomplete type); per-thread branch tables → `vector<unique_ptr>`; `MergeEEPSubTables` no longer deletes the branch it merges (that side-effect predated the owning container).  **Ownership clarity only** — each branch table was already deleted exactly once via the merge; do not credit this commit with a leak fix. |
| `ea137a7b` | **[libscuff] string_view / std::string string handling** — four duplicated `strncpy/strrchr/strcmp/strcat` extension-append blocks in `Visualize.cc` → one `WithExtension()` helper using `std::string::ends_with` (exactly equivalent for single-dot extensions; no more 996/`MAXSTR-4` truncation, one variant of which could `strcat` onto a non-terminated buffer); duplicated log-level `strcasecmp` chains → file-local `LogLevelKeywordToConstant()` (behavior identical incl. warn/log branches); `MESH__` check → `starts_with`; FIBBICache/FIPPICache `LastFileName`/`PreloadFileName` → `std::string`; file-signature checks → fixed-length `memcmp` (fread'd buffers, NUL-termination not guaranteed); exact-equality `strcmp`s → `string_view`; stray upstream debug line `Log("I checked and: ...")` (printed on every cache dump) removed. |
| `8657849f` | **[libscuff] std::filesystem for file-name handling** — all libscuff `GetFileBase`/`GetFileExtension` call sites → `path::stem()`/`extension()` (libhrutil's functions stay for other modules).  Two latent defects fixed en route: GmshMeshReader's non-libgmsh stub tested `GetFileExtension(...) != nullptr`, which is always true (extension-less files now get the accurate "libgmsh backend not enabled" message); RWGSurface's mesh dispatch dropped the same class of unreachable null check.  GmshMeshReader's std includes hoisted out of `#ifdef HAVE_LIBGMSH` (the stub needs `<filesystem>`). |
| `dbedd83b` | **[libscuffSolver] port-list and cache ownership** — `RWGPortList::Ports`/`PortEdges` → owning `vector<unique_ptr>`; per-port `RWGPort::PortEdges` are explicit non-owning views; hand-written destructor gone; port structures are plain structs (the `using X = struct X {...}` C-isms gone); `ParsePortFile`/`ReadGDSIIPorts` return `unique_ptr<RWGPortList>`; `scuffSolver::PortList` → `unique_ptr`; `CachedPortCurrents` (`new cdouble[]` + memset) → `vector<cdouble>::assign`; `CachedIF` → `unique_ptr` via `make_unique<PlaneWave/PointSource>`; AddObject's mesh/material validation uses stack objects. |
| `fd2a6bb9` | **[libscuff] Fix UB in GBarAccelerator LDim==2 grid-spacing sampling** — pre-existing, compiler-dependent `ceil(NaN)` UB exposed by the first PeriodicNEQ run on the clang Pthreads build; fixed by mirroring the `LDim==1` branch's finite-and-positive fallback idiom (byte-for-byte neutral on every previously-passing path; PeriodicNEQ re-passes on `build-full`). |
| `ba864113` | **[libscuffSolver] std::string members and unique_ptr geometry** — `SolverName`, `SubstrateFile`, `Medium`, `scuffgeoFile`, `portFile`, `SubstrateLayers` values, and the four `sVec` (= `vector<char *>`!) mesh-property vectors → `std::string`/`strVec` (= `vector<string>`); all `strdup`/`free` pairs and the `mkstemp`+`vstrdup` dances replaced (mkstemp now writes into a local buffer and the `std::string` copies it); remaining `GetFileBase` call sites → `std::filesystem`; and `scuffSolver::G` → `unique_ptr<RWGGeometry>`, leaving the destructor with an empty body (only documentation). |

## USE_PTHREAD is a supported backend, not dead code

`AssembleRHSVector.cc`'s `#ifdef USE_PTHREAD` dispatch is reachable and
supported: `cmake/ScuffDependencies.cmake` exposes
`SCUFF_THREAD_BACKEND` ∈ {`OpenMP`, `Pthreads`, `None`} and the
`Pthreads` value defines `USE_PTHREAD` through `cmake/config.h.in`
(picked up via the file's `HAVE_CONFIG_H` include).  The path is correct
when compiled in: `pthread.h` included under the same ifdef;
`Threads::Threads` linked unconditionally; `AssembleRHS_Thread` has the
pthread signature; partitioning is a continuous edge counter with
`counter % NumTasks == nt`, so all `SetEntry` writes are disjoint.  The
2026-12-05 sweep kept the block, containerized its arrays, and added the
create-failure check.  Numerically validated: the **Mie golden suite
passes on a `SCUFF_THREAD_BACKEND=Pthreads` build** (821 s under ASan+UBSan
with clang; single-core-dominated because all `#pragma omp` sites compile
to serial code in that backend — expected, not a defect).

## First full-suite run on the Pthreads build surfaced a latent UB

Running PeriodicNEQ on `build-clang-pthreads` for the first time caught
a **pre-existing, compiler-dependent UB** in `CreateGBarAccelerator`'s
`LDim==2` branch: the grid-spacing samples can come out non-finite when
an Ewald evaluation vanishes identically at a sampling point (the
relative-error estimate is then 0/0), and the raw
`ceil(Lx / MinDelta[0])` conversions are UB on such values — under
clang's FP evaluation this geometry produces NaN where gcc does not, so
the gcc builds never saw it.  The session's GBarAccelerator commit is
uninvolved (diff inspection: no floating-point operation changed).
Fixed by mirroring the `LDim==1` branch's existing sanitization idiom
(finite-and-positive check with fallback, byte-for-byte neutral wherever
samples are finite) onto the `nx`/`ny`/`nRho` conversions and the
degenerate-`RhoMax` assignment.  **Golden verdict**: the timeout-free
standalone run
(`python3 tests/TestPeriodicNEQ.py build-clang-pthreads/bin/scuff-neq`)
**PASSED** on the clang+Pthreads build ("PeriodicNEQ regression tests
(1D & 2D LATTICE, OPFT, SRFlux, BZI)", zero UBSan errors) — the full
lattice/OPFT/SRFlux/BZI comparison validates the session's libscuff
changes on that backend.  Note PeriodicNEQ remains structurally slow
on the Pthreads backend (serial DSI assembly; its 900 s ctest
`TIMEOUT` property — which the `ctest --timeout` CLI default does not
override — is sized for the OpenMP builds); run it standalone as
`python3 tests/TestPeriodicNEQ.py build-clang-pthreads/bin/scuff-neq`
for a timeout-free golden comparison.

## Tooling findings (affect any clang-based tooling on such trees)

- **clang's GCC-toolchain detection can be skewed by `-I` flags.**  A TU
  whose compile command contains `-I<prefix>/include`, where `<prefix>`
  holds another GCC installation (on workstation `brute`: a stale GCC
  10.2.1 under `~/.local`), makes clang-tidy select that GCC's libstdc++
  — which is old/partial, so standard headers (`<set>`, `<complex>`) go
  missing.  The resulting broken AST then produces *bogus*
  `cppcoreguidelines-init-variables` warnings on perfectly initialized
  locals.  Fix: pass the toolchain pin as its own argument —
  `-extra-arg=--gcc-install-dir=/usr/lib/gcc/x86_64-linux-gnu/13`
  (a combined single `-extra-arg` string does not split).
- **`cppcoreguidelines-init-variables` misfires on locals typed as a
  `using`-alias of a `struct` tag** (e.g. `EquivalentEdgePairSubTable`,
  declared `using X = struct X {...}`): initialized locals are reported
  as uninitialized, and a loop over such a member can even trip
  `bugprone-infinite-loop`.  Workaround used: eliminate the alias-typed
  locals (go through the `unique_ptr` member directly) rather than
  NOLINTing; where a loop needs a local, take a reference of a plain
  type (`const ChildPairMap &`).
- The vendored cmatheval flex scanner uses the `register` storage
  specifier, an error (not warning) under clang in C++17+; gcc only
  warns.  Local clang builds need `-Wno-register` until/unless the
  generated scanner is excluded from the register check.

## Verification summary

- Per commit: all three trees build clean; fast suites
  (`UnitTests|TypedCli|Geometry|Spherical|MeshParser`) green on all
  three; clang-tidy ratchet (AGENTS.md recipe, clang-tidy 23 with the
  `--gcc-install-dir` pin) clean on changed lines in both the OpenMP
  and Pthreads compile databases; full CTest green on `build-full` and
  `build-min` (19/19, ASan+UBSan, `detect_leaks=0`) at commits 2, 3, 4,
  and 5 (5 verified per-test after ambient-load timeouts; see below).
- `build-clang-pthreads`: Mie golden suite passed post-sweep (821 s);
  fast suites green throughout; **PeriodicNEQ golden comparison PASSED**
  (standalone, timeout-free) after the GBarAccelerator UB fix — the
  lattice/OPFT/SRFlux/BZI paths validate the whole session's libscuff
  changes on the Pthreads backend.
- Final tree: `build-full`/`build-min` full CTest — 16/19 in-suite
  under heavy co-user load with the three timeout victims
  (`TMatrixCli` 77 s, `ScuffRF190` 43 s, `PeriodicNEQ` 396 s)
  re-verified passing individually, i.e. **all 19 pass**; the
  clang-pthreads tree builds clean and its fast suites pass (its
  full suite is load-starved — serial backend, see the lessons
  below).

## Process lessons from this session

- **Never rebuild while a test suite is running**: relinking
  `libscuff.so`/binaries under a running ctest produces instant
  loader-level failures that look like regressions (one such run here
  showed 9/19 "failures", all start-up failures of binaries being
  relinked).  Re-run the suite isolated before diagnosing.
- **Machine-level contention masquerades as timeouts**: a co-user's
  25-core job slowed every test ~2.4× and pushed three long tests past
  their per-test ctest timeouts on both builds simultaneously.  Check
  `uptime`/`ps` and re-run the suspect tests individually before
  treating timeouts as regressions (all three passed individually at
  42/74/351 s).

## Remaining / deferred

- `RWGGeometry::void **FIBBICaches` opaque boundary and the KBIMB-cache
  / TBlockIO documented `new HMatrix` exceptions (geometry-core pass).
- ~~`GetPFT(char *SurfaceLabel, char *Method)` and friends: const-correct
  the scuffSolver public API (separate API-modernization pass).~~
  **DONE 2026-12-27** — landed with the batch-11 #18 const pass, see
  `upstream-issues-batch11-2026-12-27.md`.
- libMDInterp's `USE_PTHREAD` blocks: same kept-not-deleted treatment
  when that module's turn comes; a full `SCUFF_THREAD_BACKEND=Pthreads`
  audit of all `#pragma omp`-parallelized paths is open (they are
  serial in that backend).
- The `EquivalenceEdgePairSubTable`-style `using X = struct X` idiom
  should be replaced by plain `struct X` declarations where touched.
