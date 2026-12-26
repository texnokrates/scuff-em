# Upstream-Issue Batch 11 (2026-12-27, machine `brute`) — #18 const-correctness pass

Eleventh batch of upstream-issue work, continuing the sequence in
[upstream-issues-triage-2026-12-03.md](upstream-issues-triage-2026-12-03.md).
This batch lands the remaining public-API const-correctness work for
issue #18 (upstream) — the "separate API-modernization pass" that was
explicitly deferred in
[libscuff-stdlib-modernization-2026-12-05.md](libscuff-stdlib-modernization-2026-12-05.md)
("GetPFT(char *SurfaceLabel, char *Method) and friends: const-correct the
scuffSolver public API").

## Commits

| Commit | Scope |
| --- | --- |
| `7b372dbc` | **[libhmat] const read-only accessors** |
| `5a88647e` | **[libscuff] const API parameters + pure-read methods** |
| `c87e06d3` | **[libscuffSolver] const public API (#18 backlog item)** |
| (this note) | **[ai_notes]** |

## What landed

### libhmat
- `HVector::GetEntry`/`GetEntryD` → `const`; `HVector::Copy(const HVector *)`;
  free `Concat(const HVector *, const HVector *)`.
- `HMatrix::GetEntryD` → `const` (was the only non-const entry getter left;
  `GetEntry` was already const); `GetTrace`/`GetTraceD` → `const`;
  new `GetColumnPointer(size_t) const` overload returning `const void *`
  (the mutable overload is still chosen for non-const objects, so existing
  `(double *)GetColumnPointer(...)` cast-through-pointer callers are
  unaffected).
- Whole `GetEntries` family (`GetEntriesD`/`GetEntries` ×2 each,
  `ExtractEntries`, worker `DoGetEntries`) → `const` — they read the matrix
  and write only caller-owned buffers.
- `SMatrix::GetNNZ`/`isNZ`/`GetEntry`/`GetEntryD` → `const`.
- Deliberately NOT const: `HMatrix::GetNorm` (lazily reallocates its
  internal LAPACK workspace — would need `mutable` members; documented
  here as the known blocker), `SMatrix::GetRow` (hands out writable
  pointers into internal storage — logical-const violation), the
  `HVector::Dot` family (BLAS prototypes take non-const buffers;
  const-correcting them needs `const_cast`s at the Fortran boundary).

### libscuff
- `RWGSurface` ctors: `char *Keyword` / `char *pLabel` params → `const char *`
  (three entry points).
- `RWGGeometry`: `GetDimension`/`GetRegionByLabel`/`GetSurfaceByLabel`/
  `CheckGTCList` → `const` methods; `ProcessMEDIUMSection`/
  `ProcessLATTICESection` `char *FileName` → `const char *`; the two
  `GetPlaneWaveAmplitude(..., char *RegionLabel, ...)` variants →
  `const char *` (the `PlaneWave` ctor already takes `const char *`).
- Free API: `CreateFIBBICache(const char *)` (+ the internal
  `FIBBICache(const char *)` ctor), `CheckLattice(const HMatrix *)`,
  `CountCommonRegions(const RWGSurface *, const RWGSurface *, ...)`
  (reads only `RegionIndices`/`IsPEC`).
- `RWGSurface::GetEdgeByIndex` → `const`; `GTransformation::IsIdentity` /
  `IsIdentical` → `const`, `IsIdentical`'s pass-by-value `GTransformation`
  parameter → `const GTransformation &` (no in-tree callers; kept for
  embedders).
- Known blockers for const-ing the field/BEM evaluation methods
  (`GetFields`, `GetRFMatrix`, `AssembleBEMMatrix*`, `EvalSourceDistribution`,
  `Contains`, ...): they mutate the `EpsTF`/`MuTF`/`StoredOmega` cache
  (`UpdateCachedEpsMuValues`), lazily build the kd-tree (`InitkdPanels`),
  or fill FIBBI/TBlock caches. Making them `const` would require
  `mutable`-decorating the cache members — a semantic decision (and an
  ABI/layout change for embedders like QPMS) left for its own pass, not
  folded into this mechanical one.

### libscuffSolver (the deferred item)
- `scuffSolver::SetMediumMaterial`, `GetPFT`, `GetPFTMatrix`,
  `ProcessEPFile`, `ProcessFVMesh`, `PlotRFFields(..., OutFileBase)` —
  all `char *` string params → `const char *`.
- `ReadyToPostprocess()` → `const`.
- `ParsePFTString` → file-local (`static`); it was never declared in any
  header and has no other users.
- `ProcessEPFile`/`ProcessFVMesh` default-name construction rewritten to
  snprintf into the local buffer first, then point the (now `const
  char *`) parameter at it — previously the code pointed the parameter
  at the local buffer and wrote *through the parameter*, which cannot
  compile once the parameter is `const char *` (and is the fragile
  pattern generally: the write target depends on whether the caller
  passed a name). Output names unchanged, byte-for-byte.
- `GetRhoMinMax` (both overloads) and `GetRzMinMax` →
  `const RWGGeometry *` (+ `const HMatrix *XMatrix` for `GetRzMinMax`).

## Verification

- `build-full`/`build-min` (gcc-13, ASan+UBSan): both trees build clean;
  fast set (`UnitTests|TypedCli|Geometry|Spherical|MeshParser|Beyn`)
  6/6 on each; targeted app regressions exercising the touched APIs
  green on `build-full`: `ScuffRF`, `ScuffRF190`, `ScuffRFSubstrate`
  (the scuff-rf substrate-mode path calls `scuffSolver::ProcessEPFile`
  /`ProcessFVMesh`/`GetZMatrix`), `ScuffStatic`; `ScuffRF`+`ScuffStatic`
  on `build-min`.
- `build-clang-pthreads` (clang-23, Pthreads backend, ASan+UBSan):
  incremental rebuild clean; fast set 6/6 (105 s wall, serial-OMP
  backend as usual on this tree).
- All 14 edited/affected TUs `-fsyntax-only` clean with both compile DBs.
- clang-tidy-23 changed-lines ratchet (`clang-tidy-diff.py` from
  `~/.local/share/clang/`, `--gcc-install-dir=/usr/lib/gcc/x86_64-linux-gnu/13`
  pin per the machine notes) on the uncommitted diff via
  `filter-diff-to-db.py build-full`: **0 warnings**.
- Full CTest suite on `build-full`: **32/32 passed** (1551 s wall at
  `-j 6`, ASan+UBSan, `SCUFF_TEST_OMP_THREADS=20`; the long-tail tests
  `PeriodicNEQ` 325 s and `ScuffCaspol` 1551 s — which is also the wall
  time, i.e. it ran alone at the end — both green).
- No numerical behavior changes: all conversions are compile-time
  qualifiers; the only code-shape change (`ProcessEPFile`/`ProcessFVMesh`
  default-name construction) produces byte-identical names.

## Remaining for #18

- `mutable`-cache decision for the RWGGeometry/RWGSurface evaluation
  methods (see blockers above).
- `IncField::RegionLabel` is still a raw `char *` member (`SetRegionLabel`
  takes `const char *` already); converting the member to `std::string`
  is a libIncField ownership pass, same backlog style as the
  `GTComplex::Tag` note in `GTransformation.h`.
- libhrutil/libhmat file-IO method families (`ImportFrom*`) stay
  non-const by design (they mutate the container).
