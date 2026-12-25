# Upstream-Issue Batch 10 (2026-12-25, machine `belgrad`)

Tenth batch of upstream-issue work, continuing the sequence in
[upstream-issues-triage-2026-12-03.md](upstream-issues-triage-2026-12-03.md).
Two issues resolved, plus two pre-existing teardown defects the new tests
exposed. Commits (in order): `5214ecdc` [libhmat], `4cb1c07d` [libscuff],
`1f4f48c1` [libscuff], `31c8ed5c` [scuff-static], plus the [ai_notes]
commit.

## #143 — BEM-matrix caching in `scuff-static` (FIXED)

Upstream discussion (2017): reporter simulates a 32-electrode ion trap,
computing fields with 1 V per electrode in turn; Homer Reid shipped the
in-run `--ExcitationFile` for this use case (already present here), but
the across-runs half — reassembling and re-factorizing the identical BEM
matrix on every invocation — remained open.

Design notes:

- The electrostatics BEM matrix depends only on the geometry, the
  surrounding regions' eps at Ω=0, and the substrate file (its
  contributions are added directly to the matrix by
  `AddSubstrateContributionsToBEMMatrixBlock` in
  `libs/libStaticSolver/StaticSolver.cc` — the substrate is NOT
  rhs-only). The fingerprint therefore hashes: `.scuffgeo` contents,
  contents of every referenced mesh file (via
  `RWGSurface::MeshFileName`/`MeshFileDir` resolution, replicated from
  `ParseMeshFile`), per-region `GetEps(0.0)` (re/im, FNV-1a — covering
  data-file materials exactly to the extent the static kernel sees
  them), substrate-file contents, and the matrix dimension. Content
  hashes only: moving the input tree does not invalidate the cache.
- `ReassembleBEMMatrix` always ends in `M->LUFactorize()`, so a saved
  matrix is always factorized; the #47 fix (pivot array persisted as
  `<Name>_ipiv` and restored by `ImportFromHDF5`) makes the loaded
  matrix directly usable with `LUSolve()`. `ImportFromHDF5(…, Init=false)`
  enforces storage-type and dimension match on the pre-allocated matrix.
- Static assembly writes each matrix entry exactly once (no OpenMP
  reductions anywhere in `StaticSolver::AssembleBEMMatrixBlock`), so
  save/load runs are bit-identical — pinned by the regression test.
- Dataset naming mirrors `--SolutionFile`: `BEMMatrix` + `_<GTC tag>`
  under `--TransFile`, one dataset (+ `_ipiv` + `_Fingerprint`) per
  transformation. Failures to load are hard errors printing both
  fingerprints (a stale cache must not silently reassemble).

New libhmat API (commit `5214ecdc`): `HMatrix::WriteHDF5StringDataset()`
/ `ReadHDF5StringDataset()` for the fingerprint metadata. Gotcha: on
HDF5 ≥ 1.10 `H5LTmake_dataset_string` writes a *scalar* dataset (rank
0, `H5Tget_size` = strlen), so the reader must not trust
`H5LTget_dataset_info` dims; it uses `H5Tget_size` ×
`H5Sget_simple_extent_npoints == 1` and null-terminates itself.
`ReadHDF5StringDataset(nullptr …)` must be guarded (the unit test
exercised exactly that null-out-param case).

## #173 — modern COMSOL mesh formats (FIXED)

COMSOL 4.x–6.x exports meshes as *object streams*: file version header
(`0 1`), tag/type length-prefixed string lists, then objects opened by
`0 0 1` + class string. A `Mesh` object holds version (2 or 4), sdim,
vertex count, lowest vertex index, coordinates, and per element type:
type-name string, nodes/element, element count, connectivity, and
(optionally) one geometric entity index per element; v2 additionally
stores parameter values and up/down pairs. `.mphbin` is the same token
stream in little-endian int32/float64 with strings as int32 code points.

Format sources used: the real COMSOL-exported files redistributed with
deal.II's test suite (`tests/grid/grids/comsol/`; vendored:
busbar_with_selections, mesh_example_intro, with/without_domain_geom_info
— see `tests/unit/ComsolTestData/README.md`), the FEconv Fortran reader
(`module_read_mphtxt.f90`, which pins the v2 section order:
elements → local_nparam → nparam → parameter records → entity indices →
up/down pairs), and AWS Palace's reader for the binary encoding.
meshio++'s format documentation (`loumalouomega/meshioplusplus`,
`doc/formats/mphtxt.md` / `mphbin.md`) is an excellent secondary summary.

Key parsing details (each bit below was learned the hard way):

- The element-type header is ONLY the length-prefixed type name:
  `3 tri # type name` means string("tri") — the `3` is the string
  length, not a leading count. (FEconv reads it into a dummy variable.)
- Binary strings are `int32 length` + `int32 code point` per char
  (4 bytes/char, not UTF-16).
- `# Geometric entity indices` count may be 0 (none present, e.g.
  deal.II's triangles_3d) or exactly the element count; anything else is
  malformed.
- Boundary elements' entity indices are 0-based (domains from 1) — the
  tag-selection default for index-less files is entity 0.
- COMSOL numbers quad corners in tensor order (x fastest): file entries
  (v0,v1,v2,v3) form the ring v0,v1,v3,v2 → split along v0–v3.
- tri2/quad2 (and higher orders) put corner nodes first → scuff reads
  the first 3/4 connectivity entries.
- "lowest mesh vertex index" is 0 in current files, 1 in old ones —
  subtract it; classic-layout exports are already 0-based in the
  existing `ParseComsolFile` (no rebasing there).
- `.mphtxt` dispatch tries the modern layout first and only falls back
  to the classic parser when NO Mesh object was recognized; once modern
  content is seen, a content error must not be retried as classic (the
  classic parser would misparse the same bytes — the first test draft
  caught this via the classic parser's "mesh tagging not supported"
  warning leaking into a modern-file tag error).
- Volume-mesh-only files (busbar-style tet meshes: their `tri` blocks
  are interior boundary faces) are parsed fine; merging all tris into
  one surface is then honestly non-manifold, while per-entity-index
  selection (`MESHTAG`) yields valid patches — verified for 4 of the
  busbar's 43 groups.

## Pre-existing defects exposed and fixed (commit `4cb1c07d`)

1. `RWGSurface::InitEdgeList()` error paths left `NumEdges>0` with a
   null or partially-filled `Edges` array → the destructor dereferenced
   null / freed garbage for ANY surface failing edge validation. All
   five error paths now go through a `Fail()` lambda that frees the
   RWGEdge objects through an `AllEdges` vector (the BC pass rechained
   them via `Next`, so the linked lists alone are unreliable), frees all
   temporaries, and resets member state.
2. The #139 degenerate-panel guards `ErrExit()`ed from inside the
   `RWGSurface` ctor; under a recoverable ErrExit handler the throw
   skips ctor cleanup → leaks. They now use the ctor's ErrMsg contract;
   the `RWGGeometry` ctor deletes the failed surface (freeing its
   ErrMsg string BEFORE ErrExit — the message raw pointer would
   otherwise leak since nothing runs after the throw) and a `CtorGuard`
   releases surfaces/regions/substrate/GeoFileName allocated before the
   throw, mirroring `~RWGGeometry`. Post-parse-loop ErrExit points
   remain uncovered (no in-tree path reaches them; noted in code).

The batch-9 `Geometry` ASan run on `malakiitti` missed these because
that machine's `yama.ptrace_scope=2` lockdown forces
`detect_leaks=0`; on `belgrad` the unit set runs with leak detection on.

## Verification

- `build/` (gcc-14, RelWithDebInfo): fast set (UnitTests, TypedCli,
  Geometry, Spherical, MeshParser, Beyn) + affected regressions
  (ScuffStatic, ScuffStaticPlates, TransFile, TMatrixSphere,
  ScuffLDOSHalfSpace, PECBeam1D, ScuffTransmission) — 13/13 green.
- `build-asan/`: unit set with `detect_leaks=1` (MeshParser, UnitTests,
  Geometry, TypedCli) 4/4; app set with `detect_leaks=0` (ScuffStatic,
  ScuffStaticPlates, TransFile, TMatrixSphere, ScuffLDOSHalfSpace,
  PECBeam1D, ScuffTransmission, MultiFieldPFT, ScuffNEQPlotFlux) 9/9.
- clang-tidy-22 changed-lines ratchet (gcc-install-dir=/14 pin) on all
  touched `.cc` files: 0 warnings. (No clang-tidy-18 on this machine;
  per the belgrad note the 22 run is the approximation.)
- New/extended CTests: `MeshParser` (+~60 checks), `UnitTests`
  (hmatrix string datasets), `ScuffStatic` (parts 4 & 5).
- build-dev not rebuilt this session (no dev-program-facing API
  changes; libhmat gained only new static methods).
