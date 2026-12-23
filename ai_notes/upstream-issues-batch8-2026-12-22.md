# Upstream issues batch 8 — 2026-12-22 (machine `malakiitti`, branch `oc-brute`)

Continuation of the `HomerReid/scuff-em` issue campaign documented in
`upstream-issues-triage-2026-12-03.md` (see that file for the running
status table; this note records the eighth batch). All work follows the
standing stdlib-over-custom-helpers / Core-Guidelines convention from
`libscuff-stdlib-modernization-2026-12-05.md` in every touched line.

## #171 — `scuff-ldos --HalfSpace` all-NaN DGFs — FIXED (2 commits)

Issue: `scuff-ldos --geometry <empty> --EPFile ... --HalfSpace File_Silver.txt
--SkipBZIntegration` wrote `.DGFs` files with all values `nan`
(<https://github.com/HomerReid/scuff-em/issues/171>). Reproduced live
on `build-full` (all components `-nan`; `--GroundPlane` on the same
points was fine).

Root causes in `applications/scuff-ldos/AnalyticalDGFs.cc`
(the polar-coordinate half-space Sommerfeld integral):

1. **Uninitialized `q2` in the polar branch** — the `Polar` branch set
   only `qMag`, never `q2`; the subsequent `qz2 = k0*k0 - q2` read a
   garbage stack value (NaN propagation). Primary NaN source.
2. **Missing `dqMag/du` Jacobian factor `real(k0)`** in both polar
   sub-integrals (propagating `qMag = k0·u`, evanescent
   `qMag = k0/(1-u)`): the u-substitution Jacobian was `1` and
   `1/(1-u)²` respectively, silently dropping a factor `k0` from the
   whole scattered DGF.
3. **Wrong `lim_{z→0} J1(z)/z = 0` instead of `J0(0)/2`** at `qRho=0`
   (on-axis evaluation points, i.e. the standard LDOS case): zeroed the
   in-plane TE tensor entry `Sin2` (and broke `ρ=0` isotropy); the
   error partially cancelled in `Cos2` for the fallback `x̂=1` direction,
   which is why GExx looked right while GEyy was garbage.

En route (touched-code modernization): removed the stray unconditional
`/tmp/ADGFs.log` debug block (hard-coded machine path + unchecked
`fopen` into a file-static global); `using X = struct X` → plain
struct; the `static reallocEC` quadrature buffers → `std::vector`;
`new MatProp` → `unique_ptr`; unchecked `vfopen` output → checked RAII
`unique_ptr<FILE, int(*)(FILE*)>` (same idiom as #234/#155);
`GetFileBase` → `std::filesystem::path::stem()`; dead `#if 0`
`GetVacuumDGFs` (rotten beyond repair, references removed members)
deleted; `memset` on `cdouble` → `std::fill` (also kills a
`-Wclass-memaccess` warning).

Validation (all tolerances at `--RelTol 1e-7 --AbsTol 1e-11`):
- **PEC half-space vs exact image method**: with `--HalfSpace PEC
  --SkipBZIntegration`, all 18 DGF components and both LDOS columns
  match the `--GroundPlane` (image-source, `PointSource`) output at
  four heights × two frequencies to **≤1.6e-6 relative** — a fully
  independent implementation of the same physics (fixes 2's factor
  `k0` is pinned by this: without it everything is off by Ω; fix 3 is
  pinned by GExx=GEyy and the imag parts at small z).
- **Lossy metal quasi-static limit**: `CONST_EPS_-13+0.4i` gives
  `Im tr G^scat = Im[(ε-1)/(ε+1)]/(32πz³)` at `z=0.001, Ω=2` to
  4 significant digits, with positive (enhancing) electric LDOS and
  restored in-plane isotropy.
- New CTest `ScuffLDOSHalfSpace` (3 parts: image-method match,
  quasi-static limit, issue's empty-geometry command shape).
- The periodic `GetHalfSpaceDGFs_BZ` (Cartesian) path is behaviorally
  untouched (the polar-only fixes cannot affect it; buffers identical
  semantics).

Commits `4d14043c` (fix) + `ee21b030` (test).

## #141 — `scuff-tmatrix` constant-factor discrepancy — VERIFIED FIXED (+1 real bug found)

Re-checked the issue's scenario (dielectric sphere, ε=3, R=1, Ω=6/k=6,
ℓ≤3) against the closed-form Mie T-elements documented in
`doc/docs/applications/scuff-tmatrix/scuff-tmatrix.md` (computed with
an independent Python implementation of the manual formulas; these
reproduce the issue's "analytic" values digit-for-digit).
On `oc` the diagonal entries agree to mesh-convergence accuracy
(0.3–5 % on the 1362-edge gmsh sphere at Ω=6; ≤4 % at Ω=2; errors
shrink with mesh refinement), and the reported **−k/4 factor is
absent** (2018 value 1.45−0.27i vs analytic −0.965+0.183i; we return
−0.963+0.188i). The earlier exterior-medium-impedance fix `890899eb`
landed the correction; no further code change required.

Regression: new CTest `TMatrixSphere` (generated 1280-panel icosphere,
relative `MESHPATH` subdir, analytic comparison at Ω=2 with 0.15
tolerances + off-diagonal smallness). Verified to pass; guards the
normalization end-to-end.

**New defect found while verifying (fixed):** `RWGGeometry`'s
`.scuffgeo` parser strdup'd `fopenPath`'s reused thread-local `Dir`
buffer into `GeoFileDir`, used it once for the implicit
`<geo>/../mshFiles` mesh path, **freed it**, and then dereferenced it
again for every relative `MESHPATH` section — heap-use-after-free
(ASan-abort; silent UB in plain builds) for any geometry of the form
`MESHPATH <relative-dir>` (extremely common, e.g. every
`examples/GetTMatrix`-style layout). Fixed with a `std::string` copy
alive for the whole parse (also removes the `strdup/free` pair).
Commits `808e3bd9` (fix) + `1f99b13c` (test).

## #58 — `scuff-neq --EPFile` vs `.trans` displacements — VERIFIED FIXED + regression

Upstream fix: 1c3310a (2015) untransforms evaluation points in the
inside-surfaces test; the branch carries it (`PointInObject.cc`
`GetRegionIndex` is transform-aware; `GetSRFluxTrace` evaluates at
world coordinates against transformed geometry). The #117/#245
reworks (surface-aware `UndoSCUFFMatrixTransformation`,
dressed-Rytov indexing) are the same machinery this issue touches, so
an end-to-end guard was worth adding regardless.

New CTest `ScuffNEQEPTrans`: two lossy spheres (ε=4+0.3i, R=1,
centre-gap 4, Ω=1) placed (a) both directly via `.scuffgeo
DISPLACED` vs (b) sphere 2 moved by `--TransFile`; compares
- `SIFlux` rows for all 4 (source,dest) pairs, all 8 columns,
  relative to the row's dominant column (torque/force densities of
  this geometry are exactly zero and sit at the OpenMP noise floor),
- `SRFlux` maps point-by-point on a 8×8 midplane grid,
- cross-flux power reciprocity `P(1→2)=P(2→1)` in both routes.

Verified green on `build-full` and `build-min` (ASan+UBSan).
Commit `01414c0e`.

## #243 — 1D-periodic PEC beam all-NaN E-fields — NO LONGER REPRODUCES

Ran the reporter's exact inputs (their `Issue` repo:
`RoundedBeamUnitCell.msh/.scuffgeo`, `ObservePoints.txt`;
`--Lambda 1 --pwDirection 0 0 -1 --pwPolarization 1 0 0`) on
`build-full` (ASan+UBSan): exit clean, all 171 rows of the
scattered/total `.EP` files finite, smooth along the ray,
|E_scat| ~ 0.1. The NaN regime was the 1D Ewald separation-parameter
overflow, already cured by the #218 fixes (`GetRLBasis` E-floor/
`EOpt` cap, lossy-`k` `GFullTwiddle1D` branch, vectorized
`RhoPoints`) — triage's note 2c suspected exactly this.
Observation (not changed): every run prints
`warning: error in AmosBessel(K,|z|=0) (ierr=1)` — the 1D K-Bessel
branch is probed with `|z|=0` (Rho·E grid probes) and AmosBessel
warns but the caller path remains finite (result array zero-init from
#218). Cosmetic log noise; a proper guard would change no numbers.
Regression: new CTest `PECBeam1D` vendors the reporter's 31 KB mesh
(`tests/RoundedBeamUnitCell.msh`) and asserts finite nonzero EP
fields + PEC PFT physics (PAbs≈0, PScat>0) — see verification below.

## #120 — `scuff-static` parallel plates "shifted potentials" — NO LONGER REPRODUCES (residual was physics, not a bug)

Ran the reporter's exact repro (`winger/scuff-em-parallel-plates`,
gmsh 9.5 `-clscale 0.1` and `0.02`): the headline symptom — plates
reading 1.000120 V / 2.020082 V, midpoint 1.428543 V, i.e. a
**constant +1.0 offset** — is absent on this branch: the 0 V plate
interior reads 9e-5 (coarse) / −2e-4 (fine), the 1 V plate reads
1.0203 / 1.0015. Midpoint ≈0.42–0.43 matches the reporter's
1.4285−1.0 exactly: it is *not* a defect — two finite isolated
plates at 0 V/1 V against a V→0 far field carry net charge, which
legitimately breaks the naive `V(y)=1−V(−y)` mirror symmetry (that
map inverts the far-field reference; the probe confirms
Φ(+2y)≠1−Φ(−2y) consistently with a positive net charge).
Regression: new CTest `ScuffStaticPlates` vendors the reporter's
coarse plate mesh (`tests/ParallelPlates.msh`) and guards the
conductor readback (|V₀|, |V₁−1| < 0.05), axis monotonicity,
and far-field decay. — verification below.

## `MutexLog` format-string double expansion — FIXED (+unit test)

Every ASan app run (scuff-neq, scuff-static, …) printed
`AddressSanitizer: WARNING: unexpected format specifier in printf
interceptor: % (`. Root cause: `MutexLog()` (libs/libhrutil) expands
its varargs into `buffer` and then called `Log(buffer)` — which runs
`COMPLETE_VARARGS` again, i.e. treats the *already-expanded message*
as a printf format. `LogPercent`'s `"...%%..."` escapes become a
literal `%` on the first expansion and a dangling format specifier on
the second (glibc prints it by luck; `%n`/`%s` in user-derived
message text would be memory corruption — same class as the
`ErrExit("%s")` hardenings in #155). Fix: `DoLog(false,true,buffer)`
under the mutex (buffer is final text; also keeps the file write
inside the lock, which `Log()`'s own path did anyway). New unit test
`mutex log` (TestMain.cc) writes a `%%`-containing line through
`MutexLog` and asserts the log file content. Rebuild verified: the
ASan warning no longer appears in scuff-static runs and all outputs
are byte-identical.

## #96 — multi-material junctions in `scuff-neq` — TWO real bugs fixed in the half-RWG path

Attempted the canonical MMJ model (per `doc/docs/reference/Geometries.md`
section 2: two open half-shells + shared interface face + a closed
counterpart slab, `SCUFF_HALF_RWG=1`). Two sanitizer-visible defects
surfaced; both fixed:

1. **Null-pointer `memcpy` in `RWGSurface::InitRWGSurface`** — for any
   fully closed surface, `InitEdgeList`'s `mallocEC(NumTotalEdges -
   NumEdges == 0)` returns `nullptr` for `HalfRWGEdges`, and the
   `SCUFF_HALF_RWG` promotion block unconditionally ran
   `memcpy(Edges+NumEdges, HalfRWGEdges, 0)` → UBSan
   "null pointer passed as argument 2 ... declared to never be null"
   for every geometry mixing junction shells with closed bodies
   (i.e. essentially every MMJ model of the #96 type). Fixed by
   guarding the promotion block on `NumHalfRWGEdges > 0`.
2. **Double-free at teardown** — the promotion *copies* the half-RWG
   edge pointers into the `Edges` array (bumping `NumEdges`) while
   `~RWGSurface` then freed both `Edges[0..NumEdges)` and
   `HalfRWGEdges[0..NumHalfRWGEdges)`: every promoted edge was freed
   twice at exit (ASan `attempting double-free`), for any non-periodic
   `SCUFF_HALF_RWG` run regardless of MMJs. Fixed by making the
   promotion a move: with `UseHRWGFunctions` the `Edges` array owns
   the promoted objects and the destructor skips the `HalfRWGEdges`
   element loop (the array itself is still freed).
3. **`malloc`/`delete` mismatch on MMJ records** —
   `DetectMultiMaterialJunctions` allocates `MMJData` via `mallocEC`
   (POD struct) but `~RWGGeometry` released it with `delete` →
   ASan `alloc-dealloc-mismatch` at teardown for every geometry with
   detected junctions. Fixed to `free`.

Notes on scope:
- `UseHRWGFunctions` is opt-in via `SCUFF_HALF_RWG`; all ctest
  applications except the new `ScuffNEQMMJ` run with it off, so the
  fixed paths were dead in the existing suite — which is why these
  survived until now.
- The straddler machinery (`AddStraddlers`) assumes it owns
  `HalfRWGEdges` (it defragments/replaces the array and re-appends
  paired edges into `Edges`/`NewEdges`); combining LATTICE with
  `SCUFF_HALF_RWG` remains conceptually tangled (indices and EI
  overwrite order). The destructor guard is safe for that case too
  (possible leak, no double-free), but periodic+HRWG is not a tested
  combination.
- Verification (`build-full` ASan+UBSan, GRID=1 model, 4 junction
  lines): the full HRWG pipeline (assembly → dressed-Rytov → EMTPFT,
  four source cycles) now completes with zero sanitizer findings
  (before: three teardown bugs above); all 16 `SIFlux` rows finite.
  New CTest `ScuffNEQMMJ`.
- **OPEN remnant (the numerical core of #96):** two-body reciprocity
  of the EMTPFT spectral PAbs densities is violated by ~2.2e-1
  relative between the junction slab (S1∪S2∪S3) and the facing slab
  S4 (ΣᵢP(i→4)=1.19e-4 vs ΣᵢP(4→i)=9.25e-5), whereas an equivalent
  non-junction two-closed-box control geometry satisfies it to 7e-7.
  The half-RWG promoted basis functions are not consistently
  accounted in the per-surface edge/KN slot layout and bilinear/DR
  indexing (the same machinery the #117 PEC-slot fix addressed for
  IsPEC surfaces; promoted edges behave as a third case: one K-slot
  per edge like PEC, but on dielectric-material surfaces). The test
  asserts bounded asymmetry (<0.4) as a regression ceiling and
  records the measured value; lifting it to the non-junction
  precision requires half-RWG-aware flux bookkeeping — follow-up.
- The reporter's exact 2016 geometry/OPFT NaN is not reproducible
  from the issue files (geometry not attached); the OPFT/DSI
  machinery has since been reworked wholesale (#217/#245/#117).

## Tooling finding — `filter-diff-to-db.py` vs symlinked home

On this machine the repo is reached via `/u/46 → /m/home/home4/46`,
but the compile DB stores the configure-time path. The filter's
`os.path.abspath` comparison silently discarded *everything*
("No relevant changes found") because Python's `getcwd()` resolves
symlinks to the physical path. Fixed by comparing `realpath` on both
sides (behavior-identical on CI where no symlinks are involved).
Note `clang-tidy-diff-18.py` itself still resolves DB entries
literally, so on such machines run the per-file
`clang-tidy -p build-full <file>` recipe and intersect with
`git diff -U0` hunk ranges instead.

## Verification status

- `build-full` + `build-min` (gcc-13, OpenMP, ASan+UBSan,
  `SCUFF_TEST_OMP_THREADS=20`): fast suites + `ScuffLDOSHalfSpace` +
  `TransFile` green; targeted apps (`ScuffStatic`, new `TMatrixSphere`,
  `ScuffNEQEPTrans`, `PECBeam1D`, `ScuffStaticPlates`) green.
- `build-clang-pthreads`: scuff-ldos rebuilt, `ScuffLDOSHalfSpace`
  green standalone.
- clang-tidy changed-lines ratchet (18 and 23 with the
  `--gcc-install-dir=…/13` pin): 0 warnings on all changed lines.

## Follow-ups / remaining known gaps

- `examples/HalfSpaceLDOS`: the periodic `--HalfSpace` BZ route
  (issue #171's *other* half, per WenjieYao's 2018 comments) remains
  unvalidated; the Cartesian integrand looks consistent but nobody
  has pinned it against an analytic mirror result.
- `AmosBessel(K,|z|=0)` log-noise guard (see #243). **DONE 2026-12-23** in batch 9 (commit `5a92174c`).
- #120/#243 are "verified fixed + regression-locked", not re-debugged.
- Untouched queue (from the triage note): #173, #143, #44/#38
  (features); #247, #208, #144, #139, #130, #96, #82, #64, #57, #29,
  #24, #141-adjacent (needs-repro bugs). [2026-12-23 update: #29, #130,
  #242, and the #243 AmosBessel guard landed in batch 9
  (`upstream-issues-batch9-2026-12-23.md`).]
