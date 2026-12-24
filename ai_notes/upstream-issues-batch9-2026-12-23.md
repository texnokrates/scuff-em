# Upstream issues batch 9 — 2026-12-23 (machine `malakiitti`, branch `oc-brute`)

Ninth batch of the `HomerReid/scuff-em` issue campaign (running status in
`upstream-issues-triage-2026-12-03.md`; eighth batch in
`upstream-issues-batch8-2026-12-22.md`). All touched lines follow the
stdlib-over-custom-helpers / Core-Guidelines convention of
`libscuff-stdlib-modernization-2026-12-05.md`. Machine-local environment
facts (toolchain pins, the new LSan/ptrace lockdown) live in
`local/malakiitti/workstation-build-and-test-2026-12-23.md`.

## #29 — `n x MFIE` singular-integral NaNs — FIXED (three defects; the reported NaN itself is a genuine divergence, now diagnosed)

Issue: David Powell's standalone Taylor-Duffy test (two common-edge
triangles at micron scale, `TD_NMULLERC`/`TD_RP` kernels, `KParam=-3`)
returned `#IND` (NaN) for the first integral while the second
(`KParam=-1`) returned a finite `-2.56538882e-09`. The 2012 tarball is
gone from the web; the *same* TaylorDuffy.c{c,h} family is in-tree
(`libs/libscuff/TaylorDuffy.cc`) — rerunning the gist against our tree:

1. **Reproduced digit-for-digit.** With the Upsilon zero-filter disabled
   the in-tree code returns exactly the gist's numbers, including the
   `NaN` at `p=-3` and `-2.56538882e-09` at `p=-1`. (Caveat found en
   route: the gist never initializes `TDArgs->V2P` — uninitialized-stack
   input; with `V2P` set to the shared-vertex value as the API requires,
   the same laws hold and scale cleanly.)
2. **Root cause of the NaN: the requested integral genuinely diverges.**
   TD_RP kernels reduce the innermost w-power term to
   `int_0^1 w^{n+nOff+p} dw = 1/(1+n+nOff+p)`; for `p=-3`, common edge
   (`nOff=2`), the `n=0` (`w^0`) coefficient of `TD_NMULLERC` is
   generically nonzero (it contains `C[0]=AT·(A×AP)` etc.), so the sum
   hits a `1/0` pole — the underlying `~int dw/w` logarithmic
   divergence of the MFIE common-edge hyper-singular kernel, exactly the
   case the Ylä-Oijala paper quoted in the issue thread warns Duffy
   transforms cannot handle. Homer's own 2/2015 comment ("there are
   certain combinations of kernels, polynomials, and panel pairs that
   involve non-integrable singularities") is the correct resolution;
   the issue was never closed upstream.
3. **Real in-tree defect found: the absolute `1.0e-8` Upsilon zero-filter
   silently returns *wrong* (zero/garbage) results below ~0.03 um panel
   scales, including the in-use GCME/FIBBI combinations.** The filter's
   own comment admitted the threshold "should really involve a
   lengthscale"; Upsilon coefficients are dimensionful (products of
   edge vectors). Demonstrated: `TD_PMCHWC`+`TD_RP` `p=-3` (used by
   `GetGCMatrixElements` force-by-box integrals) returns the correct
   `-1.989329501920e-04` at unit scale in the old code but exactly
   `0.0` at `1e-3`/`1e-4` scale — silent corruption of FIBBI terms for
   nanostructure meshes. The 1e-8 filter also *masked* the p=-3 NaN at
   micron scale (0 instead of NaN), which is why the in-tree behavior
   differed from the tarball.

Fixes in `libs/libscuff/TaylorDuffy.cc`:
- `TD_NMULLERC` `C[3]` copy-paste bug: `VecCross(B, AP)` duplicated
  `C[2]`; restored `BP` (pattern per `NMULLERG1/G2` and `EPPFT3`
  blocks; present in upstream since the initial import). Dead path for
  in-tree users, live for MFIE embedding code (the gist's use case).
- Zero filter made scale-relative: threshold `1.0e-8 * max|Upsilon[np]|`
  (two-pass); roundoff-level numerically-zero coefficients (parallel-
  vector products etc., ~eps*MaxAbs) still get zeroed, legitimate
  small-scale terms survive. Verified scale-consistency of every in-tree
  (P, p) combination across s=1e-4..1e2 (PMCHWC p=-3 exactly
  scale-invariant, UNITY p=-1 ~L^-1, PMCHWG1 p=-1 ~L^1, NMULLERC p=-1
  ~L^2; old code broke all of these below ~1e-2 scale).
- New `CheckTDIntegrability()` precheck after `ComputeGeometricParameters`:
  if `1+nMin[np]+nOff+real(KParam) <= 0` for a TD_RP kernel with
  surviving coefficients, ErrExit with the explicit divergence message
  (replaces silent Inf/NaN propagation through the pcubature; embedders
  get it via `SetErrExitHandler`). In-tree GCME combinations provably
  never trigger it: PMCHWC's w^0 coefficients vanish identically in the
  common-edge case (`A×AP=0` and `V[0]+V[2]` cancel exactly since
  `AP=A`), and `p=-3` is not used in the common-triangle PK subset.

Tests: new `taylor-duffy issue 29` part of the `Geometry` CTest
(`tests/unit/GeometryTest.cc`): pinned reference values (post typo fix)
+ scale laws + ErrExit diagnostics for the divergent combination at two
scales.

## #242 — `warning: could not open file Sphere.cache` on every fresh run — FIXED (+2 latent defects)

Issue: `scuff-scatter` (Mie example workflow with `--Cache`) prints
`warning: could not open file Sphere.cache (skipping cache preload)` on
first runs, scaring users into thinking something failed. The
*documentation* (`doc/docs/applications/scuff-scatter/scuffScatterOptions.md`)
already promises: "If the specified file does not exist, the option is
silently ignored" — the code violated its own documented contract.

Fixes in `libs/libscuff/FIPPICache.cc` (+`FIBBICache.cc` for symmetry):
- `PreLoad`: `ENOENT` now logs (no stderr warning); genuine open
  failures keep the stderr warning **with the `strerror(errno)` reason**
  (previously the actual cause — permissions, EISDIR, ... — was
  undiagnosable).
- `Store` (dump): missing trailing `\n` in the warning (it glued the
  next log line to it) and no errno → fixed; `FIBBICache::Store` Log
  message gains the strerror reason too.
- **Found while testing: an empty-but-valid cache file (0 records,
  freshly created by `StoreCache`) failed to preload** —
  `mallocEC(0)` returns null by contract, and the null check
  misreported it as "insufficient memory to preload cache" then aborted
  the preload. Guarded on `NumRecords > 0`; a zero-record cache now
  round-trips silently (store → preload → no warning).

Test: new `fippi cache preload` unit test (`tests/unit/TestMain.cc`)
with a stderr-capture helper: missing file silent, valid round trip
silent, corrupt file warns with reason, unwritable dump path warns with
errno.

## #130 — all-NaN E-field of a point dipole near a metallic sphere — FIXED (cancellation + source-point NaN), #57-class fix en route

Issue: libscuff API user reports all-NaN (real *and* imaginary) total
E-field for an electric point dipole 1–10 um from an Al sphere (R=10 um,
Omega=1). Repro materials: reporter's script
(`amrit-poudel/Boundary_Integral_Method`) evaluates the **total** field
with `OLoc==SLoc` (Homer's 2017 reply confirms: "the implementation of
`PointSource::GetFields()` is not sophisticated enough to know that the
imaginary parts of the fields at the source point are finite even as the
real part is infinite"). But the audit found the defect is much broader
than the exact-source-point case:

`libs/libIncField/PointSource::GetFields` evaluates
`F(z)=e^z(1-1/z+1/z^2)` (plus the `G`, `H` analogues) directly for
`z=ikR`. The `1/z^2`, `1/z` intermediates are O(|z|^-2), while the
finite physics lives in cancellations several digits down: e.g.
`Im F = (2/3) z + O(z^3)` is computed from `sin + cos/z - sin/z^2`,
losing ~`2*log10(1/|z|)` digits. Measured old-code behavior at k=1,
P=zhat: relative error of `Im E_z` 3.4e-4 at `kR=1e-6`, 6.5e-9 at
`kR=1e-4`, 1.0e-12 at `kR=1e-2` (the `H`-block `Re H = cos - sin/z`
cancellation degrades comparably), and at `R=0` every component is
`NaN` (0/0 in the `1/z` terms *before* any cancellation -- the
reporter's exact symptom). This is exactly the
"displace the observation point by a small distance" workaround Homer
recommended — and it also silently degrades the `--HalfSpace`/LDOS
near-field DGF pipelines and the `GetDyadicGFs` direct term (#57-class
symptoms at small z) for every application, not just API users.

Fix (`libs/libIncField/PointSource.cc`):
- For `|z| < 0.5` evaluate the three kernel combinations via their
  exact Taylor series (`F = 1/z^2 + sum (m+1)^2/(m+2)! z^m`,
  `G = -3/z^2 + sum (1-m^2)/(m+2)! z^m`,
  `H = -1/z + z*sum (m+1)/(m+2)! z^m`), derived from the closed forms
  of `(z^2-z+1)e^z`, `(-z^2+3z-3)e^z`, `(z-1)e^z`; outside the radius
  the direct expressions lose <1e-14 and are unchanged.
- `R == 0` handled exactly: `Re E` and the full `H`(or cross-product)
  block are genuinely direction-dependent divergent -> reported as NaN
  (with a warn-once diagnostic, race-free via a relaxed `std::atomic`;
  replacing the old silent all-NaN); the finite imaginary dipole
  self-field is returned exactly:
  `Im E_self = (2/3) k^3 P/(4 pi eps)` (electric) /
  `Im H_self = (2/3) k^3 P/(4 pi mu)` (magnetic).
- Verified against 40-digit mpmath references (Ez and Hx at
  kR = 1e-6 .. 2.5): worst relative error **2.2e-15** (double roundoff;
  old code: O(1) error at 1e-6, NaN at 0). Magnetic-dipole dual checked
  at the source point.

Test: new `point source self-field` unit test (`tests/unit/TestMain.cc`)
pinning the mpmath table + self-limit for both dipole types.

## #247 — machine-dependent `.pol` results — INVESTIGATED: no code nondeterminism (guard added)

Issue: identical `scuff-static` binary + identical inputs allegedly give
differing `.pol` values on two Xeon machines (7.8 % diagonal, sign-flipped
off-diagonal — far beyond floating-point noise). No repro files attached;
issue never received an upstream reply.
Probe on this branch (`scratch/issue247/probe247.sh`): 10 runs of
`--polfile` at OMP_NUM_THREADS=1,2,4,8,16 → data rows bit-identical;
valgrind `-q --track-origins=yes` → zero findings.
`WritePolarizabilities` is structurally deterministic (sequential
3-direction loop, all slots written, caller-allocated matrices).
Conclusion candidates for the reporter: (i) the `.pol` header line carries
hostname + timestamp -- raw `diff`/`cmp` of two runs always differ even on
one machine; (ii) `.msh` files regenerated per machine (gmsh version/order
drift) -- off-diagonal ~1e-3*diagonal signatures fit a slightly asymmetric
mesh far better than any FP path; (iii) BLAS/LAPACK/libm environment
(glibc IFunc vectorized transcendentals differ per CPU microarchitecture)
-- real, but 1e-16-level, only relevant through a catastrophically
ill-conditioned system. Commit `34d967a9` locks thread-invariance + PEC
octahedron isotropy (alpha=3.946676 um^3, off-diagonals ~0) as `ScuffStatic`
CTest part 3.

## #57 -- REPRODUCED, ROOT-CAUSED, FIXED (three stacked defects)

Post-#130 recheck of the reporter's scenario (PEC stand-in for silver to
keep the anchor exact; the same machinery): three code paths for the
scattered half-space DGF at r=r', heights z=0.1/0.3 um, Omega=0.5:
 1. `--GroundPlane` (image source, independent): reference.
 2. `--HalfSpace PEC --SkipBZIntegration` (polar branch, batch-8
    validated): matches the image method to 8e-6 / 2e-4 relative.
 3. `--HalfSpace PEC` with BZ integration (Cartesian branch,
    `GetHalfSpaceDGFs_BZ`): imaginary parts (hence the LDOS column,
    1e-4) agree, but the real parts of all GE/GM components are low by
    a z-dependent factor (~32 % at z=0.1, ~0.2 % at z=0.3) --
    exactly the reporter's small-z-only disagreement signature.
Initial --RelTol probes appeared tolerance-independent; the full
A-dependence + budget study resolved it: the Cartesian
integrand is FINE -- the BZ route's reciprocal-lattice shell sum was
SILENTLY TRUNCATED. GetLatticeSum stops at MaxCells (=--MaxEvals,
default 10000) or after 3 shells under --RelTol; for the half-space
DGF the evanescent tail lives at |q| ~ 1/(2z), so at z=0.1 um, A=20 um
the sum exhausts the budget at |q|~15.9 while ~25+ is needed -- real
parts ~32 % low, imaginary parts (propagating disk, resolved) exact.
With --MaxEvals 260000 the same command matches the image method to
7.5e-4 (z=0.1) / 2e-4 (z=0.3). Fix (commit 4d2007a7): GetHalfSpaceDGFs_BZ
now warns once per process when the shell sum exhausts its budget,
naming the reached |q| and the remedies, and ScuffLDOSHalfSpace gained
part 4 pinning the BZ route against the exact image method. Scratch
repro retained: `scratch/issue57/repro57.sh` (3-way table).
Note the initial hypothesis in this note's history ("integrand defect /
missing contact term") was WRONG -- the A-dependence (A=50/100 runs got
*worse*, converging toward only-propagating-disk values) and the
budget-raise experiment (260000 cells -> 7.5e-4 agreement) are what
pinned the true truncation cause; documented here so future readers
trust the experiments over the first diagnosis.

Found while running that repro: the canonical lattice+REGION-only
.scuffgeo (no OBJECTs) -- the natural input for exactly this workflow
-- SIGSEGV'd in the `RWGGeometry` constructor (unguarded Surfaces[0]
load + null writes into the zero-size offset/Mate arrays). Fixed with
the normalization ordering bug found en route (public `AveragePanelArea`
was inf for all non-periodic geometries; no in-tree consumer, so no
numerical change). Commit `ef19a682`; regression test
`TestEmptyLatticeGeometry` in the `Geometry` CTest. Full suites after
the fix: plain 30/30, ASan build-full 30/30, ASan build-min 30/30,
tidy clean.

## #64 -- unphysical transmission/reflectance for a Ge nanodisk array -- REPRODUCED, FIXED (monitor-plane default)

Issue (2015): `scuff-transmission` on a free-standing Ge nanodisk array
(r=h=1 um, pitch 12 um, normal incidence) yields unphysical T/R curves.
Rebuilt exactly from those parameters on this branch (classic-kernel gmsh
16-gon prism `tests/GeDiskArray.msh`) and reproduced: at Lambda=6 um the
reported 'upward flux' was 1.222 (T>1 for a passive lossless-dielectric
array) and film cases gave R-flux inconsistent with the specular
amplitudes. Mechanism: the flux columns are net Poynting-flux plane
integrals, but the monitor planes were fixed absolute defaults
(ZAbove=2.0, ZBelow=-1.0 um) -- for any mid-IR-size cell they sit inside
the evanescent near field, where reactive evanescent x propagating
cross terms have not decayed. (Also clarified, from the invisible-disk
calibration: with the default from-below incidence, col3 = T and
col4 = R - 1; the header wording predates this.)

Fix: `--ZAbove/--ZBelow` now default to NaN = auto-placement at the
geometry bounding box plus/minus one free-space wavelength per frequency
(RMax/RMin aggregated over Surfaces); explicit values still override.
Verified: index-matched disk -> T=1.000008, R=-4e-6; Ge array at
Lambda=8,10 -> T=0.993, R=0.013, T+R<=1.007 (passive-physical);
documented caveat: exactly at Rayleigh anomalies the plane-flux
convergence to channel-power sums is grazing-slow (Lambda=6 with the
(2,0) order at grazing still showed ~1-4% reactive residue even at
several cell depths -- inherent to the plane-integral definition; use
deeper monitors or channel sums there). Manual section 'Flux monitor
planes (this fork)' added; fix commit `8fb6b3a3`; `TestScuffTransmission` part 2 vendors the
geometry with calibration + physicality assertions (T,R in [0,1],
T+R<=1+2e-2).

Verification (#64 fix): plain full suite **31/31** (`build7.log`, incl.
the new part 2); ASan `ScuffTransmission` gates green on both sanitizer
trees (build-full 837 s under co-user load ~180 -> per-test budget
raised to 1800 s; build-min 534 s); clang-tidy ratchet clean.

## #24 — `scuff-transmission` aborts (SIGSEGV) on periodic cube-on-film — NOT REPRODUCIBLE (2015 crash path gone); + new CTest + clean region diagnostic

Issue (2015): scuff-transmission signal-11'd in `DestroyGBarAccelerator`
during BEM/GBarV assembly for a nanocube array on a thin film; no files
attached. The implicated destructor and the surrounding GBar accelerator
machinery were reworked in the #217/#218-era fixes (RhoPoints vector,
InterpND teardown, null handling). Rebuilt the issue class from the
description: 2D-periodic unit cell, closed lossy-metal film box + closed
dielectric cube box touching it (`tests/CubeOnFilm_{film,cube}.msh`,
classic-kernel gmsh 2.12 Extrude recipe), normal incidence, Lambda=1.0/1.5
-- runs clean end-to-end on this branch, incl. under ASan/UBSan, with
physical results (|tTE|~1e-7, |rTE|~0.998, cross-polarization ~1e-8).
New CTest `ScuffTransmission` locks this (the app previously had no
coverage).

During the repro a related usability defect surfaced and was fixed: when
the .scuffgeo declares a *second* vacuum-like REGION (any name other than
the implicit exterior region) while evaluation points fall in the implicit
exterior region, `CreateRegionGBA` hit its raw sentinel
`internal error (1e89,...)(-1e89,...)` -- meaningless to users. It now
ErrExits naming the region and pointing at the 'Exterior' convention.
(While bisecting, film-only and gapped-cube variants failed identically:
the trigger is solely the region misdeclaration, not the touching
geometry.)

## #139 -- SIGFPE/NaN avalanche for MMJ-like antenna scattering -- REPRODUCED (reporter's original files), root-caused, made a clean error

Reporter's Dropbox zip still live: `antenna.{geo,msh,scuffgeo}` (2017,
pygmsh-generated) ran verbatim on this branch reproduced the exact
2017 stack: SIGFPE (signal 8) with SCUFF_ABORT_ON_FPE=1 inside
`CFDIntegrand3D` (QIFIPPI cubature, GetEdgeEdgeInteractions path).
Root causes (layered):
- The mesh has 11 exactly-zero-area triangles (pygmsh mm-units: scuff
  welds 331 vertices -> face duplicates) AND, structurally, the two
  antenna halves (SURFACE A vs E etc.) place coplanar face-to-face
  touching panels across distinct surfaces in the feed gap. The
  endpoint/interior-pole singular integrals of such pairs are
  genuinely divergent -- the 2015-era crash and the all-NaN output
  were the honest math surfacing as raw FP exceptions.
- The crash site itself: `LogFac=log((S2+A)/(S1+vp0))` lost the
  division to catastrophic cancellation (S1+vp0 -> 0 by cancellation
  while b2>0): rewritten in the conjugate-stable form
  `log((S2+A)(S1-vp0)/b2)` (identity (S1+vp0)(S1-vp0)=b2), which is
  also ~1e-16-accurate where the old form had a few digits.

Hardening (this batch):
- `RWGSurface` read time: zero/nonfinite-area panels and duplicated
  element triples (after welding) now abort with per-surface named
  diagnostics (`unit test TestDegenerateMeshGuards` cases in
  `Geometry`).
- `CFDIntegrand3D`: exact zero-area panel P -> zero output (defense
  in depth); endpoint/interior pole of the near-coplanar branch
  (`vp0*(vp0+up) <= 0`, b2<=1e-10) -> clean `ErrExit` naming the
  modeling fix (merge touching interfaces / open a gap). Returning
  NaN there was tested and rejected: hcubature's own bookkeeping
  then traps under FE_INVALID, so an explicit controlled error is
  the only trap-safe honest outcome.
Verified: reporter's exact command now exits `error: coincident
(contacting) panels detected in QIFIPPI cubature: ... (issue #139)`
instead of `received signal 8`; contact micro-geometry (two coincident
octahedra, SCUFF_ABORT_ON_FPE=1) exits the same clean error; legitimate
touching-interface MMJ model (ScuffNEQMMJ) and the full NEQ/flux suites
do not trigger the guard; tidy clean; plain/ASan sweeps as per the
Verification section: asan10 (8 targeted sanitizer tests incl. MMJ)
**8/8**, min6 **2/2**, and the final lock-down plain suite
`build10.log` **31/31** after the last test-tolerance stabilization.

Residual (deferred): reporter's mesh would additionally need its
duplicate/zero triangles removed for ANY computation -- the new read
diagnostics point them out; a fully clean run of their antenna model
requires fixing their mesh, which is a modeling issue, not a code one.

## #219 (+ #155 tail) -- last stale CLI flags in the docs removed

Issue #219 (2020) reported the SiO2Spheres example RunScript failing on
the long-removed `--Power --ZForce` scuff-neq flags; the #155 batch had
already fixed the example scripts (now `.args` files). A repo-wide sweep
found one remaining instance of the same rot:
`doc/docs/examples/TipSubstrate/TipSubstrate.md` still instructed
`scuff-neq ... --Power --ZForce`. Replaced with `--EMTPFT` (all SIFlux
quantities including force columns are computed by default since the
2017 CLI change). Verified the corrected command end-to-end with the
example's own assets (meshes regenerated from the shipped .geo files,
material substituted inline since the Krueger SiO2 matprop file lives in
the separate scuff-em-materials distribution): clean run, 25 SIFlux
rows, zero NaN. No other `--Power/--ZForce` instances remain outside
scuff-cas3D/scuff-caspol where `--ZForce` is still a valid option.

## #223 -- all-NaN Casimir-Polder potential from a geometry-file PEC plate -- REPRODUCED, TWO DEFECTS FIXED

Reporter's files (GitHub attachments, 2020) reproduce verbatim on this
branch: `scuff-caspol --geometry Plane_52.scuffgeo --Atom Rb` -> 50/50
NaN rows in .byXi while `--PECPlate` (analytic) works.

1. **HMatrix stride bug (real memory error, ASan-proven):**
   `RWGGeometry::GetDyadicGFs(XEval,XSource,...)` wrapped a `double
   XBuffer[6]` in a **LHM_COMPLEX** `HMatrix(1,6)`: every column access
   strides 16 bytes, so (a) `GetEntriesD(nx,"3:5",XSource)` read 16 bytes
   past the stack buffer (ASan stack-buffer-overflow READ at
   GetDyadicGFs.cc:143) and (b) destination/source coordinates were
   scrambled across the complex stride -- the two-point DGF path was
   *systematically broken* on this branch until fixed (it had no test
   coverage: the reason it survived). One-line fix: LHM_REAL.
2. **Silent singular solves -> centralized named error:** with the stride
   fixed, the reporter's model still yields NaN because their open
   single-sided PEC plate gives a genuinely singular BEM matrix
   (LUFactorize info=5), and every application ignores the return value.
   `HMatrix` now records the factorization info (new `LUInfo` member,
   NSDMI-initialized per Core Guidelines) and `LUSolve`/`LUInvert` abort
   with "matrix is singular (LAPACK zero pivot in column k) ... typical
   causes: open or zero-thickness PEC surfaces, missing region closures".
   Verified by `scratch/issue223/probe.cc` (links libscuff directly):
   clean ErrExit replaces the NaN avalanche.

## Machine finding — LSan unusable on `malakiitti` (yama ptrace_scope=2)

A first unguarded full ASan CTest run reported 30/30 "failures" whose
only common symptom was `LeakSanitizer does not work under ptrace` at
process exit (all numerical checks inside each test had passed before
the exit-time abort). `/proc/sys/kernel/yama/ptrace_scope` now reads 2
on this machine (batch 8 ran leak checks here fine on 2026-12-22).
ASan app suites are therefore run with `ASAN_OPTIONS=detect_leaks=0`
until the sysctl is relaxed; leak gates remain on CI and the other
workstations. Recorded in `local/malakiitti/`.

## Verification

- Closing sweep after the #24/#57 test additions (31 tests): plain
  `build6.log` **31/31**, ASan `build-full` `asan9.log` **31/31**;
  ASan `build-min` `min5.log` 30/31 with `PeriodicNEQ` timing out at its
  900 s budget while co-user load sat at ~180 (standalone rerun also
  timed out under the same load; the identical code had passed the full
  build-min suite in `min4.log` at moderate load the previous hour) ->
  classified environmental, budget raised to 1800 s
  (`tests/CMakeLists.txt`).
- FINAL SEALED SWEEP (all batch-9/10 work, 32 tests incl. ScuffCaspol):
  plain `build13.log` **32/32**, ASan `build-min` `min8.log` **32/32**;
  ASan `build-full` `asan12.log` 31/32 + `ScuffCaspol` re-run
  `caspol1.log` **Passed** (the single miss was the stale pre-bump 1800 s
  budget under load; measured 792 s on a quieter box -> budget now 3600 s
  in-tree). Net: all trees fully green on the final code.
- `build/` (plain RelWithDebInfo): full CTest 30/30 green twice
  (logs `build/ctestlogs/ctest_build3*`-era run and final `build5.log`,
  the latter including the #57 warning code, Geometry empty-lattice
  test, ScuffStatic part 3, and ScuffLDOSHalfSpace part 4)
  (incl. `Mie` reference data = FIBBI/EMTPFT numerical gate over the
  TaylorDuffy filter change and the PointSource reformulation).
- `build-full/` (ASan+UBSan, `detect_leaks=0` per above): full CTest
  **30/30 green** twice (`asan6.log` pre-#57 work; `asan8.log` final,
  incl. ScuffLDOSHalfSpace part 4 in-budget under ASan).
- `build-min/` (ASan+UBSan, `detect_leaks=0`): full CTest **30/30
  green** twice (`min1.log`, `min4.log` final). NOTE: an intermediate
  min3 run showed one stale failure only because `build-min` had failed
  to relink (the machine lost `/usr/lib/.../libopenblas.so` after its
  reboot; cache patched to `libopenblas.so.0`, see the local note).
- Leak checking (`detect_leaks=1`) impossible machine-wide during this
  batch (ptrace_scope=2 after the mid-run machine reset; it was
  permissive during batch 8); remains gated by CI. Unit binaries were
  additionally run standalone sanitizer-clean.
- Machine rebooted mid-batch (16:15): `/tmp` scratch wiped (repro
  binaries gone; provenance scripts relocated to `scratch/batch9/`,
  git-excluded, and the in-repo unit tests are the durable artifacts).
- clang-tidy-18 changed-lines ratchet: 0 warnings on all changed lines
  (run separately over the #29+#242 diff and the #130+guard diff, with
  the `--gcc-install-dir=/usr/lib/gcc/x86_64-linux-gnu/13` pin --
  required on this machine, see `local/malakiitti/`).
- `repro130` end-to-end scenario (reporter's exact `Sphere.geo`-generated
  8942-panel gmsh-v2 mesh, their Drude parameters giving
  eps(Omega=1)=-3186+807i, dipole 1--10 um above the surface, current API): scattered and total fields finite at every
  physical evaluation point; the at-source probe (their `OLoc==SLoc`
  configuration) now returns NaN real + the exact finite imaginary self-field
  contribution, replacing the old all-NaN.

## Follow-ups / remaining queue

- `PointSource::GetFields_Periodic` (compact/Ewald lattice paths) is a
different implementation (Ewald `GBarVDEwald` tensor + central finite
differences for the unmixed second partials with an `R[i]==0` step-size
guard), so it does NOT share the fixed `1/z` cancellation structure -- but
its finite-difference noise and exact-source-point behavior are unvalidated
against the non-periodic limit; relevant for periodic LDOS/DGF workflows.
- #57 (RESOLVED same day, see section above): root cause was the BZ
  shell-sum budget truncation, not the integrand; warn-on-exhaustion +
  validation part 4 landed in 4d2007a7. The *original* silver-vs-direct
  44-comment thread may still contain the #130 cancellation component
  for the API routes -- both now fixed.
- #233 part 2 / #245-era forensics, EMTPFT method-2 (default,
  `SCUFF_EMTPFTI_EHDERIVATIVES2`) scattered torque: root cause now
  fully mapped. `ScatteredPFTIs`' method-2 branch fills only PSCAT +
  force slots from the GCME (`GCME_GC`/`GCME_FX`) outputs; every torque
  slot (forward 5..10 and the `+6` reverse-pair block 11..16 that
  `GetEMTPFTMatrix` shifts into the mirrored matrix entry) is left
  zeroed/uninitialized, and GCME's `XTorque` argument is never set
  (torque would be about the global origin, not `Surfaces[ns]->Origin`,
  breaking translation invariance even if the slots were filled).
  GCME's `GCME_TX` kernel merges the spin (`bxb*G0`) and orbital
  (`PEFIE XTxdG`) pieces that the EMTPFT slot layout keeps split
  (TORQUE1/TORQUE2) -- fine for the consumer (only their sum is read)
  -- but the *reverse-direction* torque needs a second, differently
  weighted integral (bB-side kernels; cf. the method-1 `+6` block)
  that GCME does not compute per edge pair, and the FIBBI cache layout
  (`NUMGCMES` record width, `ProperlyOrdered` key) cannot be widened
  without cache-format breakage. Recommended design: a dedicated
  both-direction torque cubature inside `ScatteredPFTIs` (reusing the
  GCME asymptotic-kernel primitives via `ComputeFIBBIData`-style raw
  ME evaluation, 12 extra slots computed in-pass), not more GCME cache
  fields. Validation handles: method-1-vs-2 torque equality on lossy
  spheres, torque translation invariance via `.trans`, two-body
  antisymmetry `T(A->B) = -T(B->A)`; `tests/Mie` reference bakes the
  broken (zero) method-2 scattered torque, so reference regeneration
  for `.EMTPFT` torque columns is part of the fix.
- #143 (BEM matrix caching) is the natural companion of the now-clean
  cache round-trip path — feature, unstarted.
- Untouched queue (from batch 8): #173, #44/#38 (features); #247, #208,
  #139, #130-adjacent reporter-script issues, #82, #64, #57, #24,
  #96 remnant (half-RWG flux bookkeeping).
