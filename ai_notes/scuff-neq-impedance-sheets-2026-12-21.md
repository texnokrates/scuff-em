# scuff-neq impedance sheets as thermal sources (2026-12-21)

Resolves HomerReid/scuff-em#117 ("scuff-neq support for surface
impedance?"), confirmed still open in `upstream-issues-triage-2026-12-03.md`:
scuff-neq skipped every `IsPEC` surface when selecting thermal sources,
which silently excluded finite-impedance (`SURFACE_IMPEDANCE`, e.g.
graphene) sheets from acting as thermal emitters. The motivating
application in the thread is heat transfer between warm impedance
sheets.

## Physics: the sheet's dressed Rytov matrix

The FSC formalism (`doc/docs/tex/scuff-neq.tex`, Sec. 2; the
region-and-surface example Sec. 4) constructs the Rytov matrix of a
fluctuating body as `R_s = W sym(T_s) W'` (`W = M^{-1}`, `T_s` = the
body's **own contribution to the BEM matrix**, in the SCUFF-internal
basis normalization — `ComputeDRMatrix`'s dielectric path stamps the
`ZVAC`/`-1`/`-1/ZVAC` Hadamard pattern into the block and dresses it).
An impedance sheet is a *surface* material whose BEM contribution is
the IBC term `AddSurfaceZetaContributionToBEMMatrix` adds to the
PEC-family diagonal block, `Z_ab = -Zeta(X_ab) <b_a|b_b>`
(`doc/docs/tex/SurfaceImpedance.tex`, IPEC formulation). The
FDT-consistent bare Rytov source is therefore the Hermitian
symmetrization of that block. Since the pair block is complex
*symmetric*, `sym(Z) = Re(Z)` exactly: the reactive part of `Zeta`
drops out and the source reduces to `-Re(Zeta) * O`, i.e. the
sheet-resistance (Ohmic) fluctuation kernel — a lossless
(purely imaginary `Zeta`) sheet emits nothing, and plain PEC keeps
zero source. The same Hadamard `(K,K) -> ZVAC` factor that the dielectric
block gets is applied to the sheet block (same BEM normalization).

## Destination-side facts established experimentally

The FSC destination quantities are **field-flux bilinears of the
dressed correlations** (the dielectric control shows OPFT bulk, EMT, and
DSI all agree on the self row, which equals `-emitted power`):

- `EMTPFT` and `DSIPFT` compute destination flux through surface/box
  integrals of the dressed currents; they are material-agnostic and
  correct for sheets with no extra kernel (verified: driven-mode EMT =
  OPFT = DSI sheet absorption to printed digits; FSC-mode EMT cross flux
  matched the pre-existing OPFT Ohmic bilinear to 5 digits on the two
  1×1-sheet pair). No EMTPFT sheet term is needed (an earlier attempt to
  add one double-counted: the driven identity ext-scattered already
  equals `1/2 Re(E_par.K^*)`).
- `OPFT`'s 20151003 Ohmic sheet term is the *driven-mode* destination
  kernel; in FSC mode the pure `|K|^2` bilinear additionally picks up
  the uncancelled self-dissipation of the bare noise current (self row
  `+5.76` vs the correct `-7e-6`-scale net flux), so the term is now
  gated to driven mode (`DRMatrix == nullptr`) with a one-time warning;
  sheet destinations report 0 absorbed power under `--OPFT` in NEQ mode.
  The overlap-method dressed-flux kernel for sheets was not implemented
  (out of scope).
- The dressed-Rytov branch of `GetKNBilinears` ignored its `IsPECA/
  IsPECB` arguments and always read the `KNIndex+1` magnetic slots: for
  every FSC flux on a geometry containing *any* PEC-family surface
  (including plain PEC, which previously made the DSI/SRFlux paths
  hard-`ErrExit` "not implemented for PEC bodies") the correlations were
  mis-indexed. Fixed: single-slot K bilinears for PEC-family edges,
  zeroed N-bilinears; the `ErrExit` was lifted with the flags passed
  through (`DSIPFT.cc GetSRFluxTrace`).
- `UndoSCUFFMatrixTransformation` (scuff-neq) applied its Hadamard
  pattern on a fixed row/col stride 2, assuming every surface has the
  dielectric (K,N) interleaving; any PEC-family block corrupted the
  matrix rescaling. Replaced with a surface-type-aware pass (K vs N
  slot lookup), byte-identical for all-dielectric geometries.

## Validation summary (build/, full ctest 23/23 2026-12-21)

- New CTest `ScuffNEQImpedance` (`tests/TestScuffNEQImpedance.py`):
  reciprocity/symmetry/sign structure and the EMT `PScat == -PAbs`
  identity; lossless sheet emits exactly nothing; plain PEC sheets
  remain inert (no source rows); absolute two-sheet flux vs the analytic
  Polder–van Hove evanescent integral over **both** polarizations
  (`r_p = -q/(q+2iw zeta)`, `r_s = -q/(q+2iw/zeta)`, same `1/(4 pi^3)`
  measure convention validated by `TestPeriodicNEQ.py`) for two 4×4-LU
  sheets at d=0.125 (rtol 0.20 — finite-size edge suppression on top of
  a correct continuum scale); DSI vs EMT cross flux at d=4 (sign
  convention: DSI reports outward flux; magnitudes agree to 2.5e-5
  relative here); OPFT NEQ gating + driven OPFT=EMT equality; SRFlux
  mirror identities; LATTICE+sheet rejection; `--PlotFlux` per-edge
  sheet plots.
- New C++ unit test `TestImpedanceSheetRytov` (`GeometryTest.cc`,
  data: `tests/unit/ImpedanceSheets.scuffgeo`): `GetSurfaceZetaBEMBlock`
  equals `-Zeta*O` exactly (symmetric), its Hermitian symmetrization
  equals `-Re(Zeta)*O` (the dissipative bare source), plain PEC sheets
  yield a zero block, and `GetKNBilinears` DR mode reads only the
  electric slots for PEC-family flags.
- Dormancy gates: Mie golden suite, PeriodicNEQ, ScuffNEQDSI,
  ScuffNEQPlotFlux all pass unchanged on `build/` (the changed code
  paths are inert without PEC-family surfaces in FSC mode, and the
  OPFT/driven behavior is unchanged for constant `Zeta` because the
  evaluation moved from the origin to the edge-pair centroid — the
  origin FIXME in `GetOPFT` for spatially varying `Zeta` is fixed).

## Verification matrix (2026-12-21)

- `build/` (gcc-13+OpenMP, RelWithDebInfo): full CTest 23/23 incl. the
  new `ScuffNEQImpedance` (95 s native).
- clang-tidy ratchet (changed lines, project `.clang-tidy`,
  `--gcc-install-dir=/usr/lib/gcc/x86_64-linux-gnu/13` pin): 0 warnings
  under clang-tidy 23.1.7 **and** clang-tidy-18.
- Sanitizer trees (`build-full`, `build-min` with ASan+UBSan; the
  machine-mandatory `ASAN_OPTIONS=detect_leaks=0` applies — see
  `local/brute/`): `ScuffNEQImpedance` passes standalone on
  `build-full` in 17 min wall (85 min CPU, 8 threads); its CTest
  `TIMEOUT` was raised to 2400 s for sanitizer headroom. The
  `build-clang-pthreads` fast suites pass with the same
  `detect_leaks=0` (bare runs "fail" only in the LSan ptrace-startup
  check, the documented machine quirk).
- Final batches (2026-12-22): `build-full` golden selection (Mie,
  PeriodicNEQ, ScuffNEQDSI, ScuffNEQPlotFlux, ScuffNEQImpedance) 5/5 in
  37 min; `build-min` `ScuffNEQImpedance` passes (23 min); the
  `build-clang-pthreads` **direct** run of the test (serial backend +
  ASan, `timeout 5400`) initially caught a heap-buffer-overflow in
  `GetSRFluxTrace`: the `EE/EH/HH` bilinear products read the
  `KNIndex+1` magnetic-column entries unconditionally, which for a
  PEC-family edge is the next edge's K column — and for the last edge
  of the last surface lands one row past the `RFMatrix` allocation
  (zero times garbage, but still an out-of-range load; the gcc ASan
  trees did not report it). Fixed by reading the (+1) columns only for
  non-PEC edges; dielectric results stay byte-identical, and the
  clang-pthreads run then passed end to end.

## Session lessons

- **`FIPPICache::GetQIFIPPIData` had an insert race leaking the loser's
  entry** (found 2026-12-22 during the merge's ASan verification):
  the key lookup runs under a *shared* lock, the insert under an
  exclusive one without re-checking, and `std::map::insert` does not
  overwrite, so concurrent misses on the same panel-pair key strand
  one `mallocEC`'d `QIFIPPIData` each time - an intermittent leak in
  every OpenMP assembly, worst for periodic geometries (many identical
  image keys). It surfaced because the merged unit `Geometry` binary
  contains the first multithreaded-assembly test subject to the
  `detect_leaks=1` unit convention; single-threaded runs never hit it.
  Pre-existing upstream code, identical on both sides of the merge;
  fixed in `[libscuff] FIPPICache: plug the insert race` by
  re-checking the insert result and freeing the loser.


- The Pthreads/clang sanitizer tree is a real bug-catcher (same class
  of finding as the 2026-12-05 session's `ceil(NaN)` UB): run NEQ tests
  standalone there (`timeout 5400 python3 -u
  tests/TestScuffNEQImpedance.py build-clang-pthreads/bin/scuff-neq
  build-clang-pthreads/bin/scuff-scatter`), since its ctest `TIMEOUT`
  is sized for the OpenMP builds.
- FSC destination-column conventions differ per method: EMT reports
  net-into-destination (`PScat == -PAbs` identically in FSC mode), DSI
  uses the outward-flux convention with `PScat` sign-flipped by
  `GetSIFlux`, and OPFT only supports driven sheet absorption. A
  cross-method absolute comparison must respect these; the test
  comments encode them.
- SRFlux `Px`/`Py` columns exhibit a pre-existing symmetry-breaking
  quirk already present for purely dielectric FSC geometries; only the
  `Pz` mirror identities are asserted. Worth a separate investigation.

## Known gaps / follow-ups

- ~~`LATTICE` + `SURFACE_IMPEDANCE`: the periodic BEM assembly drops the
  sheet term entirely ... requires Bloch-summing the sheet mass matrix
  in `AssembleBEMMatrixBlock`.~~ **Corrected 2026-12-22 (merged from
  belgrad):** the assembly *had* a bug — `AddSurfaceZetaContributionToBEMMatrix`
  bailed out on the non-null but all-zero `Displacement` pointer passed
  for the innermost unit cell, so the home-cell self-block silently lost
  the sheet term (this was the observed "drops the sheet term entirely";
  no Bloch sum is needed - the overlap term is cell-local). Fixed, with
  the `TestImpedanceSheetPeriodicBlock` unit regression; deterministic
  periodic sheet scattering now works. scuff-neq still rejects
  LATTICE+sheet (thermal fluxes at LDim>0 unvalidated; `--EMTPFT` does
  not support periodic geometries).
- CDI surfaces (`SURFACE_IMPEDANCE` on two-region surfaces): ignored by
  the BEM assembly (the sheet block applies to PEC-family surfaces
  only); scuff-neq treats them as ordinary dielectric/PEC interfaces,
  same as before.
- Moment-based PFT (`SCUFF_PFT_MOMENTS`) ignores the dressed Rytov
  matrix by construction (`(void)DRMatrix`), so moment-method columns
  see sheets only through the BEM scattering, not as fluctuating
  sources; out of scope here.
- DSI PFTs with sheets in NEAR-FIELD mixed geometries are
  surface-validity-limited, not method-limited: on the belgrad
  sheet+octahedron test geometry (1x1 sheet, octahedron 0.5 LU above),
  the DSI-vs-EMT agreement is 3e-3 on the row whose destination sphere
  excludes the sheet, while the sheet-destination row deviates 12x and
  the octahedron self row even flips sign under 50->302 points — the
  autodetected bounding sphere of a small sheet intersects the nearby
  body, so flux is attributed to the wrong destination. Brute's
  validation (2.5e-5) used a wide-separation sheet pair where all
  spheres are valid. Use EMT for compact sheet neighborhoods; a
  sphere-contains-other-surface warning in `AutodetectDSIRadius` would
  be a useful guard (follow-up).
- The FSC SRFlux **lateral** momentum columns (`Px`, `Py`) show a
  pre-existing symmetry-breaking quirk already present for purely
  dielectric two-body geometries (measured on `diepair2`); the sheet
  test asserts only the normal-component mirror identities. Worth a
  separate investigation of the SRFlux MST column conventions.
- The `.SIFlux` DSI sign convention (outward-flux PAbs column with
  `PScat = -PAbs`) differs from the EMT column semantics; documented
  in `TestScuffNEQDSI.py` / `TestScuffNEQImpedance.py` comments only.

## Files touched

- `libs/libscuff`: `libscuff.h` / `RWGSurface.cc` (new public
  `GetZeta`/`GetEdgePairPoint`), `SurfaceSurfaceInteractions.cc` (refactor
  + exported `GetSurfaceZetaBEMBlock`), `GetPFT.cc` (PEC-aware
  `GetKNBilinears` DR branch), `DSIPFT.cc` (PEC-aware SRFlux trace +
  flag passing, `ErrExit` lifted), `OPFT.cc` (per-pair centroid Zeta;
  sheet term gated to driven mode + warning), `libscuffInternals.h`.
- `applications/scuff-neq`: `WriteFlux.cc` (`ComputeDRMatrix` sheet
  branch; `IsActiveSource` admits sheets; surface-aware
  `UndoSCUFFMatrixTransformation`), `CreateSNEQData.cc` (LATTICE+sheet
  guard).
- `tests/`: `TestScuffNEQImpedance.py` (+ CMake registration),
  `tests/unit/ImpedanceSheets.scuffgeo`, `tests/unit/GeometryTest.cc`.
- `doc/docs/applications/scuff-neq/scuff-neq.md`,
  `doc/docs/reference/Geometries.md` (new `SURFACE_IMPEDANCE`
  documentation).


## 2026-12-22 merge addendum (belgrad side, branch `oc`)

The same issue had been solved independently on belgrad (commits
`a3cabbbd..1203310a`: `scuff-neq-impedance-sheets` work recorded in the
triage file). Both sides derived the identical FDT sheet core (bare
block `sym(-Zeta*O) = -Re(Zeta)*O`, `(K,K)->ZVAC` factor,
surface-aware `UndoSCUFFMatrixTransformation`, PEC-aware
`GetKNBilinears`, `IsActiveSource` admission) and both verified
bit-identical behavior for all-dielectric geometries. The branches were
merged on 2026-12-22 (`e84ca4aa`) with **this (brute) implementation as
the base** — broader validated coverage (DSI/SRFlux enabled at the root
cause instead of rejected, the `GetSRFluxTrace` OOB fix, the OPFT
per-pair Zeta + driven-mode gating, the exported block builder, the
unit tests and the analytic PvH validation) — plus these belgrad-only
pieces ported on top:

1. **Periodic home-cell impedance stamp** (the LATTICE bullet above;
   now regression-tested).
2. **`.byRegion` attribution** for one-region source surfaces
   (`nsr1/nsr2 > 0` instead of `!= 0`).
3. **`TestScuffNEQSheets.py`** kept as an additional CTest with
   complementary deterministic-limit coverage: sheet+octahedron EMT
   reciprocity/`PRad=-PAbs`, two-sheet z-force antisymmetry, lossless
   sheet scattering *differently* from a PEC plate (proves the
   impedance term is active), `Zeta=1e-6` emission vanishing and
   PEC-plate scattering agreement; its method-guard check was
   re-targeted to the merged policy. Belgrad's session also verified
   isolated-sheet EMT emission against a Kirchhoff channel integration
   of the `scuff-scatter` absorption to ~5% (angular-quadrature
   limited) — a third independent absolute check of the sheet DR stamp.

Recorded physics findings from the belgrad session that the merged
tree does not (yet) exploit:

- **OPFT sheet cross rows are EMT-consistent.** The 2015 Ohmic sheet
  term in `GetOPFT` matched EMT for *cross* rows in FSC mode (belgrad:
  volume source -> sheet destination; also confirmed here by the
  5-digit agreement of the FSC-mode EMT cross flux with the pre-existing
  OPFT Ohmic bilinear on the 1x1-sheet pair). Only the sheet-as-source
  `(s,s)` row is contaminated by the uncancelled bare-noise
  self-dissipation. The shipped gate disables the term for all FSC
  modes; a follow-up could plumb the source-surface index into
  `PFTOptions`/`GetOPFT` and keep the validated cross rows (extinction
  folding for the self row remains the real formal gap).
- **Open-sheet basis dependence:** an open one-region sheet carries no
  basis functions on boundary edges unless `SCUFF_HALF_RWG` is set, so
  *absolute* sheet fluxes/cross-sections depend on that basis choice
  (a closed-mesh thin film converges to a different absolute value than
  the open sheet at matched lateral refinement); relative checks
  (reciprocity, limits, symmetries) are unaffected.
