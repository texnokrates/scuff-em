# scuff-rf implicit substrate mode (2026-12-06)

Resolves texnokrates/scuff-em#1 ("No option --substratefile in Scuff-rf"),
which is the same problem as HomerReid/scuff-em#236/#211/#145: the
scuff-rf manual documents implicit layered-medium substrates
(`--substratefile` / `SUBSTRATE...ENDSUBSTRATE`), but the application
never implemented them; the deleted `scuff-microstrip` app used to be
the only CLI for this workflow (`--Eps`/`--h`).

## Design

When a substrate is present (`--substratefile` **or** a
`SUBSTRATE...ENDSUBSTRATE` geo section), `scuff-rf` delegates the whole
calculation to `libscuffSolver::scuffSolver`, which already contained
the complete substrate-aware pipeline (MOI matrix assembly via
`AssembleMOIMatrix`, port/BF interaction matrix, impedance matrix,
MOI field evaluation). No new numerical kernels were written in the
application; `applications/scuff-rf/SubstrateMode.{h,cc}` is a driver
that configures the solver from the CLI options.

Restrictions (validated up front with clear `ErrExit` messages, see
`ValidateMOIGeometry()`): all meshed surfaces must be PEC traces in the
z=0 plane (the MOI formulation), background medium must be vacuum, no
`LATTICE` periodicity, port files must use the documented
`POSITIVE`/`NEGATIVE` syntax (the libscuffSolver port parser supports
only that syntax, not the app parser's legacy keywords). `--Moments` is
not yet supported in substrate mode. Substrate-file and geo-section
definitions are mutually exclusive (checked in scuff-rf).

Z- and S-parameter output files use the same format and names as
free-space runs (`<FileBase>.zparms`/`.sparms`, 50-ohm reference via
the app's `ZToS`). Substrate-mode Z entries are converted to the
circuit convention (Z = conj(V), cf. the free-space path in
`scuff-rf.cc`); scuffSolver's `GetZMatrix` holds the negated
exp(-i*omega*t) delta-gap voltages. `--EPFile` writes
`<FileBase>.<EPFileBase>.fields` per file (scuffSolver convention).

## Upstream defects found and fixed along the way

1. **`RWGSurface::UpdateBoundingBox()` (libscuff/RWGSurface.cc)**
   indexed `Vertices[3*nv+Mu]` with the *panel-local* vertex index
   `nv` instead of `Panels[np]->VI[nv]`, so every surface's bounding
   box covered only global vertices #0..#2 (present verbatim in
   upstream master; commit feffc540). Consequences: `GetRhoMinMax`
   gave absurdly small Rho ranges, so the libSubstrate scalar-GF
   interpolators covered a sliver of the needed range and nearly all
   MOI matrix elements fell back to (much slower) direct Sommerfeld
   evaluation -- one EFAntenna frequency took 4.5 min before the fix
   and 4.5 s after. Also affected `ExpandCurrentDistribution`
   (PointInBox correctness) and `GBarAccelerator` table ranges.

2. **`scuffSolver::GetZMatrix()` (libscuffSolver/OutputModules.cc)
   summed incompatible evaluations of the port impedance**: the
   scuff-rf memo's reaction-form terms (`-ZVAC R^T W R + ZVAC PPI`)
   *plus* the delta-gap port-voltage terms
   (`AddMinusIdVTermsToZMatrix`).  The two describe the same physics
   and are not additive; the mixed sum gave Re(Z11) < 0 for passive
   single-port structures (e.g. -629 ohm for the eps=1 EFAntenna).
   Evidence that the delta-gap terms are the correct/consistent piece:
   with eps=1 (MOI substrate terms off) they reproduce the scuff-rf
   application's long-established free-space delta-gap Z entries
   (imaginary parts to 3-4 digits; real parts to far-field-integral
   accuracy).  GetZMatrix now returns the delta-gap evaluation only;
   the `AllTerms` argument is accepted but deprecated.  Note the
   delta-gap model neglects the line integral of iwA between terminal
   reference points (standard small-gap approximation, exact when the
   negative terminal is a substrate ground plane); vs. the free-space
   application path this showed up as 0.2-0.7% differences in the
   reactive parts of the CPW example.

3. **`scuffSolver::InitSubstrate()` unconditionally deleted
   `G->Substrate`**, destroying a substrate defined by a
   `SUBSTRATE...ENDSUBSTRATE` geo section whenever the python/API-level
   substrate data was empty (then segfaulting later in the substrate
   path). Now the implicitly-defined substrate (file / layer API)
   still replaces the geo substrate, but the geo substrate is kept
   when no implicit definition was given. This also fixes the python
   `SetGeometryFile()` + SUBSTRATE-section combination.

## Verification (all on `oc`, 2026-12-06)

- `applications/scuff-rf` MicrostripDevices EFAntenna, eps=2.2 + ground
  plane at z=-0.794 mm: |S11| = 0.98 (5 GHz) -> 0.93 (5.5) -> 0.75
  (6.5) -> 0.53 (7.5 GHz), passive and dipping toward the expected
  patch resonance (~7 GHz for the 16 mm patch on eps 2.2).
- Substrate mode with a trivial substrate (`0.0 CONST_EPS_1.0`, MOI
  terms off) reproduces the free-space application path: EFAntenna Z11
  287.5+82.0j vs 288.7+82.0j ohm; CPW imaginary parts within 0.2-0.7%
  (the iwA line-term difference documented above). Matrix-level check:
  `AssembleMOIMatrix` vs `AssembleBEMMatrix` for the same geometry with
  eps=1 agree to 5e-4 relative on the largest entries (cubature
  accuracy).
- `tests/TestScuffRFSubstrate.py` (CTest `ScuffRFSubstrate`): covers
  `--substratefile`, the `SUBSTRATE...ENDSUBSTRATE` geo path
  (must reproduce the `--substratefile` Z11 exactly), the
  mutual-exclusion diagnostic, Z/S file consistency, and passivity.
- `ScuffRF`, `ScuffRF190`, `UnitTests`, `TypedCli`, `Geometry`,
  `MeshParser` all pass; full CTest suite and an ASan/UBSan substrate
  run pass (see this note's "Verification" addendum below if a failure
  appears later).

- The ASan/UBSan substrate e2e run also exposed two latent UBs in
  `libs/libSubstrate/MOI.cc`, both fixed 2026-12-06: (a)
  `PhiVDFunc_ScalarGFs` read `dRhoZMax[1]` and `RhoZ[1]` out of bounds
  for 1D (fixed-z) interpolation tables — the `zFixed` member of
  `PhiVDFuncData` was set for exactly this purpose but never consumed;
  (b) `GetSGFCorrection_MOI` indexed a `double[3]` array with SGF slot
  labels up to `_SGF_DZPHI`=4 (and the write/read index pairs were
  mismatched, so even in-bounds entries compared terms against the
  wrong reference values).  Neither changed the substrate-mode numbers
  (Z11/S11 byte-identical before/after the (b) fix at 5 GHz).

## Remaining work

- `--Moments` in substrate mode (needs KN access through the solver;
  currently rejected with a clear message).
- The scuff-ldos and scuff-scatter halves of HomerReid #236/#211/#145
  (implicit substrate support there) are untouched.
- The scuffSolver delta-gap Z neglects the iwA line integral; for
  two-terminal ports on extended structures this is measurable
  (sub-percent in the CPW example). A full implementation would line-
  integrate `GetRFFields` between terminal reference points, which the
  libscuffSolver port representation (`RWGPortList`) does not currently
  retain.
- Direct-evaluation fallback of `GetScalarGFs_MOI` (no interpolator)
  produced wildly wrong matrix values in the pre-#1 runs; with correct
  interpolator ranges it is exercised only off-grid (z != zSGFI), but
  its accuracy off the interpolation range should be audited before
  relying on it elsewhere.
- The standalone libSubstrate test programs
  (`libs/libSubstrate/tests/t*.cc`) are not wired into CMake and no
  longer compile (`tMOISGFs` uses `CLI::App` without including
  `ScuffCLI.h`, and the vendored CLI11 rejects its `double[6]` option
  types); they predate this work and were not repaired here.
