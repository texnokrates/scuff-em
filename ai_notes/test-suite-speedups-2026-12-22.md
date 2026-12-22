# Test-Suite Speedups with Minimal Coverage Loss (2026-12-22)

Goal: cut the wall-clock cost of the CTest suite while preserving what each
test actually verifies — following the "remove redundant sampling, keep every
distinct check" principle: where a calculation is swept over many sample
points (frequencies, angles, finite-difference steps, mesh cells), keep a
sparser but still representative sample and regenerate stored reference data.

Baseline (workstation `belgrad`, 6 cores, `ctest -j 2`,
`SCUFF_TEST_OMP_THREADS=2`, native `build/` tree, all 24 tests passing):

| test                | wall s | comment |
|---------------------|-------:|---------|
| BEMComplexOmega     | 403.5  | 13 sphere BEM assemblies of 654x654 |
| ScuffNEQImpedance   | 287.0  | part-B analytic comparison on 1024-BF sheet pair |
| Mie                 | 196.0  | 15-frequency sweep |
| ScuffNEQDSI         | 132.5  | not reduced (see below) |
| PeriodicCylinder    | 131.5  | not reduced |
| MagneticDipole      | 117.6  | not reduced |
| Fresnel             | 24.6   | 19-angle scan |
| (all 24 tests)      | 731.9  | full-suite wall time |

## Changes

### 1. `BEMComplexOmega` (403 -> 46 s serial, 8.8x)

The Cauchy-Riemann holomorphicity unit test assembled the 654-BF
Sphere_327 BEM matrix 13 times (1 norm + 4 evaluations x 3 Delta values
1e-4/1e-5/1e-6). Two redundant-sampling reductions, all code paths kept:

- `tests/unit/CRDrudeSphere.scuffgeo` now uses `Sphere_138.msh` (92 panels,
  276 BFs) instead of `tests/Mie/Sphere_327.msh`. The sphere is only a
  vehicle for the flipped-`csqrt2` branch + dispersive-cmatheval coverage;
  holomorphicity is mesh-independent. `tests/unit/CMakeLists.txt` copies
  the mesh from `examples/SolidSphere/`.
- The 3-point Delta sweep stays on the cheap octahedron (which carries the
  Delta-convergence evidence: residual -> 0 as Delta -> 0); the sphere is
  checked at a single Delta = 1e-4 (`BEMComplexOmegaTest.cc`).

Measured relative CR violations after the change: octahedron
7.7e-9 / 8.0e-11 / 3.7e-10 (unchanged), sphere 1.6e-7 vs the 1e-4 pass
threshold (~640x margin; the audit note in
`complex-omega-audit-2026-12-06.md` recorded 3.1e-8 for the 218-panel
sphere — the 92-panel sphere is ~5x noisier, still deep inside tolerance).

### 2. `ScuffNEQImpedance` part B (287 -> 37 s serial, 7.8x)

The absolute Polder-van Hove comparison used a 4.0x4.0 sheet with 16x16
cells (1024 BFs). Measured BEM-vs-analytic relative deviations (6 threads):

| variant            | rel deviation | part-B time |
|--------------------|--------------:|------------:|
| 4.0 side / 16 cells (old) | 0.0804 | 107 s |
| 2.0 side / 8 cells        | 0.3986 — FAILS the 20% band | 17 s |
| 4.0 side / 8 cells (new)  | 0.0853 | 17 s |

The deviation is dominated by the finite-size (edge) effect, not panel
resolution: shrinking the sheet fails badly, coarsening the mesh at fixed
footprint costs almost nothing. `write_square_msh(big, 4.0, 16)` ->
`(big, 4.0, 8)`. The `TIMEOUT 4200` property in `tests/CMakeLists.txt` is
kept (deliberate headroom for 2-thread shared machines, commit f367424a).

### 3. `Mie` (196 -> 58 s serial, 3.4x)

`tests/Mie/OmegaFile`: 15 uniform frequencies 0.2..3.0 step 0.2 -> 6
frequencies 0.2 / 0.6 / 1.0 / 1.6 / 2.2 / 3.0 (both endpoints kept, spread
over the whole range). All four checklist comparisons (EPFile fields,
EMTPFT, DSIPFT, Moments) still run at every kept frequency. Reference
files regenerated with the current build via `TestMie.sh --reference`
(OMP_NUM_THREADS=2, matching ctest) and copied back into
`tests/Mie/reference/`.

Side effect: ASan-tree `Mie` was measured at ~1850 s on `belgrad`
(50 s over its 1800 s ctest budget — the known budget casualty in
`ai_notes/local/belgrad/`); the 6-frequency run fits again (measured:
see ASan section).

### 4. `Fresnel` (25 -> 14 s serial, 1.8x)

`tests/Fresnel/TestFresnel.sh`: `--ThetaPoints 19` -> `9` (keeps theta=0
normal incidence and theta=85 near-grazing endpoints plus 7 interior
samples of the smooth Fresnel curves; both frequencies kept). Reference
regenerated via `TestFresnel.sh --reference` (444 -> 44 lines in
`E10HalfSpace_40.transmission`).

## Results (native tree, `ctest -j 2`, same machine/regime as baseline)

- All 24 tests pass.
- Full-suite wall time 731.9 s -> 284.8 s (2.6x). Serial sum of the four
  reduced tests: 911 s -> 154 s.
- clang-tidy changed-lines ratchet clean under clang-tidy-22 (GCC-14 pin).

## ASan verification (`build-asan`, standalone runs on `belgrad`)

| test | before (s) | after (s) | speedup | result |
|------|-----------:|----------:|--------:|--------|
| ScuffNEQImpedance    | ~3029 | 603 | 5.0x | Passed (detect_leaks=0) |
| Mie                  | ~1850 | 729 | 2.5x | Passed (detect_leaks=0) |
| BEMComplexOmega      | ~2000 (est., never completed standalone) | 225 | ~8.9x (est.) | Numerics pass; LSan exit report (see below) |

- `Mie` was the known ASan budget casualty on this box (~1850 s vs its
  1800 s ctest TIMEOUT, see `ai_notes/local/belgrad/`); at 6 frequencies it
  now passes in 729 s with ~1000 s of headroom.
- `BEMComplexOmega` under ASan reproduces the LeakSanitizer exit report
  documented in `complex-omega-audit-2026-12-06.md` (runner caveat): all
  21 leak records (17.9 kB) sit in the process-lifetime global MatProp
  database + cmatheval evaluator created when parsing the DRUDE_TEST
  material — zero records touch mesh/BEM code, and the material setup is
  identical pre/post change, so this is the pre-existing by-design global
  cache leak, not a regression. Run it with `ASAN_OPTIONS=detect_leaks=0`;
  the 11 CR checks then pass with residuals byte-identical to the native
  run (octahedron 7.7e-9/8.0e-11/3.7e-10, sphere 1.564e-7 vs the 1e-4
  threshold).
- `tests/CMakeLists.txt` still budgets `ScuffNEQImpedance` TIMEOUT 4200 s
  (deliberate headroom for 2-thread shared machines); the measured
  sanitizer time dropped from ~50 min to ~10 min.

## Deliberately NOT reduced (remaining cost centers)

- `ScuffNEQDSI` (133 s native, ~480 s ASan): the NC=50-vs-302 Lebedev
  cubature-consistency checks ARE the regression (silent NC=302 fallback
  was the defect); the 5% EMT-vs-DSI302 tolerance is mesh-converged on
  the 80-panel spheres. No redundant sampling to remove.
- `PeriodicCylinder` (132 s native): each of the 4 scuff-scatter runs
  targets a distinct defect mechanism of upstream #218 (K[2] overflow,
  RhoPoints overflow, E1>E2 overflow, period invariance) at a frequency
  chosen for that mechanism.
- `MagneticDipole` (118 s native): all 5 sphere runs feed tolerance-tight
  cross-method agreements (duality 1e-6, IFFile equivalence 1e-9); a
  coarser sphere would blow the tolerances, not just the runtime.
- `PeriodicNEQ`, `MultiFieldPFT`, scuff-rf trio, `TransFile`: frequency
  counts are already minimal (1-2 per run); the run counts are mapped to
  distinct upstream defects.

## Reference-data regeneration recipe (for future sampling changes)

```bash
# from a scratch dir containing the test inputs (copies of tests/Mie/* or
# tests/Fresnel/* data files), with the current build:
PATH=build/bin:$PATH CHECKSCUFFDATA=build/bin/CheckSCUFFData \
  OMP_NUM_THREADS=$SCUFF_TEST_OMP_THREADS bash tests/Mie/TestMie.sh --reference
# then copy the generated reference/ files back into tests/Mie/reference/
```

`CheckSCUFFData` compares every reference record against the data file, so
reference files must be regenerated whenever the sampled input set changes.
