# Upstream `HomerReid/scuff-em` Open Issues Triage (2026-12-03; updated 2026-12-21)

Triage of open issues on <https://github.com/HomerReid/scuff-em/issues> as of 2026-12-03 (102 open non-PR issues total; 19 installation/packaging/build-environment issues excluded, along with pure usage/documentation/Python-wrapper questions).

Evaluated against our fork on branch `oc` at commit `19047869`.

---

## Status Summary

| Status | Issues |
|---|---|
| **Fixed in our fork** | #250/#184 (GMSH MSH v4), #246 (`scuff-integrate` `.SRFlux` `DataColumn 0`), #245 (`--TransFile` in `scuff-scatter` & `scuff-ldos`), #217 (`LATTICE` in `scuff-neq` + periodic `libscuff`/`libTriInt` fixes), #231 (`scuff-rf` `--FVMesh`), #190 (`scuff-rf` port files), #237/#229/#180 (`scuff-integrate` `.SIFlux` integration), #47 (LU-factorized `HMatrix` HDF5 round trip), #234 (`scuff-rf` NULL `FILE*` on unwritable output paths), #218 (1D Ewald `EOpt` overflow for fine 1D periodic fibers), #155 (`scuff-neq` `--DSIPoints`/`--DSIMesh` dispatch + unchecked file opens), #232 (EMTPFT/MomentPFT extinction with multiple incident fields), #115 (`scuff-neq` `--PlotFlux` with `--EMTPFT`), #54 (CRLF input files), #98 (magnetic-dipole point sources in `scuff-scatter`), #117 (EMT-method `SURFACE_IMPEDANCE` thermal sources; see section 2f) |
| **Partially addressed in our fork** | #22 (PFT unit tests), #18 (const-correctness), #141 (`scuff-tmatrix` factor/units) |
| **Reproduced / Confirmed still present** | #117 |
| **Partially addressed in our fork** (also see next table row) | #236/#211/#145 — `scuff-rf` substrate support landed 2026-12-06; `scuff-ldos`/`scuff-scatter` halves still open |
| **Not yet tested (nontrivial / needs full repro)** | #247, #243, #208, #171, #144, #139, #130, #120, #96, #82, #64, #58, #57, #29, #24 |
| **Open functionality gaps** | #173, #143, #44/#38; #117 EMT-method sheet thermal sources fixed 2026-12-21 (section 2f); OPFT/DSI sheet-source trace formalism still open |

---

## 1. Issues Fixed in Our Fork

### #250 & #184 — Support GMSH `.msh` v4 format
- **Links:** <https://github.com/HomerReid/scuff-em/issues/250>, <https://github.com/HomerReid/scuff-em/issues/184>
- **Summary:** GMSH 4.0+ changed the default `.msh` file format, which upstream SCUFF-EM could not read (requiring `-format msh2` workaround).
- **Status:** **FIXED** in commit `4d740c8a` (`[libscuff,cmake,tests,ci] Add native MSH v4 (4.0-4.2) reader and optional libgmsh backend`). Native MSH 4.0–4.2 (ASCII and binary) reader is enabled by default, with an optional `SCUFF_WITH_GMSH=ON` `libgmsh` C-API backend. See `ai_notes/msh4-and-libgmsh-assessment-2026-12-02.md`.

### #246 — `[scuff-neq & scuff-integrate] error: --DataColumn 0 not in range [1,239778]`
- **Link:** <https://github.com/HomerReid/scuff-em/issues/246>
- **Summary:** `scuff-integrate` failed to autodetect `.SRFlux` files, reporting `--DataColumn 0 not in range [...]`.
- **Status:** **FIXED** in commit `041a9579` (`[scuff-neq,scuff-integrate] Migrate to typed CLI11 options`), where `DataColumns` in `applications/scuff-neq/scuff-integrate.cc` (lines 280–308) was converted from a fixed-size C array with manual count tracking to `std::vector<int>` populated via `push_back()` and `NumData = DataColumns.size()`.
- **Note:** A minor bounds-check typo remains at `applications/scuff-neq/scuff-integrate.cc:364` (`DataColumns[nd] <= NR` checks row count instead of column count `NC`).

### #245 — Non-physical results with geometric transformations (`TransFile`) in `scuff-scatter`
- **Link:** <https://github.com/HomerReid/scuff-em/issues/245>
- **Summary:** Using `--TransFile` in `scuff-scatter` for two side-by-side spheres produced asymmetric and **negative** absorbed power on `Sphere2`, even for `TRANS Default` (identity transform) and rigid-body translation of both spheres.
- **Root causes & fixes (2026-12-03):**
  1. `applications/scuff-scatter/scuff-scatter.cc` stamped lower off-diagonal BEM blocks with `M->InsertBlockAdjoint(...)` (conjugate transpose) instead of `M->InsertBlockTranspose(...)` (non-conjugate transpose) when `NumTransformations > 1`, corrupting the complex-symmetric real-frequency BEM matrix.
  2. When `--TransFile` had a single entry (`NumTransformations == 1`), `G->AssembleBEMMatrix` ran *before* `G->Transform`.
  3. Diagonal-block reuse + symmetric off-diagonal mirroring was also applied unconditionally even for periodic geometries (`LDim > 0`, where `kBloch != 0` breaks symmetry and rotations change diagonal blocks), substrates, MMJs, and `SCUFF_MATRIX_2018`; now gated on `ReuseDiagonalBlocks` with full `G->AssembleBEMMatrix` fallback after `G->Transform`.
  4. When `!NeedIncidentField` (e.g. `--HDF5File` export), `continue` skipped `G->UnTransform()`, accumulating transforms across iterations.
  5. Fixed the identical copy-pasted `InsertBlockAdjoint` / single-transform / `ReuseDiagonalBlocks` bugs in `applications/scuff-ldos/GetLDOS.cc`, along with a heap buffer overflow in `applications/scuff-ldos/scuff-ldos.cc` (`FDim` omitted `* Data->NumTransforms`) and a missing `WhichTransform` offset in `WriteData` (`applications/scuff-ldos/GetLDOS.cc`).
- **Verification:** On the `Sphere_138.msh` repro, `Sphere1` PAbs = `6.972421e-05` and `Sphere2` PAbs = `6.960576e-05` now match the no-`--TransFile` baseline to all printed digits for both `Default` and `1.0`. Automated CTest regression added in `tests/TestTransFile.py` (`TransFile`).
- **Separate pre-existing findings uncovered during investigation (not changed here to avoid disturbing `tests/Mie`):**
  - `SCUFF_EMTPFTI_EHDERIVATIVES2` (`libs/libscuff/EMTPFT.cc:336-364`, default EMTPFT method) leaves `Args->XTorque` at `{0,0,0}` (mismatching `ExtinctionPFTIntegrand`'s `G->Surfaces[ns]->Origin` under translations), leaves `PFT_XTORQUE2..PFT_ZTORQUE2` and index `16` uninitialized, and zeroes reverse-pair torques `11..15` (so `EMTPFT` torques break translation invariance and two-body symmetry, though `DSIPFT` torques are clean; `tests/Mie/reference/LossySphere_327.EMTPFT` currently bakes in method-1 `Tz`).
  - `ComputeFIBBIData` triggered UBSan (`load of value ..., which is not a valid value for type 'bool'`) at `libs/libscuff/GCMatrixElements.cc:120` — **fixed** by initializing `Data->DeSingularize = false` in `ComputeFIBBIData`.

### #217 — Segfault when using `LATTICE` option in `scuff-neq`
- **Link:** <https://github.com/HomerReid/scuff-em/issues/217>
- **Summary:** Running `scuff-neq` on a `LATTICE` geometry without `--OmegaKBFile` segfaulted in `scuff::StampInNeighborBlock()` (`libs/libscuff/AssembleBEMMatrix.cc:82`) with `kBloch = 0x0` (and passing `--OmegaKBFile` upstream failed due to `!OmegaKBPoints==0` operator-precedence inversion, already fixed on `oc` in `5ce3a31f`).
- **Root causes & fixes (2026-12-03):**
  1. `RWGGeometry::AssembleBEMMatrixBlock` (`libs/libscuff/AssembleBEMMatrix.cc`) and `RWGGeometry::GetRFMatrix` (`libs/libscuff/GetFields.cc`) lacked the `LBasis != nullptr && kBloch == nullptr` null guard that `AssembleBEMMatrix` already had, dereferencing null `kBloch`. Added clean `ErrExit` guards.
  2. `applications/scuff-neq/WriteFlux.cc` stamped lower off-diagonal BEM blocks with `M->InsertBlockTranspose(...)`, which is invalid for periodic geometries at nonzero `kBloch` (breaking reciprocity by >3×). Now allocates and assembles `ULower` `(nsp, ns)` explicitly when `kBloch != 0`.
  3. `GetSRFluxTrace` / `GetDSIPFTTrace` (`libs/libscuff/DSIPFT.cc`, `PFTOptions.h`, `GetPFT.cc`) ignored `kBloch` and hardcoded `G->GetRFMatrix(Omega, nullptr, ...)` (crashing with null `kBloch` on periodic geometries); plumbed `kBloch` through with `MinuskBloch = true` (matching `GetFields`/`GetDyadicGFs`) and set `PFTOpts->kBloch` in `WriteFlux.cc`.
  4. `GetOPFT` (`libs/libscuff/OPFT.cc`) omitted periodic straddler cross-overlaps recorded in `RWGSurface::PhasedBFCs`; added Bloch-phased unit-cell panel integration when `G->LBasis && S->TotalStraddlers > 0`.
  5. `GetEMTPFTMatrix` (`libs/libscuff/EMTPFT.cc`) uses the free-space kernel and does not support periodic geometries; added a clean `ErrExit` guard and switched `scuff-neq`'s default PFT method for `LATTICE` geometries from `--EMTPFT` to `--OPFT`.
  6. Wired Brillouin-zone integration (`InitBZIArgs` / `GetBZIntegral`) into `scuff-neq` when `--Omega`/`--OmegaFile` is used on `LATTICE` geometries without `--OmegaKBFile` (writing BZ-integrated output without `kBloch` columns plus `.byOmegakBloch` samples), fixed `--OmegaKBFile` to accept 2-column `(Omega, kx)` files for 1D lattices (and fixed the `--OmegaKBPoints` typo in error messages), and replaced `mallocEC(sizeof(*SNEQD))` with `std::make_unique<SNEQData>()` RAII.
  7. Fixed three bugs uncovered while verifying periodic examples under ASan + UBSan + LSan:
     - `libs/libTriInt/BZIntegration.cc`: restored four `HMatrix *RLBasis = Args->RLBasis;` lines accidentally replaced by default-null `std::unique_ptr<HMatrix> RLBasis;` in `1d031172`.
     - `libs/libscuff/GBarAccelerator.cc`: replaced fixed `double RhoPoints[1000]` stack buffer in the 1D path with `std::vector<double>` (preventing stack buffer overflow on 1D periodic `SiliconBeams`).
     - `libs/libscuff/PBCSetup.cc`: freed leaked temporary arrays `NewVertices`, `NewEdges`, `NewPanels` in `RWGSurface::AddStraddlers`.
- **Verification:** Verified under ASan + UBSan (`build-asan/`) on 2D periodic finite-thickness lossy slabs (OPFT and gap `SRFlux * A_cell` match exact analytical multilayer Fresnel / Polder–van Hove formula and satisfy reciprocity, `k <-> -k` symmetry, and lateral momentum signs) and 1D periodic lossy beams (`examples/SiliconBeams` + 8-panel beams), both with `--OmegaKBFile` and with BZ integration (`--Omega`). Added C++ unit tests (`Geometry`: `TestPeriodicNullKBlochGuards`, `TestBZIntegration`) and CTest regression `tests/TestPeriodicNEQ.py` (`PeriodicNEQ`).

---

## 2. Bugs Confirmed / Reproduced on Current Branch (`oc`)

### #232 — Wrong `PFTFile` / `EMTPFTFile` when using `scuff-scatter` with multiple incident fields
- **Link:** <https://github.com/HomerReid/scuff-em/issues/232>
- **Summary:** When multiple incident fields are summed (e.g., two `--pwDirection`/`--pwPolarization` pairs), `--EMTPFTFile` (and `--PFTFile`) reports incorrect absorbed power, whereas `--OPFTFile` and `--DSIPFTFile` match the equivalent single-field calculation.
- **Repro:** `Sphere_138.msh` with `CONST_EPS_4+1i` at `--Omega 0.5`: compare two summed plane waves `(0,0,1)/(1,0,0) + (0,0,1)/(1,0,0)` against a single plane wave `(0,0,1)/(2,0,0)`.
- **Observed on `oc` (2026-12-04):** **REPRODUCED** — and `--MomentPFTFile` is wrong by the same mechanism (`1.153393e-03` vs the correct `2.997281e-03`).
  - Single PW `(2,0,0)`: `EMTPFT` = `2.967026e-03`, `OPFT` = `2.966596e-03`, `DSIPFT` = `2.967025e-03`, `Moment` = `2.997281e-03`.
  - Two summed PWs `(1,0,0)+(1,0,0)`: `OPFT` = `2.966596e-03`, `DSIPFT` = `2.967025e-03`, **`EMTPFT` = `1.173123e-03`**, **`Moment` = `1.153393e-03`**.
- **Status:** **FIXED** (2026-12-04; see section 2c).

### #231 — `YagiUdaAntenna` example fails with `error: could not open file View.Light = 0; View.Visible = 0;`
- **Link:** <https://github.com/HomerReid/scuff-em/issues/231>
- **Summary:** `scuff-rf` `FieldPatterns` (`--FVMesh`) failed because `MakeMeshPlot()` was called with `PPOptions` in the `TransFile` argument slot (`applications/scuff-rf/OutputModules.cc:279`: `MakeMeshPlot(RFFluxMDF, (void *)Data, FVMesh, PPOptions, OutFileName);`), so `ReadTransFile()` tried to open the literal GMSH option string as a transformation file. The issue reporter's follow-on failure (warning `Mesh data function returned wrong-size DataMatrix` + segfault) had two further root causes.
- **Root causes & fixes (2026-12-03):**
  1. `applications/scuff-rf/OutputModules.cc`: `ProcessFVMesh` passed `PPOptions` in the `TransFile` slot of the free `MakeMeshPlot(MDFunc, UserData, MeshFile, TransFile, OutFileBase, PPOptions, UseCentroids)`; now passes `TransFile=nullptr` and `FileBase` as `CallerFileBase` (MakeMeshPlot appends `.<MeshFileBase>` itself, so outputs are the documented `<FileBase>.<FVMeshBase>.pp` instead of a doubled mesh name).
  2. The `RFFluxMDF` mesh-data function read the number of evaluation points as `XMatrix->NR` (=3) although the documented `MakeMeshPlot` convention (`libs/libscuff/Visualize.cc`) is a 3×NX matrix with points in columns (as `RFFieldsMDF` in `libs/libscuffSolver/OutputModules.cc` correctly does); the resulting 3-row `DataMatrix` tripped the "wrong-size DataMatrix" check.
  3. The free `MakeMeshPlot` (`libs/libscuff/Visualize.cc`) dereferenced the null result of a failed per-transform plot (`I->N`), producing the reported segfault; now returns null gracefully. Also replaced the fixed 100-char `snprintf` file-base buffers with `std::string` (they silently truncated long mesh/transform names) and the fixed `char ndBuffer[10]` default column name (truncation for nd >= 8 digits).
  4. ASan during the verification run additionally exposed a pre-existing heap-buffer-overflow in the `scuff-rf` frequency sweep loop (`applications/scuff-rf/scuff-rf.cc`): the increment clause `Freq=FreqList->GetEntryD(++nf)` read one entry past the end of the frequency vector on the final iteration (and the loop dereferenced a null `FreqList` when no frequencies or `--portcurrentfile` were given). The loop is now a plain indexed sweep guarded on `FreqList`.
- **Verification:** The upstream `examples/YagiUdaAntennas` `RunScript.FieldPatterns` scenario (DipoleAntenna, YUAntenna_N2, YUAntenna_N4 with `--FVMesh Hemisphere.msh`) now runs to completion under ASan + UBSan, writing the documented `*.Hemisphere.pp` files with all six data views (`Ex`, `Ey`, `Ez`, `|E|`, `|H|`, radial Poynting flux) and the PPOptions header; the only sanitizer findings remaining at exit are the long-standing by-design global-cache leaks (FIPPICache, port list). Added CTest regression `tests/TestScuffRF.py` (`ScuffRF`), which also covers the `--ZParameters` frequency sweep.

### #190 — `scuff-rf` `EdgeFedAntenna` port file rejects `POSITIVE` keyword
- **Link:** <https://github.com/HomerReid/scuff-em/issues/190>
- **Summary:** Running the documented `EdgeFedAntenna` example with `EFAntenna.ports` fails with `unknown keyword POSITIVE`. The `scuff-rf` manual documents only the `POSITIVE`/`NEGATIVE` vertex-list syntax (see `doc/docs/applications/scuff-rf/scuff-rf.md` Section 3A and `examples/MicrostripDevices/portFiles/`), but the parser in `applications/scuff-rf/RWGPorts.cc` accepted only the legacy `POBJECT`/`PSURFACE`/`PEDGES`/`PPOLYGON`/... keywords.
- **Root causes & fixes (2026-12-03):**
  1. Rewrote the port representation in `applications/scuff-rf/RWGPorts.{h,cc}`: the old per-terminal single-surface representation with parallel `malloc` arrays (`PPanelIndices`, `PPaneliQs`, `PLengths`, ...) could not express the documented format (point-defined terminals, terminals spanning multiple surfaces such as `CPW.ports`' negative terminal across the two flank objects, or a missing negative terminal). Every terminal entry (`RWGPortEdge`) now carries its own surface pointer plus the panel / apex-vertex / reference-length triple, and `ParsePortFile()` returns `std::vector<RWGPort>`.
  2. The parser now accepts `POSITIVE|NEGATIVE x1 y1 z1 [x2 y2 z2 ...]` (repeated lines accumulate): 1 vertex = point terminal (all mesh panels with a vertex at the point, snapped within 1e-6 of the geometry diagonal), 2 vertices = line-segment terminal, 3+ vertices = polygon terminal, mirroring the `libscuffSolver` port semantics (`libs/libscuffSolver/RWGPorts.cc`). A missing `NEGATIVE` line is allowed (negative terminal at spatial infinity: no RHS/field contribution, scalar-potential-only port voltage).
  3. All legacy keywords keep working (`POBJECT`/`PSURFACE`/`MOBJECT`/`MSURFACE`, `PEDGES`/`MEDGES`, `PPOLYGON`/`MPOLYGON`, `PLINE`/`MLINE FROM..TO..` as used by `examples/TwoTabCapacitor/C10.ports`, `PREFPOINT`/`MREFPOINT`), preserving their per-surface search semantics.
  4. Additional defects fixed in the touched code: `PEDGES`/`MEDGES` accepted edge index `== NumExteriorEdges` (read one past `HalfRWGEdges`); unchecked `sscanf()` conversions could leave terminal data uninitialized on malformed input; a missing negative terminal divided by a zero perimeter and read uninitialized `MRefPoint`; the artificial 100-edges-per-terminal cap was dropped; port files with zero ports or an unterminated `PORT` clause now abort with clear diagnostics.
- **Separate pre-existing finding uncovered by ASan during verification (fixed here):** `main()` in `applications/scuff-rf/scuff-rf.cc` reused the loop variable `np` for both the Z-parameter port-row loop and the four `--Moments` panel loops (`for(np=0; np<PSD->NR; np++)`), so with `--Moments --ZParameters` the panel loops clobbered `np` and `ZMatrix->SetEntry(np, npp, ...)` wrote ~`TotalPanels` rows past the `NumPorts x NumPorts` matrix (ASan: heap use-after-free in adjacent freed chunks; with `NumPorts>1` the Z/S-parameter rows were silently corrupted as well). Fixed by using a dedicated loop variable.
- **Verification:** The upstream `examples/MicrostripDevices` scenarios now run to completion under ASan + UBSan + LSan: `EFAntenna.ports` (the issue's file), `CPW.ports` (16-edge negative terminals spanning two surfaces), point ports, `--ZParameters` (finite nonzero Z11), `--Moments`, and `--EPFile` with `--portcurrentfile`. Legacy port files produce byte-for-byte identical numerical output (verified: `examples/YagiUdaAntennas` `DipoleAntenna_Medium` Z-parameters at 3.2/4.0 GHz, `OMP_NUM_THREADS=1`). Added CTest regression `tests/TestScuffRF190.py` (`ScuffRF190`).

---

## 2a. Issues Fixed in Our Fork (Second Batch, 2026-12-03)

### #237, #229, #180 — `[scuff-integrate] error: Interp1D: grid must have 2 or more data points` (and silent garbage results)
- **Links:** <https://github.com/HomerReid/scuff-em/issues/237>, <https://github.com/HomerReid/scuff-em/issues/229>, <https://github.com/HomerReid/scuff-em/issues/180>
- **Summary:** Three users running `scuff-integrate` on `scuff-neq` `.SIFlux.EMTPFT` / `.SIFlux.DSIxxx` files got `Interp1D: grid must have 2 or more data points (aborting)`, or (when no abort happened) silently wrong numbers.
- **Root causes & fixes (2026-12-03), four independent defects:**
  1. `HMatrix::ImportFromText` (`libs/libhmat/TextIO.cc`): the column-counting pass counts non-numeric tokens as columns (the 20171028 "allow strings, read as zeros" update), but the reading pass skipped them entirely, shifting every field after a non-numeric token one column to the left. Every `scuff-neq` `.SIFlux` row starts with the geometrical-transform *tag string* (e.g. `DEFAULT` or a named `.trans` tag; only single-identity and `TRANS <numeric>` transforms produce numeric tags), so `scuff-integrate`'s `.SIFlux` autodetect then sorted/grouped on data columns instead of (tag, SD index): each (source,dest) frequency sweep shattered into single-row groups → the reported `Interp1D` abort. Fixed by advancing the column position for non-numeric fields in the reading pass (they remain stored as zero).
  2. `RowSorter::operator()` (`libs/libhmat/Sort.cc`): returned `true` for rows with *identical* sort keys, violating `std::sort`'s strict-weak-ordering requirement — one duplicated frequency in the user's OmegaFile (identical tag/SD/omega rows) made libstdc++'s unguarded insertion sort run off the row-index array (ASan: heap-buffer-overflow inside `std::sort`), scrambling the grouping (same `Interp1D` symptom) and corrupting memory. The comparator's loop increment also read `SortColumns[size]` out of bounds on every full walk. Fixed: comparator returns `false` for equivalent rows and the loop no longer over-increments.
  3. `scuff-integrate.cc` temperature lookup: `TemperatureMatrix->GetEntryD(nTemp, SourceObject+1)` — but `SourceObject = SD/10` is already 1-based and column 0 of the temperature matrix is the environment. Lower-index source objects read the *wrong object's* temperature, giving vanishing integrals whenever that wrong temperature equalled the environment temperature (exactly the `--Temperature 0 300 --Temperature 1 800 --Temperature 2 300` pattern in the issues → all integrals for source object 1 silently zero, since pcubature then sees an identically-zero integrand); the highest-index source object read *past the end of the matrix* (ASan: heap-buffer-overflow at `scuff-integrate.cc:545`; heap garbage as the temperature in plain builds). Fixed to `GetEntryD(nTemp, SourceObject)`. Diagnosed via a gdb/printf-instrumented build: the integrand received correct spectral values yet `pcubature` "converged" to zero after the first rule because ΔΘ ≡ 0.
  4. Per-destination totals rows: the accumulator reset `memset` was guarded by `SourceObject==0`, unreachable for object-indexed SD values (SD ≥ 11), so totals accumulated across geometrical transformations; totals were printed after source `NSource-1` instead of the last source `NSource` (premature, and never with all contributions); the totals rows printed `DataColumns[ParmColumns[np]]` instead of `ParmColumns[np]-1` (frequency instead of tag); and both SD output columns were written without a trailing space, gluing them to the following column. Fixed (allocation is zeroed via `mallocEC`; per-destination slots are re-zeroed after each totals row).
- **Hardening in the same code paths:** column-range checks compared column indices against the *row* count `NR`, silently accepting out-of-range columns whose `GetEntryD` reads past matrix rows; now bounded by `NC`. Frequency de-duplication now also collapses a duplicated first pair (`NSamples>0` instead of `>1`; duplicated X values make Interp1D's interior 4-point solves singular). Groups with fewer than two distinct frequency samples now abort with a diagnostic naming the file, row range and the likely causes (single-frequency OmegaFile, `--FreqRelTol`, DSI frequency lists).
- **Verification:** `tests/unit/TestMain.cc` gained `hmatrix sort` (duplicate keys + data preservation) and `hmatrix text IO` (string-tag column alignment) unit tests; new CTest regression `tests/TestScuffIntegrate.py` (`ScuffIntegrate`) checks `scuff-integrate` on synthetic scuff-neq-style `.SIFlux` files with string and numeric tags against analytically integrated tabulated data (incl. per-destination totals rows and clean rejection of out-of-range `--DataColumn`). Reproduced and verified on real `scuff-neq` output for `examples/SiO2Spheres` (two-sphere geometry, 5-frequency OmegaFile, no TransFile → tag `0.0`): pre-fix, the ASan build aborted at the temperature-matrix overread and the plain build returned all-zero integrals; post-fix, integrated PAbs/PRad satisfy the two-sphere reciprocity relation to integration tolerance.

### NanoComp fork sweep (2026-12-03, user request)
- The NanoComp fork (`https://github.com/NanoComp/scuff-em.git`, branch `master`) contains 15 commits by Steven G. Johnson dated 2024-10-17 since the 2018 merge-base `9c6d0cb7`; five of them are cherry-picks of our own 2019–2020 commits (already in `oc`, often in better form — e.g. their GetYlm copy still has `m%1` where our fix uses `m%2`).
- Applied from their sweep: the `abs()`→`fabs()` double-truncation fixes in `libs/libSpherical/zbsubs.c` (their commit `dc84dd1e`, our backlog item M-14 in `ai_notes/c++23-migration-plan-2026-10-26.md`) and the defensive `int Column = 1` in `tests/CheckSCUFFData.cc` (their `9c33a711`). Their other fixes (`libhmat` `DoDot` `A->N != B->N`, `!OmegaKBPoints` precedence, `AnalyticalDGFs` parenthesization) were already present on `oc`.
- NanoComp has **no** fixes for #237/#229/#180 (the affected files are byte-identical to the 2018 upstream merge-base); their branch also carries wholesale CRLF churn, so fixes were re-applied by hand rather than cherry-picked.

### #47 — `HMatrix::LUSolve()` for an already-factorized `HMatrix` imported from HDF5
- **Link:** <https://github.com/HomerReid/scuff-em/issues/47>
- **Summary:** Importing an already-LU-factorized `HMatrix` from HDF5 still required calling `LUFactorize()` before `LUSolve()`: `LUFactorize()` stores the pivot permutation in the `ipiv` member, `LUSolve()`/`LUInvert()` abort with "LUFactorize() must be called before LUSolve()" whenever `ipiv == nullptr`, and the `ipiv` array was not persisted by `ExportToHDF5()` — so the factorized state was unrecoverable from the file, and round-tripping an expensive factorization (e.g. BEM matrices reused across solves) was impossible.
- **Root cause & fix (2026-12-03):** `HMatrix::ExportToHDF5()` (`libs/libhmat/HDF5IO.cc`) wrote only the matrix entries; it now additionally writes the `NR`-entry pivot array to an auxiliary dataset `<Name>_ipiv` whenever `ipiv != nullptr`, and `ImportFromHDF5()` restores it after reading the matrix data (with the dataset size checked against `NR`; wrong-size or unreadable `_ipiv` datasets set `ErrMsg` rather than silently fabricating unusable pivots). Files written by older exports import unchanged (no `_ipiv` dataset → `ipiv` stays null → `LUSolve()` still refuses cleanly), and the on-disk layout of the main matrix dataset is untouched. All five factorize paths that use `ipiv` (real/complex normal storage via `xgetrf`, real symmetric / complex hermitian / complex symmetric packed storage) round trip through the same mechanism.
- **Verification:** New unit test `hmatrix LU HDF5 round trip` (`tests/unit/TestMain.cc`): factorize → export → import → `LUSolve()` on arbitrary RHS matrices for all four solvable storage types, checking zero residual ‖A·X − B‖ and that a never-factorized exported matrix still refuses `LUSolve()` cleanly (via `SetErrExitHandler`). On-disk layout confirmed (`M_ipiv` is `H5T_STD_I32LE[NR]` beside the unchanged matrix dataset). Clean under ASan+UBSan and under the clang-tidy-18 changed-lines ratchet.

---

## 2b. Issues Fixed in Our Fork (Third Batch, 2026-12-04)

### #234 — Segfault while running `scuff-rf` test case (NULL `FILE*` in `setvbuf`)
- **Link:** <https://github.com/HomerReid/scuff-em/issues/234>
- **Summary:** `scuff-rf` (the `YagiUdaAntennas` `RunScript.SZParms` scenario) crashed with SIGSEGV in `__GI__IO_setbuffer` called on a null `FILE*` from `scuff-rf.cc`. The reporter ran the installed example from a directory where output-file creation fails.
- **Reproduction (2026-12-04):** Running `scuff-rf --ZParameters --SParameters` with the CWD (or the directory implied by the output file base) unwritable/read-only — e.g. an installed `share/scuff-em/examples/YagiUdaAntennas` directory — makes `CreateUniqueFile()` return `nullptr`, and `scuff-rf.cc` passed it straight to `setvbuf()`. Reproduced on `oc` under UBSan: "null pointer passed as argument 1, which is declared to never be null" at the `setvbuf` call.
- **Root causes & fixes (2026-12-04):**
  1. `CreateUniqueFile()` (`libs/libhrutil/libhrutil.cc`) had no failure contract: it could return `nullptr` (unwritable directory, null/empty base, name too long, all `MAXSTR` candidate names existing) with no `errno` guarantee, and it clobbered `errno` by writing the `FileName` out-param after the failed `fopen`. Now annotated `gsl::owner<FILE *>`, rejects null/empty bases (`EINVAL`), detects `snprintf` truncation (`ENAMETOOLONG`), reports exhaustion (`EEXIST`), preserves `errno` across the out-param write, and emits the collision warning only when the replacement file actually opened.
  2. `applications/scuff-rf/scuff-rf.cc` never checked `CreateUniqueFile()` / `vfopen()` results: `ZParFile`, `SParFile`, and `MomentFile` now go through RAII `std::unique_ptr<FILE, int (*)(FILE *)>` with `ErrExit(..., strerror(errno))` before `setvbuf`/`fprintf`; `ProcessEPFile`'s `FieldFile` (`applications/scuff-rf/OutputModules.cc`) likewise. Output names now honor `--FileBase` consistently (`.zparms`/`.sparms`/`.moments`/`.ports.pp` previously derived from the geometry filename, contradicting the `--FileBase` documentation).
  3. Additional defects fixed in the touched code: `getenv("HOST")` is null when `HOST` is unset (passed to `Log`'s `%s`); the multi-port `# %i, %i real, imag Z_{NN}` header printed `NumPorts+1` instead of `NumPorts`; and `SignalHandler` (`libhrutil.cc`) flagged stderr as locally-opened when no log file was configured (benign `fclose(stderr)` guard).
- **Verification:** New `create unique file` unit tests in `tests/unit/TestMain.cc` (successive `.1` suffixing, unwritable path returning `nullptr` with preserved `errno` and populated attempted name, `EINVAL` for null/empty base); new Part 3 in `tests/TestScuffRF.py` runs `--ZParameters --SParameters` in a read-only directory, expecting a clean nonzero exit with the explicit file-open diagnostic (previously SIGSEGV), followed by a successful run from that same read-only directory with `--FileBase` pointing into a writable directory. `ScuffRF`/`ScuffRF190`/`UnitTests` green on both verification builds.

### #218 — `*** stack smashing detected ***` in `scuff-scatter` on dense periodic cylinder mesh
- **Link:** <https://github.com/HomerReid/scuff-em/issues/218>
- **Summary:** Stack smashing in `scuff-scatter` for an infinitely extended 1D-periodic cylindrical fiber when the mesh is refined for wavelengths 0.2–2 um, in particular for x-polarized incidence.
- **Status of the historical overflows on `oc` (2026-12-04):** Both upstream stack overflows in this path are already fixed here: `GFullTwiddle1D()` (`libs/libscuff/GBarVDEwald.cc`) declared `cdouble K[2]` while requesting 3 Bessel orders from `AmosBessel` (upstream PR #222; our copy already uses `K[3]`), and the fixed `double RhoPoints[1000]` in the 1D path of `CreateGBarAccelerator()` was replaced by `std::vector<double>` during the #217 fix. A dense 1D cylinder repro (R=1 um, L=0.25 um, λ=2.0/0.2 um normal and 0.5 um oblique, x-polarized) runs without any sanitizer memory finding.
- **Third defect found by the repro (fixed 2026-12-04):** At λ=0.2 um (Ω=10π) the same run produced **all-NaN scattered fields**, traced to the 1D Ewald separation-parameter choice in `GetRLBasis()` (`libs/libscuff/GBarVDEwald.cc`):
  1. `E1 = abs(k)/20.0` aimed for H = |k|/(2E) = 10, i.e. `exp(k^2/(4E^2)) = e^100 ≈ 2.7e43`, and the `E < E1 : E > E2` cascade let `E2 = 1.2/Rho` pull E *below* E1, so `exp(k^2/(4E^2))` overflowed to Inf/NaN inside `GetEEF`/`erfc_s`, poisoning both the Ewald sums and the interpolation-grid sampling.
  2. The NaN grid-spacing probes then made `GetOptimalGridSpacing1D` return non-finite `DeltaRho`, driving `nRho` past 1000 points — i.e. exactly the upstream `RhoPoints[1000]` stack-smashing trigger (and, before PR #222, the `K[2]` overflow fires for `Rho*E > 4.5`).
- **Fixes (2026-12-04):** `GetRLBasis()` 1D path now enforces `E >= sqrt(max(0,Re(k^2)))/6` *after* the `E2` cap (H^2 = Re(k^2)/(4E^2) <= 9), and when `Rho*E > 3.5` raises E so that the `Rho*E > 4.5` switch to the Bessel-K `GFullTwiddle1D()` branch happens with `GShort` negligible (`Rho^2*E^2 - Re(k^2)/(4E^2) >= 25`, since that branch omits the `GShort` correction). `GFullTwiddle1D()` now selects the `-i|kt|` branch for real-negative `kt^2` (k real, |kx| < k) — the analytic continuation from lossy k; the principal `sqrt` picks the non-radiating `+i|kt|` side — verified against a brute-force Bloch lattice sum with lossy k to 1e-8, and zero-initializes the AmosBessel result array. `CreateGBarAccelerator()` replaced the `new[]`/`delete` `XPoints` pair with `std::vector`, guards `nx`/`DeltaRho` against non-finite spacing probes, and `DestroyGBarAccelerator()` now also deletes the `SCUFF_GBAR_NDINTERP` `InterpND` table (leaked since that path was added) and accepts `nullptr`.
- **Verification:** New `Test1DEwaldHighFreq` in `tests/unit/GeometryTest.cc` (GBarVDEwald finiteness and E-invariance across k = π..15π, lossy, and purely imaginary k at Rho up to 2, plus interpolation-vs-direct `GetGBar` accuracy on the fine 1D cylinder regime); new `tests/TestPeriodicCylinder.py` CTest (`PeriodicCylinder`) running `scuff-scatter` on a 1D-periodic cylinder at λ = 2.0/0.2 um normal and 0.5 um oblique incidence, checking finite nonzero scattered fields and exact period-invariance (L=0.25 vs L=0.50, at ω=3.5π, away from the L=0.50 Rayleigh/Wood anomaly where the physical results legitimately differ). `PeriodicNEQ` (analytical multilayer comparisons) stays green.

### #155 — `scuff-neq` segfault (`received signal 11`) on `SiO2Spheres` example
- **Link:** <https://github.com/HomerReid/scuff-em/issues/155>
- **Summary:** Running the `examples/SiO2Spheres` example in `scuff-neq` crashed with SIGSEGV. Homer Reid's only comment attributes the report to the example scripts predating the `scuff-neq`/`scuff-integrate` CLI split.
- **Forensics (2026-12-04):** The attached `scuff-neq.log` shows both crashes inside `GetDSIPFTTrace` → `LogC` → `_IO_fprintf` immediately after the `Computing DSIPFT:` message. Git history pins the root cause: upstream commit `9c5be900` (2017-08-26) reordered `LogC()` (`libs/libhrutil/libhrutil.cc`) to `fprintf(f, ...)` *before* `f = fopen(LogFileName, "r+")`, so the first `LogC()` call in a process — which for `scuff-neq --DSIPoints ...` happens right at the top of `GetDSIPFTTrace` — crashed on the uninitialized `FILE*`. Upstream itself fixed this 11 days later in `7db04d24`, and our `Log*` functions have since been refactored into `DoLog()` (upstream `6def741a`), which checks every `fopen` result. The literal 2017 crash therefore cannot occur on `oc`.
- **Live defects found by re-running the #155 workflow on `oc` (all fixed 2026-12-04):**
  1. `--DSIPoints`/`--DSIPoints2` were silently ignored: `CreateSNEQData` (`applications/scuff-neq/CreateSNEQData.cc`) overwrote `SNEQD->PFTMethods[npm]` with `SCUFF_PFT_DSI` (1), defeating `GetSIFlux`'s `PFTMethod > 10` branch (`applications/scuff-neq/WriteFlux.cc`), so every Lebedev DSI run used the 302-point default (confirmed live: `--DSIPoints 110` logged `NC=302`).
  2. Overloading `int PFTMethods[]` with raw Lebedev point counts collided with the `SCUFF_PFT_*` method ids: `--DSIPoints 6` silently ran `SCUFF_PFT_EMT_INTERIOR`, `--DSIPoints 14` matched no naming branch (uninitialized `PFTName`, UB).
  3. With both `--DSIMesh` and `--DSIPoints` given, the Lebedev pass inherited the global `PFTOpts->DSIMesh` pointer instead of using its sphere cubature rule (only the first-listed method ran as intended).
  4. Unchecked `fopen`/`vfopen` results throughout the `scuff-neq` output writers (`CreateSNEQData.cc`, `WriteFlux.cc`) and the DSIPFT plot paths (`libs/libscuff/DSIPFT.cc`: `GetDSIPFT` opened/`fclose`d a plot file unchecked; `GetDSIPFTTrace` `fprintf`ed to a possibly-null `FILE*` and leaked its `RWGSurface` on early exit).
  5. `ErrExit(S->ErrMsg)` / `ErrExit(SNEQD->SRXMatrix->ErrMsg)` passed user-influenced strings as printf formats (`-Wformat-security`).
  6. `doc/docs/examples/SiO2Spheres/RunScript` still used the long-removed `--Power --ZForce` options (the documentation half of Homer Reid's comment).
- **Fixes (2026-12-04):** Replaced the overloaded-int method list with a typed `SNEQPFTMethod {Method, DSIPoints, UseDSIMesh, FileName}` vector carried in `SNEQData` (`applications/scuff-neq/scuff-neq.h`); `GetSIFlux` now sets `PFTOpts->PFTMethod/DSIPoints/DSIMesh` per entry (mesh variant uses the mesh, point variant uses exactly the requested Lebedev order, validated against `GetLebedevRule` at startup with clean `ErrExit`s); `GetLebedevRule()` (`libs/libTriInt/LebedevRules.cc`) returns `nullptr` for unsupported counts instead of calling `exit(1)` (its only in-repo caller, `GetSCRMatrix` in `DSIPFT.cc`, already diagnoses nullptr via `ErrExit`; libraries should not exit — same rationale as the overridable `ErrExit` handler); output files are opened through a checked RAII helper (`OpenAppendOrExit`, `ErrExit` + `strerror(errno)`) in both files; `SNEQData` now owns the geometry via `std::unique_ptr` and its strings via `std::string` (the bespoke destructor is gone); `DSIPFT.cc` plot paths check `fopen`, and `GetDSIPFTTrace` uses RAII for the plot stream and plot surface; the `ErrExit("%s", Msg)` format holes are closed; `RunScript` now passes `--EMTPFT` (all quantities are computed by default since the 2017 CLI change). Note: the orphaned `applications/scuff-neq/Quadrature.cc` (not compiled by any CMake target) still references the old `SNEQData` field types and would need updating if ever revived.
- **Verification:** New CTest `tests/TestScuffNEQDSI.py` (`ScuffNEQDSI`) on a generated two-sphere icosphere geometry: `--DSIPoints 6`/`--DSIPoints2 14` log `NC=6)`/`NC=14)` and produce `.SIFlux.DSI6`/`.SIFlux.DSI14` (previously: uninitialized-name UB and silent NC=302); `--DSIMesh` + `--DSIPoints 50` + `--DSIPoints2 302` + `--EMTPFT` runs all four output files with the correct per-method cubatures; self-radiated power agrees EMTPFT vs DSIPFT-302 to <1% and DSI-50 vs DSI-302 to <15% (cubature convergence; the near-field cross flux is cubature-starved at this mesh and only checked for 12↔21 reciprocity); 11↔22 symmetry; stdin args-file invocation (`examples/SiO2Spheres/scuff-neq.args` style); clean rejection of `--DSIPoints 7`, `--DSIPoints -5`, and unwritable `--FileBase`. `PeriodicNEQ` (2D/1D periodic `scuff-neq` vs analytical formulas) stays green on both verification builds.

---

## 2c. Issues Fixed in Our Fork (Fourth Batch, 2026-12-04)

### #232 — Wrong `PFTFile` / `EMTPFTFile` (and `--MomentPFTFile`) with multiple incident fields
- **Link:** <https://github.com/HomerReid/scuff-em/issues/232> (repro numbers in section 2 above).
- **Root cause (2026-12-04):** the extinction terms of two PFT methods evaluated the incident field through the *per-node* virtuals `IncField::GetFields()` / `IncField::GetFieldGradients()` on the **head of the `IncField->Next` chain only**:
  1. `GetExtinctionPFTT()` (`libs/libscuff/EMTPFT.cc`) — the EMT (`--PFTFile`/`--EMTPFTFile`) extinction; its per-edge region filter also compared the chain head's `RegionIndex` only (the in-code `TODO: this will fail if the IF chain contains multiple field sources in different regions`).
  2. `GetExtinctionMomentPFT()` (`libs/libscuff/MomentPFT.cc`) — the moment (`--MomentPFTFile`) extinction.
  Extinction is bilinear, `P_ext ∝ conj(KN)·<b, E_inc>`: the KN vector corresponds to the **full** incident-field sum (`AssembleRHSVector` walks the whole chain, with per-region signs), so with the head-only field the extinction contributions of all sources after the first were silently dropped and the total PFT came out wrong (for N identical summed sources: extinction 2×·single instead of 4×·single while the scattered term is the full 4×·single — the observed ~2.5× low PAbs). The per-node `GetTotalFields()` chain-summation helper exists but had no callers.
  OPFT and DSIPFT were unaffected: OPFT's extinction is computed from RHS bilinears (full sum by construction), and DSIPFT evaluates incident fields through the chain-aware, region-filtered `RWGGeometry::GetFields()` (`GetFields.cc:445-446` convention: each chain member contributes only where `IF->RegionIndex` matches the eval-point region).
- **Fixes (2026-12-04):**
  1. `GetExtinctionPFTT()` now accumulates the per-source extinction cubatures over the entire `IF` chain, each member contributing only to surfaces bounding its own region (same convention as `AssembleRHSVector`/`GetFields`), then combines with `conj(KN)` as before. Resolves the in-code TODO.
  2. `GetExtinctionMomentPFT()` likewise sums `GetFields`/`GetFieldGradients` over the chain members, region-filtered against the surface's surrounding region (`RegionIndices[0]`), before `GetMomentFieldPFT`.
  3. Investigated and deliberately **not** changed: `RWGGeometry::UpdateIncFields()` calls `IF->SetFrequencyAndEpsMu(..., Traverse=true)` per chain member, which looks like it would stamp the head's region ε/μ onto all successors (corrupting multi-region chains) — but the `Traverse` loop stamps **successors only**, and every member's own iteration runs afterwards and overwrites its own state, so each member ends with its own region's properties. Verified empirically (byte-identical outputs with the call changed to per-member `Traverse=false`); reverted as pure churn.
- **Single-source runs are byte-for-byte unchanged:** with a one-member chain the new loops degenerate to exactly the previous single evaluation (verified on the `tests/Mie` reference outputs, below).
- **Adjacent code left alone:** `ExpandCurrentDistribution.cc` also calls `IF->GetFields()` head-only, but it projects a user-supplied single field/current distribution onto the RWG basis (no region context, no KN-consistency requirement) and is not part of this issue; unchanged.
- **Verification:** On the section-2 repro both `EMTPFT` and `Moment` now return the single-PW values **to all printed digits** for two summed PWs (EMTPFT `2.967026e-03`, Moment `2.997281e-03`), for all 8 PFT columns; results are invariant to the command-line listing order of the sources, including a mixed plane-wave + interior-region point-source chain; for two *distinct* summed waves EMTPFT and DSIPFT agree (PAbs to 1.7e-4 relative at `--DSIPoints 50`). New CTest regression `tests/TestMultiFieldPFT.py` (`MultiFieldPFT`) checks superposition invariance, listing-order invariance (identical and mixed-region sources, all four methods), and EMT-vs-DSI agreement on the `Sphere_138` repro geometry; confirmed to **fail** on the unfixed code (EMTPFT PAbs 46% off). Fast unit suite + `TransFile` + `MultiFieldPFT` green under ASan+UBSan on both `build-full`/`build-min`; full suites (`Mie` PFT reference data = single-source fidelity gate) green on both; clang-tidy 18 and 23 changed-lines ratchets: 0 warnings.

---

## 2d. Issues Fixed in Our Fork (Fifth Batch, 2026-12-04)

### #115 — `--PlotFlux` option of `scuff-neq` produces no visualization files (EMTPFT)
- **Link:** <https://github.com/HomerReid/scuff-em/issues/115> (repro in section 3 above).
- **Root cause (2026-12-04), two layers:**
  1. `GetSIFlux()` (`applications/scuff-neq/WriteFlux.cc`) computed the EMT (`--EMTPFT`) fluxes through `GetPFTMatrix()` and never set `PFTOpts->FluxFileName` (it is only set inside the DSI/overlap branch), so no plot files could be written.
  2. Even at the library level the EMT method had no plot capability: `GetEMTPFTMatrix()` has no per-edge output, and although `RWGGeometry::GetPFT()` allocates its `ByEdge` arrays for every non-DSI method (`libs/libscuff/GetPFT.cc`), nothing fills them for EMT — wiring plots up naively would have produced all-zero plots. (OPFT fills `ByEdge` in `GetOPFT`; DSIPFT plots internally; the MOMENTS method still plots un-filled zeros — pre-existing, left as-is and noted here.)
- **Fixes (2026-12-04):**
  1. `GetEMTPFTMatrix()` (`libs/libscuff/EMTPFT.cc`) gained an optional `double *PFTByEdge` output (`TotalEdges x NUMPFT`, edge-major, zero extra cost when null): per-edge *scattered* contributions accumulate into thread-private slots alongside the existing per-surface-pair `DeltaPFTT` slots (reduced over threads afterwards), and per-edge *extinction* contributions are exported by `GetExtinctionPFTT()` via its new `PFTTByEdge` output, scaled exactly like the matrix entries. The per-edge columns are then assembled with the same column mapping as the totals (`PAbs = extinction - scattered[PFT_PSCAT]`, torque columns = T1+T2 terms, `Interior` zeroes the per-edge PScat column too). The totals themselves are computed exactly as before, so single-source PFT numbers are unchanged.
  2. `RWGGeometry::GetPFT()`'s EMT branch fills its per-surface `ByEdge` arrays by gathering the global per-edge array through `ResolveEdge`, so the existing flux-plot machinery produces meaningful per-edge EMT plots for any caller.
  3. `GetSIFlux()` now honors `DoPlot` for the EMT method by computing surface-by-surface through `GetPFT()` (as the DSI/overlap branch always did), writing `<GeoBase>.<Src>To<Dst>.PFTFlux.pp` per destination. Without `--PlotFlux` the single `GetPFTMatrix()` call is kept. Self terms are included in both the plotted and unplotted EMT paths (matching the pre-existing EMT behavior, which — unlike DSI/overlap — never implemented `--OmitSelfTerms`). Cost note: with `--PlotFlux`, `GetEMTPFTMatrix` is recomputed once per destination surface (EMT is the O(edges^2) method), acceptable for the opt-in flag.
- **Defect caught by the new unit test during verification:** the first version of the per-edge extinction export read the edge's value from the *shared per-surface running accumulator* (`DeltaPFTT[nt][ns]`), so each edge received a partial surface sum; with many OpenMP threads (one slot per thread, one edge each) the results accidentally summed correctly, while single-threaded runs overcounted grossly — a thread-count-dependent correctness bug. Fixed by computing each edge's own contribution into a local array before accumulating into the shared slot. Lesson: accumulate shared slots and export per-edge values from the same *local* per-unit quantities, never read back shared running accumulators.
- **Follow-up (2026-12-04, same day):** `scuff-scatter --PFTFile --PlotPFTFlux` had the identical gap (`WritePFTFile()` goes through `GetPFTMatrix()`, whose EMT branch also had no plot path). `GetPFTMatrix()`'s EMT branch now computes surface-by-surface through `GetPFT()` when `Options->FluxFileName` is set (single `GetEMTPFTMatrix()` call otherwise), so all `GetPFTMatrix` callers get EMT per-edge plots with no API change; plot views are appended to `<PFTFile>.pp` exactly as the OPFT path has always done. Plotted vs unplotted totals differ only at OpenMP reduction-order noise level (physical columns byte-identical). The extended `ScuffNEQPlotFlux` CTest covers this (part 4) and was verified to fail before the follow-up.
- **Verification:** new `TestEMTPFTByEdge` unit test (`tests/unit/GeometryTest.cc`, two-octahedra geometry `tests/unit/TwoOctahedra.scuffgeo` + `tests/unit/Octahedron.msh`): per-edge sums equal the PFT matrix totals for all surfaces/columns including the extinction path (plane wave + arbitrary KN vector; `SCUFF_EMTPFTI_EHDERIVATIVES1`, since the default EHDERIVATIVES2 leaves torque-2 integrand slots uninitialized — the known EMTPFT torque defect), and calls without the per-edge argument reproduce the same totals. New CTest `tests/TestScuffNEQPlotFlux.py` (`ScuffNEQPlotFlux`): `--EMTPFT --PlotFlux` writes one `.PFTFlux.pp` per (source,destination) pair with all 8 views; plotted `.SIFlux` totals equal the unplotted totals (1e-6, OpenMP noise); `--OPFT --PlotFlux` sanity. Confirmed to **fail** on the unfixed code (missing files). Fast suite + new tests green under ASan+UBSan on `build/`, `build-full`, `build-min`; full suites (incl. `Mie` PFT reference data — totals untouched) green on both verification builds; clang-tidy 18/23 changed-lines ratchet clean (two `NOLINT(cppcoreguidelines-init-variables)` / `NOLINT(bugprone-implicit-widening-of-multiplication-result)` suppressions on initialized declarations / explicitly-casted offsets that both checkers flag even in fully-widened spelling).

### #54 — Segfault tokenizing potential file for `scuff-static` on Windows
- **Link:** <https://github.com/HomerReid/scuff-em/issues/54>
- **Forensics (2026-12-04):** the upstream crash is a MinGW/Windows threading defect in the *2017-era hand-rolled* `Tokenize()` (manual `saveptr` pointer walk plus a non-thread-safe `strtok` fallback added in commit `6e4297d`); the reporter's final state was `saveptr == 0x0`. That code does not exist on `oc`: `Tokenize()` has long been a thin, unconditional `strtok_r` wrapper, so the literal crash cannot occur here. CRLF line endings are in fact never mentioned in the upstream thread (the CRLF angle was our triage hypothesis).
- **Live defect found on `oc` (fixed 2026-12-04):** the default separator set was `" \t\n"` — no `\r` — so every parser using default-`Tokenize()` on a Windows-edited (CRLF) input file received a trailing `\r` glued to the last token of each line. Concretely, `scuff-static` excitation files failed outright: `ENDEXCITATION\r` failed the `strcasecmp` keyword match and fell through to the conductor-potential branch → `error: <file>:3: syntax error` (demonstrated live on `oc` before the fix); excitation labels carried `\r` into logs and output files; other default-`Tokenize()` parsers (`.scuffgeo` keyword lines, `--TransFile`, port files, `.SIFlux` text import, ...) were silently one `\r` away from the same failures depending on which token ended the line. (`scuff-static --potentialfile` happened to work because `sscanf("%le")` tolerates a trailing `\r` and the label is the *first* token.)
- **Fix:** the default separator set of both `Tokenize()` overloads (`libs/libhrutil/libhrutil.h`) is now `" \t\n\r"`. Callers passing custom separator sets (`libMatProp.cc` `"_"`, `libhmat/GetEntries.cc` `":"`/`"[],"`, `libhmat/tGetEntries.cc` `" "`) are unchanged. Files with Unix line endings tokenize identically (`\r` never appears in them).
- **Verification:** new `tokenize` CRLF cases in `tests/unit/TestMain.cc` (both overloads; trailing-`\r`-free tokens); new CTest `tests/TestScuffStatic.py` (`ScuffStatic`): CRLF excitation and potential files give results identical to LF references (tolerance 2e-6 = printed-precision slack), clean excitation label, `Phi(0,0,2)` in (0,1) for a 1 V PEC octahedron, and the excitation vs potential-file routes agree; confirmed to **fail** on the unfixed code (`syntax error` at the `ENDEXCITATION` line). Full suites green on both verification builds; clang-tidy ratchets clean.

---

## 2e. Issues Fixed in Our Fork (Sixth Batch, 2026-12-06)

### #98 — Magnetic dipole incident field in `scuff-scatter` CLI
- **Link:** <https://github.com/HomerReid/scuff-em/issues/98>
- **Summary:** `libscuff`/`libIncField` fully support magnetic point dipoles (`PointSource` with `LIF_MAGNETIC_DIPOLE`; compact, 1D-Ewald, and 2D-Fourier field paths, plus `MPS` lines in `--IFFile` files), but the `scuff-scatter` command line exposed only electric point dipoles (`--psLocation`/`--psStrength`); the `IncidentFields.md` reference page even stated "In API codes (but not in scuff-scatter)".
- **Fixes (2026-12-06):**
  1. `applications/scuff-scatter/scuff-scatter.cc`: new repeatable `--mdLocation`/`--mdStrength` options via the typed CLI11 wrapper (`scuff::cli`), same 3-values-per-occurrence pairing, `MAXPS` cap, and agreement check as the `--ps*` options; each pair contributes a `PointSource(..., LIF_MAGNETIC_DIPOLE)` to the same `IncField` chain, so magnetic dipoles superpose freely with plane waves, gaussian beams, and electric point sources (all RHS/PFT/field outputs consume the chain generically). The periodic-geometry "the incident field must be a single plane wave" guard now also rejects `--mdLocation`.
  2. Documentation: option tables added to `doc/docs/applications/scuff-scatter/scuffScatterOptions.md` and `doc/docs/applications/scuff-scatter/scuff-scatter.md`; the point-source section of `doc/docs/reference/IncidentFields.md` now documents `--mdStrength`/`--mdLocation` and fixes the erroneous API snippet for magnetic sources (it previously repeated the two-argument electric constructor; it is `new PointSource(X0, P0, LIF_MAGNETIC_DIPOLE)`).
- **Verification (2026-12-06):** new CTest `tests/TestMagneticDipole.py` (`MagneticDipole`), confirmed to **fail** on the unfixed code (options rejected). Its physics checks:
  1. **EM duality on a duality-symmetric geometry** (`CONST_EPS_4_MU_4` sphere in vacuum, `Sphere_138.msh`): every PFT column (PAbs, PScat, forces, torques) of an m-dipole run equals Z0² × the same column of an e-dipole run with the same strength vector — observed to ≤3.3e-7 relative in EMTPFT and DSIPFT-50 (OPFT totals ~1e-9) — validating the magnetic-dipole field normalization end-to-end through the μ≠1 BEM assembly and all three PFT methods. (Derivation: `PointSource::GetFields` gives `H_m(P) = E_e(P)` and `E_m(P) = −Z0²·H_e(P)` in vacuum; the Maxwell duality transform `(E,H) → (Z0·H, −E/Z0)` maps the e-dipole-p solution to the m-dipole-(−p/Z0) solution exactly when every medium has ε=μ, and powers scale as |moment|².)  The same runs check vanishing absorbed power on the lossless sphere (EMT residual ~2e-5 of PScat on this mesh; DSI-50 cubature-limited to ~3e-3).
  2. Lossy sphere (`CONST_EPS_4+1i`): m-dipole PAbs agrees across the independent EMT/DSI-50/OPFT/moment methods (5e-3 / 5e-3 / 5e-2 rtol; the moment-based columns are mesh-limited on 138 panels, cf. #232's single-source numbers); PScat is checked only EMT vs DSI (1e-2; OPFT/moment PScat are mesh-limited); the m/e PAbs ratio is 1.24e4, guarding against the type being silently ignored.
  3. An `--IFFile` `MPS` line reproduces the `--mdLocation`/`--mdStrength` run exactly (all four methods, all eight columns, 1e-9 — same chain construction in `libIncField`).
  4. CLI agreement rule: `--mdLocation` without `--mdStrength` exits nonzero.
  - Green on `build-full`/`build-min` (ASan+UBSan; 17/19 in-suite under a heavy co-user load spike, with the two longest tests `PeriodicNEQ` and `MagneticDipole` re-verified passing individually — 38 s for the latter — i.e. all 19 pass on both trees) and standalone on `build-clang-pthreads` (~4 min serial backend; the test's ctest `TIMEOUT` is 900 s for that tree's full-suite runs). clang-tidy-23 changed-lines ratchet clean with the `--gcc-install-dir` pin — note this TU carries no `~/.local` `-I` flag yet unpinned runs still emit the documented bogus `cppcoreguidelines-init-variables` warnings on `new`-initialized locals, so the pin matters beyond the libGDSII-include case.

---

## 2f. Issues Fixed in Our Fork (Seventh Batch, 2026-12-21)

### #117 — `scuff-neq` support for `SURFACE_IMPEDANCE` as thermal sources
- **Link:** <https://github.com/HomerReid/scuff-em/issues/117>
- **Summary:** `applications/scuff-neq/WriteFlux.cc` skipped all surfaces with `IsPEC == true` as thermal sources, which also excluded finite-impedance (`SURFACE_IMPEDANCE`) one-region sheets — the natural scuff-EM representation of graphene-like layers — from acting as thermal emitters. Upstream discussion (Homer Reid, Sep 2016) acknowledged the gap but it was never implemented.
- **Representation recap:** a one-region `SURFACE ... REGIONS R` carries `IsPEC == true` and `NumBFs = NumEdges` (electric-current unknowns only, stride-1 rows in the BEM matrix); a finite `SURFACE_IMPEDANCE Zeta` (dimensionless, in units of $Z_0$) adds a `-Zeta·Overlap` term to the raw (K,K) self-block via `AddSurfaceZetaContributionToBEMMatrix`. A true PEC is the `Zeta == 0` limit.
- **Formalism (2026-12-21):** the dressed-Rytov stamp for volume bodies (`ComputeDRMatrix`) is `−Θ(4/π)·M⁻¹·Sym(TInt[s])·M⁻¹†`, i.e. Rodriguez, Reid & Johnson, PRB **88**, 054305 (2013) Eq. (8): the bare correlation is the symmetrized portion of the source body's self-block retaining only the medium in which its currents flow. For an impedance sheet that portion is the `−Zeta·Overlap` term itself, so the sheet stamp is `−RYTOVPF·ZVAC·Re(Zeta)·Overlap ≥ 0` per edge pair (positive semidefinite for passive sheets; **exactly zero** for lossless sheets (`Re(Zeta)=0`) and for the PEC limit (`Zeta→0`)), stamped at stride-1 rows with the (K,K) `ZVAC` transformation factor. The same Gram matrix (`RWGSurface::GetOverlap`) appears in the BEM impedance term and in OPFT's Ohmic dissipation term, so correlation and dissipation are conjugate as FDT requires.
- **Fixes:**
  1. `WriteFlux.cc`: `IsActiveSource` now admits `IsPEC && SurfaceZeta` surfaces; `ComputeDRMatrix` gained the sheet branch above (and an `Omega` parameter, needed to evaluate `Zeta(w,x,y,z)`); the `.byRegion` accumulation skips the nonexistent interior region of one-region source surfaces (`nsr2 > 0`, previously `nsr2 != 0`, which misattributed sheet emission to the environment row).
  2. `WriteFlux.cc`: `UndoSCUFFMatrixTransformation` rewritten surface-aware (electric/magnetic rows alternate per surface; PEC and sheet surfaces carry K rows at stride 1). The old stride-2 global walk silently mis-scaled the BEM matrix for any geometry containing a PEC surface (and read/wrote out of bounds for odd `TotalBFs`); identical entry-by-entry operations (same entries, same factors, applied once each) for geometries without PEC/sheet surfaces, hence bit-identical output there; the full `build/` CTest suite (23/23, including the `Mie` PFT reference data and the `scuff-neq` regressions) is green with the rewrite.
  3. `libscuff/GetPFT.cc`: `GetKNBilinears`'s DR branch is now `IsPEC`-aware (stride-1 KK reads, zero KN/NK/NN for sheet/PEC surfaces) — required for the EMT method with sheet destinations/sources.
  4. `libscuff/SurfaceSurfaceInteractions.cc`: the Zeta evaluation point (centroid of the panel(s) shared by an edge pair) factored into a shared `GetSurfaceZetaAtEdgePair()` helper (declared in `libscuffInternals.h`, used by both the BEM impedance term and the new stamp); and the impedance term is now stamped for the periodic-geometry innermost unit-cell self-block (the old `Args->Displacement != 0` early return fired for the zero displacement passed by the PBC path, silently degrading periodic sheets to PEC in their BEM matrices).
- **Scope: EMT method only, guarded.** Systematic cross-method validation on an isolated sheet and sheet+body geometries showed the EMT readings of the new sheet DR are physically consistent, while the OPFT and DSI/SRFlux trace formulas are **not**:
  - EMT: reciprocity (1,2)↔(2,1) to 1e-6; `PRad = −PAbs`; zero self-force by symmetry; isolated-sheet emission matches a Kirchhoff channel-integration of its scuff-scatter absorption cross-section to ~5% (angular-quadrature limited); lossless sheet emits exactly 0; `Zeta→0` emission vanishes.
  - OPFT: the sheet-destination cross-rows with volume sources match EMT (the Ohmic `ZS` term, 2015 vintage, is KNVector/DR-consistent — proven by a rank-one DR test reproducing the KNVector mode exactly), but the sheet-source `(s,s)` row comes out `+Tr[Ohmic·DR]` where the volume-validated convention is `−Scat`-trace; no positive-semidefinite correlation can satisfy both, i.e. the one-region trace formalism needs an extinction-folding analog of the volume KN−NK structure that was never written (upstream never exercised sheet sources).
  - DSI/SRFlux: sign-flipped sheet-source self rows (right magnitude, wrong sign) and inconsistent sheet-destination rows.
  - Therefore `scuff-neq` now rejects `--OPFT`, `--DSI*`/`--DSIMesh` and `--SRFlux`/`--EPFile` for geometries containing `SURFACE_IMPEDANCE` surfaces with an explicit diagnostic instead of silently returning wrong numbers; sheets as destinations/scatterers remain supported in every method, and `--EMTPFT` supports them as sources too.
- **Validation:** new CTest `tests/TestScuffNEQSheets.py` (`ScuffNEQSheets`): EMT reciprocity and `PRad=−PAbs` on a sheet+octahedron geometry; two-sheet reciprocity and z-force antisymmetry `FZ(1,2) = −FZ(2,1)`; exact-zero lossless-sheet rows (and `<1e-9` absorption of a lossless sheet from a lossy body, the trace-mode extinction residue); PEC-limit emission vanishing and PEC-limit deterministic scattering matching a true PEC plate (and a lossless reactive sheet scattering *differently* from PEC, proving the impedance term is active); the guard rejections; sheet-free geometries still accepting all methods.
- **Verification:** full `build/` CTest suite 23/23, including the `Mie` PFT reference data (the fidelity gate for untouched code paths) and all existing `scuff-neq` regressions. ASan+UBSan on `build-asan/`: 22/23 green including the new `ScuffNEQSheets`, zero sanitizer diagnostics anywhere; the lone red is `Mie` exceeding its 1800 s ctest budget by ~50 s of pure wall clock on the 6-core workstation (1849 s timed directly with all reference checks passing — a test-budget/machine property documented in `ai_notes/local/belgrad/`; a first suite attempt had additionally lost 13 tests to timeouts under ~7x oversubscription when both suites ran concurrently). clang-tidy-22 changed-lines ratchet clean on all touched files; `build-dev/` rebuilt.
- **Known open items (documented, not bugs in what is shipped):**
  - The OPFT/DSI one-region trace formalism above is the main open piece; deriving the sheet extinction-folding (or the Langevin noise-RHS structure `S = ZSG·ν·ZSG†`, which was tested numerically and does not restore the identity either) requires the FSC trace formalism for one-region surfaces.
  - Open-surface sheets carry no basis functions on boundary edges unless `SCUFF_HALF_RWG` is set; absolute sheet cross-sections depend on that basis choice (a closed-mesh thin film converges to a different absolute value than the open sheet at matched lateral refinement). Relative checks (reciprocity, limits) are unaffected.
  - Periodic (`LATTICE`) sheet geometries now get the correct impedance term in their BEM matrices (item 4 above; deterministic scattering), but `--EMTPFT` is upstream-`ErrExit`ed for `LDim>0`, so periodic sheet *thermal* sources have no supported method yet.

---

## 3. Bugs Not Yet Tested (Nontrivial / Needs Further Repro)

### #247 — Inconsistent polarizability results on different machines using `scuff-static`
- **Link:** <https://github.com/HomerReid/scuff-em/issues/247>
- **Summary:** `.pol` output from `scuff-static` differs between two machines with identical inputs.
- **Repro info:** Issue does not attach the `.scuffgeo`/`.msh` files; likely related to OpenMP reduction order, BLAS/LAPACK differences, or uninitialized memory (worth testing `scuff-static` under ASan/UBSan and `OMP_NUM_THREADS=1` vs `>1`).

### #243 — NaN output for E-field of an infinitely long PEC beam
- **Link:** <https://github.com/HomerReid/scuff-em/issues/243>
- **Summary:** `scuff-scatter` outputs NaN for E-field of a periodic PEC beam using the `examples/SiliconBeams` unit-cell mesh, `lambda = 1 um`, `pwDirection 0 0 -1`, `pwPolarization 1 0 0`.
- **Repro info:** Use `examples/SiliconBeams` mesh with `MATERIAL PEC`, `Omega = 2*pi`, and an `EPFile` near/on the beam.
- **Note (2026-12-04):** The #218 fix repaired 1D-periodic Ewald NaNs for dielectric fibers at short wavelengths (lossy-k continuation of `GFullTwiddle1D` and the `EOpt` cap); #243 is PEC at Ω=2π and needs its own repro.

### #208 — Problem with `TransFile` option in `scuff-cas3D`
- **Link:** <https://github.com/HomerReid/scuff-em/issues/208>
- **Summary:** Unexpected behavior / errors when using `--TransFile` with `examples/SiliconBeams` in `scuff-cas3D`.
- **Repro info:** Run `scuff-cas3D` on `examples/SiliconBeams` with `--TransFile` and a single `--Xi`.

### #171 — `--HalfSpace` command doesn't work in `scuff-ldos`
- **Link:** <https://github.com/HomerReid/scuff-em/issues/171>
- **Summary:** `scuff-ldos --geometry HalfSpace.scuffgeo --EPFile EPFile --OmegaFile OmegaValues.dat --HalfSpace File_Silver.txt --SkipBZIntegration` with an empty `.scuffgeo` fails / produces invalid output.
- **Repro info:** Exact command and inputs (`EPFile`: `0 0 0.01`, empty `HalfSpace.scuffgeo`) are given in the issue.

### #144 — `scuff-rf` fails on multi-material junction (`blade_antenna.zip`)
- **Link:** <https://github.com/HomerReid/scuff-em/issues/144>
- **Summary:** `scuff-rf` errors out on a blade antenna geometry with a multi-material junction.
- **Repro info:** `blade_antenna.zip` is attached to the issue (`scuff-rf < blade_antenna.args`).

### #141 — Constant factor discrepancy in `scuff-tmatrix`
- **Link:** <https://github.com/HomerReid/scuff-em/issues/141>
- **Summary:** User observed a constant multiplicative factor discrepancy between `scuff-tmatrix` output for a sphere (`r=1`, `eps=3`, `k=6`) and Eqs. 12(c)–(d) of `scuffSpherical.tex`.
- **Status:** **Partially addressed / needs verification.** Our fork fixed exterior-medium impedance in `GetSphericalMoments` (`890899eb`) and `.TMatrix` frequency precision (`57c1849a`); verify whether any remaining constant factor exists for `r=1, eps=3, k=6` in vacuum.

### #139 — Floating-point exceptions / NaNs in multi-material junction simulation
- **Link:** <https://github.com/HomerReid/scuff-em/issues/139>
- **Summary:** Scattering simulation with multi-material junctions produces all NaNs and triggers FPEs when `SCUFF_ABORT_ON_FPE` is enabled, even with simple all-dielectric materials.
- **Repro info:** Geometry and mesh details are in the issue; test under `build-asan/` with FPE trapping.

### #130 — NaN output for E-field of a metallic sphere near a point dipole
- **Link:** <https://github.com/HomerReid/scuff-em/issues/130>
- **Summary:** Computing E-field from an electric point dipole 1–10 um from an Al sphere (`R = 10 um`, `Omega = 1`) via `libscuff` returns all NaNs.
- **Repro info:** Al sphere of radius 10 um, point electric dipole 1–10 um from surface, `Omega = 1`.

### #120 — `scuff-static` returns shifted potentials for parallel-plate capacitor
- **Link:** <https://github.com/HomerReid/scuff-em/issues/120>
- **Summary:** Two 1×1 plates 1 unit apart at 0 V and 1 V yield ~1.00 V, ~2.02 V, and ~1.43 V at midpoint instead of 0 V, 1 V, 0.5 V.
- **Repro info:** Complete repro repo linked in issue: `https://github.com/winger/scuff-em-parallel-plates`.

### #115 — `--PlotFlux` option of `scuff-neq` produces no visualization files
- **Link:** <https://github.com/HomerReid/scuff-em/issues/115>
- **Summary:** `scuff-neq --geometry ./SiCSpheres.scuffgeo --Omega 0.1 --EMTPFT --PlotFlux` produces no output visualization files.
- **Repro info:** Run `scuff-neq` on `examples/SiO2Spheres` with `--Omega 0.1 --EMTPFT --PlotFlux`.
- **Status:** **FIXED** (2026-12-04; see section 2d).

### #96 — Multi-material junctions give wrong results in `scuff-neq`
- **Link:** <https://github.com/HomerReid/scuff-em/issues/96>
- **Summary:** Heat transfer between an Au-Si multi-material junction slab and an Au slab breaks expected symmetry (`41 != 42`).
- **Repro info:** Construct symmetric multi-material slab geometry in `scuff-neq` and compare symmetric flux pairs.

### #82 — Numerical instability in quasistatic (low-frequency) calculations
- **Link:** <https://github.com/HomerReid/scuff-em/issues/82>
- **Summary:** Classic EFIE/PMCHWT low-frequency breakdown in `scuff-scatter` on a bowtie nanostructure at low frequencies.
- **Repro info:** Files attached in issue #82.

### #64 — Unphysical results from `scuff-transmission` for nanodisk array
- **Link:** <https://github.com/HomerReid/scuff-em/issues/64>
- **Summary:** Germanium nanodisk array (`r=1000nm, h=1000nm, pitch=12000nm`, normal incidence) yields unphysical transmittance/reflectance in `scuff-transmission`.
- **Repro info:** Geometry parameters given in issue.

### #58 — `--EPFile` and `.trans` file inconsistency in `scuff-neq`
- **Link:** <https://github.com/HomerReid/scuff-em/issues/58>
- **Summary:** Spatially-resolved flux (`--EPFile`) in `scuff-neq` gives different results when object displacement is specified via `.trans` file vs directly in `.scuffgeo` (possibly related to #245).
- **Repro info:** Compare `scuff-neq --EPFile` with displacement in `.scuffgeo` vs `--TransFile`.

### #57 — Dyadic Green's function for half-space geometry (`G_zz` discrepancy at small `z`)
- **Link:** <https://github.com/HomerReid/scuff-em/issues/57>
- **Summary:** Long discussion (44 comments) on `G_zz(r, r)` for a silver half-space disagreeing with direct scattered-field calculation at small distance `z = 0.1`.
- **Repro info:** Silver half-space at `z = 0.1`; compare `scuff-ldos` / `GetDyadicGF` vs direct dipole scattered field.

### #54 — Segfault tokenizing potential file for `scuff-static` on Windows (CRLF)
- **Link:** <https://github.com/HomerReid/scuff-em/issues/54>
- **Summary:** `scuff-static` segfaulted on Windows/Cygwin when parsing a `.potential` file; reporter traced it to `Tokenize()` in `libhrutil.cc`.
- **Repro info:** Test `scuff-static --PotentialFile` with CRLF (`\r\n`) line endings under ASan.
- **Status:** **FIXED** (2026-12-04; see section 2d).

### #29 — Integration of `n x MFIE` singular terms yields NaN
- **Link:** <https://github.com/HomerReid/scuff-em/issues/29>
- **Summary:** Singular-integral routines for `n x MFIE` produce NaN on specific triangle configurations on both Linux and Windows.
- **Repro info:** Test case linked in issue #29 (David Powell's gist).

### #24 — `scuff-transmission` aborting on cube-on-film geometry
- **Link:** <https://github.com/HomerReid/scuff-em/issues/24>
- **Summary:** `scuff-transmission` aborts during BEM/GBarV assembly for a nanocube array on a thin film at normal incidence.
- **Repro info:** Periodic nanocube on thin film in `scuff-transmission` at normal incidence.

---

## 4. Important Functionality Gaps

### #236, #211, #145 — Implicit `SUBSTRATE` / `--substratefile` support missing in `scuff-rf`, `scuff-ldos`, `scuff-scatter`
- **Links:** <https://github.com/HomerReid/scuff-em/issues/236>, <https://github.com/HomerReid/scuff-em/issues/211>, <https://github.com/HomerReid/scuff-em/issues/145>; same problem reported as <https://github.com/texnokrates/scuff-em/issues/1>
- **Summary:** Implicit layered substrate Green's function (`libSubstrate`) is only partially wired into applications; `scuff-rf`, `scuff-ldos`, and `scuff-scatter` lack full `--substratefile` / `SUBSTRATE` support despite documentation references.
- **Status:** **Partially fixed** on `oc` (2026-12-06): the `scuff-rf` half is done — `--substratefile` / `SUBSTRATE...ENDSUBSTRATE` now drive the `libscuffSolver` MOI pipeline (see `scuff-rf-substrate-mode-2026-12-06.md` for the design and the three upstream defects fixed along the way: `UpdateBoundingBox`, `GetZMatrix` term mixing, `InitSubstrate` geo-substrate deletion). `scuff-ldos` / `scuff-scatter` substrate support remains open.

### #173 — Modern COMSOL mesh formats (`.mphtxt` / `.mphbin`) not supported
- **Link:** <https://github.com/HomerReid/scuff-em/issues/173>
- **Summary:** Documentation claims COMSOL mesh support, but modern COMSOL formats (`.mphtxt`, `.mphbin`, `.mph`) cannot be read.
- **Status:** **Still open** on `oc` (only legacy COMSOL `.mphtxt` subset / GMSH MSH v2 & v4 / optional `libgmsh` supported).

### #143 — Caching BEM matrices across repeat runs in `scuff-static`
- **Link:** <https://github.com/HomerReid/scuff-em/issues/143>
- **Summary:** Multi-electrode electrostatic simulations (e.g., 35-electrode ion trap) reassemble the same BEM matrix on every run; caching the assembled/factorized matrix would give a large speedup.
- **Status:** **Still open** on `oc`.

### #117 — `scuff-neq` support for `SURFACE_IMPEDANCE` as thermal sources
- **Link:** <https://github.com/HomerReid/scuff-em/issues/117>
- **Summary:** `applications/scuff-neq/WriteFlux.cc` skips all surfaces with `IsPEC == true`, which also excludes finite-impedance (`SURFACE_IMPEDANCE`) sheets from acting as thermal emitters.
- **Status:** **FIXED** for the EMT method (2026-12-21; see section 2f) — sheets are active thermal sources via the symmetrized-impedance Rytov stamp; OPFT/DSI/SRFlux with sheet sources are cleanly rejected pending the one-region trace formalism.

### #98 — Magnetic dipole incident field in `scuff-scatter` CLI
- **Link:** <https://github.com/HomerReid/scuff-em/issues/98>
- **Summary:** `libscuff` supports `LIF_MAGNETIC_DIPOLE`, but `scuff-scatter` CLI only exposes electric point dipoles (`--psLocation`/`--psStrength`), not magnetic dipoles.
- **Status:** **FIXED** (2026-12-06; see section 2e) — new repeatable `--mdLocation`/`--mdStrength` options; validated by EM duality (m-dipole PFT = Z0² × e-dipole PFT on an ε=μ sphere) in `tests/TestMagneticDipole.py`.

### #47 — `HMatrix::LUSolve()` for an already-factorized `HMatrix` imported from HDF5
- **Link:** <https://github.com/HomerReid/scuff-em/issues/47>
- **Summary:** Importing an already-LU-factorized `HMatrix` from HDF5 still requires calling `LUFactorize()` before `LUSolve()` because `ipiv` / factorized state is not persisted/restored.
- **Status:** **FIXED** (2026-12-03; see section 2a) — `ExportToHDF5()` persists the LU pivot array as a `<Name>_ipiv` dataset and `ImportFromHDF5()` restores it, so a factorized matrix round trips without re-factorization.

### #44 & #38 — Optional `scuff-2D` / 1D periodic gratings in `scuff-transmission`
- **Links:** <https://github.com/HomerReid/scuff-em/issues/44>, <https://github.com/HomerReid/scuff-em/issues/38>
- **Summary:** 2D/1D-periodic problems (e.g. parallel beams, 1D gratings) are expensive in 3D; `applications/scuff-cas2D/` is dormant/unbuilt and `scuff-transmission` does not have a dedicated 1D grating mode.
- **Status:** **Still open** on `oc` (`scuff-cas2D` remains dormant).

### #22 — Unit tests for PFT functionality
- **Link:** <https://github.com/HomerReid/scuff-em/issues/22>
- **Summary:** Request for automated unit/regression tests covering Power, Force, and Torque (PFT) calculations.
- **Status:** **Partially addressed** on `oc`: CTest runs the `Mie` regression test (`tests/CMakeLists.txt`, checking `DSIPFT` and `EMTPFT` against reference data), plus fast unit tests (`UnitTests`, `TypedCli`, `Geometry`, `Spherical`, `MeshParser`). Dedicated unit tests for multi-field PFT (#232) and `TransFile` PFT (#245) are still needed.

### #18 — Const-correctness throughout the C/C++ API
- **Link:** <https://github.com/HomerReid/scuff-em/issues/18>
- **Summary:** Add `const` qualifiers to non-mutating methods and pointer/reference parameters across `libscuff` and `libhmat`.
- **Status:** **Partially addressed** during the C++23 / Core Guidelines modernization workstream, but not yet systematically completed across the public API.
