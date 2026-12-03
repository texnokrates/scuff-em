# Upstream `HomerReid/scuff-em` Open Issues Triage (2026-12-03)

Triage of open issues on <https://github.com/HomerReid/scuff-em/issues> as of 2026-12-03 (102 open non-PR issues total; 19 installation/packaging/build-environment issues excluded, along with pure usage/documentation/Python-wrapper questions).

Evaluated against our fork on branch `oc` at commit `19047869`.

---

## Status Summary

| Status | Issues |
|---|---|
| **Fixed in our fork** | #250/#184 (GMSH MSH v4), #246 (`scuff-integrate` `.SRFlux` `DataColumn 0`), #245 (`--TransFile` in `scuff-scatter` & `scuff-ldos`), #217 (`LATTICE` in `scuff-neq` + periodic `libscuff`/`libTriInt` fixes), #231 (`scuff-rf` `--FVMesh`), #190 (`scuff-rf` port files) |
| **Partially addressed in our fork** | #22 (PFT unit tests), #18 (const-correctness), #141 (`scuff-tmatrix` factor/units) |
| **Reproduced / Confirmed still present** | #232, #117, #236/#211/#145, #98, #47 |
| **Not yet tested (nontrivial / needs full repro)** | #247, #243, #237/#229/#180, #234, #218, #208, #171, #155, #144, #139, #130, #120, #115, #96, #82, #64, #58, #57, #54, #29, #24 |
| **Open functionality gaps** | #173, #143, #44/#38 |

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
- **Observed on `oc`:** **REPRODUCED.**
  - Single PW `(2,0,0)`: `EMTPFT` = `2.967026e-03`, `OPFT` = `2.966596e-03`, `DSIPFT` = `2.967025e-03`.
  - Two summed PWs `(1,0,0)+(1,0,0)`: `OPFT` = `2.966596e-03`, `DSIPFT` = `2.967025e-03`, **`EMTPFT` = `1.173123e-03`** (~2.5× too low).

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

## 3. Bugs Not Yet Tested (Nontrivial / Needs Further Repro)

### #247 — Inconsistent polarizability results on different machines using `scuff-static`
- **Link:** <https://github.com/HomerReid/scuff-em/issues/247>
- **Summary:** `.pol` output from `scuff-static` differs between two machines with identical inputs.
- **Repro info:** Issue does not attach the `.scuffgeo`/`.msh` files; likely related to OpenMP reduction order, BLAS/LAPACK differences, or uninitialized memory (worth testing `scuff-static` under ASan/UBSan and `OMP_NUM_THREADS=1` vs `>1`).

### #243 — NaN output for E-field of an infinitely long PEC beam
- **Link:** <https://github.com/HomerReid/scuff-em/issues/243>
- **Summary:** `scuff-scatter` outputs NaN for E-field of a periodic PEC beam using the `examples/SiliconBeams` unit-cell mesh, `lambda = 1 um`, `pwDirection 0 0 -1`, `pwPolarization 1 0 0`.
- **Repro info:** Use `examples/SiliconBeams` mesh with `MATERIAL PEC`, `Omega = 2*pi`, and an `EPFile` near/on the beam.

### #237, #229, #180 — `[scuff-integrate] error: Interp1D: grid must have 2 or more data points`
- **Links:** <https://github.com/HomerReid/scuff-em/issues/237>, <https://github.com/HomerReid/scuff-em/issues/229>, <https://github.com/HomerReid/scuff-em/issues/180>
- **Summary:** Three separate users hit `Interp1D: grid must have 2 or more data points` when running `scuff-integrate` on `.SIFlux.EMTPFT` / `.SIFlux.DSI302` files with many frequency points. User in #229 suspects `scuff-integrate` mishandles `(sourceSurface, destSurface)` grouping so consecutive rows have identical frequency.
- **Repro info:** Run `scuff-neq` on `examples/SiO2Spheres` with an `OmegaFile` (>2 frequencies), then run `scuff-integrate --DataFile <out>.SIFlux.EMTPFT --Temperature 0 300 --Temperature 1 800 --Temperature 2 300`.

### #234 — Segmentation fault while running `scuff-rf` test case
- **Link:** <https://github.com/HomerReid/scuff-em/issues/234>
- **Summary:** `scuff-rf` segfaults immediately on a test case when built without HDF5.
- **Repro info:** Run `scuff-rf` on `examples/` RF test cases under ASan (`build-asan/`).

### #218 — `*** stack smashing detected ***` in `scuff-scatter` on dense periodic cylinder mesh
- **Link:** <https://github.com/HomerReid/scuff-em/issues/218>
- **Summary:** Stack buffer overflow (`*** stack smashing detected ***`) in `scuff-scatter` for an infinitely extended cylindrical fiber (1D periodic in x) when mesh is refined for wavelengths 0.2–2 um.
- **Repro info:** 1D periodic cylinder with fine mesh in `scuff-scatter`, run under ASan (`build-asan/`) to pinpoint the fixed-size stack buffer.
- **Note (2026-12-03):** The fixed-size `double RhoPoints[1000]` stack buffer overflow in the 1D path of `CreateGBarAccelerator` (`libs/libscuff/GBarAccelerator.cc`) was replaced with `std::vector<double>` during the #217 fix; likely the same root cause — verify with a dense 1D periodic cylinder mesh in `scuff-scatter` before marking #218 closed.

### #208 — Problem with `TransFile` option in `scuff-cas3D`
- **Link:** <https://github.com/HomerReid/scuff-em/issues/208>
- **Summary:** Unexpected behavior / errors when using `--TransFile` with `examples/SiliconBeams` in `scuff-cas3D`.
- **Repro info:** Run `scuff-cas3D` on `examples/SiliconBeams` with `--TransFile` and a single `--Xi`.

### #171 — `--HalfSpace` command doesn't work in `scuff-ldos`
- **Link:** <https://github.com/HomerReid/scuff-em/issues/171>
- **Summary:** `scuff-ldos --geometry HalfSpace.scuffgeo --EPFile EPFile --OmegaFile OmegaValues.dat --HalfSpace File_Silver.txt --SkipBZIntegration` with an empty `.scuffgeo` fails / produces invalid output.
- **Repro info:** Exact command and inputs (`EPFile`: `0 0 0.01`, empty `HalfSpace.scuffgeo`) are given in the issue.

### #155 — `scuff-neq` segfault (`received signal 11`) on `SiO2Spheres` example
- **Link:** <https://github.com/HomerReid/scuff-em/issues/155>
- **Summary:** Running the `examples/SiO2Spheres` example in `scuff-neq` crashed with `SIGSEGV`.
- **Repro info:** Run `examples/SiO2Spheres` with `build-asan/bin/scuff-neq`.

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
- **Links:** <https://github.com/HomerReid/scuff-em/issues/236>, <https://github.com/HomerReid/scuff-em/issues/211>, <https://github.com/HomerReid/scuff-em/issues/145>
- **Summary:** Implicit layered substrate Green's function (`libSubstrate`) is only partially wired into applications; `scuff-rf`, `scuff-ldos`, and `scuff-scatter` lack full `--substratefile` / `SUBSTRATE` support despite documentation references.
- **Status:** **Still open** on `oc`.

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
- **Summary:** `applications/scuff-neq/WriteFlux.cc:321` skips all surfaces with `IsPEC == true`, which also excludes finite-impedance (`SURFACE_IMPEDANCE`) sheets from acting as thermal emitters.
- **Status:** **Still open** on `oc` (confirmed at `applications/scuff-neq/WriteFlux.cc:321`).

### #98 — Magnetic dipole incident field in `scuff-scatter` CLI
- **Link:** <https://github.com/HomerReid/scuff-em/issues/98>
- **Summary:** `libscuff` supports `LIF_MAGNETIC_DIPOLE`, but `scuff-scatter` CLI only exposes electric point dipoles (`--psLocation`/`--psStrength`), not magnetic dipoles.
- **Status:** **Still open** on `oc` (confirmed no `mdLocation`/`LIF_MAGNETIC_DIPOLE` in `applications/scuff-scatter/`).

### #47 — `HMatrix::LUSolve()` for an already-factorized `HMatrix` imported from HDF5
- **Link:** <https://github.com/HomerReid/scuff-em/issues/47>
- **Summary:** Importing an already-LU-factorized `HMatrix` from HDF5 still requires calling `LUFactorize()` before `LUSolve()` because `ipiv` / factorized state is not persisted/restored.
- **Status:** **Still open** on `oc` (`libs/libhmat/HMatrix.cc:158` resets `ipiv = nullptr` in `ReadFromFile`).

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
