# SCUFF-EM Build System, CI, Testing, and Mesh-Reading Reference (2026-12-02)

Reusable architecture snapshot collected during the MSH v4 / `libgmsh` workstream so future sessions do not need to re-explore the build, CI, test, or mesh-loading layout from scratch. All paths below are relative to the repository root unless noted otherwise.

## 1. Build System & Targets

**CMake (>= 3.20)** is the sole build system (Autotools and SWIG/Python bindings were removed; see `ai_notes/autotools-removal-2026-10-26.md`).

Key build files:
- `CMakeLists.txt` — top-level project (`C`, `CXX`, `Fortran`), C11 + GNU C++23 (`SCUFF_CXX_STANDARD=23`, `CMAKE_CXX_EXTENSIONS=ON`), defaults `CMAKE_BUILD_TYPE=RelWithDebInfo`, exports `compile_commands.json`, `scuff-em.pc`, and `scuff-emConfig.cmake` (`scuff-em::scuff`).
- `cmake/ScuffOptions.cmake` — cache options (`BUILD_SHARED_LIBS=ON`, `SCUFF_CXX_STANDARD=23`, `SCUFF_THREAD_BACKEND=OpenMP`, `SCUFF_WITH_HDF5=ON`, tri-state `AUTO|ON|OFF` options for `GSL`, `READLINE`, `DCUTRI`, `GDSII`, `GMSH` [default `OFF`], `SCUFF_USE_SYSTEM_CLI11=OFF`, `SCUFF_BUILD_DEV_PROGRAMS=OFF`, `SCUFF_ENABLE_SANITIZERS=OFF`, `SCUFF_WARNINGS=ON`, `SCUFF_WARNINGS_AS_ERRORS=OFF`).
- `cmake/ScuffDependencies.cmake` — dependency detection, math/platform checks, `FortranCInterface` -> `${CMAKE_BINARY_DIR}/include/F77.h`.
- `cmake/ScuffCLI11.cmake` — `scuff_cli11` INTERFACE target (vendored `third_party/CLI11/CLI11.hpp` v2.7.2 by default).
- `cmake/ScuffTargets.cmake` — `scuff_common` INTERFACE target (warnings, sanitizers, `HAVE_CONFIG_H=1`, `VERSIONSTRING`), `scuff_add_module()`, `scuff_add_application()`.
- `cmake/ScuffDocs.cmake` — optional `docs` (Doxygen) and `memos` (LaTeX) targets.
- `cmake/config.h.in` -> `${CMAKE_BINARY_DIR}/include/config.h` (prepended on include path).
- `cmake/scuff-emConfig.cmake.in`, `cmake/scuff-em.pc.in` — downstream packaging templates.

Library & application targets:
- `libs/CMakeLists.txt` defines 13 internal `OBJECT` libraries (`scuff_hrutil`, `scuff_hmat`, `scuff_sgjc`, `scuff_mdinterp`, `scuff_cmatheval` [compiled as C++], `scuff_matprop`, `scuff_triint`, `scuff_spherical`, `scuff_incfield`, `scuff_substrate`, `scuff_staticsolver`, `scuff_scuffsolver`, `scuff_core`) aggregated into a single installed `scuff` library (`libscuff.so.0.0.0` / `libscuff.a`) with 21 public headers installed flat under `include/scuff-em/`.
- `applications/CMakeLists.txt` builds 13 maintained CLI applications (`scuff-analyze`, `scuff-cas3D`, `scuff-caspol`, `scuff-ldos`, `scuff-neq`, `scuff-integrate`, `scuff-plotEpsMu`, `scuff-rf`, `scuff-scatter`, `scuff-spectrum`, `scuff-static`, `scuff-tmatrix`, `scuff-transmission`), all using typed CLI11 (`libs/libhrutil/ScuffCLI.{h,cc}`). `applications/scuff-cas2D/` is dormant/unbuilt; `scuff-microstrip` was deleted.

Dependencies summary:
- **Required**: BLAS, LAPACK, Threads (`pthread`), Fortran compiler (name mangling).
- **Default ON**: OpenMP (`SCUFF_THREAD_BACKEND=OpenMP`; alternatives `Pthreads`, `None`; no MPI), HDF5 (`SCUFF_WITH_HDF5=ON`, serial C + HL).
- **Optional**: GSL (`AUTO`), readline (`AUTO`, dev program `tGetEntries` only), DCUTRI (`AUTO`), libGDSII (`AUTO`), libgmsh (`OFF` by default; `AUTO|ON|OFF`, C API `gmshc.h` in `scuff_core`).

## 2. CI Workflows & Static Analysis

Workflow: `.github/workflows/cmake.yml` (runs on `ubuntu-24.04` with Ninja):
1. **`build`** (`BUILD_SHARED_LIBS=ON` and `OFF`, `Release`): builds all targets, runs `ctest --test-dir build --output-on-failure -j 2`, tests `cmake --install`.
2. **`sanitizers`** (`RelWithDebInfo`, `SCUFF_ENABLE_SANITIZERS=ON`, `SCUFF_BUILD_DEV_PROGRAMS=OFF`): runs unit tests with `ASAN_OPTIONS=detect_leaks=1:halt_on_error=1` and `UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1`, plus `TMatrixCli` and `scuff-scatter` smoke tests with `detect_leaks=0`.
3. **`clang-tidy`** (`Debug`, `CMAKE_EXPORT_COMPILE_COMMANDS=ON`): runs `git diff -U0 "$BASE_SHA"...HEAD` filtered by `.github/scripts/filter-diff-to-db.py` into `clang-tidy-diff.py` using `.clang-tidy` (curated `bugprone-*`, Core Guidelines `init-variables`/`pro-type-member-init`/`no-malloc`/`owning-memory`/`slicing`, `modernize-{use-nullptr,use-using,avoid-c-style-cast,use-override}`, `performance-*`). CI uses clang-tidy 18 (GCC 13.3); changed lines should stay at 0 warnings under both clang-tidy 18 and newer versions (e.g., 22).

## 3. Test Suite

Run via `ctest --test-dir <build_dir> --output-on-failure`:
- Integration tests (`tests/CMakeLists.txt`): `Mie` (`tests/Mie/TestMie.sh`), `Fresnel` (`tests/Fresnel/TestFresnel.sh`), `TMatrixCli` (`examples/SphericalShell`).
- Dependency-free unit tests (`tests/unit/CMakeLists.txt`, local `CHECK` harness linking against `scuff`):
  - `UnitTests` (`tests/unit/TestMain.cc`)
  - `TypedCli` (`tests/unit/ScuffCLITest.cc`)
  - `Geometry` (`tests/unit/GeometryTest.cc`)
  - `Spherical` (`tests/unit/SphericalTest.cc`)
  - `MeshParser` (`tests/unit/MeshParserTest.cc`)
- Legacy `unitTests/` and `interactiveTests/` are not part of CMake/CTest.

## 4. Mesh-Reading & Visualization Architecture

- **Entry point**: `ParseMeshFile()` in `libs/libscuff/RWGSurface.cc` resolves mesh paths via `fopenPath(getenv("SCUFF_MESH_PATH"), ...)` (which `RWGGeometry` augments with `<GeoDir>/../mshFiles` and `.scuffgeo` `MESHPATH` entries) and produces two flat vectors:
  - `dVec VertexCoordinates` (`3 * NumVertices` doubles)
  - `iVec PanelVertexIndices` (`3 * NumPanels` 0-based ints for 3-node triangular panels)
- **All `.msh` consumers** (`RWGGeometry`, `scuff-analyze`, `--FVMesh`, `--DSIMesh`, `scuff-neq --EPFile *.msh`, `scuffSolver::AddObject`) route through `RWGSurface` -> `ParseMeshFile()`.
- **Parsers**:
  - `libs/libscuff/ParseMeshFiles.{h,cc}`: native GMSH `.msh` (v1, v2, v4.0/4.1/4.2 ASCII & binary) and COMSOL `.mphtxt` (ASCII) parsers, plus shared `PostProcessMeshVertices()` (`SCUFF_PIXEL_SIZE` rounding and mesh-scale-relative `WELD_RELTOL = 1e-6` vertex welding via x-sorted sweep + union-find).
  - `libs/libscuff/GmshMeshReader.cc`: optional `libgmsh` C-API (`gmshc.h`) backend (`HAVE_LIBGMSH`), used for non-`.msh`/`.mphtxt` formats or when `SCUFF_USE_LIBGMSH=1`.
- **Element types & ports**: `libscuff` uses only 2D 3-node triangles (`elementType == 2`), filtered optionally by integer physical surface tag `MeshTag` (`-1` = all triangles). 1D lines and 3D volume elements are ignored. RF ports (`applications/scuff-rf/RWGPorts.cc`, `libs/libscuffSolver/RWGPorts.cc`) use separate `.ports`/GDSII files matched geometrically against exterior edges/vertices, not 1D elements from `.msh` files.
- **GMSH output**: SCUFF-EM has no `.msh` writers; all GMSH visualization writes parsed ASCII post-processing `.pp` files (`libs/libscuff/Visualize.cc`, `libs/libStaticSolver/PostProcessing.cc`, `libs/libscuffSolver/scuffSolver.cc`, and app `OutputModules.cc`).
- **Dormant 2D stack**: `applications/scuff-cas2D/libTDRT/ReadGMSHFile.cc` reads 1D line elements (`Type == 1`) from MSH v2 ASCII only; unbuilt.
