# MSH v4 Support and `libgmsh` Integration Assessment (2026-12-02)

## 1. Summary

SCUFF-EM now supports **GMSH MSH file format version 4** (`4.0`, `4.1`, and `4.2`, both ASCII and binary) natively with zero external dependencies, alongside an **optional `libgmsh` C-API backend** (`-DSCUFF_WITH_GMSH=ON|AUTO|OFF`, default `OFF`) for reading non-`.msh`/`.mphtxt` formats and preparing for future in-runtime mesh generation.

All paths below are relative to the SCUFF-EM repository root. References to Gmsh upstream sources are given relative to the Gmsh git repository root (`https://gitlab.onelab.info/gmsh/gmsh.git`).

---

## 2. Native MSH v4 Reader (`libs/libscuff/ParseMeshFiles.{h,cc}`)

### What SCUFF-EM consumes from a mesh
`ParseMeshFile()` (`libs/libscuff/RWGSurface.cc`) extracts only:
- `dVec VertexCoordinates` (`3 * NumVertices` doubles)
- `iVec PanelVertexIndices` (`3 * NumPanels` 0-based indices for 3-node triangles, GMSH element type `2`), optionally filtered by integer physical surface tag `MeshTag` (`-1` = all triangles).

1D curves, 3D volume elements, higher-order elements, parametric coordinates, periodicity relations, and post-processing views are ignored (RF ports use separate `.ports`/GDSII files).

### MSH v4 format coverage (cross-checked against Gmsh `doc/texinfo/gmsh.texi` and `src/geo/GModelIO_MSH4.cpp`)
- **`$MeshFormat`**:
  - Supports **4.0** (ASCII only; binary 4.0 is unsupported by Gmsh itself and rejected with a clear message), **4.1** (ASCII & binary), and **4.2** (ASCII & binary).
  - Binary mode validates `data_size` (`4` or `8`), reads the 4-byte endianness marker (`int32_t(1)`), and automatically byte-swaps if endianness differs from host.
  - Binary MSH v2 is explicitly rejected by the native reader with a message pointing to ASCII MSH v2, MSH v4, or `-DSCUFF_WITH_GMSH=ON`.
- **`$Entities` & `$PartitionedEntities`**:
  - Maps 2D surface `entityTag` -> `std::vector<int>` physical tags (handling multiple physical tags per surface, MSH 4.0's 6-double point bounding box vs 4.1+'s 3-double point coordinates, MSH 4.2's trailing `numEmbedded` `(dim, tag)` pairs on `dim >= 1` entities, partitioned surface parent-tag inheritance, and legacy ghost entity tags).
  - Optional `$Entities` (valid since MSH 4.1) is supported cleanly when `MeshTag == -1`.
- **`$Nodes` & `$Elements`**:
  - Handles 4.0 `(entityTag, entityDim)` interleaved node blocks and 4.1/4.2 `(entityDim, entityTag)` separated tag/coordinate blocks, skipping optional `(u[, v[, w]])` parametric coordinates.
  - Supports arbitrary sparse 64-bit `size_t` node tags via `NodeTagTable` (dense `std::vector<int>` when `maxTag <= 2 * numNodes + 1024`, falling back to `std::unordered_map<std::size_t, int>`).
  - Skips all non-triangle element blocks accurately in both ASCII and binary modes using a `constexpr` lookup table covering all standard fixed-size Gmsh element types from Gmsh `src/common/GmshDefines.h` (types 1–140), plus an ASCII line-skipping fallback for unknown types.
- **Other / unknown sections**:
  - Skips `$PhysicalNames`, `$Periodic`, `$GhostElements`, `$Parametrizations`, `$Polytopes`, `$Edges`, `$Faces`, `$NodeData`, `$ElementData`, `$ElementNodeData`, `$InterpolationScheme`, `$Comments`, etc. in both ASCII and binary modes (using a NUL-safe streaming byte matcher for unknown binary sections).
- **Shared post-processing & bug fixes**:
  - Factored `PostProcessMeshVertices()` (`SCUFF_PIXEL_SIZE` rounding + `WELD_RELTOL = 1e-6` mesh-scale-relative union-find welding) into `ParseMeshFiles.{h,cc}` so native MSH v1/v2/v4 and `libgmsh` share identical behavior.
  - Fixed latent bugs in the existing mesh/surface path:
    - Replaced fixed `char Line[100]` and `mallocEC(2 * NumNodes)` `GMSH2HR` (fixed sparse-tag crash, leak on early error, and out-of-bounds `FindNode(-1)` on unused tag slots).
    - Fixed MSH v2 `nTags == 0` stale-`nRead` misparsing.
    - Opened mesh files in `"rb"` mode with RAII `FILE *` closing in `ParseMeshFile()`.
    - Fixed COMSOL `MeshTag != 1` warning check (should be `MeshTag != -1`).
    - Added default member initializers (NSDMIs) to `RWGSurface` (`libs/libscuff/libscuff.h`) fixing a pre-existing double-free/UB in `~RWGSurface()` whenever an `RWGSurface` constructor returned early on `ErrMsg != nullptr`.

---

## 3. Feasibility Evaluation of Linking `libgmsh` Directly

Evaluated against Gmsh upstream (`https://gitlab.onelab.info/gmsh/gmsh.git`, `api/gmsh.h`, `api/gmshc.h`, `api/gmsh.h_cwrap`, `src/common/gmsh.cpp`, `src/common/GmshGlobal.cpp`, `src/common/OS.cpp`, `CHANGELOG.txt`, `CMakeLists.txt`) and Debian 13 (`libgmsh4.13` / `libgmsh-dev` `4.13.1+ds1-6`):

### Advantages
- **Automatic multi-format mesh reading**: `.msh` (all versions ASCII/binary), `.stl`, `.vtk`, `.med`, `.unv`, `.off`, `.ply2`, `.bdf`, `.inp`, etc., via a single `gmshMerge()` + `gmshModelMeshGetNodes()` + `gmshModelMeshGetElementsByType()` pipeline.
- **Path to in-runtime mesh generation**: Calling `gmsh::model::geo::*` / `gmsh::model::occ::*` + `gmsh::model::mesh::generate(2)` directly inside SCUFF-EM without shelling out to `gmsh` or external scripts.
- **C ABI (`gmshc.h`) avoids C++ stdlib ABI coupling**: Unlike `gmsh.h` (which passes `std::string`/`std::vector`/`std::function` across the shared-library boundary), `gmshc.h` uses only plain C types and `gmshMalloc`/`gmshFree`. Note: Debian's `/usr/include/gmshc.h` lacks an `extern "C"` guard and must be wrapped in `extern "C" { #include <gmshc.h> }` from C++.

### Costs and Hard Constraints (why `libgmsh` is optional, default `OFF`, rather than replacing the native reader)
1. **Heavy runtime dependency footprint (>120 MB on Debian/Ubuntu)**:
   - Distro `libgmsh` packages are monolithic shared builds pulling ~25 direct packages: OpenCASCADE (`libocct-*` ~87+ MB + TBB/Tcl/Tk/FreeImage), GUI/X11/OpenGL (`libfltk1.3`, `libx11`, `libgl1`, `libglu1`), `libcgns`/`libhdf5`, `libalglib`, `libmetis`, `libvoro++`, `libgmp`, and `libgomp1`.
   - Upstream Gmsh supports a headless slim build (`-DDEFAULT=0 -DENABLE_MESH=1 -DENABLE_BUILD_SHARED=1`), but distros do not ship it.
   - Upstream does not ship a `gmsh.pc` pkg-config file (only CMake `gmsh-config.cmake` with `gmsh::shared` / `gmsh::lib`), and Debian's `libgmsh-dev` omits CMake config files too (only headers + `libgmsh.so`). Static `libgmsh.a` is not shipped by Debian, whereas SCUFF-EM CI tests both `BUILD_SHARED_LIBS=ON` and `OFF`.
2. **Global mutable singleton & thread-safety hazards**:
   - `libgmsh` is **not thread-safe and not reentrant** across caller threads: all state lives in process-global singletons (`_initialized`, `CTX::instance()`, `GModel::list`, `GModel::_current`, `PView::list`).
   - `gmshInitialize()` is **not reference-counted**; calling `gmshFinalize()` unconditionally tears down **all** models/views in the process — dangerous for host applications (e.g. QPMS or Python bindings) that also use Gmsh.
   - `gmshInitialize()` calls `setrlimit(RLIMIT_STACK, ...)` on Unix (raising soft stack limit when `< 16 MB`), sets `General.Terminal = 1` and `General.AbortOnError = 2` (when `run = 0`), and reads `~/.gmshrc` unless `readConfigFiles = 0`.
   - Internal OpenMP usage (`libgomp1`) can interact with SCUFF-EM's OpenMP thread pool.
3. **Minor-version ABI/API churn**:
   - `libgmsh` sets `SOVERSION ${MAJOR}.${MINOR}` (e.g. `libgmsh.so.4.13`). Upstream `CHANGELOG.txt` records incompatible API changes in nearly every minor release (added optional parameters change C signatures and C++ mangled symbols across e.g. Ubuntu 24.04 `4.12`, Debian 13 `4.13`, and upstream `5.0`).
   - However, the minimal C API subset used by `libs/libscuff/GmshMeshReader.cc` (`gmshInitialize`, `gmshIsInitialized`, `gmshFinalize`, `gmshMerge`, `gmshModelAdd/Remove/GetCurrent/SetCurrent`, `gmshModelGetPhysicalGroups`, `gmshModelGetEntitiesForPhysicalGroup`, `gmshModelMeshGetNodes`, `gmshModelMeshGetElementsByType`, `gmshOptionGetNumber/SetNumber`, `gmshLoggerGetLastError`, `gmshFree`) has remained signature-identical across 4.13.1 and 5.0.0.

---

## 4. Optional `SCUFF_WITH_GMSH` Backend Architecture

- **Build wiring**:
  - `cmake/ScuffOptions.cmake`: `SCUFF_WITH_GMSH` (`OFF` | `AUTO` | `ON`, default `OFF`).
  - `cmake/ScuffDependencies.cmake`: tries `find_package(gmsh CONFIG QUIET)` (`gmsh::shared` / `gmsh::lib`), then falls back to `find_path(gmshc.h)` + `find_library(gmsh)`. Defines `HAVE_LIBGMSH` in `cmake/config.h.in`.
  - `libs/CMakeLists.txt`, `CMakeLists.txt`, `cmake/scuff-emConfig.cmake.in`: links `libgmsh` privately into `scuff_core`/`scuff`, updates `scuff-em.pc` `Libs.private` and CMake config.
- **Implementation (`libs/libscuff/GmshMeshReader.cc`)**:
  - Uses `<gmshc.h>` inside `extern "C"` with RAII `GmshBuffer<T>` (`gmshFree`) and a `GmshSessionGuard` holding a process-wide `std::mutex`.
  - Preserves pre-existing host Gmsh sessions: if `gmshIsInitialized()` is already true, saves/restores `General.Terminal` and the host's current model name without calling `gmshFinalize()`; if SCUFF-EM itself initialized Gmsh, calls `gmshFinalize()` on scope exit.
  - Loads meshes into an isolated temporary model (`__scuff_em_mesh_loader__`) via `gmshMerge()` and removes it on exit.
- **Dispatch (`libs/libscuff/RWGSurface.cc`)**:
  - `.msh` -> native `ParseGMSHFile()` (default; set `SCUFF_USE_LIBGMSH=1` to force `libgmsh` for A/B cross-checking).
  - `.mphtxt` -> native `ParseComsolFile()`.
  - Any other extension (`.stl`, `.vtk`, `.med`, `.unv`, `.off`, etc.) -> `ParseMeshWithLibGmsh()` when `HAVE_LIBGMSH` is enabled (otherwise returns an error pointing to `-DSCUFF_WITH_GMSH=ON`).

### Roadmap for Future Runtime Mesh Generation
With `SCUFF_WITH_GMSH` and `GmshSessionGuard` in place, in-runtime mesh generation can be layered cleanly without touching `RWGSurface` internals:
1. Add a helper (e.g. `GenerateMeshWithLibGmsh` / `.geo` / `.step` / parametric primitives) inside `GmshMeshReader.cc` (or a sibling `GmshMeshGenerator.cc`) that builds geometry via `gmshModelGeo*` or `gmshModelOcc*`, synchronizes, calls `gmshModelMeshGenerate(2)`, and extracts `(VertexCoordinates, PanelVertexIndices)` through the same extraction + `PostProcessMeshVertices()` path.
2. Expose either an `RWGSurface` factory/constructor taking parametric geometry specs or support `.geo`/`.step`/`.brep` directly in `.scuffgeo` `MESHFILE` with optional mesh-size parameters (e.g. `MESHCLMAX` / `Mesh.CharacteristicLengthMax`).
3. Keep native `.msh` reading default and zero-dependency so headless/HPC/QPMS deployments never have to pull OpenCASCADE/FLTK unless they opt in.

---

## 5. Verification Results (2026-12-02)

- **Default build (`build/`, `SCUFF_WITH_GMSH=OFF`)**: full CTest **8/8 passed** (`Mie`, `Fresnel`, `TMatrixCli`, `UnitTests`, `TypedCli`, `Geometry`, `Spherical`, `MeshParser` — 100 checks, 0 failures).
- **Dev build (`build-dev/`, `SCUFF_BUILD_DEV_PROGRAMS=ON`)**: all dev targets built cleanly; fast unit tests **5/5 passed**.
- **Optional `libgmsh` build (`-DSCUFF_WITH_GMSH=ON`, Debian `libgmsh-dev` `4.13.1+ds1-6`)**:
  - `Geometry` (9/9) and `MeshParser` (119/119, including `.stl` loading, `SCUFF_USE_LIBGMSH=1` MSH 4.1 A/B parity with multi-tag physical surfaces, and host Gmsh session/model preservation) passed.
  - End-to-end `scuff-analyze` matched identically across `tests/Mie/Sphere_327.msh`, Gmsh-exported `.stl`, and `.vtk` (`218` panels, `327` interior edges), and between native vs `SCUFF_USE_LIBGMSH=1` on binary MSH 4.1 `Trap_4` (`--PhysicalRegion 7`: `160` panels, `216` interior edges).
- **Real `/usr/bin/gmsh` round-trip validation**: `tests/Mie/Sphere_327.msh` and `examples/PaulTrap/Trap_4.msh` (physical regions `-1`, `1`, `7`, `14`) converted to MSH 4.0 ASCII, MSH 4.1 ASCII, and MSH 4.1 binary via `/usr/bin/gmsh` produced identical `scuff-analyze` panel/edge/vertex metrics vs the original MSH v2.2 files.
- **Sanitizers (ASan + UBSan + LSan, `detect_leaks=1:halt_on_error=1`)**:
  - `build-asan/` (`SCUFF_WITH_GMSH=OFF`): `Geometry` + `MeshParser` (100/100) passed with 0 leaks/errors.
  - `SCUFF_WITH_GMSH=ON` + sanitizers: `MeshParser` (119/119) passed with 0 leaks/errors (confirming `GmshSessionGuard` teardown and `GmshBuffer` cleanup are LSan-clean).
- **Static analysis (`clang-tidy-22`)**: **0 warnings** across all changed/added files (`libs/libscuff/ParseMeshFiles.{h,cc}`, `libs/libscuff/GmshMeshReader.cc`, `libs/libscuff/RWGSurface.cc` changed lines, `libs/libscuff/libscuff.h`, `tests/unit/MeshParserTest.cc`) under both default and `SCUFF_WITH_GMSH=ON` compile databases.

