# Workstation Build & Test Setup (2026-12-03) — machine `brute`

Verified configure/build/test procedure for the `brute` workstation (Ubuntu 24.04, 80 hardware threads, **no root privileges**). Contains the standing local convention plus the machine-specific gotchas that cost configure/build/test attempts on 2026-12-03; use the commands verbatim.

## Local convention: two dev builds, sanitizers on

All development verification on this machine uses **two RelWithDebInfo builds, both with `SCUFF_ENABLE_SANITIZERS=ON`** (user instruction, 2026-12-03):

| Directory | GSL | DCUTRI | libGDSII | Purpose |
|---|---|---|---|---|
| `build-full/` | ON | OFF | ON | Feature-complete path (GSL spherical-wave code, GDSII ports) |
| `build-min/` | OFF | OFF | OFF | Minimal-dependency path |

Verify (full CTest) on **both** builds. Both configure with `-DSCUFF_TEST_OMP_THREADS=20` (user decision, 2026-12-03): the OpenMP thread count exported to the integration tests (repo default 2, sized for the small CI runners). At 20 test threads both passed 14/14 under ASan+UBSan on 2026-12-03 in ~6 min each at `-j 8` (`Mie` 357 s, `Fresnel` 182 s); at the default 2 test threads the same suites took ~28.5 min each, dominated by `Mie` (1700 s at 198% CPU). The two suites can run concurrently.

Thread count does **not** perturb the Mie results: controlled 2- vs 20-thread reruns of the `LossySphere_327` EMTPFT/DSIPFT/Moments outputs are identical to all printed digits, and the fresh runs equal the 2018-vintage `tests/Mie/reference/` files exactly for EMTPFT/DSIPFT and to ≤3.2e-9 relative (`Moments`) — far inside the checklist tolerances (ABSTOL 1e-6 / RELTOL 1e-2). The residual reference gap is a fixed offset of the 2018 reference-generation environment (different CPU/LAPACK generation), not thread- or run-to-run noise. Caveat: scuff-scatter *appends* to its output files, so after an interrupted or killed suite run the `tests/Mie` working directory retains stale rows from earlier runs; clear them before trusting a rerun's raw files.

DCUTRI stays OFF in both builds: its upstream source is no longer publicly available (Homer Reid's `dcutri` repo is gone; GitHub-wide search returns zero copies). Upstream expects `find_library(DCUTRI NAMES DCUTRI)` → `libDCUTRI.a` exposing C++ `DCUTRI()` / `CreateDCUTRIWorkspace()`. Re-enable only if a DCUTRI source reappears or is recreated.

## BLAS/LAPACK: intentionally divergent between the two builds (user decision, 2026-12-03)

- `build-full` (because of `-DCMAKE_PREFIX_PATH="$HOME/.local"`) links **OpenBLAS 0.3.34** (pthreads, `DYNAMIC_ARCH NO_AFFINITY`) from `~/.local/lib/libopenblasp-r0.3.34.so` for BLAS **and** LAPACK — `FindLAPACK` resolves LAPACK into the same OpenBLAS, so no `liblapack` is linked. It also links `~/.local/lib/libgslcblas.so.0` from the GSL 2.8 install for GSL's own cblas entry points.
- `build-min` links the **distro stack**: `libblas.so.3` + `liblapack.so.3`. At runtime `libblas.so.3` resolves through Debian alternatives to the system OpenBLAS-pthread; `liblapack.so.3` is the netlib reference LAPACK.
- Do **not** "normalize" the builds onto one BLAS/LAPACK: the divergence is deliberate so the two verification builds exercise different numerical backends, catching environment-dependent problems before they surface on other deployment targets. Expect small LAPACK-level result differences between the builds for that reason.

## Configure commands

```bash
# build-full (GSL + libGDSII from ~/.local)
cmake -S . -B build-full -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DCMAKE_C_COMPILER=/usr/bin/gcc-13 -DCMAKE_CXX_COMPILER=/usr/bin/g++-13 \
  -DHDF5_ROOT=/usr -DCMAKE_PREFIX_PATH="$HOME/.local" \
  -DSCUFF_WITH_GSL=ON -DSCUFF_WITH_DCUTRI=OFF -DSCUFF_WITH_GDSII=ON \
  -DSCUFF_TEST_OMP_THREADS=20 \
  -DSCUFF_ENABLE_SANITIZERS=ON

# build-min (all three off)
cmake -S . -B build-min -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DCMAKE_C_COMPILER=/usr/bin/gcc-13 -DCMAKE_CXX_COMPILER=/usr/bin/g++-13 \
  -DHDF5_ROOT=/usr \
  -DSCUFF_WITH_GSL=OFF -DSCUFF_WITH_DCUTRI=OFF -DSCUFF_WITH_GDSII=OFF \
  -DSCUFF_TEST_OMP_THREADS=20 \
  -DSCUFF_ENABLE_SANITIZERS=ON

cmake --build build-full -j 40   # or -j 80 if the other build is idle
cmake --build build-min  -j 40
```

`build/` from the first session is a plain (no-sanitizer) CI-equivalent reference build configured before GSL/libGDSII were installed; recreate it with the build-min line (minus the OFF switches, without sanitizers) if a CI-parity run is needed.

## Test commands (this machine)

```bash
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 \
UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 \
  ctest --test-dir build-full --output-on-failure -j 8   # and the same for build-min
```

Deviations from the generic AGENTS.md sanitizer recipe, both forced by this machine:

- **`detect_leaks=1` is unusable here**: `yama/ptrace_scope=2` makes LSan abort with `LeakSanitizer has encountered a fatal error ... does not work under ptrace` at every process exit. Always set `detect_leaks=0`. Leak checking is still possible on individual binaries inside gdb where ptrace is explicitly attached, if ever needed.
- **Never set `LD_LIBRARY_PATH="$HOME/.local/lib"` for test runs.** It historically contained an old `libscuff.so.0` from a previous scuff-em install (linked against long-removed GSL 1.16); putting `~/.local/lib` on `LD_LIBRARY_PATH` made the loader substitute that old library into the new binaries, which then died with `libgsl.so.19: cannot open shared object file`. That stale `libscuff*` set was deleted from `~/.local/lib` on 2026-12-03 (user instruction), but `~/.local/lib` still holds other unrelated non-system libraries, so keep the general rule: rely on the CMake build rpath (it already resolves `~/.local/lib/libgsl.so.28` correctly) instead of `LD_LIBRARY_PATH`.
- Use `-j 8`+ for ctest per user preference (80 cores); CI's `-j 2` is only for CI parity. With `SCUFF_TEST_OMP_THREADS=20` the suite wall time is ~6 min under ASan (`Mie` ~6 min, `Fresnel` ~3 min); plain (no-sanitizer) runs scale similarly. `-j` beyond ~8 adds little because `Mie` alone saturates its 20 threads, and raising `SCUFF_TEST_OMP_THREADS` much beyond 20 risks oversubscription while tests overlap under `-j 8`.

## Toolchain & environment gotchas

- **Compilers:** `~/.local/bin/g++`/`gcc` (10.2.1, too old for GNU C++23) and a broken `~/.local/bin/clang++` (missing `libtinfo.so.5`) shadow the system toolchain. Always pass `/usr/bin/gcc-13` and `/usr/bin/g++-13` (matches CI's GCC 13.3). `gfortran` in `PATH` is fine (→ gfortran-13).
- **HDF5:** `~/.local/cmake/hdf5-config.cmake` (HDF5 1.14.6 config package without the HL component) is found before the distro serial HDF5 (1.10.10 with HL under `/usr/lib/x86_64-linux-gnu/hdf5/serial/`). Always pass `-DHDF5_ROOT=/usr`, otherwise configure fails with `Could NOT find HDF5 (missing: HL)`.
- **PATH shadows:** `~/.local/bin` held a full 2020-era scuff-em install (old `scuff-*` binaries) that shadowed bare-name invocations; the whole set was deleted on 2026-12-03 (user instruction) along with the stale pre-2.8 static `libgsl.a`/`libgslcblas.a`. Nothing else scuff-related remains under `~/.local`; the remaining PATH-shadow gotchas are the stale g++/gcc/clang++ described above.

## Dependency installs into `~/.local` (no root)

- **GSL 2.8** (2026-12-03): built from the GNU tarball (`https://ftp.gnu.org/gnu/gsl/gsl-2.8.tar.gz`) with `CC=/usr/bin/gcc-13 ./configure --prefix="$HOME/.local" --disable-static && make -j 40 && make install`. Installs shared `libgsl.so.28` / `libgslcblas.so.0`. The older static-only `libgsl.a`/`libgslcblas.a` that used to sit alongside them were deleted on 2026-12-03 (user instruction); only the 2.8 shared install remains. Found via `-DCMAKE_PREFIX_PATH="$HOME/.local"` (CMake's `FindGSL` honors it).
- **libGDSII** (2026-12-03): cloned from `https://github.com/HomerReid/libGDSII`, autotools build: `./autogen.sh && CC=/usr/bin/gcc-13 CXX=/usr/bin/g++-13 ./configure --prefix="$HOME/.local" --disable-shared --enable-static --with-pic && make -j 20 && make install`. **`--with-pic` is mandatory**: the default non-PIC static archive cannot be linked into the shared `libscuff.so` (fails with `relocation R_X86_64_PC32 ... recompile with -fPIC`). Produces `libGDSII.a` + `libGDSII.h`; found via the same prefix path.

## What the optional deps change (verified code audit, 2026-12-03)

- **GSL** — only `libs/libSpherical/{libSpherical.cc,VectorSphericalWaves.cc}` (GSL Legendre arrays vs internal `GetPlm()` fallback). Affects spherical-wave numerics behind `scuff-tmatrix`, spherical incident fields, and spherical-moment/Ewald code in `libscuff`. `TMatrixCli`/`Spherical` tests exercise the fallback when OFF; enabling GSL switches the code path.
- **DCUTRI** — only Brillouin-zone (periodic-lattice) integration: `libs/libTriInt/BZIntegration.cc` `TC` method and `applications/scuff-ldos` periodic mode `ErrExit()` without it. `CC`/`POLAR` BZI methods and all non-periodic code are unaffected.
- **libGDSII** — only `ReadGDSIIPorts()` (`libs/libscuffSolver/RWGPorts.cc`), i.e. GDSII-defined RF ports in `scuff-rf`/`scuffSolver` via `GDSIIPortLayers`; `ErrExit()` without it. Nothing else consumes GDSII in this fork.
