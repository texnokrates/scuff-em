# Workstation Notes — machine `belgrad` (2026-12-21)

Machine-local facts for the `belgrad` workstation (Debian, GCC 14.2 as
the system compiler). Written during the upstream issue #117 session;
details of that session live in the top-level
`upstream-issues-triage-2026-12-03.md` (section 2f).

## Toolchain & static analysis

- System compiler: GCC 14.2 (`/usr/bin/g++-14`, plain `g++` = 14.2). The
  clang-tidy changed-lines ratchet (AGENTS.md recipe) needs the toolchain
  pin adapted to this machine: `-extra-arg="--gcc-install-dir=/usr/lib/gcc/x86_64-linux-gnu/14"`
  (the `ai_notes/local/brute/` notes specify GCC 13 for `brute`; `belgrad`
  has GCC 14). Without the pin, clang-tidy-22 fails to resolve standard
  headers (`<complex>`, `<cmath>` file-not-found) on this machine.
- `clang-tidy-22` and `clang-tidy-diff-22.py` are at `/usr/bin/`; there is
  no clang-tidy-18 locally, so the CI-version ratchet is approximated with
  22 (as on `brute`).
- `gmsh` is installed (`/usr/bin/gmsh`), although the test suite does not
  rely on it (test meshes are generated inline in the Python tests).

## Running the test suites

- The machine has **6 cores** (`nproc`), and it is shared with other
  users (typical background load ≈ 4). `SCUFF_TEST_OMP_THREADS=2` is
  the default in all trees. Run **one** suite at a time:
  launching the `build/` and `build-asan/` suites concurrently drove the
  load average to 36–48 (≈ 7× oversubscribed), under which 13 of the 22
  ASan tests hit their ctest `TIMEOUT` budgets (`Mie`, `Fresnel`,
  `TMatrixCli`, `BEMComplexOmega`, ...) with no sanitizer diagnostics.
- *Update 2026-12-22 (test-suite sampling reductions, see
  `ai_notes/test-suite-speedups-2026-12-22.md`):* the `Mie` ASan budget
  casualty below is FIXED — `Mie` under ASan now passes in **729 s**
  (6-frequency sweep) vs ~1850 s at 15 frequencies; `ScuffNEQImpedance`
  under ASan dropped from ~3029 s to **603 s**. Also note:
  `BEMComplexOmega` under ASan triggers the (pre-existing, by-design)
  global-MatProp/cmatheval exit leak recorded in
  `complex-omega-audit-2026-12-06.md` — run it with
  `ASAN_OPTIONS=detect_leaks=0`; its 11 CR checks then pass with
  residuals identical to the native run.
- *(Historical)* `Mie` under ASan needed **~1850 s** wall on this box
  (measured directly: `cd build-asan/tests/Mie &&
  CHECKSCUFFDATA=…/bin/CheckSCUFFData PATH=…/build-asan/bin:$PATH
  OMP_NUM_THREADS=2 bash tests/Mie/TestMie.sh`),
  i.e. ~50 s over its 1800 s ctest `TIMEOUT`, so the ASan full suite
  could not finish green here; the functional reference checks all
  passed and `ctest --timeout` cannot lift a per-test property, so for
  full-ASan verification either run TestMie.sh directly or accept
  `Mie` as the known budget casualty (it passed in `build/` in-budget).

- ASan suite runs must follow the split convention (see
  `ai_notes/build-and-repo-architecture-2026-12-02.md`): unit set with
  `ASAN_OPTIONS=detect_leaks=1:halt_on_error=1`, app tests with
  `detect_leaks=0` - the app geometries leak at exit by design, so a
  default (leak-checking on) full-suite run produces ~16 spurious
  failures on this box. Measured ASan wall times here (OMP=2):
  ScuffNEQDSI ~480 s standalone (its 900 s property is exceeded only
  under concurrent in-suite load), ScuffNEQImpedance ~3029 s standalone
  (ctest property raised to 4200 s accordingly), and the whole native
  24-test suite runs in ~12 min at -j 2.
- After editing `tests/CMakeLists.txt`, remember that each tree only
  registers new tests when its CMake configuration is re-run
  (`cmake --build <tree>` is enough) — otherwise a new test is silently
  absent from `ctest` in that tree.

## Standing build directories

`build/` (RelWithDebInfo, sanitizers OFF), `build-asan/`
(RelWithDebInfo + `SCUFF_ENABLE_SANITIZERS=ON`), `build-dev/`
(`SCUFF_BUILD_DEV_PROGRAMS=ON`). The three-tree `build-full` /
`build-min` / `build-clang-pthreads` setup documented for `brute` has
not (yet) been reproduced here; `build/` and `build-asan/` both link the
distro BLAS/LAPACK stack.
