# malakiitti: build/test environment notes (2026-12-23)

Machine-local notes for `malakiitti` (branch `oc-brute`), the machine used
for the eighth and ninth upstream-issue batches. Companion to the
machine-independent `ai_notes/build-and-repo-architecture-2026-12-02.md`.

## Toolchain

- System compiler used by all build trees: `/usr/bin/g++-13`
  (`CMAKE_CXX_COMPILER` pinned in each `CMakeCache.txt`).
- `~/.local/bin` precedes `/usr/bin` in `PATH` and contains a stale
  GCC 10.2.1 (`g++`, `gcc`) — never use the bare names for this repo;
  always `/usr/bin/g++-13` (or configure-time pins). Same trap as on
  `brute` (see `../brute/workstation-build-and-test-2026-12-03.md`):
  clang/clang-tidy invoked from this machine need
  `--gcc-install-dir=/usr/lib/gcc/x86_64-linux-gnu/13` (as its own
  `-extra-arg`) plus `-isystem$(g++-13 -print-file-name=include)` or
  they skew to the stale toolchain and emit bogus warnings
  (`'cerrno' file not found`, phantom `init-variables`).
- clang-tidy available: `/usr/bin/clang-tidy-18` (matches CI) and
  `~/.local/bin/clang-tidy` (LLVM 23 installed under `~/.local`).
- `gmsh` in `~/.local/bin` (supports `-format msh2` and v4 output).

## Build trees

| dir | config | purpose |
|---|---|---|
| `build/` | RelWithDebInfo, sanitizers OFF | fast iteration, full CTest |
| `build-full/` | ASan+UBSan, GSL+libGDSII ON | sanitizer suite (see LSan note below) |
| `build-min/` | ASan+UBSan, all optionals OFF | sanitizer portability |
| `build-clang-pthreads/` | clang + Pthreads backend | backend validation |

## OpenBLAS dev symlink vanished (2026-12-23, post-reboot)

`/usr/lib/x86_64-linux-gnu/libopenblas.so` (the *dev* symlink) no longer
exists on this machine after the 2026-12-23 reboot; only the runtime
`libopenblas.so.0` remains. `build-min` had cached the dev path, so its
relink failed with `No rule to make target libopenblas.so` while the old
library silently stayed in place (making a suite run report already-fixed
bugs). Remedy applied: rewrite `BLAS_openblas_LIBRARY`,
`LAPACK_openblas_LIBRARY`, and the two `FIND_PACKAGE_MESSAGE_DETAILS_*`
cache entries in `build-min/CMakeCache.txt` to the `.so.0` path and
rebuild. Watch for the same breakage in `build-full/` and `build/` if
they were configured against the dev symlink.

## Shared-machine load (observed 2026-12-24)

Co-user load averages of ~180 on this 10-core box are normal at night;
ASan suites then over-run even generous static ctest budgets
(`PeriodicNEQ` @900 s timed out both in-sweep and standalone at load
180, passing within budget at moderate load on the same binaries).
Convention: before attributing a timeout to code, rerun the test
standalone and compare against the previous same-tree green log;
budgets were raised accordingly (`PeriodicNEQ` -> 1800 s).

## LSan is currently disabled machine-wide (2026-12-23)

`/proc/sys/kernel/yama/ptrace_scope` reads `2` on this machine as of
2026-12-23 (it was permissive during the 2026-12-22 batch-8 ASan runs).
LeakSanitizer then aborts **every** ASan binary at exit with
`LeakSanitizer has encountered a fatal error ... does not work under
ptrace`, which made an unguarded full ASan CTest run report 30/30
"failures" that were purely environmental (all numerical checks inside
each test had already passed before the exit-time LSan abort).

Conventions while this holds:

- App-level ASan suites: run with
  `ASAN_OPTIONS=detect_leaks=0` (mirrors batch 8's app-set convention).
- Leak detection on this machine: not available without root
  (`sudo sysctl kernel.yama.ptrace_scope=1`) — rely on CI, or on
  `brute`/`belgrad` runs, for LSan gates.
- The known by-design global-cache leaks (FIPPICache table, port list)
  stay invisible with `detect_leaks=0`; that is acceptable locally.

## Repro scratch convention

Issue reproductions were kept outside the repo under
`/tmp/issue29/`, `/tmp/issue130/` (standalone binaries linked against
`build/libs/libscuff.so`; `-I libs -I libs/<each lib>` include set).
Vendored/curated results always land as CTests/unit tests, not in `/tmp`.
