# CI triage 2026-12-23: clang-tidy ratchet re-greening & ScuffNEQDSI reciprocity flake

Branch `oc`. GitHub Actions showed two *independent* red causes from run
#16/#17 (2026-12-03/04) through #27 (`e9e2ba15`, 2026-12-23), neither caused
by the batch-8 commits.  The `ScuffNEQDSI` test failure is what turns the
*run* red; the clang-tidy job has been red as a job badge only — it carries
`continue-on-error: true` (`.github/workflows/cmake.yml`), which is why run
#16 (clang-tidy the only failing job) still reported run conclusion
`success`.

## 1. clang-tidy job: what was failing and why

Two stacked components, visible in run #27's log
(`gh api repos/texnokrates/scuff-em/actions/runs/51239920288/logs`):

### 1a. `omp.h` `__malloc__` clang-diagnostic-error spam (noise, not gating)

- The runner image (ubuntu24-20261129.29, GCC 13.3) ships an `omp.h` that
  annotates `omp_alloc`/`omp_aligned_alloc`/`omp_calloc`/`omp_aligned_calloc`
  with the *argument-carrying* GNU form `__attribute__((__malloc__ (omp_free,
  1)))` (lines 341–360, cols 45/33).  Clang ≤ 19 hard-errors: `'__malloc__'
  attribute takes no arguments` — 5 lines per OpenMP-parsing TU (~50 lines in
  the CI run).
- Superseded claim: §"Local-repro caveat" of
  [`clang-tidy-ci-fix-2026-11-08.md`](clang-tidy-ci-fix-2026-11-08.md) said
  CI's gcc-13.3 omp.h "uses the single-argument form clang-18 accepts".  That
  was true of the 11-08 image; the current image's omp.h now carries the
  positional form and CI produces the same noise the note attributed to local
  gcc-14 only.  Local verification (plain `clang++ -fsyntax-only -fopenmp
  -isystem$(g++ -print-file-name=include)` against gcc-14.2's omp.h): clang-18
  → 5 errors, clang-19 → 5 errors, clang-22 → 0.  Debian/Ubuntu clang
  resource headers carry no `omp.h` (it lives in `libomp-*-dev`), so the
  workflow's `-isystem$GXX_INC` always wins the lookup.
- These are `error:`-class diagnostics; the gate greps `warning:` only, so
  they never gated — but they bury genuine parse failures in the log.

**Implemented suppression** (workflow change in this commit): a function-like
macro shim passed as an extra clang-tidy arg:

    EXTRA_ARGS=(-extra-arg="-isystem$GXX_INC"
                '-extra-arg=-D__malloc__(...)=__scuff_tidy_malloc_shim__')

The parenthesized uses expand to an unknown attribute identifier (whose
"ignored attribute" warning is suppressed because `omp.h` is a `-isystem`
header); the bare `__malloc__` keyword stays intact for clang's own support.
Verified with **both** clang-tidy 18 and 22 on the full changed-lines diff:
error spam → 0, warning set unchanged.

**Would a fresher toolchain help?**  Version boundary measured on one real
OpenMP TU with identical flags: clang-18 ✗ (5 errors), clang-19 ✗ (5 errors;
apt-downloaded rootless binary), clang-22 ✓ (0 errors).  So for the noise a
toolchain bump helps only at clang ≥ 20 (which Ubuntu 24.04's apt does not
carry), i.e. apt.llvm.org + a full re-baseline of the curated check set under
the new version (e.g. `bugprone-float-loop-counter` first appeared in
20/21 — a bump changes which checks *exist*, not just which headers parse).
Not worth it for noise the shim already kills; the union-18/22 standard
stays.  For the *gating* warnings, no toolchain version helps: they are
legitimate findings (see 1b).

### 1b. 11 changed-lines warnings (the actual gate failure)

Gate = any `warning:` in the diff-filtered clang-tidy output → `exit 1`
(non-blocking at run level via `continue-on-error`, but the job badge stays
red).  The ratchet had been 0/0 (18/22) since the 11-08 campaign; December
commits re-dirtied it.  Sites, origin, and fixes (all verified clean under
clang-tidy-18 *and* 22, whole diff vs `origin/mmn_master`, 112 DB files):

| Site | Introduced | Fix |
|---|---|---|
| `libs/libhmat/LBWrappers.cc` `zwork + 2*NR` | `df219591` (12-03) | `static_cast<ptrdiff_t>(2) * NR` (established pattern) |
| `libs/libscuff/DSIPFT.cc` `free(ByPanel)` (`double **`) | `c11a9b86` (11-09) | `reinterpret_cast<void *>` + NOLINT list kept |
| `libs/libscuff/PBCSetup.cc` `free(static_cast<void *>(NewEdges/NewPanels))` | `8c6b83a6` (12-03) | `reinterpret_cast<void *>` (clang-18 flags `bugprone-multi-level-implicit-pointer-conversion` **through** `static_cast<void *>` from `T**` — same quirk the 11-08 note documents for `main`'s argv) |
| `libs/libscuff/FIPPICache.cc` `free(QIFD)` | `fde1ecd0` (12-22) | extended existing NOLINT with `cppcoreguidelines-owning-memory` + rationale |
| `libs/libscuff/GBarAccelerator.cc` `int nRho;` | `234ace2c` (12-05) | `=0` (both branches assign before use) |
| `libs/libscuff/GetFields.cc` `DestroyGBarAccelerator(RegionGBAs[nr])` | `0ca4f0de` (12-05) | trailing `NOLINT(cppcoreguidelines-owning-memory)` — see quirk note below |
| `tests/unit/BEMComplexOmegaTest.cc` ×4 (`new`/`delete` on raw `RWGGeometry *`) | `37f00640` (12-06) | `gsl::owner<RWGGeometry *>` locals (AGENTS.md convention) |
| `tests/unit/BEMComplexOmegaTest.cc` float loop `Delta/=10` | `37f00640` (12-06), flagged only by 22 | integer exponent loop (`std::pow(10.0, exp)`) — `bugprone-float-loop-counter` does not exist in 18/19 (`--list-checks` verified), present in 22 → added in clang 20/21 |

GetFields quirk (new finding): **clang-22's `cppcoreguidelines-owning-memory`
cannot see owner sugar that passes through `std::vector`'s `value_type`.**
All of `static_cast<gsl::owner<T*>>` at the call, `std::vector<gsl::owner<T*>>`
storage, and an `owner`-typed local initialized from a subscript were tried;
clang-18 accepts the first two, clang-22 accepts none (it reports "expected
argument/initialization ... got 'value_type'").  Since `gsl::owner<T> = T` is
a pure alias, this is unfixable by expression form; NOLINT with rationale is
the established treatment (RWGSurface destructor blocks precedent).  Also
note: `NOLINTNEXTLINE` does *not* survive an intervening comment line — a
multi-line rationale between marker and statement silently misses the target.

## 2. ScuffNEQDSI `EMTPFT: reciprocity mismatch` — machine-dependent flake

Assertion ([tests/TestScuffNEQDSI.py] `EMTPFT` tol `1e-3` on the 12↔21
cross-absorption row): CI reports `12 (+1.022692e-12) vs 21 (+1.024626e-12)`
⇒ relgap 1.89e-3; **identical 7-digit values in every failing run #17–#27**
(the suite pins `OMP_NUM_THREADS=2` via `SCUFF_TEST_OMP_THREADS`), while run
#25 (same tree modulo `ai_notes/`) passed.  Physical content: none — Lorentz
reciprocity + Green-function symmetry make P12=P21 *exact* for this
isothermal reciprocal pair; the check tests discrete/solver reciprocity.

Local reproduction (two identical ε=2+20i icospheres, d=2.5, Ω=1, built
binary, full-precision rows; G1=80-panel baseline):

| variant | x12 | x21 | relgap | verdict @1e-3 |
|---|---|---|---|---|
| OMP=1 | 1.02271953e-12 | 1.02211667e-12 | 5.9e-4 | pass |
| OMP=2 (CI setting) | 1.02273955e-12 | 1.02317433e-12 | 4.3e-4 | pass |
| OMP=4 | 1.02271501e-12 | 1.02165820e-12 | 1.03e-3 | **fail** |
| OMP=8 | 1.02273033e-12 | 1.02211492e-12 | 6.0e-4 | pass |
| OpenBLAS NEHALEM kernel | 1.02277327e-12 | 1.02475829e-12 | 1.94e-3 | **fail** |
| OpenBLAS SANDYBRIDGE | 1.02272189e-12 | 1.02400079e-12 | 1.25e-3 | **fail** |
| OpenBLAS HASWELL/BROADWELL (=local auto) | = OMP=2 line | | 4.3e-4 | pass |
| 320-panel mesh | 8.30992e-14 | 8.46637e-14 | 1.88e-2 | (info) |
| 1280-panel mesh | 1.40454e-16 | 2.42521e-16 | 7.3e-1 | (info) |
| d=12 separation | 6.9365e-16 | 6.6168e-16 | 4.6e-2 | (info) |
| DSI302, d=2.5, any variant | 4.6192–4.6195e-11 | 4.6192–4.6195e-11 | ≤2e-6 | pass |

Readings:

1. The *absolute* asymmetry is a **roundoff floor** (≈1–2e-15 at the
   80-panel baseline), not a physics asymmetry: it stays ~1e-15 while the
   physical cross-flux moves 12× with the mesh (8.3e-14 vs 1.02e-12: the
   value itself is truncation-dominated at this 80-panel mesh — the test's
   own comment says the near-field cross-flux is cubature-starved).
   Refinement *worsens* the relative agreement monotonically
   (4e-4→1.9e-2→7.3e-1 at 80/320/1280 panels: the EMTPFT cross value
   collapses ×7300 toward ~1e-16 faster than its own cancellation residue
   does — the absolute gap shrinks to 1e-16 by then, confirming the floor
   tracks the per-panel integrand scale, not the net flux).  At d=12 the
   flux drops to ~7e-16 with gap ~3e-17 (relgap 4.6e-2).  Net: **no
   mesh/distance regime makes a tight relative EMTPFT reciprocity check
   meaningful on this geometry** — do not "fix" the flake by refining.
2. `x12` is stable to ~2e-17 across all variants; essentially the whole gap
   lives in `x21` — the two rows are distinct bilinear evaluations (source
   cycle per body, unit-amplitude source normalization ⇒ O(1)-scale
   intermediates), so their reduction roundoff patterns are independent.
3. What decides pass/fail is (a) the OpenMP reduction split
   (`OMP_NUM_THREADS`: 4.3e-4→1.03e-3 on the *same* machine) and (b) the
   OpenBLAS kernel chosen from CPUID at runtime (4.3e-4→1.9e-3, reproduced
   here via `OPENBLAS_CORETYPE` without changing hardware; forcing an
   AVX-512 kernel on the AVX2-only i7-8750H SIGILLs, confirming OpenBLAS
   runtime dispatch is what CI's CPU family silently selects).  CI's pinned
   thread count + a dominant runner CPU family ⇒ bit-identical failures
   across weeks; #25 landed on another family and passed.
4. The tolerance `1e-3·|x12| ≈ 1e-15` is of the same order as one quantum of
   the floor ⇒ the check is a coin flip per host.
5. **Contrast DSI302 (the well-converged path):** its 12/21 values are
   4.6192–4.6195e-11 across *all* thread counts and kernels — the same
   ~1e-15 absolute drift, but the DSI off-diagonal quantity is ~45× larger
   (spectral cubature sums of a smooth density vs EMTPFT's signed
   stress-integrand cancellation) so its relative gap stays ≤2e-6, i.e.
   50× inside its own 1e-4 tol under every variant.  This isolates the
   flake to EMTPFT's cancellation structure, not to the geometry, mesh, or
   solver.  (Bonus observation, unrelated to the flake but recorded: EMTPFT
   and DSIPFT off-diagonal column-0 values differ ~45× at this ω/mesh
   while their self-column values agree to 0.4 % — the two methods'
   off-diagonal PAbs columns evidently are not the same quantity at these
   spacings; consistent with the test *not* cross-checking off-diagonals
   between methods.)

Recommendation (NOT implemented, maintainer call): raise the `EMTPFT` tol to
`3e-3` with a comment recording the host-sensitivity measurements, and/or
gate the check on the *self-flux* scale instead of `|x12|` (e.g.
`max(1e-3·|x12|, 1e-14·|Prad11|)`-style floor) so it degrades gracefully
when the cross-flux approaches the floor (fine meshes, large separations).

## 3. Verification & tooling recipes (reused/extended here)

- Rootless clang-tidy-18 alongside the system 22 (from the 11-08 note,
  worked unchanged on trixie, clang-tidy-18 1:18.1.8):
  `apt-get download clang-tidy-18 && dpkg -x ... /tmp/c18root &&
  LD_LIBRARY_PATH=/tmp/c18root/usr/lib/x86_64-linux-gnu
  /tmp/c18root/usr/bin/clang-tidy-18` (+ its
  `/usr/lib/llvm-18/share/clang/clang-tidy-diff.py`).
- Full changed-lines ratchet against the *working tree* (CI uses committed
  HEAD): replace `git diff -U0 $BASE...HEAD` with `git diff -U0 $BASE`.
  Expect ~113 "warnings generated" blocks on the current 112-file diff.
- CI-parity status after this change: 0 warnings / 0 noise under 18 and 22;
  `scuff_core` and `scuff-bem-complex-omega-tests` rebuild clean.
- ScuffNEQDSI numbers reproducible with the scratch driver pattern:
  generate `Ico1.msh`/`G1.scuffgeo` via `tests/TestScuffNEQDSI.py`'s own
  writers, run `build/bin/scuff-neq --EMTPFT --DSIMesh ... --DSIPoints 50
  --DSIPoints2 302`, parse `.SIFlux.EMTPFT` rows 12/21 at `%.16e`.  Do *not*
  force `OPENBLAS_CORETYPE=SKYLAKEX` on AVX-512-less hosts (SIGILL).

## 4. Status / remaining work

- [x] Workflow shim; sources fixed (7 files, 11 sites + 1 clang-22-only
      loop-counter).  Uncommitted at time of writing — the fixes sit in the
      working tree alongside the in-flight test-sampling edits.
- [ ] Commit + push, confirm run #28: `clang-tidy` job green (first time
      since #15), `shared`/`static` still red until the DSI tolerance is
      decided (item in §2 remains open).
- [ ] Consider flipping the clang-tidy job to blocking (drop
      `continue-on-error`) now that both-version cleanliness is demonstrated
      again — maintainer decision (unchanged from 11-08 note).
