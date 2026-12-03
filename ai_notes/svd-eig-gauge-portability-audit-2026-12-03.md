# SVD / Eigensolver Basis-Gauge Portability Audit (2026-12-03)

Audit prompted by QPMS Issue 029 (`ai_notes/issues/029_affine_basis_gauge_portability.md` in `git@version.aalto.fi:qpms/qpms.git`, commit `246f7f2`), where independently reconstructing a non-unique eigensolver/SVD basis `U` across different BLAS/LAPACK backends or thread counts caused silent basis-gauge mismatches when unpacking stored reduced-coordinate eigenvectors.

## Verdict

**SCUFF-EM is not affected by the QPMS Issue 029 basis-gauge portability pattern.**

1. **No eigensolver-/SVD-derived symmetry basis or reduced-coordinate serialization.**
   Every solver, cache, and HDF5/text export in SCUFF-EM operates directly in a deterministic canonical basis:
   - **RWG surface basis:** edge indices are assigned by deterministic traversal over mesh panels and edges in file order (`libs/libscuff/InitEdgeList.cc:127-168`), with no hash-table iteration influencing basis order.
   - **VSWF T-matrix basis:** analytic `(L, M, P)` ordering (`applications/scuff-tmatrix/scuff-tmatrix.cc:218-256`).
   - **FIPPI/FIBBI caches:** keyed purely by panel/BF geometry (`libs/libscuff/FIPPICache.cc`, `libs/libscuff/FIBBICache.cc`), with no LAPACK decomposition involved.
   - **HDF5/text solution exports:** `scuff-scatter`, `scuff-static`, `scuff-tmatrix`, and `scuff-cas3D` export vectors/matrices directly in those canonical bases.

2. **Single non-test caller of SVD / eigensolvers (`libBeyn`).**
   - `libs/libhmat/LBWrappers.cc` wraps `dgeqrf_`/`zgeqrf_` (`QR`), `dsyevr_`/`zheevr_` (`Eig`), `dgeev_`/`zgeev_` (`NSEig`), and `dgesvd_`/`zgesvd_` (`SVD`).
   - Outside standalone `libhmat` dev programs (`tEig.cc`, `tQR.cc`), the sole caller of any of these routines is `applications/scuff-spectrum/libBeyn.cc`. All other LAPACK calls across `libs/` and `applications/` are LU/Cholesky factorizations/solves and `dlange_`/`dgecon_` norm/condition queries.
   - In `ProcessAMatrices()` (`applications/scuff-spectrum/libBeyn.cc:139-182`), `V0` and `W0T` come from a single `A0->SVD(*Sigma, V0Full, W0TFull)` call, $B = V_0^H A_1 W_0 \Sigma^{-1}$ is diagonalized via `B.NSEig(Lambda, S)`, and eigenvectors are lifted immediately to the full RWG basis via $V_0 S$ in the same process. Any unitary SVD gauge $V_0 \to V_0 Q$, $W_0 \to W_0 Q$ (commuting with $\Sigma$) gives $B \to Q^H B Q$ and $S \to Q^H S$, canceling $Q$ identically in $V_0 S$. Nothing in reduced $V_0$ coordinates is serialized or reconstructed independently.

## Relation to Recorded Upstream `HomerReid/scuff-em` Issues

Cross-checked against [`upstream-issues-triage-2026-12-03.md`](upstream-issues-triage-2026-12-03.md):

- **None** of the recorded open upstream issues are caused by SVD/eigensolver basis-gauge non-uniqueness, and no recorded open issue targets `scuff-spectrum`, `libBeyn`, or `HMatrix::SVD`.
- **#247** (*Inconsistent polarizability results on different machines using `scuff-static`*): ruled out as a basis-gauge issue — `applications/scuff-static/` and `libs/libStaticSolver/` never call `SVD`, `Eig`, `NSEig`, or `QR` (only LU solves in the deterministic panel/RWG basis).
- **#47** (*`HMatrix::LUSolve()` for an already-factorized `HMatrix` imported from HDF5*): conceptually adjacent as missing factorization metadata in HDF5 (`ipiv` is not persisted alongside an LU-factorized `HMatrix`), though it fails explicitly via `ErrExit` (`ipiv == nullptr`) rather than producing a silent basis mismatch.

## Related Defects Uncovered During the Audit (Fixed 2026-12-03)

1. **Unspecified `zgeev_` eigenvalue ordering in `BeynSolve()` error estimation (`applications/scuff-spectrum/libBeyn.cc`)**
   - `BeynSolve()` invoked `ProcessAMatrices()` independently on fine `(A0, A1)` and coarse `(A0Coarse, A1Coarse)` quadrature matrices and computed `EVErrors` by index-wise subtraction `EVErrors->ZV[k] -= Eigenvalues->ZV[k]`.
   - Because `zgeev_` returns eigenvalues in arbitrary, BLAS/LAPACK/thread-dependent order (and `KCoarse` need not equal `K`), `EVErrors` could pair unrelated eigenvalues whenever $K \ge 2$ (the same `zgeev` ordering non-determinism noted in QPMS Issue 029), and the reported mode ordering itself was non-deterministic across backends.
   - **Fix:** `ProcessAMatrices()` now sorts retained eigenpairs deterministically by `(Re(z), Im(z))` (and zeroes `Eigenvalues`/`Eigenvectors` when `K == 0`), and `BeynSolve()` matches fine and coarse eigenvalues 1-to-1 by nearest distance (falling back to 100% uncertainty for any unmatched fine mode when `KCoarse < K`).

2. **`BeynSolver` `mallocEC`/`delete` mismatch and unconstructed `std::unique_ptr` members (`applications/scuff-spectrum/libBeyn.{h,cc}`)**
   - Commit `76c4a439` converted `BeynSolver`'s 11 owning members to `std::unique_ptr`, but `CreateBeynSolver()` still allocated `BeynSolver` with `mallocEC(sizeof(*Solver))` while `DestroyBeynSolver()` freed it with `delete Solver;` (UB on unconstructed `std::unique_ptr` objects and `alloc-dealloc-mismatch` under ASan).
   - **Fix:** `BeynSolver` now has NSDMIs and `std::vector<cdouble> Workspace`, `CreateBeynSolver()` allocates with `new BeynSolver()`, and `CreateBeynSolver`/`DestroyBeynSolver` annotate ownership via `gsl::owner<BeynSolver *>`.

3. **`HMatrix::SVDCore()` complex `LWORK` unit mismatch, `LDU`/`LDVT` = 0 quirk, and shared `work`/`lwork` unit hazard (`libs/libhmat/LBWrappers.cc`, `libs/libhmat/libhmat.h`)**
   - In `HMatrix::SVDCore()` (`LHM_COMPLEX`), `lworkOptimal = 2*(int)(real(zlworkOptimal))` resized `work` to `real(zlworkOptimal)` complex doubles, then passed `lwork = 2*real(zlworkOptimal)` as `LWORK` to `zgesvd_`, which interprets `LWORK` in `COMPLEX*16` elements (2× the allocated buffer size — heap buffer overflow risk).
   - Across `LBWrappers.cc`, the shared `HMatrix::work` byte buffer and `HMatrix::lwork` count tracked `double`s in some methods (`GetNorm`, `GetRCond`, `EigCore`, `SVDCore`) and `cdouble`s in others (`LUInvert`, `QR`), risking an undersized workspace whenever a complex `HMatrix` mixed those calls.
   - In `HMatrix::SVDCore()`, `LDU = U ? U->NR : 0` and `LDVT = VT ? VT->NR : 0` violated LAPACK's `LDU >= 1` / `LDVT >= 1` requirement when `U` or `VT` was null, breaking singular-values-only `HMatrix::SVD()` (`INFO = -9`/`-11`; previously noted as a known quirk in `c++23-status-2026-10-27.md`).
   - In `HMatrix::QR()`, `dormqr_`/`zunmqr_` reused `dgeqrf_`/`zgeqrf_`'s `lworkOptimal` without querying its own minimum (`>= NR` when `NR > NC`).
   - **Fix:** Added byte-accurate `EnsureWorkBytes()` across all `LBWrappers.cc` LAPACK workspace users, passed the exact element-unit `LWORK` to every routine (fixing `zgesvd_`), floored `LDU`/`LDVT` at `1`, queried `dormqr_`/`zunmqr_` in `QR()`, and replaced `SVDCore`'s raw `new[]`/`delete[]` `rwork` with `std::vector<double>`.

## Verification (2026-12-03)

- Added `TestHMatrixSVDAndWorkspaces` to `tests/unit/TestMain.cc` (`UnitTests`: real & complex singular-values-only `SVD()`, complex reduced `SVD(U, VT)` reconstruction and unitarity, cross-method `GetNorm`/`GetRCond`/`LUInvert` workspace reuse, tall complex `QR()`).
- Added `tests/unit/BeynTest.cc` (CTest target `Beyn`: multi-mode nonlinear pencil ordering & 1-to-1 coarse-grid error matching, multiplicity-2 degenerate eigenvalues, empty contour, `BeynSolver` lifecycle under ASan/UBSan).
- Verified clean builds and tests across two distinct LAPACK backends (OpenBLAS 0.3.34 LAPACK + ASan/UBSan, and distro netlib reference LAPACK + ASan/UBSan), across `OPENBLAS_NUM_THREADS=1` and `40`, on an end-to-end `scuff-spectrum` dielectric-sphere smoke test, and on the full 14/14 CTest suite (including `Mie` and `Fresnel`).

