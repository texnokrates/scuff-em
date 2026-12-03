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

## Related Defects Uncovered During the Audit

1. **Unspecified `zgeev_` eigenvalue ordering in `BeynSolve()` error estimation (`applications/scuff-spectrum/libBeyn.cc:275-283`)**
   - `BeynSolve()` invokes `ProcessAMatrices()` independently on fine `(A0, A1)` and coarse `(A0Coarse, A1Coarse)` quadrature matrices and computes `EVErrors` by index-wise subtraction `EVErrors->ZV[k] -= Eigenvalues->ZV[k]`.
   - Because `zgeev_` returns eigenvalues in arbitrary, BLAS/LAPACK/thread-dependent order (and `KCoarse` need not equal `K`), `EVErrors` can pair unrelated eigenvalues whenever $K \ge 2$ (the same `zgeev` ordering non-determinism noted in QPMS Issue 029), and the reported mode ordering itself is non-deterministic across backends.
   - **Status:** Planned fix (deterministic eigenpair ordering in `ProcessAMatrices()` + 1-to-1 nearest-neighbor matching between fine and coarse eigenvalues in `BeynSolve()`).

2. **`BeynSolver` `mallocEC`/`delete` mismatch and unconstructed `std::unique_ptr` members (`applications/scuff-spectrum/libBeyn.cc:45,92`)**
   - Commit `76c4a439` converted `BeynSolver`'s 11 owning members to `std::unique_ptr`, but `CreateBeynSolver()` still allocated `BeynSolver` with `mallocEC(sizeof(*Solver))` while `DestroyBeynSolver()` freed it with `delete Solver;` (UB on unconstructed `std::unique_ptr` objects and `alloc-dealloc-mismatch` under ASan).
   - **Status:** Planned fix (`new BeynSolver()` with NSDMIs on `BeynSolver`).

3. **`HMatrix::SVDCore()` complex `LWORK` unit mismatch, `LDU`/`LDVT` = 0 quirk, and shared `work`/`lwork` unit hazard (`libs/libhmat/LBWrappers.cc`)**
   - In `HMatrix::SVDCore()` (`LHM_COMPLEX`, lines 852–863), `lworkOptimal = 2*(int)(real(zlworkOptimal))` resizes `work` to `real(zlworkOptimal)` complex doubles, then passes `lwork = 2*real(zlworkOptimal)` as `LWORK` to `zgesvd_`, which interprets `LWORK` in `COMPLEX*16` elements (2× the allocated buffer size — heap buffer overflow risk).
   - Across `LBWrappers.cc`, the shared `HMatrix::work` byte buffer and `HMatrix::lwork` count track `double`s in some methods (`GetNorm`, `GetRCond`, `EigCore`, `SVDCore`) and `cdouble`s in others (`LUInvert`, `QR`), risking an undersized workspace whenever a complex `HMatrix` mixes those calls.
   - In `HMatrix::SVDCore()` (lines 799, 810), `LDU = U ? U->NR : 0` and `LDVT = VT ? VT->NR : 0` violate LAPACK's `LDU >= 1` / `LDVT >= 1` requirement when `U` or `VT` is null, breaking singular-values-only `HMatrix::SVD()` (`INFO = -9`/`-11`; previously noted as a known quirk in `c++23-status-2026-10-27.md`).
   - **Status:** Planned fix (byte-accurate workspace sizing helper in `LBWrappers.cc`, correct complex `LWORK` passed to `zgesvd_`, and `LDU`/`LDVT` floored at `1`).
