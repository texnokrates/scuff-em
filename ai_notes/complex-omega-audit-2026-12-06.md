# Complex-ω holomorphicity audit of the libscuff BEM matrix, 2026-12-06

Prompted by QPMS ticket 027 (hybrid T-matrix + BEM phase-0 audit; QPMS-side
summary in `qpms/ai_notes/23_libscuff_audit.md`). Question: is
`RWGGeometry::AssembleBEMMatrix(cdouble Omega, ...)` a holomorphic function
of `Omega`, as required by contour nonlinear-eigensolvers (libnles Beyn /
FEAST, scuff-spectrum libBeyn)?

## Answer

Yes — inside any region of the complex Omega plane where
`Im(Eps(Omega)*Mu(Omega))` keeps a constant sign — verified both by code
reading (all frequency entry points audited) and numerically by a new unit
test. One branch-convention finding (`csqrt2`) matters for host codes that
mix libscuff results with principal-sqrt quantities, and one latent disk-cache
bug was found (`SCUFF_TBLOCK_PATH`).

## Code findings

- **Holomorphic frequency entry points** (audited):
  - Taylor-Duffy kernels (`libs/libscuff/TaylorDuffy.cc` `GetScriptK`,
    `GetScriptJL`; `HighKTaylorDuffy.cc`): `exp(ikX) * ExpRel(-ikX, n) / (nX)`
    and integer-power monomials. `ExpRel` is an exp-series tail = entire.
    `real(KParam)` appears only in the frequency-independent static
    (`TD_RP`) branch.
  - Desingularised panel-pair integrand
    (`libs/libscuff/PanelPanelInteractions.cc:107-180`):
    `(f·f' + 4/(ik)^2) * ExpRel(ikr, 4) / (4*pi*r)` — pole cancels
    analytically at k=0; exactly holomorphic.
  - `FIPPICache`/`QDFIPPI` static-integral split
    (`PanelPanelInteractions.cc:534-560`): real geometry integrals combined
    as finite polynomials in `(ik)` — holomorphic; the k=0 fallback
    (`EdgeEdgeInteractions.cc:74`) is the consistent removable-limit branch.
  - `GBarAccelerator` interpolation (`libs/libscuff/GBarAccelerator.cc:58-99`):
    spatial weights are k-independent; tabulated values holomorphic in k.
    The `real()/imag()` calls there are just complex->interleaved-real
    storage layout.
  - `MatProp::GetEpsMu_Parsed` (`libs/libMatProp/UserDefinedMaterials.cc:369`):
    cmatheval expressions evaluate with complex arithmetic
    (`cevaluator_complex = std::complex<double>`); `w = Omega * FreqUnit`
    (= SI rad/s for the default um length unit).
- **`csqrt2()` branch flip** (`libs/libhrutil/libhrutil.cc:753`): region
  wavevectors are `k = csqrt2(Eps*Mu)*Omega` (`SurfaceSurfaceInteractions.cc:165`),
  where `csqrt2` flips the principal sqrt to keep `Im(k) >= 0`. Hence M(Omega)
  is holomorphic in any region where `Im(Eps*Mu)` keeps a constant sign, but
  jumps by `k -> -k` across curves where `Im(Eps*Mu)` changes sign (away from
  zeros). Passive lossless materials (real eps, mu) never flip short of the
  physical ENZ sqrt branch point; dispersive passive models in the lower
  half of the Omega plane live on the flipped sheet, whose real-axis boundary
  value differs from the on-axis evaluation by `k -> -k`. Host codes that
  mix libscuff matrix data with principal-sqrt wavevectors (QPMS uses plain
  `csqrt`) must align the branch; a switchable flip is the natural fix.
- **`MP_INTERP` tabulated materials are non-holomorphic by construction**
  (`libs/libMatProp/libMatProp.cc:563-591`): separate real-axis /
  imaginary-axis interpolators and `ErrExit` for off-axis Omega. Not usable
  with contour eigensolvers; use constants or cmatheval expressions.
- **Benign non-analytic-looking spots**: NaN guards that zero out
  non-finite values (`PanelPanelInteractions.cc:162`,
  `GBarVDEwald.cc:300-303`); algorithm-selection thresholds
  (`SWTHRESHOLD`/`VERYSWTHRESHOLD`/`DESINGULARIZATION_RADIUS`
  in `PanelPanelInteractions.cc:42-56`; adaptive HighKTaylorDuffy
  refinement; Ewald E-parameter from `Re(k*k)` in
  `GBarVDEwald.cc:213-241`) — different quadrature algorithms for the same
  analytic integrand; stencils straddling them see quadrature-level noise
  only.
- **Periodic (PBC) caveat** (`libs/libscuff/GBarVDEwald.cc`): reciprocal
  terms are per-term holomorphic in the open quadrant, but the real axis is
  special-cased (`GFullTwiddle1D` exactly-real `kt2 < 0` branch at
  `GBarVDEwald.cc:353-356`; `Singular` flag dropping `|Q| < 1e-4*|k|`
  terms at `GBarVDEwald.cc:326`), so the on-axis function differs from the
  lower-half-plane boundary value, and Rayleigh anomalies are genuine
  branch points. Do not use libscuff PBC machinery for complex-Omega work
  without further audit.

## Numerical verification

New unit test `tests/unit/BEMComplexOmegaTest.cc` (CTest `BEMComplexOmega`,
data files `CROctahedron.scuffgeo`, `CRDrudeSphere.scuffgeo`): Cauchy-Riemann
central differences at `Omega0 = (1.0, -0.2)` (fourth quadrant), deltas
1e-4/1e-5/1e-6, PMCHWT matrix, on

- an 8-panel octahedron with complex-constant material (all panel pairs
  singular -> heavy Taylor-Duffy usage), and
- a 327-panel unit sphere with a Drude `Eps(w)` expression
  (`Im(eps) < 0` at Omega0 -> flipped `csqrt2` sheet),

passing when `||Mx + i*My||_inf / ||Mx - i*My||_inf < 1e-4` (O(1) would
indicate a hidden `real()`/`conj()`/axis-table dispatch). Measured
relative CR violations (brute, GCC 13, sanitized RelWithDebInfo,
OMP_NUM_THREADS=8): octahedron 7.7e-9 / 8.0e-11 / 3.7e-10; Drude sphere
3.1e-8 / 2.2e-7 / 2.6e-8 for the three deltas — finite-difference and
quadrature noise, no systematic violation. The run also confirmed the
branch flip numerically: eps(Omega0) = -9.06255-3.81657i, csqrt2(eps) =
-0.620832+3.07376i = -(principal sqrt). The test also pins the `csqrt2`
branch convention with unit checks (`csqrt2(z) == -sqrt(z)` for
`Im(z) < 0`, `Im(csqrt2(z)) >= 0` always).

Runner caveat: on machines with `kernel.yama.ptrace_scope=2` (e.g.
brute), sanitizer-instrumented builds abort in LeakSanitizer at exit;
run with `ASAN_OPTIONS=detect_leaks=0` there.

## Latent bug found: T-block disk cache size computation

`libs/libscuff/AssembleBEMMatrix.cc:170` (`TBlockCacheOp`):

```c
off_t DataSize = NBF*NBF*(IsComplex ? sizeof(double) : sizeof(cdouble) );
```

The `?:` arms are swapped (complex entries need `sizeof(cdouble)`). The
read-side size check therefore rejects any externally written cache file,
but read+write are self-consistent at the wrong size for files the cache
wrote itself: a "complex" block read fills only the first `NBF*NBF/2`
entries of `ZM` with interleaved re/im garbage while reporting success.
Opt-in only (`SCUFF_TBLOCK_PATH` / `SCUFF_TBLOCK_READPATH`), so nothing in
the default paths is affected; fix the expression (and ideally key the
file name on full Omega precision — the `%.6e` `K4VStr` key truncates)
before ever using it.

Also noted while auditing (minor, embedding-relevant): the in-memory
`RWGSurface(dVec, iVec, ...)` constructor reports size errors through
`ErrExit` while every other constructor reports through the returned
`ErrMsg` string; normalize when adding the programmatic `RWGGeometry`
builder ctor (see `qpms-integration-assessment-2026-11-07.md`, route 2),
including hardening the `Mate[]` dedup, which compares `MeshFileName`
strings ("Manual_NV%zu_NP%zu" can collide for different meshes with equal
vertex/panel counts).
