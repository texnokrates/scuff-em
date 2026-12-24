/*
 * GeometryTest.cc -- lifetime tests for libscuff geometry objects.
 *
 * The rest of the test suite solves problems with geometries that are
 * never deleted (they leak at process exit by design), so the
 * RWGGeometry / RWGSurface / FIBBICache destructor paths were previously
 * unexercised.  These tests construct geometries and delete them; run
 * under ASan they would catch use-after-free in ~RWGGeometry (the Mate
 * array used to be freed before it was read) and double frees of shared
 * caches.
 */

#include <cmath>
#include <cstdio>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

#include "BZIntegration.h"
#include "libscuff.h"
#include "libscuffInternals.h"
#include "PFTOptions.h"
#include "GBarAccelerator.h"
#include "TaylorDuffy.h"

using namespace scuff;

namespace scuff
{
/* internal free function (defined in EMTPFT.cc, not in a public header) */
HMatrix *GetEMTPFTMatrix(RWGGeometry *G, cdouble Omega, IncField *IF,
                         HVector *KNVector, HMatrix *DRMatrix,
                         HMatrix *PFTMatrix, bool Interior,
                         int EMTPFTIMethod, bool Itemize,
                         double *PFTByEdge);
}

namespace {

int NumChecks = 0;
int NumFailures = 0;

void Check(bool Condition, const char *Expression, const char *File, int Line)
{
  ++NumChecks;
  if (!Condition)
   { ++NumFailures;
     std::fprintf(stderr, "FAIL %s:%i: %s\n", File, Line, Expression);
   }
}

#define CHECK(Condition) Check((Condition), #Condition, __FILE__, __LINE__)

void TestSingleSurfaceDestructor()
{
  std::unique_ptr<RWGGeometry> G(new RWGGeometry("LossySphere_327.scuffgeo"));
  CHECK(G != nullptr);
  CHECK(G->NumSurfaces == 1);
  CHECK(G->Mate[0] == -1);
  CHECK(G->FIBBICaches[0] != nullptr);

  /* ~RWGGeometry must not read the Mate array after freeing it, and
     must destroy the single FIBBI cache exactly once. */
}

void TestMatedSurfacesDestructor()
{
  /* Two OBJECTs sharing one mesh file and one material name are
     recognized as mates: the second surface aliases the first one's
     FIBBI cache, and only the first cache may be destroyed. */
  std::unique_ptr<RWGGeometry> G(new RWGGeometry("TwoSpheres.scuffgeo"));
  CHECK(G->NumSurfaces == 2);
  CHECK(G->Mate[0] == -1);
  CHECK(G->Mate[1] == 0);
  CHECK(G->FIBBICaches[0] != nullptr);
  CHECK(G->FIBBICaches[1] == G->FIBBICaches[0]);
}

struct ErrExitCaught
{
  std::string Message;
};

void ThrowOnErrExit(const char *Message, void * /*UserData*/)
{
  throw ErrExitCaught{Message ? Message : ""};
}

template <typename Fn>
bool ExpectErrExit(Fn &&Func, const char *ExpectedSubstr)
{
  SetErrExitHandler(ThrowOnErrExit, nullptr);
  bool Caught = false;
  std::string Got;
  try
   { Func(); }
  catch (const ErrExitCaught &E)
   { Caught = true;
     Got = E.Message;
   }
  SetErrExitHandler(nullptr, nullptr);
  if (!Caught)
   return false;
  return Got.find(ExpectedSubstr) != std::string::npos;
}

void TestEmptyLatticeGeometry()
{
  /* Regression test for the scuff-ldos --HalfSpace BZ-route crash found
     while investigating upstream #57 (2026-12-23): a .scuffgeo defining
     only LATTICE/REGION (no OBJECTs) is legal input, but the RWGGeometry
     constructor unconditionally loaded Surfaces[0] and stamped the
     zero-size offset/Mate arrays -> SIGSEGV. Also pins that the public
     AveragePanelArea is a finite mean panel area (it used to be divided
     by the still-zero TotalPanels -> inf for every non-periodic
     geometry, since only InitPBCData set the totals before the division). */
  {
    std::FILE *f = std::fopen("EmptyLattice.scuffgeo", "w");
    CHECK(f != nullptr);
    std::fputs("LATTICE\n"
               "  VECTOR 20 0 0\n"
               "  VECTOR 0 20 0\n"
               "ENDLATTICE\n"
               "REGION Vacuum MATERIAL VACUUM\n", f);
    std::fclose(f);
    std::unique_ptr<RWGGeometry> G(new RWGGeometry("EmptyLattice.scuffgeo"));
    CHECK(G->NumSurfaces == 0);
    CHECK(G->LDim == 2);
    CHECK(G->TotalBFs == 0);
    CHECK(G->TotalPanels == 0);
    CHECK(std::isfinite(G->AveragePanelArea));
  }
  {
    std::unique_ptr<RWGGeometry> G(new RWGGeometry("TwoSpheres.scuffgeo"));
    CHECK(G->NumSurfaces == 2);
    CHECK(std::isfinite(G->AveragePanelArea));
    CHECK(G->AveragePanelArea > 0.0);
    double sum = 0.0;
    int np = 0;
    for (int ns = 0; ns < G->NumSurfaces; ns++)
     for (int npanel = 0; npanel < G->Surfaces[ns]->NumPanels; npanel++)
      { sum += G->Surfaces[ns]->Panels[npanel]->Area;
        np++; }
    CHECK(np == G->TotalPanels);
    CHECK(std::abs(G->AveragePanelArea - sum/np) <= 1e-10*(sum/np));
  }
}

void TestDegenerateMeshGuards()
{
  /* Upstream issue #139 robustness: zero-area panels and duplicated mesh
     elements must be diagnosed at mesh read, before the singular panel-pair
     kernels divide by zero (SIGFPE under SCUFF_ABORT_ON_FPE, NaN otherwise,
     on the reporter's pygmsh mesh). */
  const char *MSH_HEAD =
    "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n4\n"
    "1 0 0 0\n2 1 0 0\n3 2 0 0\n4 0 1 0\n$EndNodes\n$Elements\n";
  const char *MSH_TAIL = "$EndElements\n";

  auto write_geo = [](const char *mshname)
   { std::FILE *g = std::fopen("degchk.scuffgeo", "w");
     CHECK(g != nullptr);
     std::fprintf(g, "OBJECT O\n\tMESHFILE %s\n\tMATERIAL PEC\nENDOBJECT\n",
                  mshname);
     std::fclose(g); };

  // (1) exactly-zero-area panel (collinear distinct vertices)
  {
    std::FILE *m = std::fopen("deg_zero.msh", "w");
    std::fputs(MSH_HEAD, m);
    std::fputs("2\n1 2 2 1 1 1 2 3\n2 2 2 1 1 1 1 2 4\n", m);
    std::fputs(MSH_TAIL, m); std::fclose(m);
    write_geo("deg_zero.msh");
    // panel 1 is collinear (zero area); panel 2 is a valid triangle
    CHECK(ExpectErrExit([&]() { RWGGeometry G("degchk.scuffgeo"); },
                        "zero or nonfinite"));
  }
  // (2) duplicate (nonzero-area) elements, no zero-area panels
  {
    std::FILE *m = std::fopen("deg_dup.msh", "w");
    std::fputs("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n3\n"
               "1 0 0 0\n2 1 0 0\n3 0 1 0\n$EndNodes\n$Elements\n", m);
    std::fputs("2\n1 2 2 1 1 1 2 3\n2 2 2 1 1 1 2 3\n", m);
    std::fputs(MSH_TAIL, m); std::fclose(m);
    write_geo("deg_dup.msh");
    CHECK(ExpectErrExit([&]() { RWGGeometry G("degchk.scuffgeo"); },
                        "duplicated mesh elements"));
  }
}

void TestPeriodicNullKBlochGuards()
{
  /* Regression test for upstream #217: calling AssembleBEMMatrixBlock or
     GetRFMatrix on a periodic (LATTICE) geometry with kBloch==nullptr
     must invoke ErrExit cleanly rather than dereferencing nullptr, and
     EMTPFT must reject periodic geometries cleanly. */
  std::unique_ptr<RWGGeometry> G(new RWGGeometry("E10HalfSpace_40.scuffgeo"));
  CHECK(G->LBasis != nullptr);
  CHECK(G->LDim == 2);

  auto M = G->AllocateBEMMatrix();
  CHECK(ExpectErrExit(
      [&]() { G->AssembleBEMMatrixBlock(0, 0, cdouble(0.5, 0.0), nullptr, M.get()); },
      "Bloch wavevector"));

  HMatrix XMatrix(1, 3, LHM_REAL);
  XMatrix.SetEntry(0, 0, 0.0);
  XMatrix.SetEntry(0, 1, 0.0);
  XMatrix.SetEntry(0, 2, 0.25);
  HMatrix RFMatrix(G->TotalBFs, 6, LHM_COMPLEX);
  CHECK(ExpectErrExit(
      [&]() { G->GetRFMatrix(cdouble(0.5, 0.0), nullptr, &XMatrix, RFMatrix); },
      "Bloch wavevector"));

  PFTOptions Opts{};
  InitPFTOptions(&Opts);
  Opts.PFTMethod = SCUFF_PFT_EMT;
  double PFT[NUMPFT]{};
  CHECK(ExpectErrExit(
      [&]() { G->GetPFT(0, nullptr, cdouble(0.5, 0.0), PFT, &Opts); },
      "EMTPFT"));
}

void TestTaylorDuffyIssue29()
{
  /* Regression test for upstream #29 (Taylor-Duffy singular-integral NaNs).
   *
   * Geometry: the common-edge panel pair of D. Powell's issue gist
   * (unit-scale version), kernel TD_RP with exponents p=-1 (convergent)
   * and p=-3 (genuinely non-integrable for TD_NMULLERC: the w^0 term
   * reduces to int_0^1 w^{-1} dw).
   *
   * Guards:
   *  (a) scale invariance of the zero-filter: Upsilon coefficients are
   *      dimensionful products of panel edge vectors; the old fixed
   *      1e-8 absolute threshold silently returned 0 for sub-30nm
   *      panels, including the in-use PMCHWC p=-3 (FIBBI / force-by-box)
   *      combination -- results must now be identical for similar
   *      geometries at all scales.
   *  (b) the non-integrable combination must ErrExit with a diagnostic
   *      instead of silently returning NaN (issue's headline symptom).
   *  (c) TD_NMULLERC C[3] copy-paste fix: pinned reference value. */
  const double V1[3] = {-1.91342, 4.6194, 0.0};
  const double V2[3] = {0.0, 5.0, 0.0};
  const double V3[3] = {-1.1985, 4.66093, 1.35621};
  const double V3P[3] = {-1.3034, 4.68479, -1.16358};

  auto EvalTD = [&](double scale, int PIdx, cdouble KParam) -> cdouble
  {
    double v1[3], v2[3], v3[3], v3p[3], s1[3], s2[3], nrm[3];
    for (int i = 0; i < 3; i++)
     { v1[i] = scale*V1[i]; v2[i] = scale*V2[i];
       v3[i] = scale*V3[i]; v3p[i] = scale*V3P[i]; }
    VecSub(v2, v1, s1); VecSub(v3, v1, s2); VecCross(s1, s2, nrm);
    double nm = std::sqrt(VecDot(nrm, nrm));
    for (int i = 0; i < 3; i++) nrm[i] /= nm;

    int PIndex[1] = {PIdx}, KIndex[1] = {TD_RP};
    cdouble kp[1] = {KParam}, Result[1], Error[1];
    TaylorDuffyArgStruct A;
    TaylorDuffyArgStruct *TD = &A;
    InitTaylorDuffyArgs(TD);
    TD->WhichCase = TD_COMMONEDGE;
    TD->V1 = v1; TD->V2 = v2; TD->V3 = v3; TD->V2P = v2; TD->V3P = v3p;
    TD->NumPKs = 1; TD->PIndex = PIndex; TD->KIndex = KIndex; TD->KParam = kp;
    TD->Result = Result; TD->Error = Error;
    TD->Q = v3; TD->QP = v3p; TD->nHat = nrm;
    TD->AbsTol = 0.0; TD->RelTol = 1.0e-10; TD->MaxEval = 10000;
    TaylorDuffy(TD);
    return Result[0];
  };

  // (a) in-use FIBBI combination PMCHWC/p=-3: scale-invariant result
  // (coefficients ~L^3 cancel the kernel L^-3); the old absolute filter
  // returned 0 below |L| ~ 3e-2, silently corrupting force-by-box
  // contributions on nano-scale meshes.
  double wc1 = real(EvalTD(1.0, TD_PMCHWC, -3.0));
  CHECK(std::abs(wc1 + 1.989329501920e-04) <= 1e-9*std::abs(wc1));
  CHECK(std::abs(real(EvalTD(1.0e-2, TD_PMCHWC, -3.0)) - wc1) <= 1e-8*std::abs(wc1));
  CHECK(std::abs(real(EvalTD(1.0e-3, TD_PMCHWC, -3.0)) - wc1) <= 1e-8*std::abs(wc1));
  CHECK(std::abs(real(EvalTD(1.0e-4, TD_PMCHWC, -3.0)) - wc1) <= 1e-8*std::abs(wc1));
  // UNITY/p=-1 scales as L^-1, PMCHWG1/p=-1 as L^1
  double un1 = real(EvalTD(1.0, TD_UNITY, -1.0));
  CHECK(std::abs(un1) > 0.0);
  CHECK(std::abs(real(EvalTD(1.0e-3, TD_UNITY, -1.0)) - un1*1.0e+3)
        <= 1e-8*std::abs(un1)*1.0e+3);
  double g1 = real(EvalTD(1.0, TD_PMCHWG1, -1.0));
  CHECK(std::abs(real(EvalTD(1.0e-3, TD_PMCHWG1, -1.0)) - g1*1.0e-3)
        <= 1e-8*std::abs(g1)*1.0e-3);

  // (c) MFIE-type polynomial, convergent exponent: scale law L^2 and
  // pinned value at unit scale (post C[3]-typo-fix reference)
  double nm1 = real(EvalTD(1.0, TD_NMULLERC, -1.0));
  CHECK(std::abs(nm1 + 3.075356983e-03) <= 1e-9*std::abs(nm1));
  CHECK(std::abs(real(EvalTD(1.0e-3, TD_NMULLERC, -1.0)) - nm1*1.0e-6)
        <= 1e-8*std::abs(nm1)*1.0e-6);

  // (b) divergent exponent: clean ErrExit diagnostic at any scale
  CHECK(ExpectErrExit([&]() { EvalTD(1.0,   TD_NMULLERC, -3.0); }, "non-integrable"));
  CHECK(ExpectErrExit([&]() { EvalTD(1.0e-3, TD_NMULLERC, -3.0); }, "non-integrable"));
}

void TestBZIntegrandTrig(void *UserData, cdouble /*Omega*/, double *kBloch,
                         double *BZIntegrand)
{
  const double *L = static_cast<const double *>(UserData);
  // Over [-pi/L, pi/L], average of 1 + 0.5*cos(kx*Lx) + 0.25*cos(ky*Ly) is 1.0,
  // and average of cos^2(kx*Lx) is 0.5.
  BZIntegrand[0] = 1.0 + 0.5 * std::cos(kBloch[0] * L[0])
                       + 0.25 * std::cos(kBloch[1] * L[1]);
  BZIntegrand[1] = std::cos(kBloch[0] * L[0]) * std::cos(kBloch[0] * L[0]);
}

void TestBZIntegration()
{
  /* Regression test for BZIntegration.cc RLBasis pointer handling
     (CC 1D, CC 2D, and TC 2D square lattice). */
  double L[2] = {2.0, 2.0};

  // 1D lattice with CC cubature
  {
    HMatrix LBasis1D(3, 1, LHM_REAL);
    LBasis1D.Zero();
    LBasis1D.SetEntry(0, 0, L[0]);
    double LVol = 0.0, RLVol = 0.0;
    auto RLBasis = GetRLBasis(&LBasis1D, &LVol, &RLVol);

    GetBZIArgStruct *Args = InitBZIArgs();
    Args->BZIFunc        = TestBZIntegrandTrig;
    Args->UserData       = static_cast<void *>(L);
    Args->FDim           = 2;
    Args->BZIMethod      = BZI_CC;
    Args->Order          = 11;
    Args->SymmetryFactor = 2;
    UpdateBZIArgs(Args, RLBasis.get(), RLVol);

    double Result[2] = {0.0, 0.0};
    GetBZIntegral(Args, cdouble(0.5, 0.0), Result);
    // In 1D, kBloch[1]==0 so 1 + 0.5*cos(kx*L) + 0.25*1 averages to 1.25.
    CHECK(std::fabs(Result[0] - 1.25) < 1.0e-6);
    CHECK(std::fabs(Result[1] - 0.5)  < 1.0e-6);
    DestroyBZIArgs(Args);
  }

  // 2D square lattice with CC and TC cubature
  HMatrix LBasis2D(3, 2, LHM_REAL);
  LBasis2D.Zero();
  LBasis2D.SetEntry(0, 0, L[0]);
  LBasis2D.SetEntry(1, 1, L[1]);
  double LVol = 0.0, RLVol = 0.0;
  auto RLBasis = GetRLBasis(&LBasis2D, &LVol, &RLVol);

  for (int Method : {BZI_CC, BZI_TC})
   { GetBZIArgStruct *Args = InitBZIArgs();
     Args->BZIFunc        = TestBZIntegrandTrig;
     Args->UserData       = static_cast<void *>(L);
     Args->FDim           = 2;
     Args->BZIMethod      = Method;
     Args->Order          = (Method == BZI_CC) ? 11 : 13;
     Args->SymmetryFactor = 4;
     UpdateBZIArgs(Args, RLBasis.get(), RLVol);

     double Result[2] = {0.0, 0.0};
     GetBZIntegral(Args, cdouble(0.5, 0.0), Result);
     CHECK(std::fabs(Result[0] - 1.0) < 1.0e-5);
     CHECK(std::fabs(Result[1] - 0.5) < 1.0e-5);
     DestroyBZIArgs(Args);
   }
}

void Test1DEwaldHighFreq()
{
  /* Regression test for upstream issue #218 (1D periodic fiber at short
     wavelengths / fine period):
       1. GFullTwiddle1D previously overflowed cdouble K[2] with 3 AmosBessel
          orders whenever Rho*E > 4.5.
       2. CreateGBarAccelerator previously overflowed double RhoPoints[1000].
       3. GetRLBasis() previously let E2 = 1.2/Rho pull E below E1 and used
          H = 10 (exp(100)), overflowing exp(k^2/(4E^2)) to NaN/garbage at
          short wavelengths. */
  const double L = 0.25;
  double LBV[3][3] = {{L, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  double kBloch[2] = {0.0, 0.0};

  const cdouble Wavenumbers[] = {
    cdouble(M_PI, 0.0),
    cdouble(4.0 * M_PI, 0.0),
    cdouble(10.0 * M_PI, 0.0),
    cdouble(15.0 * M_PI, 0.0),
    cdouble(10.0 * M_PI, 2.0),
    cdouble(0.0, 10.0),
  };
  const double Rhos[] = {0.02, 0.15, 0.30, 0.55, 0.80, 1.50, 2.00};

  for (bool Excl : {false, true})
   for (cdouble k : Wavenumbers)
    for (double Rho : Rhos)
     { double R[3] = {0.05, Rho, 0.0};
       cdouble GAuto[8]{};
       GBarVDEwald(R, k, kBloch, LBV, 1, -1.0, Excl, GAuto);
       for (int i = 0; i < 8; i++)
        CHECK(std::isfinite(real(GAuto[i])) && std::isfinite(imag(GAuto[i])));

       /* Verify E-invariance against an independent high-E evaluation that
          exercises GFullTwiddle1D when Rho is large, and against a moderate-E
          evaluation when Rho is small. */
       const double ReK2 = std::fmax(0.0, real(k * k));
       double ERef = std::fmax(std::sqrt(M_PI) / L, std::sqrt(ReK2) / 6.0);
       if (Rho * ERef > 3.0)
        { const double c = 0.25 * ReK2;
          ERef = std::fmax(
              ERef * 1.25,
              std::sqrt((35.0 + std::sqrt(1225.0 + 4.0 * Rho * Rho * c))
                        / (2.0 * Rho * Rho)));
        }
       else
        ERef *= 1.15;
       cdouble GRef[8]{};
       GBarVDEwald(R, k, kBloch, LBV, 1, ERef, Excl, GRef);
       const double Denom = std::fmax(1.0e-12, std::abs(GRef[0]));
       CHECK(std::abs(GAuto[0] - GRef[0]) / Denom < 1.0e-4);
     }

  /* Verify CreateGBarAccelerator + GetGBar at the short-wavelength 1D cylinder
     regime (L=0.25, Rho in [0, 2], k=10*pi): must stay finite, accurate, and
     free of stack/heap overflows under ASan+UBSan. */
  HMatrix LBasis(3, 1, LHM_REAL);
  LBasis.Zero();
  LBasis.SetEntry(0, 0, L);
  std::unique_ptr<GBarAccelerator, void (*)(GBarAccelerator *)> GBA(
      CreateGBarAccelerator(&LBasis, 0.0, 2.0, cdouble(10.0 * M_PI, 0.0),
                            kBloch, 1.0e-3, true, LMDI_LOGLEVEL_NONE),
      DestroyGBarAccelerator);
  CHECK(GBA != nullptr);
  for (double Rho : {0.25, 0.9, 1.75})
   { double R[3] = {0.06, Rho, 0.0};
     cdouble dG[3]{};
     cdouble GInterp = GetGBar(R, GBA.get(), dG, nullptr, false);
     cdouble GDirect = GetGBar(R, GBA.get(), nullptr, nullptr, true);
     CHECK(std::isfinite(real(GInterp)) && std::isfinite(imag(GInterp)));
     CHECK(std::abs(GInterp - GDirect) / std::fmax(1.0e-12, std::abs(GDirect)) < 2.0e-2);
   }
}

} // namespace

/***************************************************************/
/* EMTPFT per-edge flux decomposition (upstream issue #115):   */
/* the per-edge contributions returned via GetEMTPFTMatrix's   */
/* PFTByEdge argument must sum to the surface-level PFT matrix.*/
/***************************************************************/
void TestEMTPFTByEdge()
{
  std::unique_ptr<RWGGeometry> G(new RWGGeometry("TwoOctahedra.scuffgeo"));
  CHECK(G->NumSurfaces == 2);
  CHECK(G->TotalEdges == 24);
  cdouble Omega = cdouble(0.5, 0.0);

  /* Arbitrary (nonphysical) surface currents: the decomposition is an
     algebraic identity and must hold for any KN vector. */
  auto KN = std::make_unique<HVector>(G->TotalBFs, LHM_COMPLEX);
  for (int n = 0; n < G->TotalBFs; n++)
    KN->SetEntry(n, cdouble(1.0 / (1 + n), 0.25 * (n % 5)));

  /* A plane-wave incident field exercises the extinction path. */
  PlaneWave PW;
  PW.SetFrequency(Omega);

  /* EHDERIVATIVES1 fills all integrand slots; the default
     EHDERIVATIVES2 leaves the torque-2 slots uninitialized
     (a documented pre-existing EMTPFT defect). */
  int Method = SCUFF_EMTPFTI_EHDERIVATIVES1;

  auto PFTMatrix = std::make_unique<HMatrix>(G->NumSurfaces, NUMPFT, LHM_COMPLEX);
  std::vector<double> EdgePFT(static_cast<size_t>(G->TotalEdges) * NUMPFT);
  GetEMTPFTMatrix(G.get(), Omega, &PW, KN.get(), nullptr, PFTMatrix.get(),
                  false, Method, false, EdgePFT.data());

  /* the per-edge contributions must sum to the totals */
  for (int ns = 0; ns < G->NumSurfaces; ns++)
    for (int nq = 0; nq < NUMPFT; nq++)
      {
        double Sum = 0.0;
        for (int neTot = 0; neTot < G->TotalEdges; neTot++)
          {
            int nsEdge = 0, ne = 0, KNIndex = 0;
            G->ResolveEdge(neTot, &nsEdge, &ne, &KNIndex);
            if (nsEdge == ns)
              Sum += EdgePFT[static_cast<size_t>(neTot) * NUMPFT + nq];
          }
        double Total = PFTMatrix->GetEntryD(ns, nq);
        if (!(std::fabs(Sum - Total)
              <= 1e-8 * (std::fabs(Sum) + std::fabs(Total)) + 1e-10))
         { NumChecks++; NumFailures++;
           std::fprintf(stderr,
                        "FAIL %s:%i: surface %i column %i: edge sum %.12e vs total %.12e\n",
                        __FILE__, __LINE__, ns, nq, Sum, Total);
         }
        else
         ++NumChecks;
      }

  /* calling without the per-edge argument must reproduce the same
     totals (identical addends up to OpenMP reduction order) */
  auto PFTMatrix2 = std::make_unique<HMatrix>(G->NumSurfaces, NUMPFT, LHM_COMPLEX);
  GetEMTPFTMatrix(G.get(), Omega, &PW, KN.get(), nullptr, PFTMatrix2.get(),
                  false, Method, false, nullptr);
  for (int ns = 0; ns < G->NumSurfaces; ns++)
    for (int nq = 0; nq < NUMPFT; nq++)
      {
        double V1 = PFTMatrix->GetEntryD(ns, nq);
        double V2 = PFTMatrix2->GetEntryD(ns, nq);
        CHECK(std::fabs(V1 - V2) <= 1e-6 * (std::fabs(V1) + std::fabs(V2)) + 1e-10);
      }
}

/* Unit test for the SURFACE_IMPEDANCE fluctuation machinery added for
 * upstream issue #117:
 *  - GetSurfaceZetaBEMBlock must reproduce the sheet's BEM diagonal
 *    contribution -Zeta*<b_a|b_b> exactly (symmetric, since Zeta is
 *    evaluated at the shared-panel centroid of each edge pair),
 *  - its Hermitian symmetrization must reduce to the dissipative
 *    -Re(Zeta)*O kernel (the fluctuation-dissipation theorem bare
 *    Rytov source for a sheet),
 *  - plain PEC surfaces contribute no sheet block,
 *  - GetKNBilinears in dressed-Rytov mode must not read the (nonexistent)
 *    magnetic-current slots of PEC-family surfaces.
 */
void TestImpedanceSheetRytov()
{
  std::unique_ptr<RWGGeometry> G(new RWGGeometry("ImpedanceSheets.scuffgeo"));
  CHECK(G->NumSurfaces == 2);
  RWGSurface *S0 = G->Surfaces[0];
  RWGSurface *S1 = G->Surfaces[1];
  CHECK(S0->IsPEC);
  CHECK(S0->SurfaceZeta != nullptr);
  CHECK(S1->SurfaceZeta == nullptr);

  const cdouble Omega(0.3, 0.0);
  const int NE = S0->NumEdges;

  // constant surface impedance expression: GetZeta must match at any point
  const double X[3] = { 0.125, 0.375, 0.0 };
  cdouble Zs = S0->GetZeta(Omega, X);
  CHECK(std::abs(Zs - cdouble(0.5, 0.1)) < 1e-13);
  // plain PEC surface: no impedance evaluator, GetZeta returns zero
  CHECK(S1->GetZeta(Omega, X) == 0.0);

  HMatrix B(NE, NE, LHM_COMPLEX);
  GetSurfaceZetaBEMBlock(S0, Omega, &B);
  bool block_ok = true, sym_ok = true, herm_ok = true;
  for (int a = 0; a < NE; a++)
    for (int b = 0; b < NE; b++)
      {
        cdouble Oa = S0->GetOverlap(a, b);
        cdouble want = -Zs * Oa;
        if (std::abs(B.GetEntry(a, b) - want) > 1e-12 * (1.0 + std::abs(want)))
         block_ok = false;
        if (B.GetEntry(a, b) != B.GetEntry(b, a))
         sym_ok = false;
        // Hermitian symmetrization (as stamped into the dressed Rytov
        // matrix) must pick out exactly -Re(Zeta) times the overlap matrix
        cdouble sym = 0.5 * (B.GetEntry(a, b) + conj(B.GetEntry(b, a)));
        if (std::abs(sym - (-0.5 * Oa)) > 1e-12 * (1.0 + std::abs(Oa)))
         herm_ok = false;
      }
  CHECK(block_ok);
  CHECK(sym_ok);
  CHECK(herm_ok);

  // plain PEC surfaces must yield an identically vanishing sheet block
  HMatrix Bz(S1->NumEdges, S1->NumEdges, LHM_COMPLEX);
  GetSurfaceZetaBEMBlock(S1, Omega, &Bz);
  bool zero_ok = true;
  for (int a = 0; a < S1->NumEdges; a++)
    for (int b = 0; b < S1->NumEdges; b++)
      if (Bz.GetEntry(a, b) != 0.0)
       zero_ok = false;
  CHECK(zero_ok);

  // dressed-Rytov bilinears: with IsPEC flags set, only the electric-slot
  // (KNIndex+0) correlation may be read; the +1 (magnetic) entries of a
  // single-slot (PEC-family) block must not appear in KK/KN/NK/NN
  const int NBF = G->TotalBFs;
  HMatrix DR(NBF, NBF, LHM_COMPLEX);
  for (int i = 0; i < NBF; i++)
    for (int j = 0; j < NBF; j++)
      DR.SetEntry(i, j, cdouble(1.0e4 * i + j, 0.0));
  int nsa = 0, nea = 0, KNIndexA = 0, nsb = 0, neb = 0, KNIndexB = 0;
  RWGSurface *SA = G->ResolveEdge(3, &nsa, &nea, &KNIndexA);
  RWGSurface *SB = G->ResolveEdge(7, &nsb, &neb, &KNIndexB);
  CHECK(SA->IsPEC && SB->IsPEC);
  cdouble Bilinears[4];
  GetKNBilinears(nullptr, &DR, SA->IsPEC, KNIndexA, SB->IsPEC, KNIndexB,
                 Bilinears);
  CHECK(Bilinears[0] == DR.GetEntry(KNIndexB, KNIndexA));
  CHECK(Bilinears[0] != DR.GetEntry(KNIndexB + 1, KNIndexA));
  CHECK(Bilinears[1] == 0.0 && Bilinears[2] == 0.0 && Bilinears[3] == 0.0);
}

void TestImpedanceSheetPeriodicBlock()
{
  /* Regression test for the periodic home-cell impedance stamp merged
     from the oc side of upstream #117: the SURFACE_IMPEDANCE (overlap)
     term is cell-local, so the 1D-periodic BEM assembly must include it
     exactly once in the unit-cell self-block - which reaches the stamp
     through the all-zero Displacement pointer of the innermost grid
     path - and must not leak it into displaced image pairs. The old
     code bailed out on the non-null pointer itself, silently degrading
     periodic sheets to plain PEC.

        Assemble the self-blocks of two identical periodic geometries
     differing only by the SURFACE_IMPEDANCE line: the difference must
     equal the exported sheet block builder GetSurfaceZetaBEMBlock
     entry-by-entry (one stamp of -Zeta*O, no doubles, no omissions). */
  std::unique_ptr<RWGGeometry> Gs(new RWGGeometry("ImpedanceSheetsPBC.scuffgeo"));
  std::unique_ptr<RWGGeometry> Gr(new RWGGeometry("ImpedanceSheetsPBCref.scuffgeo"));
  CHECK(Gs->LDim == 1 && Gr->LDim == 1);
  RWGSurface *S = Gs->Surfaces[0];
  CHECK(S->IsPEC && S->SurfaceZeta != nullptr);
  CHECK(S->NumEdges == Gr->Surfaces[0]->NumEdges);

  const cdouble Omega(0.3, 0.0);
  double kBloch[2] = { 0.0, 0.0 };

  auto Ms = Gs->AllocateBEMMatrix();
  auto Mr = Gr->AllocateBEMMatrix();
  Gs->AssembleBEMMatrixBlock(0, 0, Omega, kBloch, Ms.get());
  Gr->AssembleBEMMatrixBlock(0, 0, Omega, kBloch, Mr.get());

  const int NE = S->NumEdges;
  HMatrix B(NE, NE, LHM_COMPLEX);
  GetSurfaceZetaBEMBlock(S, Omega, &B);
  double scale = 0.0, resid = 0.0;
  for (int a = 0; a < NE; a++)
   for (int b = 0; b < NE; b++)
    {
      cdouble diff = Ms->GetEntry(a, b) - Mr->GetEntry(a, b);
      double adiff = std::abs(diff);
      double ares  = std::abs(diff - B.GetEntry(a, b));
      if (adiff > scale) scale = adiff;
      if (ares  > resid) resid  = ares;
    }
  // Single-threaded assembly reproduces the stamp to ~1e-16 relative;
  // the OpenMP assembly sums pair contributions in schedule-dependent
  // order, so the two runs' Green parts differ at ~1e-8. The tolerance
  // must sit above that noise but far below the structural signatures:
  // double-stamping (2*B) or GBA leakage inflate resid to O(|B|)~1e-2,
  // and the old silent-PEC behavior forces scale==0.
  CHECK(resid <= 1e-6 * (1.0 + scale));
  CHECK(scale > 0.0);
}

int main()
{
  TestSingleSurfaceDestructor();
  TestMatedSurfacesDestructor();
  TestEmptyLatticeGeometry();
  TestDegenerateMeshGuards();
  TestPeriodicNullKBlochGuards();
  TestTaylorDuffyIssue29();
  TestBZIntegration();
  Test1DEwaldHighFreq();
  TestEMTPFTByEdge();
  TestImpedanceSheetRytov();
  TestImpedanceSheetPeriodicBlock();

  std::printf("%s: %i checks, %i failures\n",
              NumFailures ? "FAILED" : "PASSED", NumChecks, NumFailures);
  return NumFailures ? 1 : 0;
}
