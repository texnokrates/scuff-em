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
#include "GBarAccelerator.h"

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

int main()
{
  TestSingleSurfaceDestructor();
  TestMatedSurfacesDestructor();
  TestPeriodicNullKBlochGuards();
  TestBZIntegration();
  Test1DEwaldHighFreq();
  TestEMTPFTByEdge();

  std::printf("%s: %i checks, %i failures\n",
              NumFailures ? "FAILED" : "PASSED", NumChecks, NumFailures);
  return NumFailures ? 1 : 0;
}
