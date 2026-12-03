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

#include "BZIntegration.h"
#include "libscuff.h"

using namespace scuff;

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

} // namespace

int main()
{
  TestSingleSurfaceDestructor();
  TestMatedSurfacesDestructor();
  TestPeriodicNullKBlochGuards();
  TestBZIntegration();

  std::printf("%s: %i checks, %i failures\n",
              NumFailures ? "FAILED" : "PASSED", NumChecks, NumFailures);
  return NumFailures ? 1 : 0;
}
