/* Copyright (C) 2026 M. Nečada
 *
 * This file is part of SCUFF-EM.
 *
 * SCUFF-EM is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * SCUFF-EM is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
 */

/*
 * BEMComplexOmegaTest.cc -- complex-frequency holomorphicity checks for
 * the libscuff BEM matrix.
 *
 * Contour-based nonlinear eigensolvers (libnles Beyn/FEAST, and the
 * scuff-spectrum Beyn solver) require the BEM matrix M(Omega) produced
 * by RWGGeometry::AssembleBEMMatrix() to be a holomorphic function of
 * Omega inside the integration contour.  The resonance contours used
 * by QPMS lie strictly inside the fourth quadrant of the complex omega
 * plane (Re Omega > 0, Im Omega < 0).
 *
 * This test verifies the Cauchy-Riemann identity
 *
 *    dM/dOmegaBar = (1/2) * ( dM/dReOmega + i * dM/dImOmega ) = 0
 *
 * numerically via central finite differences in the Re and Im
 * directions at Omega0 = (1.0, -0.2), i.e. it computes
 *
 *    Mx = (M(Omega0+d)  - M(Omega0-d)) /(2d)
 *    My = (M(Omega0+id) - M(Omega0-id))/(2d)
 *
 * and checks that the CR-violation residual ||Mx + i*My||_inf is small
 * relative to the derivative scale ||Mx - i*My||_inf.  A hidden
 * real()/conj() truncation or a tabulated-material axis branch would
 * produce an O(1) relative violation; quadrature noise from k-dependent
 * algorithm selection is far below the loose 1e-4 pass threshold.
 *
 * The test also pins the csqrt2() branch convention, which hosts
 * applications need to replicate (it differs from the C99 principal
 * csqrt in the lower half of its argument's complex plane):
 * Im(csqrt2(z)) >= 0 always, i.e. csqrt2(z) = -csqrt(z) for Im(z) < 0.
 *
 * Two geometries from the sibling .scuffgeo files are exercised:
 *   - CROctahedron.scuffgeo: 8-panel octahedron, complex-constant
 *     material; every panel pair shares a vertex or edge, so the
 *     assembly runs the Taylor-Duffy singular quadrature heavily.
 *   - CRDrudeSphere.scuffgeo: unit-radius Sphere_138 (92 panels) with
 *     a Drude material evaluated through the complex cmatheval path;
 *     at the test frequency its Im(eps) < 0, so this geometry
 *     exercises the flipped csqrt2 branch (Im(k) >= 0).
 *
 * Runtime note: each sphere assembly dominates the test's cost, so the
 * Delta sweep (1e-4 .. 1e-6, which demonstrates that the CR residual
 * is a finite-difference artifact converging to zero) runs only on the
 * cheap octahedron; the sphere is checked at a single Delta, which
 * retains its branch-flip and dispersive-material coverage.
 *
 * Frequency-unit note: material expressions see w = Omega * c / LUnit
 * (SI rad/s for the default um length unit); the DRUDE_TEST parameters
 * (wp = 1e15 rad/s, gamma = 1e13 rad/s) sit at Omega ~ 3.3 scuff units,
 * comfortably away from both the Omega0 = (1.0, -0.2) evaluation point
 * and the material's ENZ point.
 */

#include <cmath>
#include <complex>
#include <cstdio>

#include "libhrutil.h"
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

/* infinity-norm of a complex matrix, entry-wise */
double MaxAbs(const HMatrix *M)
{
  double N2=0.0;
  for(int nr=0; nr<M->NR; nr++)
   for(int nc=0; nc<M->NC; nc++)
    N2 = std::max(N2, abs(M->GetEntry(nr, nc)));
  return N2;
}

/* Assemble M at Omega and return its infinity norm (diagnostics). */
double AssembleNorm(RWGGeometry *G, cdouble Omega)
{
  auto M=G->AllocateBEMMatrix();
  M->Zero();
  G->AssembleBEMMatrix(Omega, *M);
  return MaxAbs(M.get());
}

/* Central-difference Cauchy-Riemann check at Omega0 (which must lie
   strictly inside one open quadrant of the complex Omega plane, away
   from algorithm-switching thresholds and material ENZ points).
   Returns the relative CR violation ||Mx + i*My|| / ||Mx - i*My||. */
double CheckCR(RWGGeometry *G, cdouble Omega0, double Delta, const char *Tag)
{
  double Norms[4];
  cdouble Omegas[4] = { Omega0 + Delta,     Omega0 - Delta,
                        Omega0 + Delta*cdouble(0,1),
                        Omega0 - Delta*cdouble(0,1) };
  auto Mx=G->AllocateBEMMatrix();
  auto My=G->AllocateBEMMatrix();
  Mx->Zero();
  My->Zero();

  for(int nt=0; nt<4; nt++)
   {
     auto M=G->AllocateBEMMatrix();
     M->Zero();
     G->AssembleBEMMatrix(Omegas[nt], *M);
     Norms[nt]=MaxAbs(M.get());

     cdouble Sign = (nt%2==0) ? +1.0 : -1.0; // +M for the +d evaluations
     Sign /= 2.0*Delta;
     for(int nr=0; nr<M->NR; nr++)
      for(int nc=0; nc<M->NC; nc++)
       { cdouble Entry = Sign*M->GetEntry(nr,nc);
         if (nt<2) Mx->AddEntry(nr,nc,Entry);
         else      My->AddEntry(nr,nc,Entry);
       };
   };

  // CR violation: dM/dOmegaBar = (1/2)(Mx + i*My); accumulate max |.| entries
  double Viol=0.0, DerivScale=0.0;
  for(int nr=0; nr<Mx->NR; nr++)
   for(int nc=0; nc<Mx->NC; nc++)
    { cdouble CR = Mx->GetEntry(nr,nc) + cdouble(0,1)*My->GetEntry(nr,nc);
      cdouble DR = Mx->GetEntry(nr,nc) - cdouble(0,1)*My->GetEntry(nr,nc);
      Viol      = std::max(Viol, abs(CR));
      DerivScale= std::max(DerivScale, abs(DR));
    };
  double RelViol = (DerivScale==0.0) ? Viol : Viol/DerivScale;

  std::printf("%s: Delta=%g  M-norms %g %g %g %g\n", Tag, Delta,
              Norms[0],Norms[1],Norms[2],Norms[3]);
  std::printf("%s: |Mx+iMy|=%g  |Mx-iMy|=%g  relative CR violation %g\n",
              Tag, Viol, DerivScale, RelViol);
  return RelViol;
}

void csqrt2BranchChecks()
{
  // upper-half-plane argument: csqrt2 == principal sqrt
  cdouble ZUp(0.8, 0.1);
  cdouble SUp=csqrt2(ZUp), SUpRef=std::sqrt(ZUp);
  CHECK( abs(SUp - SUpRef) < 1.0e-14*abs(SUpRef) );
  CHECK( imag(SUp) >= 0.0 );

  // lower-half-plane argument: csqrt2 == -principal sqrt, Im >= 0
  cdouble ZDn(0.8, -0.1);
  cdouble SDn=csqrt2(ZDn), SDnRef=std::sqrt(ZDn);
  CHECK( abs(SDn + SDnRef) < 1.0e-14*abs(SDnRef) );
  CHECK( imag(SDn) >= 0.0 );

  // real positive argument: +sqrt, zero imaginary part
  cdouble SPos=csqrt2(cdouble(4.0, 0.0));
  CHECK( abs(SPos - 2.0) < 1.0e-14 );
  CHECK( imag(SPos)==0.0 );

  // real negative argument: +i*sqrt(|z|)
  cdouble SNeg=csqrt2(cdouble(-4.0, 0.0));
  CHECK( abs(SNeg - cdouble(0,2)) < 1.0e-14 );
}

} // namespace

int main(int argc, char *argv[])
{
  (void) argc;
  (void) argv;

  /* unbuffered diagnostics: each assembly takes minutes, and a killed
     or sanitizer-aborted run must still show how far it got */
  setvbuf(stdout, nullptr, _IONBF, 0);

  /* be reproducible: never consult on-disk caches */
  setenv("SCUFF_DISABLE_CACHE","1",1);
  RWGGeometry::DisableCache=true;

  csqrt2BranchChecks();

  const double PASS_THRESHOLD = 1.0e-4;

  /***************************************************************/
  /* octahedron: complex-constant material (no csqrt2 branch flip, */
  /* no material dispersion); all panel pairs singular            */
  /***************************************************************/
  setenv("SCUFF_LOGLEVEL", "NONE", 1); // keep the CR diagnostics readable
  std::printf("--- CROctahedron (CONST_EPS_4+1i), Omega0=(1.0,-0.2) ---\n");
  { gsl::owner<RWGGeometry *> G=new RWGGeometry("CROctahedron.scuffgeo");
    cdouble Omega0(1.0, -0.2);
    std::printf("matrix %ix%i, norm at Omega0: %g\n",
                G->TotalBFs, G->TotalBFs, AssembleNorm(G, Omega0));
    for(int DeltaExp=-4; DeltaExp>=-6; DeltaExp--) // int counter: clang-22 bugprone-float-loop-counter
     { double Delta=std::pow(10.0, DeltaExp);
       double RelViol=CheckCR(G, Omega0, Delta, "CROctahedron");
       CHECK( RelViol < PASS_THRESHOLD );
     };
    delete G;
  }

  /***************************************************************/
  /* Drude sphere: dispersive cmatheval material with Im(eps)<0 at */
  /* Omega0 -> exercises the flipped csqrt2 branch.  Sphere       */
  /* assemblies are the test's cost driver, so (unlike the        */
  /* octahedron above) only a single Delta is checked here; the   */
  /* Delta-convergence sweep is carried by the octahedron.        */
  /***************************************************************/
  std::printf("--- CRDrudeSphere (DRUDE_TEST), Omega0=(1.0,-0.2) ---\n");
  { gsl::owner<RWGGeometry *> G=new RWGGeometry("CRDrudeSphere.scuffgeo");
    cdouble Omega0(1.0, -0.2);
    cdouble Eps=G->RegionMPs[1]->GetEps(Omega0);
    std::printf("eps(Omega0) = %s; region k flip: csqrt2(eps)=%s vs principal=%s\n",
                z2s(Eps),
                z2s(csqrt2(Eps)), z2s(std::sqrt(Eps)));
    std::printf("matrix %ix%i, norm at Omega0: %g\n",
                G->TotalBFs, G->TotalBFs, AssembleNorm(G, Omega0));
    double RelViol=CheckCR(G, Omega0, 1.0e-4, "CRDrudeSphere");
    CHECK( RelViol < PASS_THRESHOLD );
    delete G;
  }

  std::printf("%i checks, %i failures\n", NumChecks, NumFailures);
  return NumFailures ? 1 : 0;
}
