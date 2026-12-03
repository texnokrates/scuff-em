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
 * Regression tests for applications/scuff-spectrum/libBeyn.cc:
 *   - BeynSolver lifecycle under ASan/UBSan (proper new/delete construction
 *     of std::unique_ptr members and std::vector workspace);
 *   - deterministic (Re(z), Im(z)) eigenvalue ordering independent of
 *     zgeev_'s unspecified return order;
 *   - order-independent 1-to-1 fine/coarse eigenvalue matching for EVErrors
 *     on multi-mode and degenerate problems;
 *   - empty contour handling.
 */

#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

#include "libhrutil.h"
#include "libhmat.h"
#include "libBeyn.h"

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

/* Build a non-Hermitian matrix A = S * diag(Lambda) * S^{-1} with a
   well-conditioned complex similarity transform S, and evaluate
   M(z) = (z * I - A) * (1 + 0.1 * sin(z)) so M(z) is nonlinear in z
   while having exact known eigenvalues Lambda. */
struct PencilData
{
  std::unique_ptr<HMatrix> A;
  std::unique_ptr<HMatrix> M;
};

std::unique_ptr<HMatrix> BuildSimilarMatrix(const std::vector<cdouble> &Eigs)
{
  const int N = static_cast<int>(Eigs.size());
  HMatrix S(N, N, LHM_COMPLEX);
  for (int r = 0; r < N; r++)
   for (int c = 0; c < N; c++)
    { const double Phase = 0.37 * (r + 1) * (c + 1);
      const cdouble Off = 0.08 * cdouble(std::cos(Phase), std::sin(Phase));
      S.SetEntry(r, c, (r == c) ? cdouble(2.0 + 0.1 * r, 0.05 * r) : Off);
    }

  HMatrix SInv(N, N, LHM_COMPLEX);
  SInv.Copy(&S);
  CHECK(SInv.LUFactorize() == 0);
  CHECK(SInv.LUInvert() == 0);

  HMatrix SDiag(N, N, LHM_COMPLEX);
  for (int r = 0; r < N; r++)
   for (int c = 0; c < N; c++)
    SDiag.SetEntry(r, c, S.GetEntry(r, c) * Eigs[static_cast<size_t>(c)]);

  auto A = std::make_unique<HMatrix>(N, N, LHM_COMPLEX);
  SDiag.Multiply(&SInv, A.get());
  return A;
}

void PencilFunc(cdouble z, void *UserData, HMatrix *VHat, HMatrix *MVHat)
{
  auto *Data = static_cast<PencilData *>(UserData);
  HMatrix *M = Data->M.get();
  const HMatrix *A = Data->A.get();
  const int N = A->NR;
  const cdouble Scale = 1.0 + 0.1 * std::sin(z);

  for (int r = 0; r < N; r++)
   for (int c = 0; c < N; c++)
    { cdouble Val = -A->GetEntry(r, c);
      if (r == c) Val += z;
      M->SetEntry(r, c, Scale * Val);
    }

  if (MVHat)
   M->Multiply(VHat, MVHat);
  else
   { CHECK(M->LUFactorize() == 0);
     CHECK(M->LUSolve(VHat) == 0);
   }
}

void TestMultiModeMatchingAndOrdering()
{
  /* 4 eigenvalues inside |z - (1.4 - 0.15i)| < 0.65, 6 outside. */
  const std::vector<cdouble> AllEigs = {
    cdouble(1.80, -0.20),
    cdouble(1.00, -0.10),
    cdouble(1.50, -0.05),
    cdouble(1.20, -0.30),
    cdouble(3.50, -0.40),
    cdouble(-1.20, 0.30),
    cdouble(4.00,  0.50),
    cdouble(0.10, -2.00),
    cdouble(2.90,  1.10),
    cdouble(-2.50, -0.80),
  };
  const std::vector<cdouble> ExpectedSorted = {
    cdouble(1.00, -0.10),
    cdouble(1.20, -0.30),
    cdouble(1.50, -0.05),
    cdouble(1.80, -0.20),
  };

  const int N = static_cast<int>(AllEigs.size());
  PencilData Data{BuildSimilarMatrix(AllEigs),
                  std::make_unique<HMatrix>(N, N, LHM_COMPLEX)};

  std::unique_ptr<BeynSolver, void (*)(gsl::owner<BeynSolver *>)> Solver(
      CreateBeynSolver(N, 7), DestroyBeynSolver);
  ReRandomize(Solver.get(), 12345);

  const int K = BeynSolve(Solver.get(), PencilFunc, &Data,
                          cdouble(1.4, -0.15), 0.65, 0.65, 48);
  CHECK(K == 4);

  for (int k = 0; k < K; k++)
   { const cdouble z = Solver->Eigenvalues->GetEntry(k);
     const cdouble Err = Solver->EVErrors->GetEntry(k);
     CHECK(std::abs(z - ExpectedSorted[static_cast<size_t>(k)]) < 1.0e-9);
     /* Coarse/fine matching must pair each eigenvalue with its own coarse
        counterpart, not a different mode from zgeev_'s return order. */
     CHECK(real(Err) < 1.0e-5 && imag(Err) < 1.0e-5);

     /* Check full-space eigenvector residual ||M(z) v|| / ||v||. */
     HMatrix Vk(N, 1, LHM_COMPLEX);
     HMatrix MVk(N, 1, LHM_COMPLEX);
     double VNormSq = 0.0;
     for (int r = 0; r < N; r++)
      { const cdouble vr = Solver->Eigenvectors->GetEntry(r, k);
        Vk.SetEntry(r, 0, vr);
        VNormSq += std::norm(vr);
      }
     PencilFunc(z, &Data, &Vk, &MVk);
     double RNormSq = 0.0;
     for (int r = 0; r < N; r++)
      RNormSq += std::norm(MVk.GetEntry(r, 0));
     CHECK(VNormSq > 0.0);
     CHECK(std::sqrt(RNormSq / VNormSq) < 1.0e-9);
   }
}

void TestDegenerateEigenvalues()
{
  /* Multiplicity-2 eigenvalue at 1.3 - 0.15i plus a simple mode at 1.7 - 0.1i. */
  const std::vector<cdouble> AllEigs = {
    cdouble(1.30, -0.15),
    cdouble(1.70, -0.10),
    cdouble(1.30, -0.15),
    cdouble(3.20,  0.40),
    cdouble(-1.50, -0.50),
    cdouble(0.20,  2.20),
    cdouble(4.10, -0.90),
    cdouble(-2.00, 1.30),
  };

  const int N = static_cast<int>(AllEigs.size());
  PencilData Data{BuildSimilarMatrix(AllEigs),
                  std::make_unique<HMatrix>(N, N, LHM_COMPLEX)};

  std::unique_ptr<BeynSolver, void (*)(gsl::owner<BeynSolver *>)> Solver(
      CreateBeynSolver(N, 6), DestroyBeynSolver);
  ReRandomize(Solver.get(), 54321);

  const int K = BeynSolve(Solver.get(), PencilFunc, &Data,
                          cdouble(1.5, -0.12), 0.5, 0.5, 48);
  CHECK(K == 3);
  CHECK(std::abs(Solver->Eigenvalues->GetEntry(0) - cdouble(1.30, -0.15)) < 1.0e-9);
  CHECK(std::abs(Solver->Eigenvalues->GetEntry(1) - cdouble(1.30, -0.15)) < 1.0e-9);
  CHECK(std::abs(Solver->Eigenvalues->GetEntry(2) - cdouble(1.70, -0.10)) < 1.0e-9);

  for (int k = 0; k < K; k++)
   { const cdouble Err = Solver->EVErrors->GetEntry(k);
     CHECK(real(Err) < 1.0e-5 && imag(Err) < 1.0e-5);
   }
}

void TestEmptyContour()
{
  const std::vector<cdouble> AllEigs = {
    cdouble(3.0, 0.0),
    cdouble(-3.0, 0.0),
    cdouble(0.0, 3.0),
    cdouble(0.0, -3.0),
  };
  const int N = static_cast<int>(AllEigs.size());
  PencilData Data{BuildSimilarMatrix(AllEigs),
                  std::make_unique<HMatrix>(N, N, LHM_COMPLEX)};

  std::unique_ptr<BeynSolver, void (*)(gsl::owner<BeynSolver *>)> Solver(
      CreateBeynSolver(N, 3), DestroyBeynSolver);
  ReRandomize(Solver.get(), 777);

  const int K = BeynSolve(Solver.get(), PencilFunc, &Data,
                          cdouble(0.0, 0.0), 0.5, 0.5, 24);
  CHECK(K == 0);
}

struct TestCase
{
  const char *Name;
  void (*Function)();
};

} // namespace

int main()
{
  const TestCase Tests[] = {
    {"Beyn multi-mode ordering and error matching", TestMultiModeMatchingAndOrdering},
    {"Beyn degenerate eigenvalues", TestDegenerateEigenvalues},
    {"Beyn empty contour", TestEmptyContour},
  };

  for (const TestCase &Test : Tests)
   { std::printf("[ RUN      ] %s\n", Test.Name);
     Test.Function();
   }

  std::printf("%i checks, %i failures\n", NumChecks, NumFailures);
  return NumFailures == 0 ? 0 : 1;
}
