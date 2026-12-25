/*
 * Unit tests for the maintainable C++ surface of SCUFF-EM.
 *
 * The harness is deliberately small and dependency-free.  Tests are added
 * here as the libhrutil parser and string helpers are modernized; numerical
 * regression coverage remains in tests/Mie and tests/Fresnel.
 */

#include <cerrno>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <unistd.h>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>

#include "libhrutil.h"
#include "libhmat.h"
#include "libscuff.h"

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif

namespace {

constexpr std::size_t MAXSTR_UNDER_TEST = 1000;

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

void CheckStringEqual(const char *Actual, const char *Expected,
                      const char *File, int Line)
{
  ++NumChecks;
  if (std::strcmp(Actual, Expected) != 0)
   { ++NumFailures;
     std::fprintf(stderr, "FAIL %s:%i: expected \"%s\", got \"%s\"\n",
                  File, Line, Expected, Actual);
   }
}

#define CHECK(Condition) Check((Condition), #Condition, __FILE__, __LINE__)
#define CHECK_STRING(Actual, Expected) \
  CheckStringEqual((Actual), (Expected), __FILE__, __LINE__)

void TestPathHelpers()
{
  CHECK_STRING(RemoveDirectories("/a/b/c.dat"), "c.dat");
  CHECK_STRING(RemoveDirectories("c.dat"), "c.dat");

  CHECK_STRING(RemoveExtension("/a/b/c.dat"), "/a/b/c");
  CHECK_STRING(RemoveExtension("/a.b/c"), "/a.b/c");
  CHECK_STRING(RemoveExtension("c"), "c");

  CHECK_STRING(GetFileExtension("/a/b/c.dat"), "dat");
  CHECK_STRING(GetFileExtension("/a.b/c"), "");
  CHECK_STRING(GetFileExtension("c"), "");

  CHECK_STRING(GetFileBase("/a/b/c.dat"), "c");
  CHECK_STRING(GetFileBase("c.dat"), "c");

  /* Boundary-length inputs must remain NUL-terminated rather than
     overrunning the fixed-size result buffers. */
  std::string LongName(2000, 'a');
  CHECK(std::strlen(RemoveDirectories(LongName.c_str())) == MAXSTR_UNDER_TEST - 1);
  CHECK(std::strlen(RemoveExtension((LongName + ".dat").c_str())) ==
        MAXSTR_UNDER_TEST - 1);
  CHECK_STRING(GetFileExtension((LongName + ".dat").c_str()), "dat");
}

void TestComplexParsing()
{
  cdouble z;

  CHECK(S2CD("3+4i", &z) == 0);
  CHECK(real(z) == 3.0);
  CHECK(imag(z) == 4.0);

  CHECK(S2CD("3+4j", &z) == 0);
  CHECK(real(z) == 3.0);
  CHECK(imag(z) == 4.0);

  CHECK(S2CD("3-4I", &z) == 0);
  CHECK(real(z) == 3.0);
  CHECK(imag(z) == -4.0);

  CHECK(S2CD("3-4J", &z) == 0);
  CHECK(real(z) == 3.0);
  CHECK(imag(z) == -4.0);

  CHECK(S2CD("3i", &z) == 0);
  CHECK(real(z) == 0.0);
  CHECK(imag(z) == 3.0);

  CHECK(S2CD("3j", &z) == 0);
  CHECK(real(z) == 0.0);
  CHECK(imag(z) == 3.0);

  CHECK(S2CD("3 + 4i", &z) == 0);
  CHECK(real(z) == 3.0);
  CHECK(imag(z) == 4.0);

  CHECK(S2CD("-2.5", &z) == 0);
  CHECK(real(z) == -2.5);
  CHECK(imag(z) == 0.0);

  CHECK(S2CD("1e3", &z) == 0);
  CHECK(real(z) == 1000.0);

  CHECK(S2CD("", &z) != 0);
  CHECK(S2CD("i", &z) != 0);
  CHECK(S2CD("1foo", &z) != 0);
  CHECK(S2CD("3+4x", &z) != 0);
  CHECK(S2CD("3+4i tail", &z) != 0);
  CHECK(S2CD("3i4", &z) != 0);
}

void TestComplexFormatting()
{
  const char *s = CD2S(cdouble(1.5, 0.0), "%g");
  CHECK_STRING(s, "1.5");

  s = CD2S(cdouble(1.0, -2.0), "%g%+gi");
  CHECK_STRING(s, "1-2i");

  /* A format without conversion specifiers is copied literally and must
     still be NUL-terminated. */
  s = CD2S(cdouble(1.0, 2.0),
           "012345678901234567890123456789012345678901234567890123456789");
  CHECK(std::strlen(s) == 49);
}

void TestTokenize()
{
  char Line[] = "alpha beta gamma";
  char *Tokens[4] = {nullptr, nullptr, nullptr, nullptr};
  int NumTokens = Tokenize(Line, Tokens, 4);

  CHECK(NumTokens == 3);
  CHECK_STRING(Tokens[0], "alpha");
  CHECK_STRING(Tokens[1], "beta");
  CHECK_STRING(Tokens[2], "gamma");
  CHECK(Tokens[3] == nullptr);

  char TruncatedLine[] = "one two three four";
  char *TruncatedTokens[2] = {nullptr, nullptr};
  bool Truncated = false;
  NumTokens = Tokenize(TruncatedLine, TruncatedTokens, 2, " \t\n", &Truncated);

  CHECK(NumTokens == 2);
  CHECK(Truncated);
  CHECK_STRING(TruncatedTokens[0], "one");
  CHECK_STRING(TruncatedTokens[1], "two");

  char EmptyLine[] = "";
  Truncated = true;
  NumTokens = Tokenize(EmptyLine, TruncatedTokens, 2, " \t\n", &Truncated);
  CHECK(NumTokens == 0);
  CHECK(!Truncated);

  /* Windows (CRLF) line endings: \r must be part of the default
     separator set so the final token on a line carries no \r
     (upstream issue #54). */
  char CRLFLine[] = "alpha beta gamma\r\n";
  char *CRLFTokens[4] = {nullptr, nullptr, nullptr, nullptr};
  NumTokens = Tokenize(CRLFLine, CRLFTokens, 4);
  CHECK(NumTokens == 3);
  CHECK_STRING(CRLFTokens[0], "alpha");
  CHECK_STRING(CRLFTokens[1], "beta");
  CHECK_STRING(CRLFTokens[2], "gamma");
  CHECK(CRLFTokens[3] == nullptr);

  /* CRLF text through the sVec overload as well. */
  char CRLOnlyLabel[] = "ENDEXCITATION\r\n";
  sVec CRLFVec = Tokenize(CRLOnlyLabel);
  CHECK(CRLFVec.size() == 1);
  CHECK_STRING(CRLFVec[0], "ENDEXCITATION");
}

void TestMutexLog()
{
  /* MutexLog expands its format+args into a buffer and must then write
     that buffer verbatim. Re-passing it through Log() (which does its
     own vararg expansion) would treat a literal '%' produced by the
     first expansion -- e.g. from a %% escape -- as a format specifier,
     which both corrupts the message and constitutes a format-string
     injection when the data carries '%'. Regression guard for the
     'unexpected format specifier' ASan warning seen in every app. */
  const std::filesystem::path LogDir =
      std::filesystem::temp_directory_path() / "scuff-mutex-log-test";
  std::error_code EC;
  std::filesystem::remove_all(LogDir, EC);
  std::filesystem::create_directories(LogDir, EC);
  CHECK(!EC);
  const std::filesystem::path LogPath = LogDir / "mlog.log";

  SetLogFileName("%s", LogPath.c_str());

  // "50 %% " expands to "50 % "; the second expansion in the old code
  // would try to interpret the trailing "% " as a conversion.
  MutexLog("ratio %i%% done", 50);

  std::ifstream In(LogPath);
  std::string Contents((std::istreambuf_iterator<char>(In)),
                       std::istreambuf_iterator<char>());
  CHECK(Contents.find("ratio 50% done") != std::string::npos);
  // A stray reinterpretation would have appended/inserted garbage or
  // dropped the percent; ensure the exact substring with no doubled %.
  CHECK(Contents.find("%%") == std::string::npos);

  std::filesystem::remove_all(LogDir, EC);
}

void TestHMatrixSort()
{
  /* Rows with identical sort keys (here: both columns equal) previously
     drove HMatrix::Sort into undefined behavior: the row comparator
     returned true for equivalent rows, violating std::sort's strict
     weak ordering, which made libstdc++'s unguarded insertion step run
     off the row-index array (caught by ASan as a heap-buffer-overflow)
     and scrambled row order for data files with duplicated
     (transform, SD index, frequency) rows. */
  HMatrix M(6, 2);
  const double Rows[6][2] = {
    {1.0, 20.0},
    {0.0, 11.0},
    {1.0, 20.0}, /* exact duplicate of row 0 */
    {0.0, 12.0},
    {1.0, 10.0},
    {0.0, 11.0}, /* duplicate keys of row 1 */
  };
  for (int nr = 0; nr < 6; nr++)
    for (int nc = 0; nc < 2; nc++)
      M.SetEntry(nr, nc, Rows[nr][nc]);

  ivec SortColumns;
  SortColumns.push_back(0);
  SortColumns.push_back(1);
  M.Sort(SortColumns);

  /* rows must be in nondecreasing lexicographic order */
  for (int nr = 1; nr < 6; nr++)
    CHECK(M.GetEntryD(nr - 1, 0) < M.GetEntryD(nr, 0) ||
          (M.GetEntryD(nr - 1, 0) == M.GetEntryD(nr, 0) &&
           M.GetEntryD(nr - 1, 1) <= M.GetEntryD(nr, 1)));

  /* sorting must permute, not lose or duplicate, rows */
  auto CountRows = [&M](double a, double b) {
    int Count = 0;
    for (int nr = 0; nr < M.NR; nr++)
      if (M.GetEntryD(nr, 0) == a && M.GetEntryD(nr, 1) == b)
        Count++;
    return Count;
  };
  CHECK(CountRows(1.0, 20.0) == 2);
  CHECK(CountRows(0.0, 11.0) == 2);
  CHECK(CountRows(0.0, 12.0) == 1);
  CHECK(CountRows(1.0, 10.0) == 1);
}

void TestHMatrixTextIO()
{
  /* scuff-neq .SIFlux data files begin each row with a non-numeric
     geometrical-transform tag.  The text importer counts such fields as
     columns ("allow strings, read as zeros"), and the reading pass must
     advance the column position for them too; previously non-numeric
     tokens were skipped entirely, shifting every subsequent field left
     by one column and corrupting downstream column-index-based
     processing (e.g. scuff-integrate's sort/group keys). */
  const char *TestFile = "scuff_unit_textio.dat";
  {
    std::ofstream f(TestFile);
    CHECK(f.is_open());
    if (!f.is_open())
      return;
    f << "# comment line\n";
    f << "DEFAULT 1.000000e+00 11 1.0 2.0\n";
    f << "DEFAULT 2.000000e+00 21 3.0 4.0\n";
  }

  HMatrix M(TestFile);
  CHECK(M.NR == 2);
  CHECK(M.NC == 5);
  CHECK(M.GetEntryD(0, 0) == 0.0);  /* tag field reads as zero ...   */
  CHECK(M.GetEntryD(1, 0) == 0.0);
  CHECK(M.GetEntryD(0, 1) == 1.0);  /* ... in its own column, so the  */
  CHECK(M.GetEntryD(1, 1) == 2.0);  /* numeric fields stay aligned    */
  CHECK(M.GetEntryD(0, 2) == 11.0);
  CHECK(M.GetEntryD(1, 2) == 21.0);
  CHECK(M.GetEntryD(0, 3) == 1.0);
  CHECK(M.GetEntryD(1, 3) == 3.0);
  CHECK(M.GetEntryD(0, 4) == 2.0);
  CHECK(M.GetEntryD(1, 4) == 4.0);

  /* purely numeric files are unaffected */
  {
    std::ofstream f(TestFile);
    CHECK(f.is_open());
    if (!f.is_open())
      return;
    f << "1 2\n3 4\n";
  }
  HMatrix N(TestFile);
  CHECK(N.NR == 2 && N.NC == 2);
  CHECK(N.GetEntryD(0, 0) == 1.0 && N.GetEntryD(1, 1) == 4.0);

  std::remove(TestFile);
}

void TestHMatrixSVDAndWorkspaces()
{
  /* 1. Singular-values-only SVD (U == nullptr, VT == nullptr): previously
     passed LDU = 0 / LDVT = 0 to LAPACK dgesvd_/zgesvd_, failing with
     INFO = -9/-11. */
  {
    HMatrix MR(4, 3, LHM_REAL);
    MR.Zero();
    MR.SetEntry(0, 0, 5.0);
    MR.SetEntry(1, 1, 3.0);
    MR.SetEntry(2, 2, 1.5);
    auto SigmaR = MR.SVD();
    CHECK(SigmaR->N == 3);
    CHECK(std::abs(SigmaR->GetEntryD(0) - 5.0) < 1.0e-12);
    CHECK(std::abs(SigmaR->GetEntryD(1) - 3.0) < 1.0e-12);
    CHECK(std::abs(SigmaR->GetEntryD(2) - 1.5) < 1.0e-12);

    HMatrix MC(3, 5, LHM_COMPLEX);
    MC.Zero();
    MC.SetEntry(0, 0, cdouble(3.0, 4.0));   /* |.| = 5.0 */
    MC.SetEntry(1, 1, cdouble(0.0, -2.5));  /* |.| = 2.5 */
    MC.SetEntry(2, 2, cdouble(-0.6, 0.8));  /* |.| = 1.0 */
    auto SigmaC = MC.SVD();
    CHECK(SigmaC->N == 3);
    CHECK(std::abs(SigmaC->GetEntryD(0) - 5.0) < 1.0e-12);
    CHECK(std::abs(SigmaC->GetEntryD(1) - 2.5) < 1.0e-12);
    CHECK(std::abs(SigmaC->GetEntryD(2) - 1.0) < 1.0e-12);
  }

  /* 2. Complex reduced SVD (U and VT): previously passed LWORK = 2 * zwork
     to zgesvd_ while allocating only zwork cdoubles.  Check reconstruction
     ||A - U * diag(Sigma) * VT|| and unitarity U^H U = I, VT VT^H = I. */
  {
    constexpr int NR = 8;
    constexpr int NC = 5;
    HMatrix AOrig(NR, NC, LHM_COMPLEX);
    for (int r = 0; r < NR; r++)
     for (int c = 0; c < NC; c++)
      AOrig.SetEntry(r, c, cdouble(0.3 * (r + 1) - 0.5 * (c + 1),
                                   0.2 * (r + 2) * (c + 1) - 1.1));

    HMatrix A(NR, NC, LHM_COMPLEX);
    A.Copy(&AOrig);
    HMatrix U(NR, NC, LHM_COMPLEX);
    HMatrix VT(NC, NC, LHM_COMPLEX);
    auto Sigma = A.SVD(U, VT);
    CHECK(Sigma->N == NC);

    double MaxRecErr = 0.0;
    for (int r = 0; r < NR; r++)
     for (int c = 0; c < NC; c++)
      { cdouble Val = 0.0;
        for (int k = 0; k < NC; k++)
         Val += U.GetEntry(r, k) * Sigma->GetEntryD(k) * VT.GetEntry(k, c);
        MaxRecErr = std::fmax(MaxRecErr, std::abs(Val - AOrig.GetEntry(r, c)));
      }
    CHECK(MaxRecErr < 1.0e-11);

    double MaxOrthoErr = 0.0;
    for (int i = 0; i < NC; i++)
     for (int j = 0; j < NC; j++)
      { cdouble UDot = 0.0;
        cdouble VDot = 0.0;
        for (int r = 0; r < NR; r++)
         UDot += std::conj(U.GetEntry(r, i)) * U.GetEntry(r, j);
        for (int c = 0; c < NC; c++)
         VDot += VT.GetEntry(i, c) * std::conj(VT.GetEntry(j, c));
        const double Target = (i == j) ? 1.0 : 0.0;
        MaxOrthoErr = std::fmax(MaxOrthoErr, std::abs(UDot - Target));
        MaxOrthoErr = std::fmax(MaxOrthoErr, std::abs(VDot - Target));
      }
    CHECK(MaxOrthoErr < 1.0e-11);
  }

  /* 3. Cross-method workspace reuse on a single complex HMatrix (double-unit
     GetNorm/GetRCond followed by cdouble-unit LUInvert and tall QR). */
  {
    constexpr int N = 6;
    HMatrix AOrig(N, N, LHM_COMPLEX);
    for (int r = 0; r < N; r++)
     for (int c = 0; c < N; c++)
      AOrig.SetEntry(r, c, cdouble((r == c ? 5.0 : 0.1 * (r - c)),
                                   0.05 * (r + c + 1)));

    HMatrix A(N, N, LHM_COMPLEX);
    A.Copy(&AOrig);
    const double Norm = A.GetNorm(true);
    CHECK(Norm > 0.0);
    CHECK(A.LUFactorize() == 0);
    const double RCond = A.GetRCond(Norm, true);
    CHECK(RCond > 0.0 && RCond <= 1.0);
    CHECK(A.LUInvert() == 0);

    HMatrix Prod(N, N, LHM_COMPLEX);
    AOrig.Multiply(&A, &Prod);
    double MaxInvErr = 0.0;
    for (int r = 0; r < N; r++)
     for (int c = 0; c < N; c++)
      MaxInvErr = std::fmax(MaxInvErr,
                            std::abs(Prod.GetEntry(r, c) - (r == c ? 1.0 : 0.0)));
    CHECK(MaxInvErr < 1.0e-12);

    /* Tall complex QR (NR > NC) exercising zunmqr_ workspace query. */
    HMatrix Tall(12, 2, LHM_COMPLEX);
    for (int r = 0; r < 12; r++)
     for (int c = 0; c < 2; c++)
      Tall.SetEntry(r, c, cdouble(r + 1.0, (c + 1.0) * 0.5 - r * 0.1));
    HMatrix Q(12, 12, LHM_COMPLEX);
    HMatrix R(12, 2, LHM_COMPLEX);
    CHECK(Tall.QR(Q, R) == 0);
    HMatrix QRProd(12, 2, LHM_COMPLEX);
    Q.Multiply(&R, &QRProd);
    double MaxQRErr = 0.0;
    for (int r = 0; r < 12; r++)
     for (int c = 0; c < 2; c++)
      MaxQRErr = std::fmax(MaxQRErr,
                           std::abs(QRProd.GetEntry(r, c) - Tall.GetEntry(r, c)));
    CHECK(MaxQRErr < 1.0e-11);
  }
}

struct TestCase
{
  const char *Name;
  void (*Function)();
};

#ifdef HAVE_HDF5
/* GeometryTest.cc-style ErrExit interception: the handler throws, letting
   the test verify that operations fail cleanly rather than aborting the
   test binary. */
struct ErrExitCaught
{
  std::string Message;
};

void ThrowOnErrExit(const char *Message, void * /*UserData*/)
{
  throw ErrExitCaught{Message ? Message : ""};
}

bool ExpectErrExit(const std::function<void()> &Func, const char *ExpectedSubstr)
{
  SetErrExitHandler(ThrowOnErrExit, nullptr);
  bool Caught = false;
  try
   { Func(); }
  catch (const ErrExitCaught &E)
   { Caught = true;
     if (std::strstr(E.Message.c_str(), ExpectedSubstr) == nullptr)
      std::fprintf(stderr, "FAIL: ErrExit message \"%s\" lacks \"%s\"\n",
                   E.Message.c_str(), ExpectedSubstr);
   }
  SetErrExitHandler(nullptr, nullptr);
  return Caught;
}

/* Round trip of LU-factorized HMatrices through HDF5 (upstream issue #47):
   ExportToHDF5 must persist the LU pivot array so that an imported matrix
   can be passed directly to LUSolve()/LUInvert() without a fresh
   LUFactorize(), for all storage types LUFactorize() supports. */
void TestHMatrixLUHDF5RoundTrip()
{
  constexpr int N = 7;
  constexpr int NRHS = 3;
  const char *TestFile = "scuff_unit_luhdf5.hdf5";

  void *HC = HMatrix::OpenHDF5Context("%s", TestFile);
  CHECK(HC != nullptr);

  /* factorize one matrix per storage type and export each; the exported
     entries are the LU factors themselves, so the pivots are what make
     the factorized state usable after import */
  HMatrix AReal(N, N, LHM_REAL);
  for (int r = 0; r < N; r++)
   for (int c = 0; c < N; c++)
    AReal.SetEntry(r, c, (r == c ? 6.0 : 0.25 * (r - 2.0 * c)));
  {
    HMatrix LU(N, N, LHM_REAL);
    LU.Copy(&AReal);
    CHECK(LU.LUFactorize() == 0);
    LU.ExportToHDF5(HC, "MReal");
  }

  HMatrix AComplex(N, N, LHM_COMPLEX);
  for (int r = 0; r < N; r++)
   for (int c = 0; c < N; c++)
    AComplex.SetEntry(r, c, cdouble(r == c ? 5.0 : 0.2 * (r - c),
                                    0.4 * r - 0.1 * c - (r == c ? 0.0 : 1.0)));
  {
    HMatrix LU(N, N, LHM_COMPLEX);
    LU.Copy(&AComplex);
    CHECK(LU.LUFactorize() == 0);
    LU.ExportToHDF5(HC, "MComplex");
  }

  HMatrix ASymReal(N, N, LHM_REAL, LHM_SYMMETRIC);
  for (int r = 0; r < N; r++)
   for (int c = 0; c < N; c++)
    ASymReal.SetEntry(r, c, (r == c ? 7.0 : 1.0 / (1.0 + std::abs(r - c))));
  {
    HMatrix LU(N, N, LHM_REAL, LHM_SYMMETRIC);
    LU.Copy(&ASymReal);
    CHECK(LU.LUFactorize() == 0);
    LU.ExportToHDF5(HC, "MSymReal");
  }

  HMatrix AHermComplex(N, N, LHM_COMPLEX, LHM_HERMITIAN);
  for (int r = 0; r < N; r++)
   for (int c = 0; c < N; c++)
    AHermComplex.SetEntry(r, c,
     (r == c ? cdouble(8.0 + 0.1 * r, 0.0)
             : cdouble(1.0 / (1.0 + std::abs(r - c)), (r < c ? 0.3 : -0.3))));
  {
    HMatrix LU(N, N, LHM_COMPLEX, LHM_HERMITIAN);
    LU.Copy(&AHermComplex);
    CHECK(LU.LUFactorize() == 0);
    LU.ExportToHDF5(HC, "MHermComplex");
  }

  /* a never-factorized matrix, for the negative check below */
  {
    HMatrix Plain(N, N, LHM_REAL);
    Plain.SetEntry(0, 0, 2.0);
    Plain.ExportToHDF5(HC, "MPlain");
  }

  HMatrix::CloseHDF5Context(HC);

  /* importing each factorized matrix must restore the pivots, so that
     LUSolve() on an arbitrary RHS reproduces A^{-1} * B without
     re-factorization */
  HMatrix *AMatrices[4] = {&AReal, &AComplex, &ASymReal, &AHermComplex};
  const char *Names[4] = {"MReal", "MComplex", "MSymReal", "MHermComplex"};
  for (int nm = 0; nm < 4; nm++)
   {
     HMatrix *A = AMatrices[nm];
     HMatrix M(TestFile, LHM_HDF5, Names[nm]);
     CHECK(M.ErrMsg == nullptr);
     CHECK(M.NR == N && M.NC == N);

     HMatrix B(N, NRHS, A->RealComplex);
     for (int r = 0; r < N; r++)
      for (int c = 0; c < NRHS; c++)
       B.SetEntry(r, c, cdouble(1.0 + 0.25 * r - 0.5 * c,
                                0.5 * r - 0.75 * c));
     HMatrix X(N, NRHS, A->RealComplex);
     X.Copy(&B);
     CHECK(M.LUSolve(&X) == 0);

     /* residual || A*X - B || must vanish; use GetEntry, which works for
        normal and packed storage alike */
     double MaxResidual = 0.0;
     for (int r = 0; r < N; r++)
      for (int c = 0; c < NRHS; c++)
       { cdouble Val = 0.0;
         for (int k = 0; k < N; k++)
          Val += A->GetEntry(r, k) * X.GetEntry(k, c);
         MaxResidual = std::fmax(MaxResidual,
                                 std::abs(Val - B.GetEntry(r, c)));
       }
     CHECK(MaxResidual < 1.0e-8);
   }

  /* the never-factorized matrix must still refuse LUSolve() after import */
  {
    HMatrix M(TestFile, LHM_HDF5, "MPlain");
    CHECK(M.ErrMsg == nullptr);
    HMatrix X(N, N, LHM_REAL);
    CHECK(ExpectErrExit([&M, &X]() { M.LUSolve(&X); },
                        "LUFactorize() must be called before LUSolve()"));
  }

  std::remove(TestFile);
}

/* string-valued metadata datasets in HDF5 contexts (used by the
   scuff-static BEM-matrix cache to fingerprint the geometry) */
void TestHMatrixStringDatasets()
{
  const char *TestFile = "scuff_unit_strdata.hdf5";
  const char *LongValue =
      "scuff-static BEM-matrix cache v1 | geofile Cube.scuffgeo=0123456789abcdef "
      "| mesh[Cube] Oct.msh=9af2df92bf217f24 | eps[EXTERIOR]=2f125cea1c5d04b8 "
      "| substrate Substrate.scuffgeo=1122334455667788 | nbf=0000000000000008";

  void *HC = HMatrix::OpenHDF5Context("%s", TestFile);
  CHECK(HC != nullptr);
  CHECK(HMatrix::WriteHDF5StringDataset(HC, "Fingerprint", LongValue));
  CHECK(HMatrix::WriteHDF5StringDataset(HC, "Empty", ""));
  HMatrix::CloseHDF5Context(HC);

  char *Value = nullptr;
  CHECK(HMatrix::ReadHDF5StringDataset(TestFile, "Fingerprint", &Value));
  CHECK_STRING(Value, LongValue);
  std::free(Value); // NOLINT(cppcoreguidelines-no-malloc,cppcoreguidelines-owning-memory) -- ReadHDF5StringDataset returns a mallocEC-allocated string

  /* the empty string round trips as an empty (non-null) string */
  Value = nullptr;
  CHECK(HMatrix::ReadHDF5StringDataset(TestFile, "Empty", &Value));
  CHECK(Value != nullptr && Value[0] == '\0');
  std::free(Value); // NOLINT(cppcoreguidelines-no-malloc,cppcoreguidelines-owning-memory)

  /* negative cases: missing file, missing dataset, null args */
  Value = nullptr;
  CHECK(!HMatrix::ReadHDF5StringDataset("scuff_unit_no_such_file.hdf5", "Fingerprint", &Value));
  CHECK(Value == nullptr);
  CHECK(!HMatrix::ReadHDF5StringDataset(TestFile, "NoSuchDataset", &Value));
  CHECK(Value == nullptr);
  CHECK(!HMatrix::ReadHDF5StringDataset(TestFile, "Fingerprint", nullptr));
  CHECK(!HMatrix::WriteHDF5StringDataset(nullptr, "Fingerprint", "x"));

  std::remove(TestFile);
}
#endif /* HAVE_HDF5 */

/* RAII redirection of fd 2 into a temp file; content available on Stop(). */
class StderrCapture
{
 public:
  void Start()
   { char tmpl[] = "/tmp/scuff-stderr-XXXXXX";
     int fd = mkstemp(tmpl);
     if (fd < 0) throw std::runtime_error("mkstemp");
     Path = tmpl;
     std::fflush(stderr);
     Saved = dup(fileno(stderr));
     dup2(fd, fileno(stderr));
     ::close(fd);
   }
  std::string Stop()
   { std::fflush(stderr);
     dup2(Saved, fileno(stderr));
     ::close(Saved);
     std::ifstream in(Path);
     std::string content((std::istreambuf_iterator<char>(in)),
                          std::istreambuf_iterator<char>());
     std::filesystem::remove(Path);
     return content;
   }
 private:
  int Saved = -1;
  std::string Path{};
};

/* Upstream issue #242: a --Cache FILE script on a fresh run has no cache
   file yet; that must be a silent skip, not a stderr "warning". Genuine
   failures (unreadable existing file, unwritable dump path) still warn,
   now carrying the errno reason. */
void TestFIPPICachePreload()
{
  namespace fs = std::filesystem;
  fs::path Dir = fs::temp_directory_path() / "scuff_fippi_cache_test";
  fs::remove_all(Dir);
  fs::create_directories(Dir);

  // (1) missing preload file: no exception, no stderr output
  {
    StderrCapture Cap; Cap.Start();
    scuff::PreloadCache((Dir / "does_not_exist.cache").c_str());
    std::string out = Cap.Stop();
    CHECK(out.find("warning") == std::string::npos);
  }

  // (2) valid round trip: store then preload must be silent
  {
    StderrCapture Cap; Cap.Start();
    scuff::StoreCache((Dir / "round.cache").c_str());
    std::string out1 = Cap.Stop();
    CHECK(out1.find("warning") == std::string::npos);    CHECK(fs::exists(Dir / "round.cache"));
    StderrCapture Cap2; Cap2.Start();
    scuff::PreloadCache((Dir / "round.cache").c_str());
    std::string out2 = Cap2.Stop();
    CHECK(out2.find("warning") == std::string::npos);  }

  // (3) garbage file present and readable: must warn on stderr, with the
  // corruption reason (not silently ignore)
  {
    { std::ofstream(Dir / "garbage.cache") << "this is not a FIPPI cache"; }
    StderrCapture Cap; Cap.Start();
    scuff::PreloadCache((Dir / "garbage.cache").c_str());
    std::string out = Cap.Stop();
    CHECK(out.find("warning") != std::string::npos);
    CHECK(out.find("garbage.cache") != std::string::npos);  }

  // (4) store into a nonexistent directory: warn with errno reason,
  // clean return (no crash, no ErrExit)
  {
    StderrCapture Cap; Cap.Start();
    scuff::StoreCache((Dir / "no_such_dir" / "x.cache").c_str());
    std::string out = Cap.Stop();
    CHECK(out.find("warning") != std::string::npos);
    CHECK(out.find("aborting cache dump") != std::string::npos);
    CHECK(out.find("No such file or directory") != std::string::npos);  }

  fs::remove_all(Dir);
}

/* Upstream issue #130 (and the #57-class symptom): PointSource::GetFields
   evaluated the e^{ikr}(1 - 1/z + 1/z^2)-type combinations directly, so near
   the source (|k r| << 1) the finite imaginary dipole self-field was
   destroyed by catastrophic cancellation, and exactly at the source
   everything came out NaN although Im E_self = (2/3) k^3 P / (4 pi eps) is
   finite. Reference values computed with 40-digit mpmath arithmetic
   (k=1, eps=mu=1, P=zhat, theta=0.9, phi=0.4). */
void TestPointSourceSelfField()
{
  const double X0[3] = {0.0, 0.0, 0.0};
  const cdouble P[3] = {cdouble(0,0), cdouble(0,0), cdouble(1,0)};
  const double th = 0.9, ph = 0.4;
  // Ez and (H_x*Z0/...) table entries: the library reports H in units of
  // E/Z0 (Hermite convention retained from upstream); the table below
  // already includes the 1/ZVAC factor and the sign of (rhat x zhat)_x.
  struct { double R; double ezr, ezi, hxr, hxi; } Ref[] = {
    {1e-06, 12668483434600732, 0.053051647697289886, -2.147819416604383e-11, 64434582.498170145},
    {0.0001, 12668483986.176184, 0.053051647611694251, -2.1478194144567782e-09, 6443.4582820310834},
    {0.01, 12673.999480728295, 0.053050791659575443, -2.147797938487139e-07, 0.64437804146720057},
    {0.3, 0.6453377089595641, 0.052284620797114968, -6.3856532152584652e-06, 0.0007474358240315707},
    {0.6, 0.13544309226240794, 0.050024123654484089, -1.2428912703876717e-05, 0.00020836015829973358},
    {1.0, 0.043887296020335656, 0.044903385576449718, -1.9405678088998971e-05, 8.9033985091788577e-05},
    {2.5, -0.015084034987319583, 0.013798190356395517, -2.681851019426278e-05, 7.165504394631086e-06},
  };
  const double SelfTerm = 0.053051647697298445; // (2/3) k^3/(4 pi), k=1

  PointSource PS(X0, P, LIF_ELECTRIC_DIPOLE);
  PS.SetFrequencyAndEpsMu(1.0, 1.0, 1.0);
  for (const auto &r : Ref)
   {
     double X[3] = { r.R*std::sin(th)*std::cos(ph), r.R*std::sin(th)*std::sin(ph),
                     r.R*std::cos(th) };
     cdouble EH[6];
     PS.GetFields(X, EH);
     CHECK(std::abs(EH[2]-cdouble(r.ezr,r.ezi)) <= 1e-12*std::hypot(r.ezr,r.ezi));
     CHECK(std::abs(EH[3]-cdouble(r.hxr,r.hxi)) <= 1e-12*std::hypot(r.hxr,r.hxi));
   }

  // exact at the source point: finite imaginary self term, NaN real part
  cdouble EH0[6];
  PS.GetFields(X0, EH0);
  CHECK(std::isnan(std::real(EH0[2])));
  CHECK(std::abs(std::imag(EH0[2])-SelfTerm) <= 1e-13*SelfTerm);
  CHECK(std::isnan(std::real(EH0[4]))); // 1/R^2 divergent parts -> NaN

  // magnetic dipole: dual structure, same self limit in H slot
  PointSource MS(X0, P, LIF_MAGNETIC_DIPOLE);
  MS.SetFrequencyAndEpsMu(1.0, 1.0, 1.0);
  MS.GetFields(X0, EH0);
  CHECK(std::isnan(std::real(EH0[0])));
  CHECK(std::abs(std::imag(EH0[5])-SelfTerm) <= 1e-13*SelfTerm);
}

void TestCreateUniqueFile()
{
  const std::filesystem::path BaseDir =
      std::filesystem::temp_directory_path() / "scuff-create-unique-file-test";
  std::error_code EC;
  std::filesystem::remove_all(BaseDir, EC);
  std::filesystem::create_directories(BaseDir, EC);
  CHECK(!EC);

  const std::string Base = (BaseDir / "sample.out").string();
  char CreatedName[MAXSTR_UNDER_TEST]{};

  /* First call creates Base directly; second call avoids collision with .1. */
  {
    std::unique_ptr<FILE, int (*)(FILE *)> F0(
        CreateUniqueFile(Base.c_str(), 0, CreatedName), &std::fclose);
    CHECK(F0 != nullptr);
    CHECK_STRING(CreatedName, Base.c_str());
    std::fprintf(F0.get(), "first\n");
  }
  {
    std::unique_ptr<FILE, int (*)(FILE *)> F1(
        CreateUniqueFile(Base.c_str(), 0, CreatedName), &std::fclose);
    CHECK(F1 != nullptr);
    const std::string Expected1 = Base + ".1";
    CHECK_STRING(CreatedName, Expected1.c_str());
    std::fprintf(F1.get(), "second\n");
  }

  /* Unwritable / missing parent directory must return nullptr, populate the
     attempted filename, and preserve a nonzero errno (upstream #234). */
  {
    const std::string Missing = (BaseDir / "no-such-dir" / "out.zparms").string();
    CreatedName[0] = '\0';
    errno = 0;
    std::unique_ptr<FILE, int (*)(FILE *)> FBad(
        CreateUniqueFile(Missing.c_str(), 0, CreatedName), &std::fclose);
    CHECK(FBad == nullptr);
    CHECK(errno != 0);
    CHECK_STRING(CreatedName, Missing.c_str());
  }

  /* Null or empty base must return nullptr with EINVAL. */
  {
    errno = 0;
    std::unique_ptr<FILE, int (*)(FILE *)> FNull(
        CreateUniqueFile(nullptr, 0, nullptr), &std::fclose);
    CHECK(FNull == nullptr);
    CHECK(errno == EINVAL);
    errno = 0;
    std::unique_ptr<FILE, int (*)(FILE *)> FEmpty(
        CreateUniqueFile("", 0, nullptr), &std::fclose);
    CHECK(FEmpty == nullptr);
    CHECK(errno == EINVAL);
  }

  std::filesystem::remove_all(BaseDir, EC);
}

} // namespace

int main()
{
  const TestCase Tests[] = {
    {"path helpers", TestPathHelpers},
    {"create unique file", TestCreateUniqueFile},
    {"fippi cache preload", TestFIPPICachePreload},
    {"point source self-field", TestPointSourceSelfField},
    {"complex parsing", TestComplexParsing},
    {"complex formatting", TestComplexFormatting},
    {"tokenize", TestTokenize},
    {"mutex log", TestMutexLog},
    {"hmatrix sort", TestHMatrixSort},
    {"hmatrix text IO", TestHMatrixTextIO},
    {"hmatrix SVD and workspaces", TestHMatrixSVDAndWorkspaces},
#ifdef HAVE_HDF5
    {"hmatrix LU HDF5 round trip", TestHMatrixLUHDF5RoundTrip},
    {"hmatrix string datasets", TestHMatrixStringDatasets},
#endif
  };

  for (const TestCase &Test : Tests)
   { std::printf("[ RUN      ] %s\n", Test.Name);
     Test.Function();
   }

  std::printf("%i checks, %i failures\n", NumChecks, NumFailures);
  return NumFailures == 0 ? 0 : 1;
}
