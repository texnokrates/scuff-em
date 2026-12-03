/*
 * Unit tests for the maintainable C++ surface of SCUFF-EM.
 *
 * The harness is deliberately small and dependency-free.  Tests are added
 * here as the libhrutil parser and string helpers are modernized; numerical
 * regression coverage remains in tests/Mie and tests/Fresnel.
 */

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>

#include "libhrutil.h"
#include "libhmat.h"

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

struct TestCase
{
  const char *Name;
  void (*Function)();
};

} // namespace

int main()
{
  const TestCase Tests[] = {
    {"path helpers", TestPathHelpers},
    {"complex parsing", TestComplexParsing},
    {"complex formatting", TestComplexFormatting},
    {"tokenize", TestTokenize},
    {"hmatrix sort", TestHMatrixSort},
    {"hmatrix text IO", TestHMatrixTextIO},
  };

  for (const TestCase &Test : Tests)
   { std::printf("[ RUN      ] %s\n", Test.Name);
     Test.Function();
   }

  std::printf("%i checks, %i failures\n", NumChecks, NumFailures);
  return NumFailures == 0 ? 0 : 1;
}
