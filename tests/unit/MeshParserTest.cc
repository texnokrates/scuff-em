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
 * MeshParserTest.cc -- unit tests for native MSH v1/v2/v4.0/v4.1/v4.2
 * (ASCII & binary) parsing, vertex welding, error handling, and the optional
 * libgmsh C-API backend.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include "libscuff.h"

#ifdef HAVE_LIBGMSH
extern "C" {
#  include <gmshc.h>
}
#endif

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
#define CHECK_NEAR(A, B, Tol) Check(std::fabs((A) - (B)) <= (Tol), #A " ~= " #B, __FILE__, __LINE__)

class TempFile {
 public:
  explicit TempFile(const std::string &FileName, const std::string &Content)
    : Path(std::filesystem::current_path() / FileName)
  {
    std::ofstream Out(Path, std::ios::binary | std::ios::trunc);
    Out.write(Content.data(), static_cast<std::streamsize>(Content.size()));
  }

  ~TempFile()
  {
    std::error_code Ec;
    std::filesystem::remove(Path, Ec);
  }

  TempFile(const TempFile &) = delete;
  TempFile &operator=(const TempFile &) = delete;

  [[nodiscard]] std::string Str() const { return Path.string(); }

 private:
  std::filesystem::path Path;
};

template <typename T>
void AppendBinary(std::string &Buf, T Value, bool Swap)
{
  std::array<char, sizeof(T)> Bytes{};
  std::memcpy(Bytes.data(), &Value, sizeof(T));
  if (Swap)
   std::reverse(Bytes.begin(), Bytes.end());
  Buf.append(Bytes.data(), Bytes.size());
}

void AppendSizeT(std::string &Buf, std::size_t Value, int DataSize, bool Swap)
{
  if (DataSize == 8)
   AppendBinary<std::uint64_t>(Buf, static_cast<std::uint64_t>(Value), Swap);
  else
   AppendBinary<std::uint32_t>(Buf, static_cast<std::uint32_t>(Value), Swap);
}

double TotalSurfaceArea(const RWGSurface &S)
{
  double Area = 0.0;
  for (int np = 0; np < S.NumPanels; ++np)
   Area += S.Panels[np]->Area;
  return Area;
}

void TestMSH1()
{
  const std::string Data =
    "$NOD\n"
    "4\n"
    "1 0.0 0.0 0.0\n"
    "2 1.0 0.0 0.0\n"
    "3 1.0 1.0 0.0\n"
    "4 0.0 1.0 0.0\n"
    "$ENDNOD\n"
    "$ELM\n"
    "2\n"
    "1 2 10 1 3 1 2 3\n"
    "2 2 20 2 3 1 3 4\n"
    "$ENDELM\n";

  const TempFile File("test_msh1.msh", Data);
  const std::unique_ptr<RWGSurface> SAll(new RWGSurface(File.Str().c_str(), -1));
  CHECK(SAll->ErrMsg == nullptr);
  CHECK(SAll->NumPanels == 2);
  CHECK(SAll->NumEdges == 1);
  CHECK_NEAR(TotalSurfaceArea(*SAll), 1.0, 1.0e-12);

  const std::unique_ptr<RWGSurface> STag(new RWGSurface(File.Str().c_str(), 20));
  CHECK(STag->ErrMsg == nullptr);
  CHECK(STag->NumPanels == 1);
  CHECK_NEAR(TotalSurfaceArea(*STag), 0.5, 1.0e-12);
}

void TestMSH2SparseAndZeroTags()
{
  const std::string Data =
    "$MeshFormat\n"
    "2.2 0 8\n"
    "$EndMeshFormat\n"
    "$PhysicalNames\n"
    "1\n"
    "2 7 \"SquareHalf\"\n"
    "$EndPhysicalNames\n"
    "$Nodes\n"
    "4\n"
    "100 0.0 0.0 0.0\n"
    "100000 1.0 0.0 0.0\n"
    "200000 1.0 1.0 0.0\n"
    "300000 0.0 1.0 0.0\n"
    "$EndNodes\n"
    "$Elements\n"
    "5\n"
    "1 15 0 100\n"
    "2 1 0 100 100000\n"
    "3 2 0 100 100000 200000\n"
    "4 2 2 7 1 100 200000 300000\n"
    "5 3 2 7 1 100 100000 200000 300000\n"
    "$EndElements\n";

  const TempFile File("test_msh2_sparse.msh", Data);
  const std::unique_ptr<RWGSurface> SAll(new RWGSurface(File.Str().c_str(), -1));
  CHECK(SAll->ErrMsg == nullptr);
  CHECK(SAll->NumPanels == 2);
  CHECK(SAll->NumEdges == 1);
  CHECK_NEAR(TotalSurfaceArea(*SAll), 1.0, 1.0e-12);

  const std::unique_ptr<RWGSurface> STag(new RWGSurface(File.Str().c_str(), 7));
  CHECK(STag->ErrMsg == nullptr);
  CHECK(STag->NumPanels == 1);
  CHECK_NEAR(TotalSurfaceArea(*STag), 0.5, 1.0e-12);
}

void TestMSH40Ascii()
{
  // MSH 4.0: points have 6 bbox values; $Nodes/$Elements use (entityTag, entityDim)
  // and $Nodes interleaves tag + coords.
  const std::string Data =
    "$MeshFormat\n"
    "4.0 0 8\n"
    "$EndMeshFormat\n"
    "$Entities\n"
    "1 0 2 0\n"
    "1 0.0 0.0 0.0 0.0 0.0 0.0 0\n"
    "1 0.0 0.0 0.0 1.0 1.0 0.0 1 10 0\n"
    "2 0.0 0.0 0.0 1.0 1.0 0.0 1 20 0\n"
    "$EndEntities\n"
    "$Nodes\n"
    "1 4\n"
    "1 2 1 4\n"
    "1 0.0 0.0 0.0 0.0 0.0\n"
    "2 1.0 0.0 0.0 1.0 0.0\n"
    "3 1.0 1.0 0.0 1.0 1.0\n"
    "4 0.0 1.0 0.0 0.0 1.0\n"
    "$EndNodes\n"
    "$Elements\n"
    "3 3\n"
    "1 1 1 1\n"
    "1 1 2\n"
    "1 2 2 1\n"
    "2 1 2 3\n"
    "2 2 2 1\n"
    "3 1 3 4\n"
    "$EndElements\n";

  const TempFile File("test_msh40.msh", Data);
  const std::unique_ptr<RWGSurface> SAll(new RWGSurface(File.Str().c_str(), -1));
  CHECK(SAll->ErrMsg == nullptr);
  CHECK(SAll->NumPanels == 2);
  CHECK(SAll->NumEdges == 1);
  CHECK_NEAR(TotalSurfaceArea(*SAll), 1.0, 1.0e-12);

  const std::unique_ptr<RWGSurface> S10(new RWGSurface(File.Str().c_str(), 10));
  CHECK(S10->ErrMsg == nullptr);
  CHECK(S10->NumPanels == 1);

  const std::unique_ptr<RWGSurface> S20(new RWGSurface(File.Str().c_str(), 20));
  CHECK(S20->ErrMsg == nullptr);
  CHECK(S20->NumPanels == 1);
}

std::string MakeMSH41AsciiContent()
{
  // Two triangles on two surfaces; surface 1 belongs to physical tags 10 and 30,
  // surface 2 belongs to tag 20. Uses 64-bit sparse node tags, parametric coords,
  // unknown $Comments section, and mixed non-triangle elements (point/line/quad/tet).
  return
    "$MeshFormat\n"
    "4.1 0 8\n"
    "$EndMeshFormat\n"
    "$Comments\n"
    "arbitrary user metadata line\n"
    "$EndComments\n"
    "$PhysicalNames\n"
    "3\n"
    "2 10 \"SurfA\"\n"
    "2 20 \"SurfB\"\n"
    "2 30 \"SurfA_Alias\"\n"
    "$EndPhysicalNames\n"
    "$Entities\n"
    "1 1 2 1\n"
    "1 0.0 0.0 0.0 0\n"
    "1 0.0 0.0 0.0 1.0 0.0 0.0 0 1 1\n"
    "1 0.0 0.0 0.0 1.0 1.0 0.0 2 10 30 1 1\n"
    "2 0.0 0.0 0.0 1.0 1.0 0.0 1 20 0\n"
    "1 0.0 0.0 0.0 1.0 1.0 1.0 0 2 1 2\n"
    "$EndEntities\n"
    "$Nodes\n"
    "2 5 10 5000000005\n"
    "0 1 0 1\n"
    "10\n"
    "0.0 0.0 0.0\n"
    "2 1 1 4\n"
    "5000000002\n"
    "5000000003\n"
    "5000000004\n"
    "5000000005\n"
    "1.0 0.0 0.0 1.0 0.0\n"
    "1.0 1.0 0.0 1.0 1.0\n"
    "0.0 1.0 0.0 0.0 1.0\n"
    "0.0 0.0 1.0 0.0 0.0\n"
    "$EndNodes\n"
    "$Elements\n"
    "5 5 1 5\n"
    "0 1 15 1\n"
    "1 10\n"
    "1 1 1 1\n"
    "2 10 5000000002\n"
    "2 1 2 1\n"
    "3 10 5000000002 5000000003\n"
    "2 2 2 1\n"
    "4 10 5000000003 5000000004\n"
    "3 1 4 1\n"
    "5 10 5000000002 5000000003 5000000005\n"
    "$EndElements\n";
}

void TestMSH41Ascii()
{
  const TempFile File("test_msh41_ascii.msh", MakeMSH41AsciiContent());

  const std::unique_ptr<RWGSurface> SAll(new RWGSurface(File.Str().c_str(), -1));
  CHECK(SAll->ErrMsg == nullptr);
  CHECK(SAll->NumPanels == 2);
  CHECK(SAll->NumEdges == 1);
  CHECK_NEAR(TotalSurfaceArea(*SAll), 1.0, 1.0e-12);

  const std::unique_ptr<RWGSurface> S10(new RWGSurface(File.Str().c_str(), 10));
  CHECK(S10->ErrMsg == nullptr);
  CHECK(S10->NumPanels == 1);
  CHECK_NEAR(TotalSurfaceArea(*S10), 0.5, 1.0e-12);

  // Multi-tag surface: tag 30 also selects surface 1.
  const std::unique_ptr<RWGSurface> S30(new RWGSurface(File.Str().c_str(), 30));
  CHECK(S30->ErrMsg == nullptr);
  CHECK(S30->NumPanels == 1);
  CHECK_NEAR(TotalSurfaceArea(*S30), 0.5, 1.0e-12);

  const std::unique_ptr<RWGSurface> S20(new RWGSurface(File.Str().c_str(), 20));
  CHECK(S20->ErrMsg == nullptr);
  CHECK(S20->NumPanels == 1);
  CHECK_NEAR(TotalSurfaceArea(*S20), 0.5, 1.0e-12);

  // Non-existent physical tag produces 0 panels.
  const std::unique_ptr<RWGSurface> S99(new RWGSurface(File.Str().c_str(), 99));
  CHECK(S99->ErrMsg == nullptr);
  CHECK(S99->NumPanels == 0);
}

void TestMSH41MinimalNoEntities()
{
  const std::string Data =
    "$MeshFormat\n"
    "4.1 0 8\n"
    "$EndMeshFormat\n"
    "$Nodes\n"
    "1 4 1 4\n"
    "2 1 0 4\n"
    "1\n2\n3\n4\n"
    "0 0 0\n1 0 0\n1 1 0\n0 1 0\n"
    "$EndNodes\n"
    "$Elements\n"
    "1 2 1 2\n"
    "2 1 2 2\n"
    "1 1 2 3\n"
    "2 1 3 4\n"
    "$EndElements\n";

  const TempFile File("test_msh41_minimal.msh", Data);
  const std::unique_ptr<RWGSurface> S(new RWGSurface(File.Str().c_str(), -1));
  CHECK(S->ErrMsg == nullptr);
  CHECK(S->NumPanels == 2);
  CHECK(S->NumEdges == 1);
  CHECK_NEAR(TotalSurfaceArea(*S), 1.0, 1.0e-12);
}

std::string MakeMSH4BinaryContent(int MinorVersion, int DataSize, bool Swap)
{
  std::string Buf;
  Buf += "$MeshFormat\n";
  Buf += (MinorVersion == 2 ? "4.2 1 " : "4.1 1 ");
  Buf += std::to_string(DataSize) + "\n";
  AppendBinary<std::int32_t>(Buf, 1, Swap);
  Buf += "\n$EndMeshFormat\n";

  // Binary unknown section containing embedded NUL bytes to exercise binary skipping.
  Buf += "$CustomBinary\n";
  Buf.push_back('\0');
  Buf.push_back('\x01');
  Buf.push_back('\0');
  Buf += "payload\n$EndCustomBinary\n";

  // $Entities: 1 point, 0 curves, 2 surfaces, 0 volumes
  Buf += "$Entities\n";
  AppendSizeT(Buf, 1, DataSize, Swap); // numPoints
  AppendSizeT(Buf, 0, DataSize, Swap); // numCurves
  AppendSizeT(Buf, 2, DataSize, Swap); // numSurfaces
  AppendSizeT(Buf, 0, DataSize, Swap); // numVolumes
  // Point 1: (0,0,0), 0 physical tags
  AppendBinary<std::int32_t>(Buf, 1, Swap);
  AppendBinary<double>(Buf, 0.0, Swap);
  AppendBinary<double>(Buf, 0.0, Swap);
  AppendBinary<double>(Buf, 0.0, Swap);
  AppendSizeT(Buf, 0, DataSize, Swap);
  // Surface 1: bbox, phys tags [10, 30], 0 bounding curves (+ 1 embedded point in 4.2)
  AppendBinary<std::int32_t>(Buf, 1, Swap);
  for (const double V : {0.0, 0.0, 0.0, 1.0, 1.0, 0.0})
   AppendBinary<double>(Buf, V, Swap);
  AppendSizeT(Buf, 2, DataSize, Swap);
  AppendBinary<std::int32_t>(Buf, 10, Swap);
  AppendBinary<std::int32_t>(Buf, 30, Swap);
  AppendSizeT(Buf, 0, DataSize, Swap); // numBoundingCurves
  if (MinorVersion >= 2)
   { AppendSizeT(Buf, 1, DataSize, Swap); // numEmbedded
     AppendBinary<std::int32_t>(Buf, 0, Swap); // embedded dim = 0
     AppendBinary<std::int32_t>(Buf, 1, Swap); // embedded tag = 1
   }
  // Surface 2: bbox, phys tag [20], 0 bounding curves (+ 0 embedded in 4.2)
  AppendBinary<std::int32_t>(Buf, 2, Swap);
  for (const double V : {0.0, 0.0, 0.0, 1.0, 1.0, 0.0})
   AppendBinary<double>(Buf, V, Swap);
  AppendSizeT(Buf, 1, DataSize, Swap);
  AppendBinary<std::int32_t>(Buf, 20, Swap);
  AppendSizeT(Buf, 0, DataSize, Swap);
  if (MinorVersion >= 2)
   AppendSizeT(Buf, 0, DataSize, Swap);
  Buf += "\n$EndEntities\n";

  // $Nodes: 2 entity blocks, 4 nodes, min=1, max=4
  Buf += "$Nodes\n";
  AppendSizeT(Buf, 2, DataSize, Swap);
  AppendSizeT(Buf, 4, DataSize, Swap);
  AppendSizeT(Buf, 1, DataSize, Swap);
  AppendSizeT(Buf, 4, DataSize, Swap);
  // Block 1: dim=0, tag=1, parametric=0, 1 node (tag 1)
  AppendBinary<std::int32_t>(Buf, 0, Swap);
  AppendBinary<std::int32_t>(Buf, 1, Swap);
  AppendBinary<std::int32_t>(Buf, 0, Swap);
  AppendSizeT(Buf, 1, DataSize, Swap);
  AppendSizeT(Buf, 1, DataSize, Swap);
  for (const double V : {0.0, 0.0, 0.0})
   AppendBinary<double>(Buf, V, Swap);
  // Block 2: dim=2, tag=1, parametric=1, 3 nodes (tags 2,3,4) with (x,y,z,u,v)
  AppendBinary<std::int32_t>(Buf, 2, Swap);
  AppendBinary<std::int32_t>(Buf, 1, Swap);
  AppendBinary<std::int32_t>(Buf, 1, Swap);
  AppendSizeT(Buf, 3, DataSize, Swap);
  for (const std::size_t T : {2UL, 3UL, 4UL})
   AppendSizeT(Buf, T, DataSize, Swap);
  for (const double V : {1.0, 0.0, 0.0, 1.0, 0.0,
                         1.0, 1.0, 0.0, 1.0, 1.0,
                         0.0, 1.0, 0.0, 0.0, 1.0})
   AppendBinary<double>(Buf, V, Swap);
  Buf += "\n$EndNodes\n";

  // Optional 4.2 $Edges section between $Nodes and $Elements to verify skipping.
  if (MinorVersion >= 2)
   { Buf += "$Edges\n";
     AppendSizeT(Buf, 1, DataSize, Swap);
     AppendSizeT(Buf, 1, DataSize, Swap);
     AppendSizeT(Buf, 1, DataSize, Swap);
     AppendSizeT(Buf, 2, DataSize, Swap);
     Buf += "\n$EndEdges\n";
   }

  // $Elements: 3 blocks (1 point, 1 tri on surf 1, 1 tri on surf 2)
  Buf += "$Elements\n";
  AppendSizeT(Buf, 3, DataSize, Swap);
  AppendSizeT(Buf, 3, DataSize, Swap);
  AppendSizeT(Buf, 1, DataSize, Swap);
  AppendSizeT(Buf, 3, DataSize, Swap);
  // Block 1: dim=0, tag=1, type=15 (point), 1 element
  AppendBinary<std::int32_t>(Buf, 0, Swap);
  AppendBinary<std::int32_t>(Buf, 1, Swap);
  AppendBinary<std::int32_t>(Buf, 15, Swap);
  AppendSizeT(Buf, 1, DataSize, Swap);
  AppendSizeT(Buf, 1, DataSize, Swap);
  AppendSizeT(Buf, 1, DataSize, Swap);
  // Block 2: dim=2, tag=1, type=2 (tri), 1 element (1, 2, 3)
  AppendBinary<std::int32_t>(Buf, 2, Swap);
  AppendBinary<std::int32_t>(Buf, 1, Swap);
  AppendBinary<std::int32_t>(Buf, 2, Swap);
  AppendSizeT(Buf, 1, DataSize, Swap);
  AppendSizeT(Buf, 2, DataSize, Swap);
  for (const std::size_t N : {1UL, 2UL, 3UL})
   AppendSizeT(Buf, N, DataSize, Swap);
  // Block 3: dim=2, tag=2, type=2 (tri), 1 element (1, 3, 4)
  AppendBinary<std::int32_t>(Buf, 2, Swap);
  AppendBinary<std::int32_t>(Buf, 2, Swap);
  AppendBinary<std::int32_t>(Buf, 2, Swap);
  AppendSizeT(Buf, 1, DataSize, Swap);
  AppendSizeT(Buf, 3, DataSize, Swap);
  for (const std::size_t N : {1UL, 3UL, 4UL})
   AppendSizeT(Buf, N, DataSize, Swap);
  Buf += "\n$EndElements\n";

  return Buf;
}

void TestMSH4BinaryCases()
{
  struct Case {
    const char *Name = nullptr;
    int Minor = 1;
    int DataSize = 8;
    bool Swap = false;
  };
  const std::array<Case, 4> Cases{{
    {"test_msh41_bin_native8.msh", 1, 8, false},
    {"test_msh41_bin_swap8.msh", 1, 8, true},
    {"test_msh41_bin_native4.msh", 1, 4, false},
    {"test_msh42_bin_native8.msh", 2, 8, false},
  }};

  for (const auto &C : Cases)
   { const TempFile File(C.Name, MakeMSH4BinaryContent(C.Minor, C.DataSize, C.Swap));

     const std::unique_ptr<RWGSurface> SAll(new RWGSurface(File.Str().c_str(), -1));
     CHECK(SAll->ErrMsg == nullptr);
     CHECK(SAll->NumPanels == 2);
     CHECK(SAll->NumEdges == 1);
     CHECK_NEAR(TotalSurfaceArea(*SAll), 1.0, 1.0e-12);

     const std::unique_ptr<RWGSurface> S30(new RWGSurface(File.Str().c_str(), 30));
     CHECK(S30->ErrMsg == nullptr);
     CHECK(S30->NumPanels == 1);
     CHECK_NEAR(TotalSurfaceArea(*S30), 0.5, 1.0e-12);

     const std::unique_ptr<RWGSurface> S20(new RWGSurface(File.Str().c_str(), 20));
     CHECK(S20->ErrMsg == nullptr);
     CHECK(S20->NumPanels == 1);
     CHECK_NEAR(TotalSurfaceArea(*S20), 0.5, 1.0e-12);
   }
}

void TestMSH42Ascii()
{
  // MSH 4.2 ASCII with numEmbedded on curves/surfaces and extra $Edges/$Faces sections.
  const std::string Data =
    "$MeshFormat\n"
    "4.2 0 8\n"
    "$EndMeshFormat\n"
    "$Entities\n"
    "1 1 1 0\n"
    "1 0.0 0.0 0.0 0\n"
    "1 0.0 0.0 0.0 1.0 0.0 0.0 0 1 1 0\n"
    "1 0.0 0.0 0.0 1.0 1.0 0.0 1 42 1 1 1 0 1\n"
    "$EndEntities\n"
    "$Nodes\n"
    "1 4 1 4\n"
    "2 1 0 4\n"
    "1\n2\n3\n4\n"
    "0 0 0\n1 0 0\n1 1 0\n0 1 0\n"
    "$EndNodes\n"
    "$Faces\n"
    "1 2\n"
    "3 2\n"
    "1 1 2 3\n"
    "2 1 3 4\n"
    "$EndFaces\n"
    "$Elements\n"
    "1 2 1 2\n"
    "2 1 2 2\n"
    "1 1 2 3\n"
    "2 1 3 4\n"
    "$EndElements\n";

  const TempFile File("test_msh42_ascii.msh", Data);
  const std::unique_ptr<RWGSurface> S(new RWGSurface(File.Str().c_str(), 42));
  CHECK(S->ErrMsg == nullptr);
  CHECK(S->NumPanels == 2);
  CHECK(S->NumEdges == 1);
  CHECK_NEAR(TotalSurfaceArea(*S), 1.0, 1.0e-12);
}

void TestMSH4PartitionedEntities()
{
  // Surface 1 in $Entities has physical tag 55.
  // Partitioned surface 101 has parent (2, 1) and inherits tag 55.
  // Ghost entity 999 is listed in ghost entities and must be skipped.
  const std::string Data =
    "$MeshFormat\n"
    "4.1 0 8\n"
    "$EndMeshFormat\n"
    "$Entities\n"
    "0 0 1 0\n"
    "1 0 0 0 1 1 0 1 55 0\n"
    "$EndEntities\n"
    "$PartitionedEntities\n"
    "2\n"
    "1\n"
    "999 2\n"
    "0 0 1 0\n"
    "101 2 1 1 1 0 0 0 1 1 0 0 0\n"
    "$EndPartitionedEntities\n"
    "$Nodes\n"
    "1 4 1 4\n"
    "2 101 0 4\n"
    "1\n2\n3\n4\n"
    "0 0 0\n1 0 0\n1 1 0\n0 1 0\n"
    "$EndNodes\n"
    "$Elements\n"
    "2 3 1 3\n"
    "2 101 2 2\n"
    "1 1 2 3\n"
    "2 1 3 4\n"
    "2 999 2 1\n"
    "3 1 2 4\n"
    "$EndElements\n";

  const TempFile File("test_msh41_partitioned.msh", Data);
  const std::unique_ptr<RWGSurface> S(new RWGSurface(File.Str().c_str(), 55));
  CHECK(S->ErrMsg == nullptr);
  CHECK(S->NumPanels == 2);
  CHECK(S->NumEdges == 1);
  CHECK_NEAR(TotalSurfaceArea(*S), 1.0, 1.0e-12);
}

void TestMSH4Welding()
{
  // Two triangles with duplicated shared-edge nodes separated by 1e-8 (< WELD_RELTOL * sqrt(2)).
  const std::string Data =
    "$MeshFormat\n"
    "4.1 0 8\n"
    "$EndMeshFormat\n"
    "$Nodes\n"
    "1 6 1 6\n"
    "2 1 0 6\n"
    "1\n2\n3\n4\n5\n6\n"
    "0.0 0.0 0.0\n"
    "1.0 0.0 0.0\n"
    "1.0 1.0 0.0\n"
    "1.0e-8 0.0 0.0\n"
    "1.0 1.00000001 0.0\n"
    "0.0 1.0 0.0\n"
    "$EndNodes\n"
    "$Elements\n"
    "1 2 1 2\n"
    "2 1 2 2\n"
    "1 1 2 3\n"
    "2 4 5 6\n"
    "$EndElements\n";

  const TempFile File("test_msh41_weld.msh", Data);
  const std::unique_ptr<RWGSurface> S(new RWGSurface(File.Str().c_str(), -1));
  CHECK(S->ErrMsg == nullptr);
  CHECK(S->NumPanels == 2);
  CHECK(S->NumEdges == 1);
  CHECK_NEAR(TotalSurfaceArea(*S), 1.0, 1.0e-6);
}

void TestErrorCases()
{
  // 1. Binary MSH 4.0 must be rejected.
  {
    std::string Buf = "$MeshFormat\n4.0 1 8\n";
    AppendBinary<std::int32_t>(Buf, 1, false);
    Buf += "\n$EndMeshFormat\n";
    const TempFile File("test_err_bin40.msh", Buf);
    const std::unique_ptr<RWGSurface> S(new RWGSurface(File.Str().c_str(), -1));
    CHECK(S->ErrMsg != nullptr);
  }

  // 2. Binary MSH 2.2 must be rejected cleanly by native reader.
  {
    std::string Buf = "$MeshFormat\n2.2 1 8\n";
    AppendBinary<std::int32_t>(Buf, 1, false);
    Buf += "\n$EndMeshFormat\n";
    const TempFile File("test_err_bin22.msh", Buf);
    const std::unique_ptr<RWGSurface> S(new RWGSurface(File.Str().c_str(), -1));
    CHECK(S->ErrMsg != nullptr);
  }

  // 3. Unsupported version 3.0.
  {
    const TempFile File("test_err_v3.msh",
                        "$MeshFormat\n3.0 0 8\n$EndMeshFormat\n");
    const std::unique_ptr<RWGSurface> S(new RWGSurface(File.Str().c_str(), -1));
    CHECK(S->ErrMsg != nullptr);
  }

  // 4. Missing $Elements section.
  {
    const std::string Data =
      "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n"
      "$Nodes\n1 3 1 3\n2 1 0 3\n1\n2\n3\n0 0 0\n1 0 0\n0 1 0\n$EndNodes\n";
    const TempFile File("test_err_no_elms.msh", Data);
    const std::unique_ptr<RWGSurface> S(new RWGSurface(File.Str().c_str(), -1));
    CHECK(S->ErrMsg != nullptr);
  }

  // 5. Undefined node tag referenced by triangle.
  {
    const std::string Data =
      "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n"
      "$Nodes\n1 3 1 3\n2 1 0 3\n1\n2\n3\n0 0 0\n1 0 0\n0 1 0\n$EndNodes\n"
      "$Elements\n1 1 1 1\n2 1 2 1\n1 1 2 999\n$EndElements\n";
    const TempFile File("test_err_bad_node.msh", Data);
    const std::unique_ptr<RWGSurface> S(new RWGSurface(File.Str().c_str(), -1));
    CHECK(S->ErrMsg != nullptr);
  }
}

void TestLibGmshBackend()
{
  const std::string StlData =
    "solid unit_square\n"
    "  facet normal 0 0 1\n"
    "    outer loop\n"
    "      vertex 0 0 0\n"
    "      vertex 1 0 0\n"
    "      vertex 1 1 0\n"
    "    endloop\n"
    "  endfacet\n"
    "  facet normal 0 0 1\n"
    "    outer loop\n"
    "      vertex 0 0 0\n"
    "      vertex 1 1 0\n"
    "      vertex 0 1 0\n"
    "    endloop\n"
    "  endfacet\n"
    "endsolid unit_square\n";

  const TempFile StlFile("test_unit_square.stl", StlData);

#ifdef HAVE_LIBGMSH
  // 1. Load non-.msh format (.stl) via optional libgmsh backend.
  {
    const std::unique_ptr<RWGSurface> S(new RWGSurface(StlFile.Str().c_str(), -1));
    CHECK(S->ErrMsg == nullptr);
    CHECK(S->NumPanels == 2);
    CHECK(S->NumEdges == 1);
    CHECK_NEAR(TotalSurfaceArea(*S), 1.0, 1.0e-12);
  }

  // 2. Cross-check MSH 4.1 ASCII + physical tags via SCUFF_USE_LIBGMSH=1.
  {
    const TempFile MshFile("test_libgmsh_msh41.msh", MakeMSH41AsciiContent());
    setenv("SCUFF_USE_LIBGMSH", "1", 1);
    const std::unique_ptr<RWGSurface> SAll(new RWGSurface(MshFile.Str().c_str(), -1));
    const std::unique_ptr<RWGSurface> S10(new RWGSurface(MshFile.Str().c_str(), 10));
    const std::unique_ptr<RWGSurface> S30(new RWGSurface(MshFile.Str().c_str(), 30));
    const std::unique_ptr<RWGSurface> S99(new RWGSurface(MshFile.Str().c_str(), 99));
    unsetenv("SCUFF_USE_LIBGMSH");

    CHECK(SAll->ErrMsg == nullptr);
    CHECK(SAll->NumPanels == 2);
    CHECK(SAll->NumEdges == 1);
    CHECK_NEAR(TotalSurfaceArea(*SAll), 1.0, 1.0e-12);
    CHECK(S10->ErrMsg == nullptr);
    CHECK(S10->NumPanels == 1);
    CHECK(S30->ErrMsg == nullptr);
    CHECK(S30->NumPanels == 1);
    CHECK(S99->ErrMsg == nullptr);
    CHECK(S99->NumPanels == 0);
  }

  // 3. Verify host Gmsh initialization and active model are preserved.
  {
    int Err = 0;
    gmshInitialize(0, nullptr, 0, 0, &Err);
    CHECK(Err == 0);
    gmshOptionSetNumber("General.Terminal", 0.0, &Err);
    gmshModelAdd("host_preserved_model", &Err);
    CHECK(Err == 0);

    {
      const std::unique_ptr<RWGSurface> S(new RWGSurface(StlFile.Str().c_str(), -1));
      CHECK(S->ErrMsg == nullptr);
      CHECK(S->NumPanels == 2);
    }

    CHECK(gmshIsInitialized(&Err) == 1);
    char *CurModel = nullptr;
    gmshModelGetCurrent(&CurModel, &Err);
    CHECK(Err == 0);
    CHECK(CurModel != nullptr && std::strcmp(CurModel, "host_preserved_model") == 0);
    if (CurModel != nullptr)
     gmshFree(CurModel);
    gmshFinalize(&Err);
  }
#else
  // Without libgmsh, unknown extensions fail with a helpful message.
  {
    const std::unique_ptr<RWGSurface> S(new RWGSurface(StlFile.Str().c_str(), -1));
    CHECK(S->ErrMsg != nullptr);
    CHECK(std::strstr(S->ErrMsg, "SCUFF_WITH_GMSH") != nullptr);
  }
#endif
}

} // namespace

int main()
{
  TestMSH1();
  TestMSH2SparseAndZeroTags();
  TestMSH40Ascii();
  TestMSH41Ascii();
  TestMSH41MinimalNoEntities();
  TestMSH4BinaryCases();
  TestMSH42Ascii();
  TestMSH4PartitionedEntities();
  TestMSH4Welding();
  TestErrorCases();
  TestLibGmshBackend();

  std::printf("%s: %i checks, %i failures\n",
              NumFailures ? "FAILED" : "PASSED", NumChecks, NumFailures);
  return NumFailures ? 1 : 0;
}
