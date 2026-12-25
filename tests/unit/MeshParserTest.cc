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

#include "ParseMeshFiles.h"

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


/* Open a file for direct parser access (TempFile owns the disk copy). */
struct ScopedFile {
  explicit ScopedFile(const std::string &Path)
    : F(std::fopen(Path.c_str(), "rb"))
  { CHECK(F != nullptr); }
  ~ScopedFile() { if (F) std::fclose(F); }
  ScopedFile(const ScopedFile &) = delete;
  ScopedFile &operator=(const ScopedFile &) = delete;
  gsl::owner<std::FILE *> F;
};

/**********************************************************************************/
/* Fixture emitter for the modern COMSOL mesh formats (.mphtxt / .mphbin):        */
/* the same object/token stream in either serialization, Mesh object versions     */
/* 2 and 4, with per-type blocks carrying optional geometric entity indices,      */
/* v2 parameter values, and up/down element pairs.                                */
/**********************************************************************************/
struct MPHFixtureBlock
{
  std::string Name;
  int NPE = 0;
  std::vector<int> Conn;
  std::vector<int> Entity;   // one per element, or empty = no entity indices
  int LocalNParam = 0;       // v2 only: parameter values per element
  int NumParams = 0;         // v2 only: number of parameter records
  int NUpDown = 0;           // v2 only: up/down element pairs
};

struct MPHFixture
{
  int Version = 4;
  int SDim = 3;
  int LowestIndex = 0;
  std::vector<std::array<double, 3>> Vertices;
  std::vector<MPHFixtureBlock> Blocks;
  bool Binary = false;
  bool IncludeSelection = false;
  bool IncludeSecondMesh = false;
  bool OmitMesh = false;     // emit tags/types + Selection objects only
};

void AppendMPHBString(std::string &Buf, const std::string &Str)
{
  AppendBinary<std::int32_t>(Buf, static_cast<std::int32_t>(Str.size()), false);
  for (const char c : Str)
   AppendBinary<std::int32_t>(Buf, static_cast<std::int32_t>(c), false);
}

std::string EmitMPHFixture(const MPHFixture &F)
{
  std::string S;
  auto Line = [&S](const char *Fmt, auto... Args)
   { char Buffer[256];
     std::snprintf(Buffer, sizeof(Buffer), Fmt, Args...);
     S += Buffer;
     S += "\n";
   };

  if (!F.Binary)
   { S += "# Created by COMSOL Multiphysics.\n\n";
     S += "# Major & minor version\n0 1 \n";
     Line("%i # number of tags", 1);
     S += "# Tags\n5 mesh1 \n";
     Line("%i # number of types", 1);
     S += "# Types\n3 obj \n\n";
     if (!F.OmitMesh)
      { S += "# --------- Object 0 ----------\n\n0 0 1 \n";
        S += "4 Mesh # class\n";
      }
   }
  else
   { AppendBinary<std::int32_t>(S, 0, false);
     AppendBinary<std::int32_t>(S, 1, false);
     AppendBinary<std::int32_t>(S, 1, false);
     AppendMPHBString(S, "mesh1");
     AppendBinary<std::int32_t>(S, 1, false);
     AppendMPHBString(S, "obj");
     if (!F.OmitMesh)
      { AppendBinary<std::int32_t>(S, 0, false);
        AppendBinary<std::int32_t>(S, 0, false);
        AppendBinary<std::int32_t>(S, 1, false);
        AppendMPHBString(S, "Mesh");
      }
   };

  auto EmitInt = [&S, &F](int V)
   { if (F.Binary) AppendBinary<std::int32_t>(S, V, false);
     else { char B[32]; std::snprintf(B, sizeof(B), "%i ", V); S += B; } };
  auto EmitDouble = [&S, &F](double V)
   { if (F.Binary) AppendBinary<double>(S, V, false);
     else { char B[32]; std::snprintf(B, sizeof(B), "%.17g ", V); S += B; } };

  if (F.OmitMesh)
   return S;

  EmitInt(F.Version);
  EmitInt(F.SDim);
  EmitInt(static_cast<int>(F.Vertices.size()));
  EmitInt(F.LowestIndex);
  if (!F.Binary)
   { S += "\n# Mesh vertex coordinates\n"; }
  for (const auto &V : F.Vertices)
   // SDim>3 fixtures exist only to trip the reader's dimension check,
   // which fires before any coordinates are read
   for (int d = 0; d < F.SDim && d < 3; d++)
    EmitDouble(V[d]);
  if (!F.Binary)
   S += "\n";

  EmitInt(static_cast<int>(F.Blocks.size()));
  if (!F.Binary)
   S += "\n";

  for (std::size_t nb = 0; nb < F.Blocks.size(); nb++)
   { const MPHFixtureBlock &B = F.Blocks[nb];
     if (!F.Binary)
      { S += "\n# Type #" + std::to_string(nb) + "\n\n";
        char Head[64];
        std::snprintf(Head, sizeof(Head), "%zu %s # type name\n\n\n",
                      B.Name.size(), B.Name.c_str());
        S += Head;
      }
     else
      AppendMPHBString(S, B.Name);
     EmitInt(B.NPE);
     EmitInt(static_cast<int>(B.Conn.size() / std::max(B.NPE, 1)));
     if (!F.Binary)
      S += "# Elements\n";
     for (const int Node : B.Conn)
      EmitInt(Node);
     if (!F.Binary)
      S += "\n";

     if (F.Version == 2)
      { EmitInt(B.LocalNParam);
        EmitInt(B.NumParams);
        if (!F.Binary)
         { for (int np = 0; np < B.NumParams; np++)
            S += "0 0 0 \n";
         }
        else
         { for (int np = 0; np < B.NumParams * B.LocalNParam * B.NPE; np++)
            EmitDouble(0.0);
         };
      };

     EmitInt(B.Entity.empty() ? 0 : static_cast<int>(B.Entity.size()));
     if (!F.Binary && !B.Entity.empty())
      S += "# Geometric entity indices\n";
     for (const int E : B.Entity)
      EmitInt(E);
     if (!F.Binary)
      S += "\n";

     if (F.Version == 2)
      { EmitInt(B.NUpDown);
        for (int np = 0; np < B.NUpDown; np++)
         { EmitInt(np);
           EmitInt(np + 4);
         };
      };
   };

  if (F.IncludeSecondMesh)
   { // a second Mesh object with different contents; the reader must
     // use the first one
     if (!F.Binary)
      { S += "\n# --------- Object 1 ----------\n\n0 0 1 \n4 Mesh # class\n";
        S += "4 # version\n3 # sdim\n1 # number of mesh vertices\n0 # lowest mesh vertex index\n";
        S += "\n# Mesh vertex coordinates\n9 9 9 \n\n1 # number of element types\n\n# Type #0\n\n3 tri # type name\n\n\n";
        S += "3 # number of vertices per element\n1 # number of elements\n# Elements\n0 0 0 \n\n0 # number of geometric entity indices\n";
      }
     else
      { AppendBinary<std::int32_t>(S, 0, false);
        AppendBinary<std::int32_t>(S, 0, false);
        AppendBinary<std::int32_t>(S, 1, false);
        AppendMPHBString(S, "Mesh");
        AppendBinary<std::int32_t>(S, 4, false);
        AppendBinary<std::int32_t>(S, 3, false);
        AppendBinary<std::int32_t>(S, 1, false);
        AppendBinary<std::int32_t>(S, 0, false);
        EmitDouble(9.0); EmitDouble(9.0); EmitDouble(9.0);
        AppendBinary<std::int32_t>(S, 1, false);
        AppendMPHBString(S, "tri");
        AppendBinary<std::int32_t>(S, 3, false);
        AppendBinary<std::int32_t>(S, 1, false);
        EmitInt(0); EmitInt(0); EmitInt(0);
        AppendBinary<std::int32_t>(S, 0, false);
      };
   };

  if (F.IncludeSelection)
   { if (!F.Binary)
      { S += "\n# --------- Object 9 ----------\n\n0 0 1 \n9 Selection # class\n";
        S += "0 # Version\n4 Name # Label\n5 mesh1 # Geometry/mesh tag\n3 # Dimension\n2 # Number of entities\n# Entities\n1 \n2 \n";
      }
     else
      { AppendBinary<std::int32_t>(S, 0, false);
        AppendBinary<std::int32_t>(S, 0, false);
        AppendBinary<std::int32_t>(S, 1, false);
        AppendMPHBString(S, "Selection");
        AppendBinary<std::int32_t>(S, 0, false);
        AppendMPHBString(S, "Name");
        AppendMPHBString(S, "mesh1");
        AppendBinary<std::int32_t>(S, 3, false);
        AppendBinary<std::int32_t>(S, 2, false);
        AppendBinary<std::int32_t>(S, 1, false);
        AppendBinary<std::int32_t>(S, 2, false);
      };
   };

  return S;
}

/* the unit PEC octahedron of tests/unit/Octahedron.msh (8 panels, 12
   edges, surface area 4*sqrt(3)) as a modern COMSOL Mesh object */
MPHFixture MakeMPHOctahedron(const std::vector<int> &EntityOfPanel = {})
{
  MPHFixture F;
  F.Vertices = { {1.0, 0.0, 0.0}, {-1.0, 0.0, 0.0}, {0.0, 1.0, 0.0},
                 {0.0, -1.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, 0.0, -1.0} };
  MPHFixtureBlock B;
  B.Name = "tri";
  B.NPE = 3;
  B.Conn = { 0, 2, 4,  2, 1, 4,  1, 3, 4,  3, 0, 4,
             2, 0, 5,  1, 2, 5,  3, 1, 5,  0, 3, 5 };
  B.Entity = EntityOfPanel;
  F.Blocks.push_back(std::move(B));
  return F;
}

/**********************************************************************************/
/* modern COMSOL text + binary formats: octahedron equivalence with the GMSH      */
/* path, real COMSOL fixtures, tag selection, quads, quadratic triangles, planar  */
/* meshes, Mesh version 2, classic-layout fallback, and error handling            */
/**********************************************************************************/
void TestComsolMPH()
{
  const double OctArea = 4.0 * std::sqrt(3.0);

  /* ---- synthetic text v4: same mesh as the GMSH v2 path ---- */
  MPHFixture OctText = MakeMPHOctahedron();
  {
    const TempFile TxtFile("test_mph_oct.mphtxt", EmitMPHFixture(OctText));
    const std::unique_ptr<RWGSurface> S(new RWGSurface(TxtFile.Str().c_str(), -1));
    CHECK(S->ErrMsg == nullptr);
    CHECK(S->NumPanels == 8);
    CHECK(S->NumEdges == 12);
    CHECK_NEAR(TotalSurfaceArea(*S), OctArea, 1.0e-12);

    /* cross-parser equality: GMSH v2, modern text, and modern binary
       must produce identical vertex coordinates and panel connectivity */
    const TempFile MshFile("test_mph_oct.msh",
      "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n6\n"
      "1  1.0  0.0  0.0\n2 -1.0  0.0  0.0\n3  0.0  1.0  0.0\n"
      "4  0.0 -1.0  0.0\n5  0.0  0.0  1.0\n6  0.0  0.0 -1.0\n$EndNodes\n"
      "$Elements\n8\n"
      "1 2 2 1 1 1 3 5\n2 2 2 1 1 3 2 5\n3 2 2 1 1 2 4 5\n4 2 2 1 1 4 1 5\n"
      "5 2 2 1 1 3 1 6\n6 2 2 1 1 2 3 6\n7 2 2 1 1 4 2 6\n8 2 2 1 1 1 4 6\n"
      "$EndElements\n");
    dVec VMsh, VMphTxt, VMphBin;
    iVec PMsh, PMphTxt, PMphBin;
    {
      ScopedFile F(MshFile.Str());
      CHECK(ParseGMSHFile(F.F, "oct.msh", -1, VMsh, PMsh) == nullptr);
    }
    {
      ScopedFile F(TxtFile.Str());
      CHECK(ParseComsolMeshFile(F.F, "oct.mphtxt", -1, VMphTxt, PMphTxt) == nullptr);
    }
    CHECK(VMsh == VMphTxt);
    CHECK(PMsh == PMphTxt);
    CHECK(VMphTxt.size() == 18);
    CHECK(PMphTxt.size() == 24);
  }

  /* ---- synthetic binary v4: identical results to the text parse ---- */
  {
    MPHFixture OctBin = MakeMPHOctahedron();
    OctBin.Binary = true;
    const TempFile BinFile("test_mph_oct.mphbin", EmitMPHFixture(OctBin));
    const std::unique_ptr<RWGSurface> S(new RWGSurface(BinFile.Str().c_str(), -1));
    CHECK(S->ErrMsg == nullptr);
    CHECK(S->NumPanels == 8);
    CHECK(S->NumEdges == 12);
    CHECK_NEAR(TotalSurfaceArea(*S), OctArea, 1.0e-12);

    dVec VTxt, VBin;
    iVec PTxt, PBin;
    {
      const TempFile TxtRef("test_mph_oct_ref.mphtxt", EmitMPHFixture(MakeMPHOctahedron()));
      ScopedFile FTxt(TxtRef.Str());
      CHECK(ParseComsolMeshFile(FTxt.F, "oct.mphtxt", -1, VTxt, PTxt) == nullptr);
    }
    {
      ScopedFile F(BinFile.Str());
      CHECK(ParseMPHBinFile(F.F, "oct.mphbin", -1, VBin, PBin) == nullptr);
    }
    CHECK(VTxt == VBin);
    CHECK(PTxt == PBin);
  }

  /* ---- MeshTag selection on a two-entity text + binary fixture ---- */
  {
    MPHFixture Two = MakeMPHOctahedron({0, 0, 0, 0, 1, 1, 1, 1});
    const TempFile TxtFile("test_mph_oct2.mphtxt", EmitMPHFixture(Two));
    Two.Binary = true;
    const TempFile BinFile("test_mph_oct2.mphbin", EmitMPHFixture(Two));

    const std::unique_ptr<RWGSurface> S0(new RWGSurface(TxtFile.Str().c_str(), 0));
    CHECK(S0->ErrMsg == nullptr);
    CHECK(S0->NumPanels == 4);
    const std::unique_ptr<RWGSurface> S1(new RWGSurface(TxtFile.Str().c_str(), 1));
    CHECK(S1->ErrMsg == nullptr);
    CHECK(S1->NumPanels == 4);
    CHECK_NEAR(TotalSurfaceArea(*S0), 0.5 * OctArea, 1.0e-12);
    CHECK_NEAR(TotalSurfaceArea(*S1), 0.5 * OctArea, 1.0e-12);
    const std::unique_ptr<RWGSurface> S7(new RWGSurface(TxtFile.Str().c_str(), 7));
    CHECK(S7->ErrMsg != nullptr);
    CHECK(std::strstr(S7->ErrMsg, "selects no elements") != nullptr);
    CHECK(std::strstr(S7->ErrMsg, "0 1") != nullptr);

    const std::unique_ptr<RWGSurface> SBin(new RWGSurface(BinFile.Str().c_str(), 1));
    CHECK(SBin->ErrMsg == nullptr);
    CHECK(SBin->NumPanels == 4);
  }

  /* ---- quads: tensor-order corner numbering, split into two triangles ---- */
  {
    MPHFixture F;
    F.Vertices = { {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0},
                   {1.0, 1.0, 0.0}, {2.0, 0.0, 0.0}, {2.0, 1.0, 0.0} };
    MPHFixtureBlock B;
    B.Name = "quad";
    B.NPE = 4;
    // corners in COMSOL tensor order (x fastest): ring is v0,v1,v3,v2
    B.Conn = { 0, 1, 2, 3,   1, 4, 3, 5 };
    F.Blocks.push_back(std::move(B));
    const TempFile FFile("test_mph_quad.mphtxt", EmitMPHFixture(F));
    const std::unique_ptr<RWGSurface> S(new RWGSurface(FFile.Str().c_str(), -1));
    CHECK(S->ErrMsg == nullptr);
    CHECK(S->NumPanels == 4);
    CHECK_NEAR(TotalSurfaceArea(*S), 2.0, 1.0e-12);
  }

  /* ---- quadratic triangle (tri2): corner nodes come first ---- */
  {
    MPHFixture F;
    F.Vertices = { {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0},
                   {0.5, 0.0, 0.0}, {0.0, 0.5, 0.0}, {0.5, 0.5, 0.0} };
    MPHFixtureBlock B;
    B.Name = "tri2";
    B.NPE = 6;
    B.Conn = { 0, 1, 2, 3, 4, 5 };
    F.Blocks.push_back(std::move(B));
    const TempFile FFile("test_mph_tri2.mphtxt", EmitMPHFixture(F));
    const std::unique_ptr<RWGSurface> S(new RWGSurface(FFile.Str().c_str(), -1));
    CHECK(S->ErrMsg == nullptr);
    CHECK(S->NumPanels == 1);
    CHECK_NEAR(TotalSurfaceArea(*S), 0.5, 1.0e-12);
  }

  /* ---- planar (sdim=2) mesh: embedded in the z=0 plane ---- */
  {
    MPHFixture F;
    F.SDim = 2;
    F.Vertices = { {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0} };
    MPHFixtureBlock B;
    B.Name = "tri";
    B.NPE = 3;
    B.Conn = { 0, 1, 2 };
    F.Blocks.push_back(std::move(B));
    const TempFile FFile("test_mph_2d.mphtxt", EmitMPHFixture(F));
    const std::unique_ptr<RWGSurface> S(new RWGSurface(FFile.Str().c_str(), -1));
    CHECK(S->ErrMsg == nullptr);
    CHECK(S->NumPanels == 1);
    CHECK_NEAR(TotalSurfaceArea(*S), 0.5, 1.0e-12);
    CHECK_NEAR(S->Vertices[2], 0.0, 0.0);
    CHECK_NEAR(S->Vertices[5], 0.0, 0.0);
    CHECK_NEAR(S->Vertices[8], 0.0, 0.0);
  }

  /* ---- Mesh version 2 (parameter values + up/down pairs) ---- */
  {
    MPHFixture V2 = MakeMPHOctahedron();
    V2.Version = 2;
    V2.Blocks[0].LocalNParam = 3;
    V2.Blocks[0].NumParams = 8;
    V2.Blocks[0].NUpDown = 4;
    const TempFile TxtFile("test_mph_v2.mphtxt", EmitMPHFixture(V2));
    const std::unique_ptr<RWGSurface> S(new RWGSurface(TxtFile.Str().c_str(), -1));
    CHECK(S->ErrMsg == nullptr);
    CHECK(S->NumPanels == 8);
    CHECK_NEAR(TotalSurfaceArea(*S), OctArea, 1.0e-12);

    V2.Binary = true;
    const TempFile BinFile("test_mph_v2.mphbin", EmitMPHFixture(V2));
    const std::unique_ptr<RWGSurface> SBin(new RWGSurface(BinFile.Str().c_str(), -1));
    CHECK(SBin->ErrMsg == nullptr);
    CHECK(SBin->NumPanels == 8);
    CHECK_NEAR(TotalSurfaceArea(*SBin), OctArea, 1.0e-12);
  }

  /* ---- lowest mesh vertex index 1 (1-based connectivity) ---- */
  {
    MPHFixture F = MakeMPHOctahedron();
    F.LowestIndex = 1;
    for (int &Node : F.Blocks[0].Conn)
     Node += 1;
    const TempFile FFile("test_mph_lowest1.mphtxt", EmitMPHFixture(F));
    const std::unique_ptr<RWGSurface> S(new RWGSurface(FFile.Str().c_str(), -1));
    CHECK(S->ErrMsg == nullptr);
    CHECK(S->NumPanels == 8);
    CHECK_NEAR(TotalSurfaceArea(*S), OctArea, 1.0e-12);
  }

  /* ---- multiple Mesh objects: the first one is used ---- */
  {
    MPHFixture F = MakeMPHOctahedron();
    F.IncludeSecondMesh = true;
    const TempFile TxtFile("test_mph_2obj.mphtxt", EmitMPHFixture(F));
    const std::unique_ptr<RWGSurface> S(new RWGSurface(TxtFile.Str().c_str(), -1));
    CHECK(S->ErrMsg == nullptr);
    CHECK(S->NumPanels == 8);
    F.Binary = true;
    const TempFile BinFile("test_mph_2obj.mphbin", EmitMPHFixture(F));
    const std::unique_ptr<RWGSurface> SBin(new RWGSurface(BinFile.Str().c_str(), -1));
    CHECK(SBin->ErrMsg == nullptr);
    CHECK(SBin->NumPanels == 8);
  }

  /* ---- Selection objects (before and after the Mesh object) ---- */
  {
    MPHFixture F = MakeMPHOctahedron();
    F.IncludeSelection = true;
    const TempFile TxtFile("test_mph_sel.mphtxt", EmitMPHFixture(F));
    const std::unique_ptr<RWGSurface> S(new RWGSurface(TxtFile.Str().c_str(), -1));
    CHECK(S->ErrMsg == nullptr);
    CHECK(S->NumPanels == 8);
    F.Binary = true;
    const TempFile BinFile("test_mph_sel.mphbin", EmitMPHFixture(F));
    const std::unique_ptr<RWGSurface> SBin(new RWGSurface(BinFile.Str().c_str(), -1));
    CHECK(SBin->ErrMsg == nullptr);
    CHECK(SBin->NumPanels == 8);
  }

  /* ---- real COMSOL-exported fixtures (deal.II test-suite copies) ---- */
  {
    const std::string DataDir = SCUFF_MPH_TEST_DATA_DIR;

    /* mesh_example_intro: 12 vertices; 13 tri + 5 quad elements ->
       13 + 2*5 = 23 panels via direct parse */
    {
      const std::string Path = DataDir + "/mesh_example_intro.mphtxt";
      ScopedFile F(Path);
      dVec V;
      iVec P;
      CHECK(ParseComsolMeshFile(F.F, Path.c_str(), -1, V, P) == nullptr);
      CHECK(V.size() == 36);
      CHECK(P.size() == 3 * 23);
      for (const int Index : P)
       CHECK(Index >= 0 && Index < 12);
    }

    /* the tet/prism-only example meshes have no surface elements */
    for (const char *Name : { "mesh_example_with_domain_geom_info.mphtxt",
                              "mesh_example_without_domain_geom_info.mphtxt" })
     {
       const std::string Path = DataDir + std::string("/") + Name;
       ScopedFile F(Path);
       dVec V;
       iVec P;
       char *ErrMsg = ParseComsolMeshFile(F.F, Path.c_str(), -1, V, P);
       CHECK(ErrMsg != nullptr);
       if (ErrMsg)
        { CHECK(std::strstr(ErrMsg, "no triangular or quadrilateral elements") != nullptr);
          CHECK(std::strstr(ErrMsg, "tet, prism") != nullptr);
          free(ErrMsg); // NOLINT(cppcoreguidelines-no-malloc,cppcoreguidelines-owning-memory) -- parser errors are vstrdup'd
        };
     };

    /* busbar: 510 boundary-triangle elements across 43 geometric entity
       indices; tag-selected groups are valid closed-manifold-free
       surface patches, the unselected merge is honestly non-manifold */
    {
      const std::string Path = DataDir + "/busbar_with_selections.mphtxt";
      ScopedFile F(Path);
      dVec V;
      iVec P;
      CHECK(ParseComsolMeshFile(F.F, Path.c_str(), -1, V, P) == nullptr);
      CHECK(V.size() == 3 * 232);
      CHECK(P.size() == 3 * 510);
      /* entity-index selection on real data */
      for (int Tag : { 0, 5, 17, 42 })
       { const std::unique_ptr<RWGSurface> S(new RWGSurface(Path.c_str(), Tag));
         CHECK(S->ErrMsg == nullptr);
         CHECK(S->NumPanels > 0);
         CHECK(TotalSurfaceArea(*S) > 0.0);
       };
      const std::unique_ptr<RWGSurface> SAll(new RWGSurface(Path.c_str(), -1));
      CHECK(SAll->ErrMsg != nullptr);
      CHECK(std::strstr(SAll->ErrMsg, "invalid mesh topology") != nullptr);
    }
  }

  /* ---- classic COMSOL export layout: fallback dispatch ---- */
  {
    const TempFile ClassicFile("test_mph_classic.mphtxt",
      "# classic COMSOL export\n"
      "6 # number of mesh points\n"
      "# Mesh point coordinates\n"
      "1.0 0.0 0.0 \n-1.0 0.0 0.0 \n0.0 1.0 0.0 \n"
      "0.0 -1.0 0.0 \n0.0 0.0 1.0 \n0.0 0.0 -1.0 \n"
      "3 # number of nodes per element\n"
      "8 # number of elements\n"
      "# Elements\n"
      "0 2 4 \n2 1 4 \n1 3 4 \n3 0 4 \n2 0 5 \n1 2 5 \n3 1 5 \n0 3 5 \n");
    const std::unique_ptr<RWGSurface> S(new RWGSurface(ClassicFile.Str().c_str(), -1));
    CHECK(S->ErrMsg == nullptr);
    CHECK(S->NumPanels == 8);
    CHECK_NEAR(TotalSurfaceArea(*S), OctArea, 1.0e-12);
  }

  /* ---- error cases ---- */
  {
    auto ExpectParseError = [](const std::string &Content, bool Binary,
                               const char *Needle)
     { const TempFile F("test_mph_err", Content);
       dVec V;
       iVec P;
       char *ErrMsg = nullptr;
       if (Binary)
        { ScopedFile SF(F.Str());
          ErrMsg = ParseMPHBinFile(SF.F, "err.mphbin", -1, V, P);
        }
       else
        { ScopedFile SF(F.Str());
          ErrMsg = ParseComsolMeshFile(SF.F, "err.mphtxt", -1, V, P);
        };
       CHECK(ErrMsg != nullptr);
       if (ErrMsg)
        { if (std::strstr(ErrMsg, Needle) == nullptr)
           std::fprintf(stderr, "unexpected parse error: %s\n", ErrMsg);
          CHECK(std::strstr(ErrMsg, Needle) != nullptr);
          free(ErrMsg); // NOLINT(cppcoreguidelines-no-malloc,cppcoreguidelines-owning-memory)
        };
     };

    /* empty file / pure garbage */
    ExpectParseError("", false, "not recognizable as a modern COMSOL mesh file");
    ExpectParseError("hello world\n", false, "not recognizable as a modern COMSOL mesh file");

    /* version header but no Mesh object */
    MPHFixture F = MakeMPHOctahedron();
    {
      std::string Stub = EmitMPHFixture(F);
      const std::size_t CoordPos = Stub.find("# Mesh vertex coordinates");
      CHECK(CoordPos != std::string::npos);
      if (CoordPos != std::string::npos)
       ExpectParseError(Stub.substr(0, CoordPos + 30), false, "mesh vertex coordinates");
      F.Binary = true;
      std::string BinStub = EmitMPHFixture(F);
      BinStub = BinStub.substr(0, 100);
      ExpectParseError(BinStub, true, "");
    }

    /* unsupported Mesh object version and space dimension */
    {
      MPHFixture Bad = MakeMPHOctahedron();
      Bad.Version = 3;
      ExpectParseError(EmitMPHFixture(Bad), false, "unsupported Mesh object version");
      Bad = MakeMPHOctahedron();
      Bad.SDim = 4;
      ExpectParseError(EmitMPHFixture(Bad), false, "space dimension");
      Bad = MakeMPHOctahedron();
      Bad.Binary = true;
      Bad.Version = 7;
      ExpectParseError(EmitMPHFixture(Bad), true, "unsupported Mesh object version");
    }

    /* out-of-range vertex reference */
    {
      MPHFixture Bad = MakeMPHOctahedron();
      Bad.Blocks[0].Conn[0] = 99;
      ExpectParseError(EmitMPHFixture(Bad), false, "outside the mesh");
      Bad.Binary = true;
      ExpectParseError(EmitMPHFixture(Bad), true, "outside the mesh");
    }

    /* malformed object header and unknown object class */
    {
      std::string Stub = EmitMPHFixture(MakeMPHOctahedron());
      // replace the object header line "0 0 1 " with "0 0 2 "
      const std::size_t Pos = Stub.find("0 0 1 ");
      CHECK(Pos != std::string::npos);
      if (Pos != std::string::npos)
       { Stub.replace(Pos, 6, "0 0 2 ");
         ExpectParseError(Stub, false, "malformed object header");
       };
    }
    {
      std::string Stub = EmitMPHFixture(MakeMPHOctahedron());
      const std::size_t Pos = Stub.find("4 Mesh # class");
      CHECK(Pos != std::string::npos);
      if (Pos != std::string::npos)
       { Stub.replace(Pos, 14, "6 Geom3 # class");
         ExpectParseError(Stub, false, "unsupported object class");
       };
    }

    /* partial geometric entity index list */
    {
      MPHFixture Bad = MakeMPHOctahedron({0, 0, 0, 0, 0, 0, 0, 0});
      Bad.Blocks[0].Entity.pop_back();   // 7 indices for 8 elements
      ExpectParseError(EmitMPHFixture(Bad), false,
                       "invalid number of geometric entity indices");
    }

    /* Selection-only file: no Mesh object */
    {
      MPHFixture SelOnly;
      SelOnly.OmitMesh = true;
      SelOnly.IncludeSelection = true;
      ExpectParseError(EmitMPHFixture(SelOnly), false, "before any Mesh object");
      SelOnly.Binary = true;
      ExpectParseError(EmitMPHFixture(SelOnly), true, "before any Mesh object");
    }
  }
}

}

int main()
{
  TestComsolMPH();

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
