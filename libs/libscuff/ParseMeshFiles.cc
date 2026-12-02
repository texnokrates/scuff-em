/* Copyright (C) 2005-2011 M. T. Homer Reid
 * Copyright (C) 2026 M. Nečada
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
 * ParseMeshFiles.cc -- native mesh parsers for GMSH (.msh v1, v2, v4.0-4.2
 *                      ASCII and binary) and COMSOL (.mphtxt) files.
 *
 * homer reid    -- 3/2007
 */

#include "ParseMeshFiles.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <string_view>
#include <system_error>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace scuff {

namespace {

constexpr int TYPE_TRIANGLE = 2;
constexpr int TYPE_POINT = 15;

constexpr int FORMAT_GMSH1 = 1;
constexpr int FORMAT_GMSH2 = 2;
constexpr int FORMAT_GMSH4 = 4;

// Vertices whose pairwise separation is less than WELD_RELTOL times the
// diagonal of the mesh bounding box are considered equivalent and welded
// together. The tolerance is deliberately relative to the mesh size: a
// hard-coded absolute tolerance (the historical behavior, 1.0e-6 in
// mesh-file length units) silently welded essentially all vertices of
// any mesh whose coordinates are not written in scuff-em's default
// length unit of microns.
constexpr double WELD_RELTOL = 1.0e-6;

constexpr std::size_t MAX_DENSE_TAG_TABLE = 100'000'000ULL;

// Read an arbitrarily long line from Fp, stripping trailing CR/LF.
// Returns false on immediate EOF.
bool ReadLine(FILE *Fp, std::string &Out, int &LineNum)
{
  Out.clear();
  std::array<char, 512> Buf{};
  bool GotAny = false;
  while (std::fgets(Buf.data(), static_cast<int>(Buf.size()), Fp) != nullptr)
   { GotAny = true;
     Out.append(Buf.data());
     if (!Out.empty() && Out.back() == '\n')
      break;
   }
  if (!GotAny)
   return false;
  ++LineNum;
  while (!Out.empty() && (Out.back() == '\n' || Out.back() == '\r'))
   Out.pop_back();
  return true;
}

std::string TrimWhitespace(std::string_view Input)
{
  const std::size_t First = Input.find_first_not_of(" \t\r\n");
  if (First == std::string_view::npos)
   return {};
  const std::size_t Last = Input.find_last_not_of(" \t\r\n");
  return std::string(Input.substr(First, Last - First + 1));
}

template <typename IntT>
bool ParseIntegerToken(std::string_view Tok, IntT &Out)
{
  if (Tok.empty())
   return false;
  if (Tok.front() == '+')
   Tok.remove_prefix(1);
  if (Tok.empty())
   return false;
  const char *Begin = Tok.data();
  const char *End = Begin + Tok.size();
  const auto Res = std::from_chars(Begin, End, Out);
  return Res.ec == std::errc{} && Res.ptr == End;
}

bool ParseDoubleToken(std::string_view Tok, double &Out)
{
  if (Tok.empty())
   return false;
  if (Tok.front() == '+')
   Tok.remove_prefix(1);
  if (Tok.empty())
   return false;
  const char *Begin = Tok.data();
  const char *End = Begin + Tok.size();
  const auto Res = std::from_chars(Begin, End, Out);
  return Res.ec == std::errc{} && Res.ptr == End;
}

// Lightweight whitespace-delimited token scanner over a single line.
class LineScanner {
 public:
  explicit LineScanner(std::string_view Line) : View(Line) {}

  bool NextToken(std::string_view &Out)
  {
    const std::size_t Start = View.find_first_not_of(" \t\r\n", Pos);
    if (Start == std::string_view::npos)
     { Pos = View.size();
       return false;
     }
    const std::size_t End = View.find_first_of(" \t\r\n", Start);
    if (End == std::string_view::npos)
     { Out = View.substr(Start);
       Pos = View.size();
     }
    else
     { Out = View.substr(Start, End - Start);
       Pos = End;
     }
    return true;
  }

  template <typename IntT>
  bool ReadInt(IntT &Out)
  {
    std::string_view Tok;
    return NextToken(Tok) && ParseIntegerToken(Tok, Out);
  }

  bool ReadDouble(double &Out)
  {
    std::string_view Tok;
    return NextToken(Tok) && ParseDoubleToken(Tok, Out);
  }

 private:
  std::string_view View;
  std::size_t Pos = 0;
};

// Read the next whitespace-delimited ASCII token from Fp without consuming
// trailing whitespace past the token (the delimiter character is pushed back
// so subsequent ReadLine calls observe the newline).
bool ReadAsciiToken(FILE *Fp, std::string &Out)
{
  Out.clear();
  int Ch = 0;
  while ((Ch = std::fgetc(Fp)) != EOF)
   { if (std::isspace(static_cast<unsigned char>(Ch)) == 0)
      break;
   }
  if (Ch == EOF)
   return false;
  Out.push_back(static_cast<char>(Ch));
  while ((Ch = std::fgetc(Fp)) != EOF)
   { if (std::isspace(static_cast<unsigned char>(Ch)) != 0)
      { std::ungetc(Ch, Fp);
        break;
      }
     Out.push_back(static_cast<char>(Ch));
   }
  return true;
}

// Number of nodes per standard GMSH element type (Gmsh src/common/GmshDefines.h),
// or -1 for unknown / variable-length (polytope) element types.
constexpr std::array<int, 141> MakeGmshElementNodeCounts()
{
  std::array<int, 141> T{};
  T.fill(-1);
  T[1] = 2;     // 2-node line
  T[2] = 3;     // 3-node triangle
  T[3] = 4;     // 4-node quad
  T[4] = 4;     // 4-node tet
  T[5] = 8;     // 8-node hex
  T[6] = 6;     // 6-node prism
  T[7] = 5;     // 5-node pyramid
  T[8] = 3;     // 3-node 2nd-order line
  T[9] = 6;     // 6-node 2nd-order triangle
  T[10] = 9;    // 9-node 2nd-order quad
  T[11] = 10;   // 10-node 2nd-order tet
  T[12] = 27;   // 27-node 2nd-order hex
  T[13] = 18;   // 18-node 2nd-order prism
  T[14] = 14;   // 14-node 2nd-order pyramid
  T[15] = 1;    // 1-node point
  T[16] = 8;    // 8-node 2nd-order serendipity quad
  T[17] = 20;   // 20-node 2nd-order serendipity hex
  T[18] = 15;   // 15-node 2nd-order serendipity prism
  T[19] = 13;   // 13-node 2nd-order serendipity pyramid
  T[20] = 9;    // 9-node 3rd-order incomplete triangle
  T[21] = 10;   // 10-node 3rd-order triangle
  T[22] = 12;   // 12-node 4th-order incomplete triangle
  T[23] = 15;   // 15-node 4th-order triangle
  T[24] = 15;   // 15-node 5th-order incomplete triangle
  T[25] = 21;   // 21-node 5th-order triangle
  T[26] = 4;    // 4-node 3rd-order line
  T[27] = 5;    // 5-node 4th-order line
  T[28] = 6;    // 6-node 5th-order line
  T[29] = 20;   // 20-node 3rd-order tet
  T[30] = 35;   // 35-node 4th-order tet
  T[31] = 56;   // 56-node 5th-order tet
  T[32] = 22;   // 22-node 3rd-order incomplete tet
  T[33] = 28;   // 28-node 4th-order incomplete tet
  T[36] = 16;   // 16-node 3rd-order quad
  T[37] = 25;   // 25-node 4th-order quad
  T[38] = 36;   // 36-node 5th-order quad
  T[39] = 12;   // 12-node 3rd-order incomplete quad
  T[40] = 16;   // 16-node 4th-order incomplete quad
  T[41] = 20;   // 20-node 5th-order incomplete quad
  T[42] = 28;   // 28-node 6th-order triangle
  T[43] = 36;   // 36-node 7th-order triangle
  T[44] = 45;   // 45-node 8th-order triangle
  T[45] = 55;   // 55-node 9th-order triangle
  T[46] = 66;   // 66-node 10th-order triangle
  T[47] = 49;   // 49-node 6th-order quad
  T[48] = 64;   // 64-node 7th-order quad
  T[49] = 81;   // 81-node 8th-order quad
  T[50] = 100;  // 100-node 9th-order quad
  T[51] = 121;  // 121-node 10th-order quad
  T[52] = 18;   // 18-node 6th-order incomplete triangle
  T[53] = 21;   // 21-node 7th-order incomplete triangle
  T[54] = 24;   // 24-node 8th-order incomplete triangle
  T[55] = 27;   // 27-node 9th-order incomplete triangle
  T[56] = 30;   // 30-node 10th-order incomplete triangle
  T[57] = 24;   // 24-node 6th-order incomplete quad
  T[58] = 28;   // 28-node 7th-order incomplete quad
  T[59] = 32;   // 32-node 8th-order incomplete quad
  T[60] = 36;   // 36-node 9th-order incomplete quad
  T[61] = 40;   // 40-node 10th-order incomplete quad
  T[62] = 7;    // 7-node 6th-order line
  T[63] = 8;    // 8-node 7th-order line
  T[64] = 9;    // 9-node 8th-order line
  T[65] = 10;   // 10-node 9th-order line
  T[66] = 11;   // 11-node 10th-order line
  T[71] = 84;   // 84-node 6th-order tet
  T[72] = 120;  // 120-node 7th-order tet
  T[73] = 165;  // 165-node 8th-order tet
  T[74] = 220;  // 220-node 9th-order tet
  T[75] = 286;  // 286-node 10th-order tet
  T[79] = 34;   // 34-node 5th-order incomplete tet
  T[80] = 40;   // 40-node 6th-order incomplete tet
  T[81] = 46;   // 46-node 7th-order incomplete tet
  T[82] = 52;   // 52-node 8th-order incomplete tet
  T[83] = 58;   // 58-node 9th-order incomplete tet
  T[84] = 1;    // 1-node 0th-order line
  T[85] = 1;    // 1-node 0th-order triangle
  T[86] = 1;    // 1-node 0th-order quad
  T[87] = 1;    // 1-node 0th-order tet
  T[88] = 1;    // 1-node 0th-order hex
  T[89] = 1;    // 1-node 0th-order prism
  T[90] = 40;   // 40-node 3rd-order prism
  T[91] = 75;   // 75-node 4th-order prism
  T[92] = 64;   // 64-node 3rd-order hex
  T[93] = 125;  // 125-node 4th-order hex
  T[94] = 216;  // 216-node 5th-order hex
  T[95] = 343;  // 343-node 6th-order hex
  T[96] = 512;  // 512-node 7th-order hex
  T[97] = 729;  // 729-node 8th-order hex
  T[98] = 1000; // 1000-node 9th-order hex
  T[99] = 32;   // 32-node 3rd-order incomplete hex
  T[100] = 44;  // 44-node 4th-order incomplete hex
  T[101] = 56;  // 56-node 5th-order incomplete hex
  T[102] = 68;  // 68-node 6th-order incomplete hex
  T[103] = 80;  // 80-node 7th-order incomplete hex
  T[104] = 92;  // 92-node 8th-order incomplete hex
  T[105] = 104; // 104-node 9th-order incomplete hex
  T[106] = 126; // 126-node 5th-order prism
  T[107] = 196; // 196-node 6th-order prism
  T[108] = 288; // 288-node 7th-order prism
  T[109] = 405; // 405-node 8th-order prism
  T[110] = 550; // 550-node 9th-order prism
  T[111] = 24;  // 24-node 3rd-order incomplete prism
  T[112] = 33;  // 33-node 4th-order incomplete prism
  T[113] = 42;  // 42-node 5th-order incomplete prism
  T[114] = 51;  // 51-node 6th-order incomplete prism
  T[115] = 60;  // 60-node 7th-order incomplete prism
  T[116] = 69;  // 69-node 8th-order incomplete prism
  T[117] = 78;  // 78-node 9th-order incomplete prism
  T[118] = 30;  // 30-node 3rd-order pyramid
  T[119] = 55;  // 55-node 4th-order pyramid
  T[120] = 91;  // 91-node 5th-order pyramid
  T[121] = 140; // 140-node 6th-order pyramid
  T[122] = 204; // 204-node 7th-order pyramid
  T[123] = 285; // 285-node 8th-order pyramid
  T[124] = 385; // 385-node 9th-order pyramid
  T[125] = 21;  // 21-node 3rd-order incomplete pyramid
  T[126] = 29;  // 29-node 4th-order incomplete pyramid
  T[127] = 37;  // 37-node 5th-order incomplete pyramid
  T[128] = 45;  // 45-node 6th-order incomplete pyramid
  T[129] = 53;  // 53-node 7th-order incomplete pyramid
  T[130] = 61;  // 61-node 8th-order incomplete pyramid
  T[131] = 69;  // 69-node 9th-order incomplete pyramid
  T[132] = 1;   // 1-node 0th-order pyramid
  T[137] = 16;  // 16-node tet
  T[138] = 4;   // 4-node mini triangle
  T[139] = 5;   // 5-node mini tet
  T[140] = 4;   // 4-node trihedron
  return T;
}

int GmshElementNumNodes(int ElementType)
{
  static constexpr auto Table = MakeGmshElementNodeCounts();
  if (ElementType < 0 || static_cast<std::size_t>(ElementType) >= Table.size())
   return -1;
  return Table[static_cast<std::size_t>(ElementType)];
}

template <typename T>
T SwapEndian(T Value)
{
  std::array<std::byte, sizeof(T)> Bytes{};
  std::memcpy(Bytes.data(), &Value, sizeof(T));
  std::reverse(Bytes.begin(), Bytes.end());
  T Swapped{};
  std::memcpy(&Swapped, Bytes.data(), sizeof(T));
  return Swapped;
}

// Helper for streaming ASCII and binary primitives from MSH v4 files.
class Msh4Reader {
 public:
  Msh4Reader(FILE *FpIn, const char *FileNameIn, int &LineNumIn,
             int MinorVersionIn, bool BinaryIn, bool SwapBytesIn, int DataSizeIn)
    : Fp(FpIn), FileName(FileNameIn), LineNum(LineNumIn),
      MinorVersion(MinorVersionIn), Binary(BinaryIn),
      SwapBytes(SwapBytesIn), DataSize(DataSizeIn)
  {}

  bool ReadInt(int &Out)
  {
    if (Binary)
     { std::int32_t Raw = 0;
       if (std::fread(&Raw, sizeof(Raw), 1, Fp) != 1)
        return false;
       if (SwapBytes)
        Raw = SwapEndian(Raw);
       Out = static_cast<int>(Raw);
       return true;
     }
    return ReadAsciiToken(Fp, TokenBuf) && ParseIntegerToken(TokenBuf, Out);
  }

  bool ReadSizeT(std::size_t &Out)
  {
    if (Binary)
     { if (DataSize == 8)
        { std::uint64_t Raw = 0;
          if (std::fread(&Raw, sizeof(Raw), 1, Fp) != 1)
           return false;
          if (SwapBytes)
           Raw = SwapEndian(Raw);
          Out = static_cast<std::size_t>(Raw);
          return true;
        }
       std::uint32_t Raw = 0;
       if (std::fread(&Raw, sizeof(Raw), 1, Fp) != 1)
        return false;
       if (SwapBytes)
        Raw = SwapEndian(Raw);
       Out = static_cast<std::size_t>(Raw);
       return true;
     }
    return ReadAsciiToken(Fp, TokenBuf) && ParseIntegerToken(TokenBuf, Out);
  }

  bool ReadDouble(double &Out)
  {
    if (Binary)
     { double Raw = 0.0;
       if (std::fread(&Raw, sizeof(Raw), 1, Fp) != 1)
        return false;
       if (SwapBytes)
        Raw = SwapEndian(Raw);
       Out = Raw;
       return true;
     }
    return ReadAsciiToken(Fp, TokenBuf) && ParseDoubleToken(TokenBuf, Out);
  }

  bool SkipInts(std::size_t Count)
  {
    if (Count == 0)
     return true;
    if (Binary)
     return SkipBytes(Count * sizeof(std::int32_t));
    int Dummy = 0;
    for (std::size_t i = 0; i < Count; ++i)
     if (!ReadInt(Dummy))
      return false;
    return true;
  }

  bool SkipSizeTs(std::size_t Count)
  {
    if (Count == 0)
     return true;
    if (Binary)
     return SkipBytes(Count * static_cast<std::size_t>(DataSize));
    std::size_t Dummy = 0;
    for (std::size_t i = 0; i < Count; ++i)
     if (!ReadSizeT(Dummy))
      return false;
    return true;
  }

  bool SkipDoubles(std::size_t Count)
  {
    if (Count == 0)
     return true;
    if (Binary)
     return SkipBytes(Count * sizeof(double));
    double Dummy = 0.0;
    for (std::size_t i = 0; i < Count; ++i)
     if (!ReadDouble(Dummy))
      return false;
    return true;
  }

  bool ReadSizeTArray(std::vector<std::size_t> &Out, std::size_t Count)
  {
    Out.resize(Count);
    if (Count == 0)
     return true;
    if (Binary && static_cast<std::size_t>(DataSize) == sizeof(std::size_t))
     { if (std::fread(Out.data(), sizeof(std::size_t), Count, Fp) != Count)
        return false;
       if (SwapBytes)
        for (std::size_t &V : Out)
         V = SwapEndian(V);
       return true;
     }
    for (std::size_t i = 0; i < Count; ++i)
     if (!ReadSizeT(Out[i]))
      return false;
    return true;
  }

  bool ReadDoubleArray(std::vector<double> &Out, std::size_t Count)
  {
    Out.resize(Count);
    if (Count == 0)
     return true;
    if (Binary)
     { if (std::fread(Out.data(), sizeof(double), Count, Fp) != Count)
        return false;
       if (SwapBytes)
        for (double &V : Out)
         V = SwapEndian(V);
       return true;
     }
    for (std::size_t i = 0; i < Count; ++i)
     if (!ReadDouble(Out[i]))
      return false;
    return true;
  }

  // Consume any trailing blank/newline bytes left after a section's payload
  // and verify that the next non-empty line equals EndKeyword.
  bool ExpectEndSection(const std::string &EndKeyword)
  {
    std::string Line;
    while (ReadLine(Fp, Line, LineNum))
     { const std::string Trimmed = TrimWhitespace(Line);
       if (Trimmed.empty())
        continue;
       return Trimmed == EndKeyword;
     }
    return false;
  }

  // Skip an ignored section up to and including its closing EndKeyword line.
  bool SkipUnknownSection(const std::string &EndKeyword, bool ForceAscii)
  {
    if (!Binary || ForceAscii)
     { std::string Line;
       while (ReadLine(Fp, Line, LineNum))
        if (TrimWhitespace(Line) == EndKeyword)
         return true;
       return false;
     }

    // Binary unknown section: scan byte-by-byte for EndKeyword starting at
    // byte 0 of the section or immediately after '\n', followed by '\r', '\n',
    // or EOF. Works even if binary data contains embedded NUL bytes.
    bool AtLineStart = true;
    std::size_t MatchPos = 0;
    int Ch = 0;
    while ((Ch = std::fgetc(Fp)) != EOF)
     { const char C = static_cast<char>(Ch);
       if (MatchPos == EndKeyword.size())
        { if (C == '\n')
           { ++LineNum;
             return true;
           }
          if (C == '\r')
           { const int Next = std::fgetc(Fp);
             if (Next != '\n' && Next != EOF)
              std::ungetc(Next, Fp);
             ++LineNum;
             return true;
           }
          // False prefix match (e.g. $EndFooBar vs $EndFoo).
          MatchPos = 0;
          AtLineStart = false;
        }

       if (MatchPos > 0)
        { if (C == EndKeyword[MatchPos])
           ++MatchPos;
          else
           { MatchPos = 0;
             AtLineStart = (C == '\n');
             if (C == '\n')
              ++LineNum;
           }
        }
       else if (AtLineStart && C == EndKeyword[0])
        { MatchPos = 1;
          AtLineStart = false;
        }
       else
        { AtLineStart = (C == '\n');
          if (C == '\n')
           ++LineNum;
        }
     }
    return MatchPos == EndKeyword.size();
  }

  [[nodiscard]] FILE *Stream() const { return Fp; }
  [[nodiscard]] const char *Path() const { return FileName; }
  [[nodiscard]] int Line() const { return LineNum; }
  [[nodiscard]] int Minor() const { return MinorVersion; }
  [[nodiscard]] bool IsBinary() const { return Binary; }

 private:
  bool SkipBytes(std::size_t NumBytes)
  {
    std::array<char, 4096> Scratch{};
    std::size_t Remaining = NumBytes;
    while (Remaining > 0)
     { const std::size_t Chunk = std::min(Remaining, Scratch.size());
       if (std::fread(Scratch.data(), 1, Chunk, Fp) != Chunk)
        return false;
       Remaining -= Chunk;
     }
    return true;
  }

  FILE *Fp = nullptr;
  const char *FileName = nullptr;
  int &LineNum;
  int MinorVersion = 1;
  bool Binary = false;
  bool SwapBytes = false;
  int DataSize = 8;
  std::string TokenBuf{};
};

char *ParseGMSH12(FILE *MeshFile, const char *FileName, int MeshTag,
                  int WhichMeshFormat, int LineNum,
                  dVec &VertexCoordinates, iVec &PanelVertexIndices)
{
  std::string Line;
  if (WhichMeshFormat == FORMAT_GMSH2)
   { bool NodesKeywordFound = false;
     while (!NodesKeywordFound)
      { if (!ReadLine(MeshFile, Line, LineNum))
         return vstrdup("%s:%i: failed to find $Nodes keyword", FileName, LineNum);
        if (TrimWhitespace(Line) == "$Nodes")
         NodesKeywordFound = true;
      }
   }

  if (!ReadLine(MeshFile, Line, LineNum))
   return vstrdup("%s:%i: invalid number of nodes", FileName, LineNum);
  long long NumNodesLL = 0;
  { LineScanner Sc(Line);
    if (!Sc.ReadInt(NumNodesLL) || NumNodesLL <= 0)
     return vstrdup("%s:%i: invalid number of nodes", FileName, LineNum);
  }
  const auto NumNodes = static_cast<std::size_t>(NumNodesLL);

  /*------------------------------------------------------------*/
  /* Read vertices (nodes) and build tag -> 0-based index table */
  /*------------------------------------------------------------*/
  VertexCoordinates.clear();
  VertexCoordinates.reserve(3 * NumNodes);
  NodeTagTable NodeMap;
  NodeMap.Reserve(NumNodes, NumNodes);

  for (std::size_t nn = 0; nn < NumNodes; ++nn)
   { if (!ReadLine(MeshFile, Line, LineNum))
      return vstrdup("%s:%i: too few nodes", FileName, LineNum);
     std::size_t NodeTag = 0;
     std::array<double, 3> V{};
     LineScanner Sc(Line);
     if (!Sc.ReadInt(NodeTag) || !Sc.ReadDouble(V[0])
         || !Sc.ReadDouble(V[1]) || !Sc.ReadDouble(V[2]))
      return vstrdup("%s:%i: invalid node specification", FileName, LineNum);
     VertexCoordinates.push_back(V[0]);
     VertexCoordinates.push_back(V[1]);
     VertexCoordinates.push_back(V[2]);
     NodeMap.Insert(NodeTag, static_cast<int>(nn));
   }

  const std::vector<int> WeldMap = PostProcessMeshVertices(VertexCoordinates, FileName);

  /*------------------------------------------------------------*/
  /* Confirm end-of-nodes and start-of-elements keywords        */
  /*------------------------------------------------------------*/
  if (!ReadLine(MeshFile, Line, LineNum))
   return vstrdup("%s: bad file format (nodes section not terminated)", FileName);
  const char *ExpectedEndNodes = (WhichMeshFormat == FORMAT_GMSH1) ? "$ENDNOD" : "$EndNodes";
  if (TrimWhitespace(Line) != ExpectedEndNodes)
   return vstrdup("%s:%i: unexpected keyword (expected %s)", FileName, LineNum, ExpectedEndNodes);

  if (!ReadLine(MeshFile, Line, LineNum))
   return vstrdup("%s: bad file format (elements section not initiated)", FileName);
  const char *ExpectedStartElms = (WhichMeshFormat == FORMAT_GMSH1) ? "$ELM" : "$Elements";
  if (TrimWhitespace(Line) != ExpectedStartElms)
   return vstrdup("%s:%i: unexpected keyword (expected %s)", FileName, LineNum, ExpectedStartElms);

  if (!ReadLine(MeshFile, Line, LineNum))
   return vstrdup("%s: bad file format (invalid number of elements)", FileName);
  long long NumElementsLL = 0;
  { LineScanner Sc(Line);
    if (!Sc.ReadInt(NumElementsLL) || NumElementsLL < 0)
     return vstrdup("%s:%i: invalid number of elements", FileName, LineNum);
  }
  const auto NumElements = static_cast<std::size_t>(NumElementsLL);

  /*------------------------------------------------------------*/
  /* Read element lines and collect matching 3-node triangles   */
  /*------------------------------------------------------------*/
  PanelVertexIndices.clear();
  for (std::size_t ne = 0; ne < NumElements; ++ne)
   { if (!ReadLine(MeshFile, Line, LineNum))
      return vstrdup("%s:%i: too few elements in input file", FileName, LineNum);

     std::array<std::size_t, 3> VI{};
     int ElType = 0;
     int RegPhys = 0;
     LineScanner Sc(Line);
     if (WhichMeshFormat == FORMAT_GMSH1)
      { std::size_t ElNum = 0;
        int RegElem = 0;
        int NodeCnt = 0;
        if (!Sc.ReadInt(ElNum) || !Sc.ReadInt(ElType) || !Sc.ReadInt(RegPhys)
            || !Sc.ReadInt(RegElem) || !Sc.ReadInt(NodeCnt))
         return vstrdup("%s:%i: invalid element specification", FileName, LineNum);
        if (ElType == TYPE_TRIANGLE)
         { if (!Sc.ReadInt(VI[0]) || !Sc.ReadInt(VI[1]) || !Sc.ReadInt(VI[2]))
            return vstrdup("%s:%i: invalid triangle element specification", FileName, LineNum);
         }
      }
     else
      { std::size_t ElNum = 0;
        int nTags = 0;
        if (!Sc.ReadInt(ElNum) || !Sc.ReadInt(ElType) || !Sc.ReadInt(nTags) || nTags < 0)
         return vstrdup("%s:%i: invalid element specification", FileName, LineNum);

        // First tag (when present) is the physical entity tag.
        if (nTags == 0)
         { RegPhys = 0;
         }
        else
         { if (!Sc.ReadInt(RegPhys))
            return vstrdup("%s:%i: invalid element tag specification", FileName, LineNum);
           int iDummy = 0;
           for (int nt = 1; nt < nTags; ++nt)
            if (!Sc.ReadInt(iDummy))
             return vstrdup("%s:%i: invalid element tag specification", FileName, LineNum);
         }

        if (ElType == TYPE_TRIANGLE)
         { if (!Sc.ReadInt(VI[0]) || !Sc.ReadInt(VI[1]) || !Sc.ReadInt(VI[2]))
            return vstrdup("%s:%i: invalid element specification", FileName, LineNum);
         }
        else if (ElType == TYPE_POINT)
         { if (!Sc.ReadInt(VI[0]))
            return vstrdup("%s:%i: invalid element specification", FileName, LineNum);
         }
      }

     if (ElType == TYPE_TRIANGLE && ((MeshTag == -1) || (MeshTag == RegPhys)))
      { for (std::size_t k = 0; k < 3; ++k)
         { const int DenseIdx = NodeMap.Lookup(VI[k]);
           if (DenseIdx < 0)
            return vstrdup("%s:%i: triangle references undefined node tag %zu",
                           FileName, LineNum, VI[k]);
           PanelVertexIndices.push_back(WeldMap[static_cast<std::size_t>(DenseIdx)]);
         }
      }
   }

  return nullptr;
}

char *ParseMSH4EntitiesSection(Msh4Reader &R, bool Partitioned,
                               std::unordered_map<int, std::vector<int>> &SurfacePhysicalTags,
                               std::unordered_set<int> &GhostEntityTags)
{
  const char *SectionName = Partitioned ? "$PartitionedEntities" : "$Entities";
  const char *EndKeyword = Partitioned ? "$EndPartitionedEntities" : "$EndEntities";

  if (Partitioned)
   { std::size_t NumPartitions = 0;
     std::size_t NumGhostEntities = 0;
     if (!R.ReadSizeT(NumPartitions) || !R.ReadSizeT(NumGhostEntities))
      return vstrdup("%s: truncated %s header", R.Path(), SectionName);
     for (std::size_t g = 0; g < NumGhostEntities; ++g)
      { int GhostTag = 0;
        int GhostPart = 0;
        if (!R.ReadInt(GhostTag) || !R.ReadInt(GhostPart))
         return vstrdup("%s: truncated ghost entity list in %s", R.Path(), SectionName);
        GhostEntityTags.insert(GhostTag);
      }
   }

  std::array<std::size_t, 4> NumEntities{};
  for (int Dim = 0; Dim < 4; ++Dim)
   if (!R.ReadSizeT(NumEntities[static_cast<std::size_t>(Dim)]))
    return vstrdup("%s: truncated entity counts in %s", R.Path(), SectionName);

  for (int Dim = 0; Dim < 4; ++Dim)
   { const std::size_t Count = NumEntities[static_cast<std::size_t>(Dim)];
     for (std::size_t i = 0; i < Count; ++i)
      { int EntityTag = 0;
        if (!R.ReadInt(EntityTag))
         return vstrdup("%s: truncated entity tag in %s", R.Path(), SectionName);

        int ParentDim = 0;
        int ParentTag = 0;
        if (Partitioned)
         { std::size_t NumPart = 0;
           if (!R.ReadInt(ParentDim) || !R.ReadInt(ParentTag) || !R.ReadSizeT(NumPart))
            return vstrdup("%s: truncated partition header in %s", R.Path(), SectionName);
           if (!R.SkipInts(NumPart))
            return vstrdup("%s: truncated partition list in %s", R.Path(), SectionName);
         }

        // Points have 6 bbox doubles in MSH 4.0 and 3 coords (X,Y,Z) in MSH 4.1+.
        const std::size_t NumGeomDoubles = (Dim == 0 && R.Minor() >= 1) ? 3 : 6;
        if (!R.SkipDoubles(NumGeomDoubles))
         return vstrdup("%s: truncated entity coordinates in %s", R.Path(), SectionName);

        std::size_t NumPhysTags = 0;
        if (!R.ReadSizeT(NumPhysTags))
         return vstrdup("%s: truncated physical tag count in %s", R.Path(), SectionName);

        if (Dim == 2)
         { auto &PhysList = SurfacePhysicalTags[EntityTag];
           PhysList.reserve(PhysList.size() + NumPhysTags);
           for (std::size_t p = 0; p < NumPhysTags; ++p)
            { int PhysTag = 0;
              if (!R.ReadInt(PhysTag))
               return vstrdup("%s: truncated physical tag in %s", R.Path(), SectionName);
              PhysList.push_back(PhysTag);
            }
           // If a partitioned surface has no physical tags of its own, inherit
           // from its parent surface if that parent was already recorded.
           if (Partitioned && PhysList.empty() && ParentDim == 2 && ParentTag != 0)
            { const auto ParentIt = SurfacePhysicalTags.find(ParentTag);
              if (ParentIt != SurfacePhysicalTags.end())
               PhysList = ParentIt->second;
            }
         }
        else
         { if (!R.SkipInts(NumPhysTags))
            return vstrdup("%s: truncated physical tags in %s", R.Path(), SectionName);
         }

        if (Dim >= 1)
         { std::size_t NumBounding = 0;
           if (!R.ReadSizeT(NumBounding) || !R.SkipInts(NumBounding))
            return vstrdup("%s: truncated bounding entities in %s", R.Path(), SectionName);
           // MSH 4.2 appends embedded entity (dim, tag) pairs for dim >= 1.
           if (R.Minor() >= 2)
            { std::size_t NumEmbedded = 0;
              if (!R.ReadSizeT(NumEmbedded) || !R.SkipInts(2 * NumEmbedded))
               return vstrdup("%s: truncated embedded entities in %s", R.Path(), SectionName);
            }
         }
      }
   }

  if (!R.ExpectEndSection(EndKeyword))
   return vstrdup("%s: missing %s", R.Path(), EndKeyword);
  return nullptr;
}

char *ParseMSH4NodesSection(Msh4Reader &R, dVec &VertexCoordinates,
                            NodeTagTable &NodeMap)
{
  std::size_t NumEntityBlocks = 0;
  std::size_t NumNodes = 0;
  std::size_t MinNodeTag = 0;
  std::size_t MaxNodeTag = 0;
  if (!R.ReadSizeT(NumEntityBlocks) || !R.ReadSizeT(NumNodes))
   return vstrdup("%s: truncated $Nodes header", R.Path());
  if (R.Minor() >= 1)
   { if (!R.ReadSizeT(MinNodeTag) || !R.ReadSizeT(MaxNodeTag))
      return vstrdup("%s: truncated $Nodes min/max tag header", R.Path());
   }
  (void)MinNodeTag;

  VertexCoordinates.reserve(VertexCoordinates.size() + 3 * NumNodes);
  NodeMap.Reserve(NumNodes, MaxNodeTag);

  std::vector<std::size_t> BlockTags;
  std::vector<double> BlockCoords;

  for (std::size_t b = 0; b < NumEntityBlocks; ++b)
   { int EntityDim = 0;
     int EntityTag = 0;
     int Parametric = 0;
     std::size_t NumNodesInBlock = 0;
     if (R.Minor() == 0)
      { if (!R.ReadInt(EntityTag) || !R.ReadInt(EntityDim)
            || !R.ReadInt(Parametric) || !R.ReadSizeT(NumNodesInBlock))
         return vstrdup("%s: truncated MSH 4.0 $Nodes block header", R.Path());
      }
     else
      { if (!R.ReadInt(EntityDim) || !R.ReadInt(EntityTag)
            || !R.ReadInt(Parametric) || !R.ReadSizeT(NumNodesInBlock))
         return vstrdup("%s: truncated $Nodes block header", R.Path());
      }

     const std::size_t NumParam =
       (Parametric != 0 && EntityDim > 0 && EntityDim <= 3)
         ? static_cast<std::size_t>(EntityDim)
         : 0;

     if (R.Minor() == 0)
      { // MSH 4.0 interleaves tag + coordinates per node.
        for (std::size_t j = 0; j < NumNodesInBlock; ++j)
         { std::size_t NodeTag = 0;
           double X = 0.0;
           double Y = 0.0;
           double Z = 0.0;
           if (!R.ReadSizeT(NodeTag) || !R.ReadDouble(X)
               || !R.ReadDouble(Y) || !R.ReadDouble(Z)
               || !R.SkipDoubles(NumParam))
            return vstrdup("%s: truncated MSH 4.0 node data", R.Path());
           const auto DenseIdx = static_cast<int>(VertexCoordinates.size() / 3);
           VertexCoordinates.push_back(X);
           VertexCoordinates.push_back(Y);
           VertexCoordinates.push_back(Z);
           NodeMap.Insert(NodeTag, DenseIdx);
         }
      }
     else
      { // MSH 4.1+: all tags in block first, then all coordinate tuples.
        if (!R.ReadSizeTArray(BlockTags, NumNodesInBlock))
         return vstrdup("%s: truncated node tags in $Nodes block", R.Path());

        const std::size_t Stride = 3 + NumParam;
        if (!R.ReadDoubleArray(BlockCoords, Stride * NumNodesInBlock))
         return vstrdup("%s: truncated node coordinates in $Nodes block", R.Path());

        for (std::size_t j = 0; j < NumNodesInBlock; ++j)
         { const auto DenseIdx = static_cast<int>(VertexCoordinates.size() / 3);
           const std::size_t Base = Stride * j;
           VertexCoordinates.push_back(BlockCoords[Base + 0]);
           VertexCoordinates.push_back(BlockCoords[Base + 1]);
           VertexCoordinates.push_back(BlockCoords[Base + 2]);
           NodeMap.Insert(BlockTags[j], DenseIdx);
         }
      }
   }

  if (!R.ExpectEndSection("$EndNodes"))
   return vstrdup("%s: missing $EndNodes", R.Path());
  return nullptr;
}

char *ParseMSH4ElementsSection(Msh4Reader &R, int MeshTag,
                               const std::unordered_map<int, std::vector<int>> &SurfacePhysicalTags,
                               const std::unordered_set<int> &GhostEntityTags,
                               std::vector<std::size_t> &RawTriangleNodeTags)
{
  std::size_t NumEntityBlocks = 0;
  std::size_t NumElements = 0;
  std::size_t MinElementTag = 0;
  std::size_t MaxElementTag = 0;
  if (!R.ReadSizeT(NumEntityBlocks) || !R.ReadSizeT(NumElements))
   return vstrdup("%s: truncated $Elements header", R.Path());
  if (R.Minor() >= 1)
   { if (!R.ReadSizeT(MinElementTag) || !R.ReadSizeT(MaxElementTag))
      return vstrdup("%s: truncated $Elements min/max tag header", R.Path());
   }
  (void)NumElements;
  (void)MinElementTag;
  (void)MaxElementTag;

  std::vector<std::size_t> BlockData;

  for (std::size_t b = 0; b < NumEntityBlocks; ++b)
   { int EntityDim = 0;
     int EntityTag = 0;
     int ElType = 0;
     std::size_t NumElInBlock = 0;
     if (R.Minor() == 0)
      { if (!R.ReadInt(EntityTag) || !R.ReadInt(EntityDim)
            || !R.ReadInt(ElType) || !R.ReadSizeT(NumElInBlock))
         return vstrdup("%s: truncated MSH 4.0 $Elements block header", R.Path());
      }
     else
      { if (!R.ReadInt(EntityDim) || !R.ReadInt(EntityTag)
            || !R.ReadInt(ElType) || !R.ReadSizeT(NumElInBlock))
         return vstrdup("%s: truncated $Elements block header", R.Path());
      }

     bool Selected = (ElType == TYPE_TRIANGLE) && !GhostEntityTags.contains(EntityTag);
     if (Selected && MeshTag != -1)
      { Selected = false;
        if (EntityDim == 2)
         { const auto It = SurfacePhysicalTags.find(EntityTag);
           if (It != SurfacePhysicalTags.end())
            { const auto &Tags = It->second;
              Selected = std::find(Tags.begin(), Tags.end(), MeshTag) != Tags.end();
            }
         }
      }

     if (Selected)
      { if (!R.ReadSizeTArray(BlockData, 4 * NumElInBlock))
         return vstrdup("%s: truncated triangle block in $Elements", R.Path());
        RawTriangleNodeTags.reserve(RawTriangleNodeTags.size() + 3 * NumElInBlock);
        for (std::size_t e = 0; e < NumElInBlock; ++e)
         { const std::size_t Base = 4 * e;
           RawTriangleNodeTags.push_back(BlockData[Base + 1]);
           RawTriangleNodeTags.push_back(BlockData[Base + 2]);
           RawTriangleNodeTags.push_back(BlockData[Base + 3]);
         }
      }
     else
      { const int NodesPerEl = GmshElementNumNodes(ElType);
        if (NodesPerEl > 0)
         { const std::size_t ValuesPerEl = 1 + static_cast<std::size_t>(NodesPerEl);
           if (!R.SkipSizeTs(ValuesPerEl * NumElInBlock))
            return vstrdup("%s: truncated element block (type %d) in $Elements",
                           R.Path(), ElType);
         }
        else if (R.IsBinary())
         { return vstrdup("%s: unsupported GMSH element type %d in binary MSH4 file",
                          R.Path(), ElType);
         }
        else
         { // ASCII fallback for an unknown element type: consume remainder of
           // block-header line, then skip NumElInBlock element lines.
           std::string Scratch;
           int DummyLine = R.Line();
           if (!ReadLine(R.Stream(), Scratch, DummyLine))
            return vstrdup("%s: truncated element block (type %d) in $Elements",
                           R.Path(), ElType);
           for (std::size_t e = 0; e < NumElInBlock; ++e)
            if (!ReadLine(R.Stream(), Scratch, DummyLine))
             return vstrdup("%s: truncated element block (type %d) in $Elements",
                            R.Path(), ElType);
         }
      }
   }

  if (!R.ExpectEndSection("$EndElements"))
   return vstrdup("%s: missing $EndElements", R.Path());
  return nullptr;
}

char *ParseGMSH4(FILE *MeshFile, const char *FileName, int MeshTag,
                 int MinorVersion, bool Binary, bool SwapBytes, int DataSize,
                 int LineNum, dVec &VertexCoordinates, iVec &PanelVertexIndices)
{
  Msh4Reader Reader(MeshFile, FileName, LineNum, MinorVersion, Binary, SwapBytes, DataSize);

  VertexCoordinates.clear();
  PanelVertexIndices.clear();

  std::unordered_map<int, std::vector<int>> SurfacePhysicalTags;
  std::unordered_set<int> GhostEntityTags;
  NodeTagTable NodeMap;
  std::vector<std::size_t> RawTriangleNodeTags;
  bool SawNodes = false;
  bool SawElements = false;

  std::string Line;
  while (ReadLine(MeshFile, Line, LineNum))
   { const std::string Section = TrimWhitespace(Line);
     if (Section.empty())
      continue;
     if (Section[0] != '$')
      return vstrdup("%s:%i: expected '$' section header, got '%s'",
                     FileName, LineNum, Section.c_str());

     if (Section == "$Entities")
      { char *Err = ParseMSH4EntitiesSection(Reader, false, SurfacePhysicalTags, GhostEntityTags);
        if (Err != nullptr)
         return Err;
      }
     else if (Section == "$PartitionedEntities")
      { char *Err = ParseMSH4EntitiesSection(Reader, true, SurfacePhysicalTags, GhostEntityTags);
        if (Err != nullptr)
         return Err;
      }
     else if (Section == "$Nodes")
      { SawNodes = true;
        char *Err = ParseMSH4NodesSection(Reader, VertexCoordinates, NodeMap);
        if (Err != nullptr)
         return Err;
      }
     else if (Section == "$Elements")
      { SawElements = true;
        char *Err = ParseMSH4ElementsSection(Reader, MeshTag, SurfacePhysicalTags,
                                             GhostEntityTags, RawTriangleNodeTags);
        if (Err != nullptr)
         return Err;
      }
     else
      { const std::string EndKeyword = "$End" + Section.substr(1);
        const bool AlwaysAscii =
          (Section == "$PhysicalNames") || (Section == "$InterpolationScheme");
        if (!Reader.SkipUnknownSection(EndKeyword, AlwaysAscii))
         return vstrdup("%s: unterminated section %s (missing %s)",
                        FileName, Section.c_str(), EndKeyword.c_str());
      }
   }

  if (!SawNodes)
   return vstrdup("%s: MSH4 file has no $Nodes section", FileName);
  if (!SawElements)
   return vstrdup("%s: MSH4 file has no $Elements section", FileName);

  const std::vector<int> WeldMap = PostProcessMeshVertices(VertexCoordinates, FileName);

  PanelVertexIndices.reserve(RawTriangleNodeTags.size());
  for (const std::size_t Tag : RawTriangleNodeTags)
   { const int DenseIdx = NodeMap.Lookup(Tag);
     if (DenseIdx < 0)
      return vstrdup("%s: triangle references undefined node tag %zu", FileName, Tag);
     PanelVertexIndices.push_back(WeldMap[static_cast<std::size_t>(DenseIdx)]);
   }

  return nullptr;
}

} // namespace

/*************************************************************/
/* NodeTagTable                                              */
/*************************************************************/
void NodeTagTable::Reserve(std::size_t NumNodes, std::size_t MaxTag)
{
  if (MaxTag > 0 && MaxTag <= 2 * NumNodes + 1024 && MaxTag <= MAX_DENSE_TAG_TABLE)
   { if (!UseDense && Sparse.empty())
      { UseDense = true;
        Dense.assign(MaxTag + 1, -1);
      }
     else if (UseDense && MaxTag + 1 > Dense.size())
      { Dense.resize(MaxTag + 1, -1);
      }
   }
  else
   { Sparse.reserve(Sparse.size() + NumNodes);
   }
}

void NodeTagTable::Insert(std::size_t Tag, int DenseIndex)
{
  if (UseDense && Tag < Dense.size())
   Dense[Tag] = DenseIndex;
  else
   Sparse[Tag] = DenseIndex;
}

int NodeTagTable::Lookup(std::size_t Tag) const
{
  if (UseDense && Tag < Dense.size())
   return Dense[Tag];
  const auto It = Sparse.find(Tag);
  return (It != Sparse.end()) ? It->second : -1;
}

/*************************************************************/
/* Shared vertex snapping and mesh-scale-relative welding    */
/*************************************************************/
std::vector<int> PostProcessMeshVertices(dVec &VertexCoordinates,
                                         const char *FileName)
{
  const std::size_t NumNodes = VertexCoordinates.size() / 3;

  const char *PixelEnv = std::getenv("SCUFF_PIXEL_SIZE");
  if (PixelEnv != nullptr)
   { double PixelSize = 0.0;
     LineScanner Sc(PixelEnv);
     if (!Sc.ReadDouble(PixelSize) || PixelSize <= 0.0)
      Log("Invalid specification for SCUFF_PIXEL_SIZE (ignoring)");
     else
      { Log("Rounding all vertex coordinates to be an integer multiple of %e", PixelSize);
        for (double &Coord : VertexCoordinates)
         Coord = PixelSize * std::round(Coord / PixelSize);
      }
   }

  std::vector<int> NodeParent(NumNodes);
  for (std::size_t nn = 0; nn < NumNodes; ++nn)
   NodeParent[nn] = static_cast<int>(nn);

  int NumRedundantNodes = 0;
  if (NumNodes > 1)
   { const double *Vertices = VertexCoordinates.data();
     std::array<double, 3> MinCorner{Vertices[0], Vertices[1], Vertices[2]};
     std::array<double, 3> MaxCorner{Vertices[0], Vertices[1], Vertices[2]};
     for (std::size_t nn = 1; nn < NumNodes; ++nn)
      for (std::size_t nc = 0; nc < 3; ++nc)
       { const double Val = Vertices[3 * nn + nc];
         MinCorner[nc] = std::min(MinCorner[nc], Val);
         MaxCorner[nc] = std::max(MaxCorner[nc], Val);
       }
     const double DX = MaxCorner[0] - MinCorner[0];
     const double DY = MaxCorner[1] - MinCorner[1];
     const double DZ = MaxCorner[2] - MinCorner[2];
     const double MeshDiagonal = std::sqrt(DX * DX + DY * DY + DZ * DZ);
     const double WeldTol = WELD_RELTOL * MeshDiagonal;

     auto FindNode = [&NodeParent](int nn) {
       while (NodeParent[static_cast<std::size_t>(nn)] != nn)
        { auto &Parent = NodeParent[static_cast<std::size_t>(nn)];
          Parent = NodeParent[static_cast<std::size_t>(Parent)];
          nn = Parent;
        }
       return nn;
     };

     std::vector<int> Order(NumNodes);
     for (std::size_t nn = 0; nn < NumNodes; ++nn)
      Order[nn] = static_cast<int>(nn);
     std::sort(Order.begin(), Order.end(), [Vertices](int na, int nb) {
       return Vertices[3 * static_cast<std::size_t>(na)]
            < Vertices[3 * static_cast<std::size_t>(nb)];
     });

     for (std::size_t ii = 0; ii < NumNodes; ++ii)
      { const int na = Order[ii];
        const std::size_t BaseA = 3 * static_cast<std::size_t>(na);
        for (std::size_t jj = ii + 1; jj < NumNodes; ++jj)
         { const int nb = Order[jj];
           const std::size_t BaseB = 3 * static_cast<std::size_t>(nb);
           if (Vertices[BaseB] - Vertices[BaseA] >= WeldTol)
            break;
           const double d0 = Vertices[BaseB + 0] - Vertices[BaseA + 0];
           const double d1 = Vertices[BaseB + 1] - Vertices[BaseA + 1];
           const double d2 = Vertices[BaseB + 2] - Vertices[BaseA + 2];
           if (std::sqrt(d0 * d0 + d1 * d1 + d2 * d2) < WeldTol)
            { const int RootA = FindNode(na);
              const int RootB = FindNode(nb);
              if (RootA != RootB)
               { // Lower-indexed node survives.
                 if (RootA < RootB)
                  NodeParent[static_cast<std::size_t>(RootB)] = RootA;
                 else
                  NodeParent[static_cast<std::size_t>(RootA)] = RootB;
                 ++NumRedundantNodes;
               }
            }
         }
      }

     if (NumRedundantNodes > 0)
      for (std::size_t nn = 0; nn < NumNodes; ++nn)
       NodeParent[nn] = FindNode(static_cast<int>(nn));
   }

  if (NumRedundantNodes > 0)
   Log("Welded %i redundant vertices in mesh file %s", NumRedundantNodes, FileName);
  if (static_cast<std::size_t>(NumRedundantNodes) > NumNodes / 100)
   Warn("%i of %zu vertices welded in mesh file %s; the mesh coordinates are "
        "probably not in scuff-em's default length unit (microns). Check "
        "your mesh!", NumRedundantNodes, NumNodes, FileName);

  return NodeParent;
}

/*************************************************************/
/* Read vertices and panels from a GMSH .msh file to specify */
/* a surface (MSH v1, v2 ASCII, and v4.0/4.1/4.2 ASCII &     */
/* binary).                                                  */
/* If MeshTag == -1, then all triangular panels are read.    */
/* Otherwise, only panels on the specified physical surface  */
/* region are read.                                          */
/*************************************************************/
char *ParseGMSHFile(FILE *MeshFile, const char *FileName, int MeshTag,
                    dVec &VertexCoordinates, iVec &PanelVertexIndices)
{
  int LineNum = 0;
  std::string Line;
  if (!ReadLine(MeshFile, Line, LineNum))
   return vstrdup("%s:%i: failed to find valid MSH file version specification", FileName, LineNum);

  const std::string FirstKeyword = TrimWhitespace(Line);
  if (FirstKeyword == "$NOD")
   return ParseGMSH12(MeshFile, FileName, MeshTag, FORMAT_GMSH1, LineNum,
                      VertexCoordinates, PanelVertexIndices);

  if (FirstKeyword != "$MeshFormat")
   return vstrdup("%s:%i: expected $MeshFormat or $NOD keyword", FileName, LineNum);

  if (!ReadLine(MeshFile, Line, LineNum))
   return vstrdup("%s:%i: failed to read MSH format version line", FileName, LineNum);

  double MeshFormatVersion = 0.0;
  int FileType = 0;
  int DataSize = 0;
  { LineScanner Sc(Line);
    if (!Sc.ReadDouble(MeshFormatVersion) || !Sc.ReadInt(FileType) || !Sc.ReadInt(DataSize))
     return vstrdup("%s:%i: invalid $MeshFormat header line", FileName, LineNum);
  }

  if (FileType != 0 && FileType != 1)
   return vstrdup("%s:%i: invalid MSH file-type %d (expected 0 or 1)", FileName, LineNum, FileType);

  bool SwapBytes = false;
  if (FileType == 1)
   { std::int32_t One = 0;
     if (std::fread(&One, sizeof(One), 1, MeshFile) != 1)
      return vstrdup("%s:%i: truncated binary endianness marker in $MeshFormat", FileName, LineNum);
     if (One == 1)
      SwapBytes = false;
     else if (SwapEndian(One) == 1)
      SwapBytes = true;
     else
      return vstrdup("%s:%i: invalid binary endianness marker in $MeshFormat", FileName, LineNum);
   }

  // Consume optional newline after binary marker and expect $EndMeshFormat.
  bool FoundEndFormat = false;
  while (ReadLine(MeshFile, Line, LineNum))
   { const std::string Trimmed = TrimWhitespace(Line);
     if (Trimmed.empty())
      continue;
     if (Trimmed == "$EndMeshFormat")
      FoundEndFormat = true;
     break;
   }
  if (!FoundEndFormat)
   return vstrdup("%s:%i: expected $EndMeshFormat keyword", FileName, LineNum);

  const int MajorFormat = static_cast<int>(MeshFormatVersion);
  if (MajorFormat == FORMAT_GMSH2)
   { if (FileType != 0)
      return vstrdup("%s:%i: binary MSH v2 format is not supported by native reader "
                     "(use ASCII MSH v2, MSH v4, or build with SCUFF_WITH_GMSH=ON)",
                     FileName, LineNum);
     return ParseGMSH12(MeshFile, FileName, MeshTag, FORMAT_GMSH2, LineNum,
                        VertexCoordinates, PanelVertexIndices);
   }

  if (MajorFormat == FORMAT_GMSH4)
   { const int SubVersion = static_cast<int>(std::lround(MeshFormatVersion * 10.0));
     if (SubVersion < 40 || SubVersion > 42)
      return vstrdup("%s:%i: unsupported MSH v4 revision v%g (supported: 4.0, 4.1, 4.2)",
                     FileName, LineNum, MeshFormatVersion);
     if (SubVersion == 40 && FileType == 1)
      return vstrdup("%s:%i: binary MSH 4.0 format is not supported (binary MSH4 starts at v4.1)",
                     FileName, LineNum);
     if (FileType == 1 && DataSize != 4 && DataSize != 8)
      return vstrdup("%s:%i: unsupported binary MSH4 data-size %d (expected 4 or 8)",
                     FileName, LineNum, DataSize);
     return ParseGMSH4(MeshFile, FileName, MeshTag, SubVersion - 40,
                       FileType == 1, SwapBytes, DataSize, LineNum,
                       VertexCoordinates, PanelVertexIndices);
   }

  return vstrdup("%s:%i: unsupported MSH format version v%g (supported: v1, v2, v4.0-4.2)",
                 FileName, LineNum, MeshFormatVersion);
}

/***************************************************************/
/* Given an open file f, read lines until one is found that    */
/* contains the given search string. Returns the number of     */
/* lines read or 0 if the file ended before the string was     */
/* found. If the return value is nonzero, Line contains the    */
/* last line read from the file.                               */
/***************************************************************/
namespace {

int SkipTo(FILE *Fp, const char *SearchString, std::string &Line)
{
  int Lines = 0;
  while (ReadLine(Fp, Line, Lines))
   { if (Line.find(SearchString) != std::string::npos)
      return Lines;
   }
  return 0;
}

} // namespace

/***************************************************************/
/* Constructor helper function for reading in nodes and        */
/* elements for a .mphtxt file as produced by COMSOL           */
/***************************************************************/
char *ParseComsolFile(FILE *MeshFile, const char *FileName, int MeshTag,
                      dVec &VertexCoordinates, iVec &PanelVertexIndices)
{
  if (MeshTag != -1)
   Warn("mesh tagging not supported for COMSOL files (ignoring mesh tag %i)", MeshTag);

  std::string Line;
  int LineNum = 0;
  int LinesRead = SkipTo(MeshFile, "# number of mesh points", Line);
  if (LinesRead == 0)
   return vstrdup("%s: failed to find line '# number of mesh points'", FileName);
  LineNum += LinesRead;

  int NumVertices = 0;
  { LineScanner Sc(Line);
    if (!Sc.ReadInt(NumVertices) || NumVertices < 0)
     return vstrdup("%s:%i: invalid number of vertices (%i)", FileName, LineNum, NumVertices);
  }

  LinesRead = SkipTo(MeshFile, "# Mesh point coordinates", Line);
  if (LinesRead == 0)
   return vstrdup("%s: failed to find line '# Mesh point coordinates'", FileName);
  LineNum += LinesRead;

  VertexCoordinates.clear();
  VertexCoordinates.reserve(3 * static_cast<std::size_t>(NumVertices));
  for (int nv = 0; nv < NumVertices; ++nv)
   { if (!ReadLine(MeshFile, Line, LineNum))
      return vstrdup("%s: unexpected end of file", FileName);

     std::array<double, 3> V{};
     LineScanner Sc(Line);
     if (!Sc.ReadDouble(V[0]) || !Sc.ReadDouble(V[1]) || !Sc.ReadDouble(V[2]))
      return vstrdup("%s:%i: syntax error", FileName, LineNum);
     VertexCoordinates.push_back(V[0]);
     VertexCoordinates.push_back(V[1]);
     VertexCoordinates.push_back(V[2]);
   }
  if (VertexCoordinates.size() != 3 * static_cast<std::size_t>(NumVertices))
   return vstrdup("%s: stated number of vertices (%i) disagrees with actual (%zu)",
                  FileName, NumVertices, VertexCoordinates.size() / 3);

  LinesRead = SkipTo(MeshFile, "3 # number of nodes per element", Line);
  if (LinesRead == 0)
   return vstrdup("%s: failed to find line '3 # number of nodes per element'", FileName);
  LineNum += LinesRead;

  if (!ReadLine(MeshFile, Line, LineNum))
   return vstrdup("%s: unexpected end of file", FileName);
  int NumPanels = 0;
  { LineScanner Sc(Line);
    if (!Sc.ReadInt(NumPanels) || NumPanels < 0
        || Line.find("# number of elements") == std::string::npos)
     return vstrdup("%s:%i: syntax error", FileName, LineNum);
  }

  if (!ReadLine(MeshFile, Line, LineNum))
   return vstrdup("%s: unexpected end of file", FileName);
  if (Line.find("# Elements") == std::string::npos)
   return vstrdup("%s:%i: syntax error", FileName, LineNum);

  PanelVertexIndices.clear();
  PanelVertexIndices.reserve(3 * static_cast<std::size_t>(NumPanels));
  for (int np = 0; np < NumPanels; ++np)
   { if (!ReadLine(MeshFile, Line, LineNum))
      return vstrdup("%s: unexpected end of file", FileName);

     std::array<int, 3> VI{};
     LineScanner Sc(Line);
     if (!Sc.ReadInt(VI[0]) || !Sc.ReadInt(VI[1]) || !Sc.ReadInt(VI[2]))
      return vstrdup("%s:%i: syntax error", FileName, LineNum);

     PanelVertexIndices.push_back(VI[0]);
     PanelVertexIndices.push_back(VI[1]);
     PanelVertexIndices.push_back(VI[2]);
   }
  if (PanelVertexIndices.size() != 3 * static_cast<std::size_t>(NumPanels))
   return vstrdup("%s: stated number of panels (%i) disagrees with actual (%zu)",
                  FileName, NumPanels, PanelVertexIndices.size() / 3);

  return nullptr;
}

} // namespace scuff
